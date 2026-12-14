#!/usr/bin/env python3
"""P68: re-run Stage 1 (every guess_* method) and an oracle comb fit on sampled missing-candidate stars.

The pool is the ranker v1 loss category ``no_correct_cand_searchable`` (430 star-tables): searchable
rotators whose candidate table has no ``correct`` or ``diffrot`` candidate. For each sampled star-table
this script reloads the light curve exactly as ``tools/build_feature_tables.py`` does, runs every
guess_* method through ``two_view_guesses`` and keeps their spectra, then fits the comb with a single
*oracle* guess at the true period (P0 = P_eq) under the default comb variant. Per-star results are
pickled (spectra, LC, oracle fit) to --cache (outside the repo) and summarised in --out (CSV).

    python reports/2026-11-22_p68-missing-candidates/rerun_sample.py --sample data/sample.csv \
        --cache <scratch>/p68_cache --out data/rerun_metrics.csv --n-workers 2
    python ... --pool-oracle   # oracle fit only (no spectra) on every star in --sample

Diagnosis only: it changes no pipeline code.
"""
from __future__ import annotations

import argparse
import os
import pickle
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "claude_files"))
sys.path.insert(0, str(ROOT / "benchmarks"))
sys.path.insert(0, str(ROOT / "tools"))
sys.path.insert(0, str(ROOT / "tools" / "audit"))

import determinism  # noqa: E402

determinism.pin_blas_threads()

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import build_feature_tables as bft  # noqa: E402
import evaluation as ev  # noqa: E402
import scorecard as sc  # noqa: E402
from acf_utils import STAGE1_MAX_LAG_FRAC, compute_acf  # noqa: E402
from comb_fit import fit_rotation_period  # noqa: E402
from guesses import InitialGuess, two_view_guesses  # noqa: E402

MANIFESTS = {"dev_medium": "datasets/dev_medium_clean.csv", "dev_medium_b": "datasets/dev_medium_b_clean.csv"}
DATA_ROOT = "data/smarts_dev"


def tasks_for(sample: pd.DataFrame) -> list:
    """Scorecard task dicts for the sampled (set, mode, star_id) rows, in sample order."""
    out = []
    for (s, m), grp in sample.groupby(["set", "mode"], sort=False):
        ns = argparse.Namespace(manifest=str(ROOT / MANIFESTS[s]), data_root=str(ROOT / DATA_ROOT),
                                ignore_manifest_sectors=(m == "fullyear"), flags=None,
                                coherent_list=None, only=None, limit=None, nonrotator=False, only_set=None)
        by_id = {t["star_id"]: t for t in bft.build_tasks(ns)}
        for sid in grp.star_id:
            t = dict(by_id[sid])
            t["set"], t["mode"] = s, m
            out.append(t)
    return out


def _spectra(guesses: list) -> dict:
    """Pull each method's spectrum (period grid, power) out of its guesses' info dicts.

    Keys: '<method>' for the short-view (or only) spectrum, '<method>_long' for a long-view one.
    Spectra are deduplicated by grid identity.
    """
    out, seen = {}, set()
    for g in guesses:
        info = g.info or {}
        if "periodogram" in info:
            p, pw = info["periodogram"]
        elif "fft_freq" in info:
            p, pw = 1.0 / np.asarray(info["fft_freq"]), np.asarray(info["fft_power"])
        elif "gwps" in info:
            p, pw = np.asarray(info["periods"]), np.asarray(info["gwps"])
        else:
            continue
        key = (g.method, len(p), float(np.min(p)), float(np.max(p)))
        if key in seen:
            continue
        seen.add(key)
        name = g.method if g.method not in out else g.method + "_long"
        if name in out:
            name = f"{g.method}_{len(out)}"
        o = np.argsort(p)
        out[name] = (np.asarray(p)[o].astype(float), np.asarray(pw)[o].astype(float))
    return out


def run_one(task: dict, cache: str, spectra: bool) -> dict:
    """Reload one star, run Stage 1 + oracle fit, pickle the details, return a summary row."""
    warnings.simplefilter("ignore")
    t0 = time.perf_counter()
    row = dict(set=task["set"], mode=task["mode"], star_id=task["star_id"])
    try:
        star_id, t, f, true_p, prange, meta, sectors = sc._load(task)
        lags, acf, counts = compute_acf(t, f, return_counts=True)
        guesses = []
        if spectra:
            lags1, acf1 = compute_acf(t, f, max_lag_frac=STAGE1_MAX_LAG_FRAC)
            for name, fn in sc.discover_guess_functions().items():
                try:
                    flux_in = sc._gap_filled(f) if name == "wavelet" else f
                    guesses.extend(two_view_guesses(fn, t, flux_in, (lags1, acf1), (lags, acf),
                                                    n_guesses=sc.N_GUESSES.get(name, sc.N_GUESSES_DEFAULT)))
                except Exception as exc:  # noqa: BLE001
                    row[f"err_{name}"] = f"{type(exc).__name__}: {exc}"
        # oracle: the comb fit seeded at the true period only
        res = fit_rotation_period(lags, acf, [InitialGuess(P0=float(true_p), method="lombscargle", rank=1,
                                                           strength=1.0)], acf_counts=counts)
        cand = (res.candidates or [None])[0]
        fitP = float(cand.fit.P) if cand is not None and cand.fit is not None else np.nan
        row.update(true_period=true_p, P_lo=prange[0] if prange else np.nan, P_hi=prange[1] if prange else np.nan,
                   oracle_success=bool(res.success), oracle_fitted_P=fitP,
                   oracle_outcome=ev.classify_period(fitP if np.isfinite(fitP) else None, true_p, 0.1, prange),
                   oracle_passed_gates=bool(cand.passed_gates) if cand is not None else False,
                   oracle_n_fit=len(res.candidates), oracle_n_failed=len(res.failed_candidates),
                   oracle_beyond_reach=len(res.beyond_reach_candidates),
                   oracle_decline=";".join((res.decline_reason or {}).get("gates", [])),
                   oracle_decline_kind=(res.decline_reason or {}).get("kind", ""))
        ok = np.isfinite(f)
        d = np.diff(f[ok])
        row.update(n_points=int(ok.sum()), baseline=float(t[ok][-1] - t[ok][0]),
                   sigma_ptp=float(1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2)),
                   flux_p5_p95=float(np.percentile(f[ok], 95) - np.percentile(f[ok], 5)))
        if spectra:
            # downsample the LC for plotting (2 h bins keep sub-day shape for P >~ 0.2 d)
            with open(os.path.join(cache, f"{task['set']}__{task['mode']}__{star_id}.pkl"), "wb") as fh:
                pickle.dump(dict(t=t.astype(np.float32), f=f.astype(np.float32), lags=lags, acf=acf,
                                 spectra=_spectra(guesses),
                                 guesses=[(g.method, g.P0, g.rank, g.strength) for g in guesses],
                                 row=row), fh, protocol=pickle.HIGHEST_PROTOCOL)
    except Exception as exc:  # noqa: BLE001
        row["error"] = f"{type(exc).__name__}: {exc}"
    row["seconds"] = time.perf_counter() - t0
    return row


def main(argv=None):
    """CLI entry point."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--sample", required=True)
    ap.add_argument("--cache", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-workers", type=int, default=2)
    ap.add_argument("--pool-oracle", action="store_true", help="oracle fit only, no Stage-1 spectra")
    args = ap.parse_args(argv)
    os.chdir(ROOT)
    os.makedirs(args.cache, exist_ok=True)
    sample = pd.read_csv(args.sample)
    tasks = tasks_for(sample)
    rows = []
    with ProcessPoolExecutor(args.n_workers, initializer=determinism.init_worker) as ex:
        futs = [ex.submit(run_one, t, args.cache, not args.pool_oracle) for t in tasks]
        for i, fu in enumerate(as_completed(futs), 1):
            rows.append(fu.result())
            if i % 10 == 0:
                print(f"{i}/{len(tasks)}", flush=True)
    pd.DataFrame(rows).to_csv(args.out, index=False)


if __name__ == "__main__":
    main()
