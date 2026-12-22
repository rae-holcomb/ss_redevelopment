#!/usr/bin/env python3
"""P136: run the unchanged pipeline on real TESS stars, then measure eclipses at the trial periods of every declined star.

Same steps as benchmarks/scorecard.score_one_star (default candidate methods, SAP flux, 30-min grid). Everything needed to apply any limits later
is stored, one JSON line per star, so tuning needs no rerun. Resumable: stars already in the output are skipped.

Usage: nice -n 15 python tools/eb_second_look/run_stars.py --stars stars.csv --root DIR --out rows.jsonl [--split tune] [--n-workers 2]
  stars.csv needs star_id and product; files are <root>/<product>/<star_id>/*lc.fits
"""
from __future__ import annotations

import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / "claude_files"), str(REPO / "benchmarks")]
import determinism  # noqa: E402

determinism.pin_blas_threads()
import argparse  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import eclipse_look as el  # noqa: E402


def run_one(a: tuple) -> dict:
    star, folder = a
    warnings.simplefilter("ignore")
    from acf_utils import STAGE1_MAX_LAG_FRAC, compute_acf
    from comb_fit import fit_rotation_period
    from guesses import two_view_guesses
    from scorecard import DEFAULT_PIPELINE_METHODS, N_GUESSES, N_GUESSES_DEFAULT, discover_guess_functions
    from tess_lc import load_tess_star
    t0 = time.perf_counter()
    try:
        lc = load_tess_star(sorted(Path(folder).glob("*lc.fits")), flux_column="SAP_FLUX")
        t, f = lc.time, lc.flux
        lags, acf, counts = compute_acf(t, f, return_counts=True)
        l1, a1 = compute_acf(t, f, max_lag_frac=STAGE1_MAX_LAG_FRAC)
        fns, pooled = discover_guess_functions(), []
        for m in DEFAULT_PIPELINE_METHODS:
            pooled += two_view_guesses(fns[m], t, f, (l1, a1), (lags, acf), n_guesses=N_GUESSES.get(m, N_GUESSES_DEFAULT))
        r = fit_rotation_period(lags, acf, pooled, acf_counts=counts)
        ok = np.isfinite(f)
        sr = r.searchable_range or dict(p_min=0.125, p_max=float(np.ptp(t[ok])) / 2)
        rec = dict(star_id=star, final_period=float(r.best_fit.P) if r.success else None, proposed=[float(g.P0) for g in pooled],
                   candidates=[dict(P0=float(c.period), P=float(c.fit.P), redchi=float(c.fit.redchi), passed=bool(c.passed_gates), failed=c.failed_gates)
                               for c in r.candidates],
                   p_min=float(sr["p_min"]), p_max=float(sr["p_max"]), n_sectors=len(lc.sectors_used), decline=(r.decline_reason or {}).get("kind", ""))
        t1 = time.perf_counter()
        rec["looks"] = [] if r.success else el.measure_all(t, f, [c.period for c in r.candidates], rec["p_min"], rec["p_max"])
        rec.update(error=None, pipeline_s=t1 - t0, look_s=time.perf_counter() - t1)
        return rec
    except Exception as e:  # noqa: BLE001 - recorded, reported by the caller
        return dict(star_id=star, error=f"{type(e).__name__}: {e}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stars", required=True)
    ap.add_argument("--root", required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--split")
    ap.add_argument("--n-workers", type=int, default=2)
    a = ap.parse_args()
    s = pd.read_csv(a.stars)
    s = s[s.split == a.split] if a.split else s
    done = {json.loads(x)["star_id"] for x in a.out.read_text().splitlines()} if a.out.exists() else set()
    todo = [(r.star_id, f"{a.root}/{r.product}/{r.star_id}") for r in s.itertuples() if r.star_id not in done]
    a.out.parent.mkdir(parents=True, exist_ok=True)
    n_err = 0
    with open(a.out, "a") as h, ProcessPoolExecutor(a.n_workers, initializer=determinism.init_worker) as ex:
        for k, r in enumerate(ex.map(run_one, todo, chunksize=2), 1):
            n_err += r["error"] is not None
            h.write(json.dumps(r) + "\n")
            h.flush()
            if k % 25 == 0 or k == len(todo):
                print(f"{k}/{len(todo)} stars, {n_err} errors", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
