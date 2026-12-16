#!/usr/bin/env python3
"""P103 probe: run the unchanged pipeline on known EBs / pulsators and record what happens at each stage.

For each star of reports/2026-12-16_p103-periodic-vars-scope/data/probe_round<k>.csv:
  1. Preprocessing: the loader's pipeline-ready light curve (TESS: tess_lc.load_tess_star, SAP_FLUX, 30-min grid; WG6:
     wg6.load_wg6_roman, F146, one 71-d season) and, for TESS, the raw native-cadence SAP flux, to check that eclipses /
     pulsations survive (fractional amplitude retained after the regrid; no point is clipped anywhere in either loader).
  2. Stage 1: every guess_* method, exactly as benchmarks/scorecard.score_one_star calls it; is P_true, P_true/2 or 2 P_true
     (EBs: P_orb, P_orb/2, 2 P_orb) proposed by any method?
  3. Stage 2: fit_rotation_period on the pooled default-method candidates; gate outcomes of the best candidate at each
     truth-related period; the final answer, classified against P_true with evaluation.classify_period.
Writes data/probe_results.csv (one row per star) and data/probe_candidates_round<k>.csv; light curves + ACF for figures go
to <main>/data/p103/probe_cache/<star>.npz (gitignored).

TESS files are read from <main>/data/p103/tess/spoc/TIC<tic>/ (fetched by --download, a few sectors per star).
The WG6 zips are read in place from the Data_Vault drive (checks the mount).

Usage:
  python tools/audit/p103_probe.py --round 1 --download      # MAST: <= MAX_SECTORS TESS-SPOC sectors per TESS star
  nice -n 15 python tools/audit/p103_probe.py --round 1      # the probe (1 process, ~1 min per star)
"""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "claude_files"))
import determinism  # noqa: E402

determinism.pin_blas_threads()

import argparse  # noqa: E402
import glob  # noqa: E402
import warnings  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.join(REPO, "benchmarks"))
sys.path.insert(0, os.path.join(REPO, "tools"))
import evaluation as ev  # noqa: E402
from acf_utils import STAGE1_MAX_LAG_FRAC, compute_acf  # noqa: E402
from comb_fit import fit_rotation_period  # noqa: E402
from guesses import two_view_guesses  # noqa: E402

OUT = os.path.join(REPO, "reports", "2026-12-16_p103-periodic-vars-scope", "data")
MAIN_DATA = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p103")
TESS_ROOT = MAIN_DATA / "tess"
CACHE = MAIN_DATA / "probe_cache"
MAX_SECTORS = 4
MAX_SECTORS_BY_CLS = {"red-giant SR": 13}  # 36-56 d periods need ~1 yr of CVZ coverage to be within R/2
PIPELINE_METHODS = ("pairwise_histogram", "lombscargle", "acf_fft")  # scorecard default pool


def truth_targets(row) -> dict:
    """Truth-related periods. EBs/ELL: P_orb and its half (Rae's label rule picks one, the probe records both)."""
    p = float(row["P_true"])
    return {"P_true": p, "P_true/2": p / 2, "2P_true": 2 * p}


def _rel(m, p):
    return abs(m - p) / p


def download(stars: pd.DataFrame) -> None:
    import download_tess_validation as dtv
    log = lambda msg: print(msg, flush=True)  # noqa: E731
    t = stars[stars["source"] == "TESS"].copy()
    t["tic"] = t["star_id"].str.replace("TIC", "").astype(int)
    plan = dtv.query_plan(t, ["spoc"], log)
    cap = dict(zip(t["tic"], t["cls"].map(MAX_SECTORS_BY_CLS).fillna(MAX_SECTORS).astype(int)))
    plan = pd.concat([g.sort_values("sector").head(cap[k]) for k, g in plan.groupby("tic")])
    print(plan[["star_id", "sector", "size_bytes"]].to_string(), f"\n{plan.size_bytes.sum() / 1e6:.1f} MB", flush=True)
    TESS_ROOT.mkdir(parents=True, exist_ok=True)
    res = dtv.download(plan, TESS_ROOT, log)
    print(res.status.value_counts().to_string())


def load_star(row):
    """-> (time, flux, raw) with raw = (t_native, f_native) for TESS, None for WG6."""
    if row["source"] == "TESS":
        from tess_lc import load_tess_sector, load_tess_star
        paths = sorted(glob.glob(str(TESS_ROOT / "spoc" / row["star_id"] / "*_lc.fits")))
        if not paths:
            raise FileNotFoundError(f"no TESS files for {row['star_id']} (run --download)")
        lc = load_tess_star(paths, flux_column="SAP_FLUX", true_period=float(row["P_true"]))
        raws = [load_tess_sector(p, flux_column="SAP_FLUX") for p in paths]
        t0 = lc.meta["t0_btjd"]
        raw = (np.concatenate([r["time"] for r in raws]) - t0, np.concatenate([r["flux"] for r in raws]))
        return lc.time, lc.flux, raw, lc.sectors_used
    from wg6 import load_wg6_roman, resampled_root
    w = pd.read_csv(os.path.join(REPO, "datasets", "wg6_roman_v0.csv"))
    r = w[w["star_id"] == row["star_id"]].iloc[0]
    zp = resampled_root() / r["zip"]
    if not zp.exists():
        sys.exit("plug in the Data_Vault drive (WG6 zips live there)")
    lc = load_wg6_roman(str(zp), r["member"], band="F146", season=int(r["season"]), true_period=float(r["P_true"]))
    return lc.time, lc.flux, None, lc.sectors_used


def amplitude_retained(raw, t, f, p) -> float:
    """Peak-to-peak (5-95%) of the phase-folded, binned light curve after the regrid / before it, at period p."""
    def ptp(tt, ff):
        ok = np.isfinite(ff)
        ph = (tt[ok] / p) % 1.0
        nb = max(20, min(200, int(ok.sum() / 50)))
        idx = np.minimum((ph * nb).astype(int), nb - 1)
        med = np.array([np.nanmedian(ff[ok][idx == k]) if np.any(idx == k) else np.nan for k in range(nb)])
        return np.nanpercentile(med, 95) - np.nanpercentile(med, 5)
    if raw is None:
        return float("nan")
    return float(ptp(t, f) / ptp(*raw))


def probe_one(row) -> tuple:
    from scorecard import N_GUESSES, N_GUESSES_DEFAULT, _gap_filled, discover_guess_functions
    warnings.simplefilter("ignore")
    t, f, raw, sectors = load_star(row)
    tg = truth_targets(row)
    lags, acf, counts = compute_acf(t, f, return_counts=True)
    lags1, acf1 = compute_acf(t, f, max_lag_frac=STAGE1_MAX_LAG_FRAC)
    cand_rows, pooled = [], []
    for name, fn in discover_guess_functions().items():
        try:
            out = two_view_guesses(fn, t, _gap_filled(f) if name == "wavelet" else f, (lags1, acf1), (lags, acf),
                                   n_guesses=N_GUESSES.get(name, N_GUESSES_DEFAULT))
        except Exception as exc:  # noqa: BLE001
            out = []
            print(f"  {name} failed: {exc}")
        for g in out:
            cand_rows.append(dict(star_id=row["star_id"], method=name, P0=float(g.P0), rank=int(g.rank)))
        if name in PIPELINE_METHODS:
            pooled.extend(out)
    res = fit_rotation_period(lags, acf, pooled, acf_counts=counts)
    P = float(res.best_fit.P) if res.success else None
    rec = dict(star_id=row["star_id"], cls=row["cls"], subtype=row.get("subtype"), source=row["source"],
               P_true=tg["P_true"], sectors=" ".join(map(str, sectors)), n_finite=int(np.isfinite(f).sum()),
               baseline_d=float(t[-1] - t[0]), cadence_min=float(np.median(np.diff(t)) * 1440),
               amp_retained_Ptrue=amplitude_retained(raw, t, f, tg["P_true"]),
               final_period=P, final_ratio=(P / tg["P_true"]) if P else np.nan,
               final_outcome=ev.classify_period(P, tg["P_true"]), pipeline_message=res.message[:200])
    cands = pd.DataFrame(cand_rows)
    for key, p in tg.items():
        near = cands[(cands.P0 - p).abs() / p <= ev.REL_TOL] if len(cands) else cands
        rec[f"proposed_{key}"] = bool(len(near))
        rec[f"methods_{key}"] = ";".join(sorted(set(near.method))) if len(near) else ""
        fits = [r for r in res.candidates if r.fit is not None and _rel(r.fit.P, p) <= ev.REL_TOL]
        rec[f"fit_{key}"] = bool(fits)
        rec[f"passed_{key}"] = any(r.passed_gates for r in fits)
        if fits:
            best = min(fits, key=lambda r: r.fit.redchi if np.isfinite(r.fit.redchi) else np.inf)
            rec[f"failed_gates_{key}"] = ";".join(best.failed_gates) if hasattr(best, "failed_gates") else ""
    CACHE.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(CACHE / f"{row['star_id']}.npz", t=t, f=f, lags=lags, acf=acf,
                        raw_t=raw[0] if raw else np.array([]), raw_f=raw[1] if raw else np.array([]))
    return rec, cands


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--round", type=int, default=1)
    ap.add_argument("--download", action="store_true")
    a = ap.parse_args()
    stars = pd.read_csv(os.path.join(OUT, f"probe_round{a.round}.csv"))
    if a.download:
        download(stars)
        return
    recs, cands = [], []
    for _, row in stars.iterrows():
        print(row["star_id"], row["cls"], flush=True)
        try:
            r, c = probe_one(row)
        except SystemExit:
            raise
        except Exception as exc:  # noqa: BLE001
            r, c = dict(star_id=row["star_id"], cls=row["cls"], error=f"{type(exc).__name__}: {exc}"), pd.DataFrame()
        r["round"] = a.round
        if "label_rule" in row and isinstance(row["label_rule"], str):
            r["label_rule"] = row["label_rule"]
        print({k: r.get(k) for k in ("final_outcome", "final_ratio", "proposed_P_true", "proposed_P_true/2",
                                     "passed_P_true", "passed_P_true/2", "amp_retained_Ptrue", "error")}, flush=True)
        recs.append(r)
        cands.append(c)
    path = os.path.join(OUT, "probe_results.csv")
    new = pd.DataFrame(recs)
    if os.path.exists(path):
        old = pd.read_csv(path)
        new = pd.concat([old[~old.star_id.isin(new.star_id)], new], ignore_index=True)
    new.to_csv(path, index=False)
    pd.concat(cands, ignore_index=True).to_csv(os.path.join(OUT, f"probe_candidates_round{a.round}.csv"), index=False)


if __name__ == "__main__":
    main()
