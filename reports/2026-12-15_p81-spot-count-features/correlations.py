"""P81 (a): which ranker features follow the true period at fixed SMARTS activity? ~1 min, no light curves read.

Joins the SMARTS header parameters (activity, inclination, spot lifetime `tspot` in rotations) from the frozen manifests
onto the ranker feature tables, and computes for every ranker input the partial Spearman correlation with log10(true
period), holding log10(activity) and sin(inclination) fixed (rank-transform everything, regress the covariates out
of both ranks, correlate the residuals). Features are taken from each star's correct-candidate row (highest
relevance; stars with no correct row are left out), so candidate-level features describe the true period's candidate.

The estimated number of spots present at once follows `reports/2026-12-14_noise-free-build/spot_population_check.py`
(SMARTS recipe: 0.871 x activity spots/day, lifetime tspot rotations).

Writes data/star_features.csv.gz (no fluxes; one row per star, features of its correct row), data/partial_corr.csv.
Usage (repo root): python reports/2026-12-15_p81-spot-count-features/correlations.py
"""
from __future__ import annotations

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path[:0] = [os.path.join(ROOT, "claude_files"), os.path.join(ROOT, "tools")]
import determinism  # noqa: E402

determinism.pin_blas_threads()
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import ranking_model as rm  # noqa: E402
import train_ranker_v1 as tr  # noqa: E402

DATA = os.path.join(HERE, "data")
MAIN = tr.MAIN
RATE = 0.871  # butterpy spots/day at activity 1 (spot_population_check.py)
TABLES = {("train", "assigned"): f"{tr.TT}/train_3k", ("train", "fullyear"): f"{tr.TT}/train_1k_fullyear",
          **{(s, m): p for (s, m), p in tr.DEV.items()}}
MANIFESTS = {"train": "train_v0.csv", "dev_medium": "dev_medium_clean_v2.csv", "dev_medium_b": "dev_medium_b_clean.csv"}

# Features that are a function of the candidate period and the sampling by construction (P91's period/coverage
# carriers); a correlation with true period is expected and is not SMARTS spot physics.
BY_CONSTRUCTION = {"period", "log_period", "fitted_P", "period_frac_of_baseline", "n_cycles_spanned", "n_teeth_available",
                   "n_peaks_required", "few_peaks", "P_over_lc_baseline", "P_over_longest_segment",
                   "n_cycles_observed_total", "P_over_reach", "tess_timescale_rel_dist", "beyond_reach",
                   "gate_n_peaks_threshold", "passes_min_peaks", "gate_n_peaks_pass", "gate_few_peaks_height_enabled",
                   "fft_highpass_best_window", "coverage_at_generation", "coverage_at_fit"}
# Light-curve amplitude measures (P81's suspects: SMARTS amplitude grows with P at fixed activity).
AMPLITUDE = ["r_var", "flux_std", "flicker_std", "acf_std", "mean_peak_trough_depth", "min_peak_trough_depth",
             "std_peak_trough_depth"]


def spots_at_once(period, tspot, activity):
    """SMARTS spots present at once (fixed daily rate, lifetime tspot rotations); as spot_population_check.old_count."""
    decay = period * tspot
    return RATE * activity * 0.5 * np.sqrt(np.pi) * (decay + np.maximum(2, decay / 5))


def partial_spearman(x, y, covs):
    """Spearman correlation of x and y with the covariates' ranks regressed out of both ranks."""
    ok = np.isfinite(x) & np.isfinite(y) & np.all(np.isfinite(covs), axis=1)
    if ok.sum() < 30 or np.nanstd(x[ok]) == 0:
        return np.nan, int(ok.sum())
    r = lambda v: stats.rankdata(v)  # noqa: E731
    Z = np.column_stack([np.ones(ok.sum())] + [r(c) for c in covs[ok].T])
    res = []
    for v in (x[ok], y[ok]):
        rv = r(v)
        beta, *_ = np.linalg.lstsq(Z, rv, rcond=None)
        res.append(rv - Z @ beta)
    return float(np.corrcoef(*res)[0, 1]), int(ok.sum())


def star_rows(path, setname, cols):
    """One row per rotator star: its best (highest-relevance) candidate's features + header parameters."""
    c, s = rm.load_table(path)
    if setname == "dev_medium":
        s = s[s.star_id.isin(set(pd.read_csv(os.path.join(ROOT, "datasets", MANIFESTS["dev_medium"])).star_id))]
        c = c[c.star_id.isin(set(s.star_id))]
    X = rm.feature_matrix(c, cols)[0]
    X["star_id"], X["relevance"] = c.star_id.values, c.relevance.values
    best = X.sort_values(["star_id", "relevance"], ascending=[True, False], kind="mergesort").groupby("star_id").head(1)
    best = best[best.relevance > 0].drop(columns="relevance")
    man = pd.read_csv(os.path.join(ROOT, "datasets", MANIFESTS[setname]),
                      usecols=["star_id", "activity", "incl", "tspot", "true_period"])
    out = s[["star_id", "true_period", "eval_pbin"]].merge(man.drop(columns="true_period"), on="star_id", how="left")
    out = out.merge(best, on="star_id", how="inner")
    out["spots_at_once"] = spots_at_once(out.true_period, out.tspot, out.activity)
    return out


def main():
    cols = json.load(open(os.path.join(MAIN, "runs/ranker_p62/base/config.json")))["columns"]
    frames = []
    for (setname, mode), path in TABLES.items():
        f = star_rows(path, setname, cols)
        frames.append(f.assign(set=setname, mode=mode))
        print(setname, mode, len(f), flush=True)
    allst = pd.concat(frames, ignore_index=True)
    allst.to_csv(os.path.join(DATA, "star_features.csv.gz"), index=False)

    rows = []
    for grp, sub in (("train", allst[allst.set == "train"]), ("dev", allst[allst.set != "train"])):
        logp = np.log10(sub.true_period.to_numpy(float))
        covs = np.column_stack([np.log10(sub.activity.to_numpy(float)), sub.incl.to_numpy(float)])
        for f in cols:
            x = sub[f].to_numpy(float)
            rho_p, n = partial_spearman(x, logp, covs)
            rho_a, _ = partial_spearman(x, covs[:, 0], np.column_stack([logp, covs[:, 1]]))
            rows.append(dict(group=grp, feature=f, family=rm.feature_family(f), by_construction=f in BY_CONSTRUCTION,
                             amplitude=f in AMPLITUDE, partial_rho_logP=rho_p, partial_rho_logact=rho_a,
                             raw_rho_logP=stats.spearmanr(x, logp, nan_policy="omit")[0], n=n))
    pc = pd.DataFrame(rows)
    pc.to_csv(os.path.join(DATA, "partial_corr.csv"), index=False)
    w = pc.pivot(index="feature", columns="group", values="partial_rho_logP")
    w["by_construction"] = pc.groupby("feature").by_construction.first()
    w = w.reindex(w.train.abs().sort_values(ascending=False).index)
    print(w[~w.by_construction].head(30).round(3).to_string())
    print(pc[pc.amplitude & (pc.group == "train")][["feature", "partial_rho_logP", "partial_rho_logact"]].round(3))


if __name__ == "__main__":
    main()
