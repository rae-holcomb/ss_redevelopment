"""P81 (b): amplitude against period, real TESS rotators (unlocked validation split) vs SMARTS training stars. Seconds.

Amplitude is the ranker's own `r_var` (95th-5th percentile of the 4 h-smoothed flux), read from the existing P64 feature
tables (`runs/p64_tessval_{sap,pdcsap}`), so both samples went through the same preprocessing and the same feature code.
No light curve is read here. TESS rows are restricted to `tess_validation_v1` rows with split == 'validation' (the
unlocked 70%) and label == 'rotator'; the locked 30% is never used.

Slopes are least-squares d log10(r_var) / d log10(P), with log10(activity) (SMARTS) or Teff class (TESS) as covariates,
and 1,000-star bootstrap 68% intervals.

Writes data/amp_period_binned.csv and data/amp_period_slopes.csv (binned medians and fits only; no per-star TESS rows,
no fluxes) and figures/fig_amp_vs_period_tess.png.
Usage (repo root): python reports/2026-12-15_p81-spot-count-features/tess_amplitude.py
"""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path[:0] = [os.path.join(ROOT, "claude_files"), os.path.join(ROOT, "tools")]
import determinism  # noqa: E402

determinism.pin_blas_threads()
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import train_ranker_v1 as tr  # noqa: E402

MAIN = tr.MAIN
DATA, FIG = os.path.join(HERE, "data"), os.path.join(HERE, "figures")
EDGES = [0.1, 0.5, 1, 2, 4, 8, 15, 30, 60, 180]
TEFF = [(0, 5000, "Teff < 5000 K"), (5000, 6000, "5000-6000 K"), (6000, 2e4, "Teff > 6000 K")]
BLUE, ORANGE, GREEN, GREY = "#2a6f97", "#c2571a", "#4d8b31", "#9aa5ab"


def first_rows(path, cols=("star_id", "r_var")):
    c = pd.read_csv(os.path.join(path, "candidates.csv.gz"), usecols=list(cols), low_memory=False)
    return c.groupby("star_id", sort=False).head(1).reset_index(drop=True)


def slope(logp, logy, covs=None, n_boot=1000, seed=0):
    """OLS slope of logy on logp (plus covariates) and its bootstrap 16-84% interval."""
    def fit(idx):
        Z = [np.ones(len(idx)), logp[idx]] + ([c[idx] for c in covs] if covs else [])
        return np.linalg.lstsq(np.column_stack(Z), logy[idx], rcond=None)[0][1]
    ok = np.isfinite(logp) & np.isfinite(logy)
    if covs:
        for c in covs:
            ok &= np.isfinite(c)
    idx0 = np.flatnonzero(ok)
    rng = np.random.default_rng(seed)
    boots = [fit(rng.choice(idx0, len(idx0))) for _ in range(n_boot)]
    return fit(idx0), *np.percentile(boots, [16, 84]), len(idx0)


def binned(p, y, label):
    b = pd.cut(p, EDGES)
    g = pd.DataFrame(dict(p=p, y=y, b=b)).groupby("b", observed=True)
    return g.agg(p_med=("p", "median"), y_med=("y", "median"), y_lo=("y", lambda v: np.percentile(v, 25)),
                 y_hi=("y", lambda v: np.percentile(v, 75)), n=("y", "size")).reset_index().assign(sample=label)


def main():
    man = pd.read_csv(os.path.join(ROOT, "datasets", "tess_validation_v1.csv"))
    unlocked = man[(man.split == "validation") & (man.label == "rotator")].set_index("star_id")
    tess = {}
    for prod in ("sap", "pdcsap"):
        t = first_rows(f"{MAIN}/runs/p64_tessval_{prod}")
        t = t[t.star_id.isin(unlocked.index)].copy()  # unlocked 70% only
        t["P"] = t.star_id.map(unlocked.truth_period).astype(float)
        t["Teff"] = t.star_id.map(unlocked.Teff).astype(float)
        tess[prod] = t
    train_man = pd.read_csv(os.path.join(ROOT, "datasets", "train_v0.csv"), usecols=["star_id", "true_period", "activity"])
    sm = first_rows(f"{tr.TT}/train_3k").merge(train_man, on="star_id")

    rows, bins = [], []
    lp, ly, la = np.log10(sm.true_period), np.log10(sm.r_var), np.log10(sm.activity)
    rows.append(dict(sample="SMARTS train (assigned)", control="none", **dict(zip(["slope", "lo", "hi", "n"], slope(lp, ly)))))
    rows.append(dict(sample="SMARTS train (assigned)", control="log activity",
                     **dict(zip(["slope", "lo", "hi", "n"], slope(lp, ly, [la])))))
    bins.append(binned(sm.true_period, sm.r_var, "SMARTS train"))
    for prod, t in tess.items():
        lp, ly = np.log10(t.P.to_numpy()), np.log10(t.r_var.to_numpy(float))
        cls = [((t.Teff >= lo) & (t.Teff < hi)).to_numpy(float) for lo, hi, _ in TEFF[1:]]
        rows.append(dict(sample=f"TESS {prod}", control="none", **dict(zip(["slope", "lo", "hi", "n"], slope(lp, ly)))))
        rows.append(dict(sample=f"TESS {prod}", control="Teff class",
                         **dict(zip(["slope", "lo", "hi", "n"], slope(lp, ly, cls)))))
        for lo, hi, lab in TEFF:
            m = (t.Teff >= lo) & (t.Teff < hi)
            rows.append(dict(sample=f"TESS {prod}", control=lab,
                             **dict(zip(["slope", "lo", "hi", "n"], slope(lp[m], ly[m])))))
        bins.append(binned(t.P, t.r_var, f"TESS {prod}"))
    sl = pd.DataFrame(rows)
    sl.to_csv(os.path.join(DATA, "amp_period_slopes.csv"), index=False)
    pd.concat(bins).to_csv(os.path.join(DATA, "amp_period_binned.csv"), index=False)
    print(sl.round(3).to_string(index=False))

    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6), sharey=True)
    terc = np.quantile(sm.activity, [1 / 3, 2 / 3])
    for (lo, hi), c, lab in (((0, terc[0]), GREY, "low"), ((terc[0], terc[1]), BLUE, "mid"), ((terc[1], 99), ORANGE, "high")):
        s = sm[(sm.activity >= lo) & (sm.activity < hi)]
        ax[0].scatter(s.true_period, 1e3 * s.r_var, s=3, color=c, alpha=0.25)
        b = binned(s.true_period, s.r_var, lab)
        ax[0].plot(b.p_med, 1e3 * b.y_med, "o-", color=c, label=f"activity {lab} third (median)")
    ax[0].set_title("SMARTS training stars (assigned coverage)")
    for a, prod in zip(ax[1:], ("sap", "pdcsap")):
        t = tess[prod]
        for (lo, hi, lab), c in zip(TEFF, (ORANGE, BLUE, GREEN)):
            s = t[(t.Teff >= lo) & (t.Teff < hi)]
            a.scatter(s.P, 1e3 * s.r_var, s=14, color=c, alpha=0.7, label=f"{lab} (n={len(s)})")
        b = binned(t.P, t.r_var, prod)
        a.plot(b.p_med, 1e3 * b.y_med, "s-", color="k", label="median, all")
        bs = binned(sm.true_period, sm.r_var, "smarts")
        a.plot(bs.p_med, 1e3 * bs.y_med, "--", color=GREY, label="SMARTS median (left panel)")
        a.set_title(f"TESS validation rotators, unlocked split, {prod.upper()} (n={len(t)})")
    for a in ax:
        a.set(xscale="log", yscale="log", xlabel="true rotation period (d)")
        a.legend(fontsize=7)
    ax[0].set_ylabel("r_var (ppt, ranker feature)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_amp_vs_period_tess.png"), dpi=120)


if __name__ == "__main__":
    main()
