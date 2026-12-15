"""P81 figures from saved data (data/). Seconds. Usage (repo root): python reports/2026-12-15_p81-spot-count-features/figures.py

fig_partial_corr.png   partial Spearman rho with log P at fixed activity, every ranker input (train vs dev)
fig_spots_features.png spot count, r_var and ACF depth against period at fixed activity (SMARTS training stars)
fig_variants.png       two-set rule and per-bin success for the P81 retrains
(fig_shap_amplitude.png comes from shap_p81.py, fig_amp_vs_period_tess.png from tess_amplitude.py)
"""
from __future__ import annotations

import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA, FIG = os.path.join(HERE, "data"), os.path.join(HERE, "figures")
BLUE, ORANGE, GREEN, GREY = "#2a6f97", "#c2571a", "#4d8b31", "#9aa5ab"


def fig_partial_corr():
    pc = pd.read_csv(os.path.join(DATA, "partial_corr.csv"))
    w = pc.pivot(index="feature", columns="group", values="partial_rho_logP")
    meta = pc.groupby("feature")[["by_construction", "amplitude"]].first()
    w = w.join(meta).dropna(subset=["train"]).sort_values("train")
    fig, ax = plt.subplots(figsize=(8, 18))
    y = np.arange(len(w))
    col = np.where(w.amplitude, ORANGE, np.where(w.by_construction, GREY, BLUE))
    ax.barh(y, w.train, color=col, height=0.8)
    ax.plot(w.dev, y, "k.", ms=3, label="dev sets (both, both modes)")
    ax.set_yticks(y, w.index, fontsize=5.5)
    ax.axvline(0, color="k", lw=0.6)
    ax.set(xlabel="partial Spearman rho with log10(true P), activity and inclination held fixed",
           title="Ranker inputs at the correct candidate, SMARTS\n(orange = amplitude, grey = a function of period by construction, blue = other)")
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_partial_corr.png"), dpi=120)


def fig_spots_features():
    s = pd.read_csv(os.path.join(DATA, "star_features.csv.gz"))
    s = s[s.set == "train"]
    act_bins = [(0, 0.5), (0.5, 2), (2, 99)]
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.4))
    edges = [0.1, 0.3, 1, 3, 10, 30, 90, 180]
    for (lo, hi), c in zip(act_bins, (GREY, BLUE, ORANGE)):
        g = s[(s.activity >= lo) & (s.activity < hi)]
        b = pd.cut(g.true_period, edges)
        for a, col, scale in zip(ax, ("spots_at_once", "r_var", "mean_peak_trough_depth"), (1, 1e3, 1)):
            a.scatter(g.true_period, scale * g[col], s=2, color=c, alpha=0.2)
            m = g.groupby(b, observed=True)[["true_period", col]].median()
            a.plot(m.true_period, scale * m[col], "o-", color=c, label=f"activity {lo}-{hi if hi < 99 else 'max'} (n={len(g)})")
    for a, lab in zip(ax, ("SMARTS spots present at once (estimate)", "r_var (ppt)", "mean ACF peak-trough depth")):
        a.set(xscale="log", xlabel="true period (d)", ylabel=lab)
        a.legend(fontsize=7)
    ax[0].set_yscale("log")
    ax[1].set_yscale("log")
    fig.suptitle("SMARTS training stars with a correct candidate (assigned + full-year rows); medians per period bin")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_spots_features.png"), dpi=120)


def fig_variants():
    ts = pd.read_csv(os.path.join(DATA, "compare", "two_set.csv"))
    pb = pd.read_csv(os.path.join(DATA, "compare", "perbin.csv"))
    runs = ["base", "drop_amp3", "drop_amp7", "ampdecorr"]
    cols = dict(zip(runs, ("k", ORANGE, BLUE, GREEN)))
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.6))
    lab = [f"{r.judged_on}\n{r.mode}" for r in ts[ts.run == "base"].itertuples()]
    x = np.arange(len(lab))
    for i, r in enumerate(runs):
        t = ts[ts.run == r]
        ax[0].bar(x + 0.2 * (i - 1.5), t.success, width=0.2, color=cols[r], label=f"{r} (picks {sorted(set(t.pick))})")
        ax[1].bar(x + 0.2 * (i - 1.5), t.wrong, width=0.2, color=cols[r])
    for a, t in zip(ax[:2], ("success", "wrong")):
        a.set_xticks(x, lab, fontsize=7)
        a.set(ylabel=t, title=f"Two-set rule: {t} on the judged set at each run's pick")
    ax[0].legend(fontsize=7)
    order = ["0.1-0.2d", "0.2-1d", "1-3d", "3-10d", "10-30d", "30-60d", "60-90d", "90-120d", "120-180d"]
    for r in runs:
        t = pb[(pb.run == r) & (pb.point == "ranker_only") & (pb.bin != "all")]
        g = t.groupby("bin").apply(lambda d: np.average(d.success, weights=d.n)).reindex(order)
        ax[2].plot(order, g.values, "o-", color=cols[r], label=r)
    ax[2].set(ylabel="top-1 success (ranker alone, no decline)", title="Ranker alone, 4 dev tables pooled, per true-period bin")
    ax[2].tick_params(axis="x", labelsize=7, rotation=30)
    ax[2].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_variants.png"), dpi=120)


if __name__ == "__main__":
    fig_partial_corr()
    fig_spots_features()
    fig_variants()
