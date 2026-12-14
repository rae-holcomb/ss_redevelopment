#!/usr/bin/env python3
"""P68 summary figures from data/causes.csv and data/control_flags.csv (run classify.py first).

Writes into figures/:
- causes_by_bin.png: primary cause per period bin, full-year and assigned coverage (all 430 star-tables);
- detection_evidence.png: (a) each star's contrast percentile at P within its own null, pool vs
  answered-right controls; (b) share of stars whose comb fit, seeded at the true P, passes every gate;
- amplitude.png: (a) amplitude proxy of the pool vs the controls; (b) share of all searchable dev
  rotators that land in the pool, by amplitude-proxy bin and period bin.

    python reports/2026-11-22_p68-missing-candidates/figures.py
"""
from __future__ import annotations

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
DATA, FIG = os.path.join(HERE, "data"), os.path.join(HERE, "figures")
BINS = ["<1d", "1-3d", "3-10d", "10-30d", ">30d"]
CAUSES = ["below_noise", "harmonic_only", "near_miss", "detected_at_P", "beyond_reach"]
LABELS = {"below_noise": "below noise (nothing at P, P/2, 2P or near P)", "harmonic_only": "harmonic only (P/2 or 2P)",
          "near_miss": "near miss (peak 10-33% off P)", "detected_at_P": "peak at P, not proposed/fit",
          "beyond_reach": "beyond comb reach"}
# reference categorical palette, fixed order (dataviz skill, references/palette.md)
COL = dict(zip(CAUSES, ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]))
POOL_C, CTRL_C = "#2a78d6", "#eb6834"
INK2 = "#52514e"


def _style(ax):
    """Recessive axes: no top/right spines, light y grid."""
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="0.9", lw=0.6)
    ax.set_axisbelow(True)


def causes_by_bin(pool):
    """Stacked bars of primary cause per bin, one panel per coverage mode."""
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    for ax, mode in zip(axs, ["fullyear", "assigned"]):
        t = pd.crosstab(pool[pool["mode"] == mode].period_bin, pool[pool["mode"] == mode].cause)
        t = t.reindex(index=BINS, columns=CAUSES, fill_value=0)
        bottom = np.zeros(len(BINS))
        for c in CAUSES:
            ax.bar(range(len(BINS)), t[c], bottom=bottom, color=COL[c], width=0.65, edgecolor="white", lw=1,
                   label=LABELS[c])
            bottom += t[c].to_numpy()
        for i, tot in enumerate(bottom):
            share = t.iloc[i]["below_noise"] / tot if tot else 0
            ax.text(i, tot + 1.5, f"{int(tot)}\n({share:.0%} b.n.)", ha="center", fontsize=8, color=INK2)
        ax.set_xticks(range(len(BINS)), BINS)
        ax.set_title(f"{mode} coverage ({int(bottom.sum())} star-tables)", fontsize=10)
        ax.set_xlabel("true-period bin")
        _style(ax)
    axs[0].set_ylabel("star-tables with no correct candidate")
    axs[0].set_ylim(0, 95)
    axs[1].legend(fontsize=8, frameon=False, loc="upper right")
    fig.suptitle("Why no method proposes the true period: primary cause per star-table (all 430)", fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "causes_by_bin.png"), dpi=110)
    plt.close(fig)


def detection_evidence(pool, ctrl):
    """Percentile-at-P histograms per bin, and oracle gate-pass rate per bin."""
    fig = plt.figure(figsize=(13, 4.2))
    gs = fig.add_gridspec(1, 6, width_ratios=[1, 1, 1, 1, 1, 1.6], wspace=0.35)
    edges = np.linspace(0, 1, 11)
    for i, b in enumerate(BINS):
        ax = fig.add_subplot(gs[0, i])
        for d, c, lab in ((pool, POOL_C, "missing pool"), (ctrl, CTRL_C, "answered right")):
            v = d.loc[d.period_bin == b, "pct_P"]
            ax.hist(v, bins=edges, weights=np.ones(len(v)) / len(v), histtype="step", lw=2, color=c, label=lab)
        ax.axhline(0.1, color="0.5", ls=":", lw=1)
        ax.set_title(b, fontsize=10)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_xlabel("percentile of P\nin own null", fontsize=8)
        if i == 0:
            ax.set_ylabel("fraction of stars")
            ax.legend(fontsize=7, frameon=False, loc="upper left")
        _style(ax)
    ax = fig.add_subplot(gs[0, 5])
    x = np.arange(len(BINS))
    for k, (d, c, lab) in enumerate(((pool, POOL_C, "missing pool"), (ctrl, CTRL_C, "answered right"))):
        ok = d.oracle_passed_gates & d.oracle_outcome.isin(["correct", "diffrot"])
        r = ok.groupby(d.period_bin).mean().reindex(BINS)
        ax.bar(x + (k - 0.5) * 0.38, r, width=0.36, color=c, label=lab)
        for xi, v in zip(x, r):
            ax.text(xi + (k - 0.5) * 0.38, v + 0.02, f"{v:.0%}", ha="center", fontsize=7, color=INK2)
    ax.set_xticks(x, BINS, fontsize=8, rotation=30)
    ax.set_ylim(0, 1)
    ax.set_title("(b) comb fit seeded at true P\npasses all gates", fontsize=10)
    ax.legend(fontsize=7, frameon=False)
    _style(ax)
    fig.suptitle("(a) Contrast at P vs the star's own null (20 random off-target periods; pure noise -> flat at 0.1 per bar)",
                 fontsize=10, x=0.42)
    fig.savefig(os.path.join(FIG, "detection_evidence.png"), dpi=110, bbox_inches="tight")
    plt.close(fig)


def amplitude(pool, ctrl):
    """Amplitude proxy distributions and pool share vs amplitude per period bin."""
    L = pd.read_csv(os.path.join(HERE, "..", "2026-11-21_ranker-v1", "data", "loss_categories.csv"))
    man = pd.concat([pd.read_csv(os.path.join(HERE, "..", "..", "datasets", f"{s}_clean.csv")).assign(set=s)
                     for s in ("dev_medium", "dev_medium_b")])[["set", "star_id", "amp_proxy"]]
    L = L[L.searchable == 1].merge(man, on=["set", "star_id"])
    L["in_pool"] = L.category == "no_correct_cand_searchable"
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    ax = axs[0]
    e = np.logspace(-2.5, 1, 30)
    for d, c, lab in ((L, "0.6", "all searchable dev rotators"), (ctrl, CTRL_C, "answered right (control)"),
                      (pool, POOL_C, "missing pool")):
        ax.hist(d.amp_proxy, bins=e, weights=np.ones(len(d)) / len(d), histtype="step", lw=2, color=c, label=lab)
    ax.set_xscale("log")
    ax.set_xlabel("amplitude proxy  ACTIVITY x sin(i) x cos(band lat)")
    ax.set_ylabel("fraction")
    ax.legend(fontsize=8, frameon=False)
    ax.set_title(f"(a) pool median {pool.amp_proxy.median():.2f} vs control {ctrl.amp_proxy.median():.2f}", fontsize=10)
    _style(ax)
    ax = axs[1]
    q = np.quantile(L.amp_proxy, np.linspace(0, 1, 9))
    L["abin"] = pd.cut(L.amp_proxy, q, include_lowest=True)
    mids = np.sqrt(q[:-1] * q[1:])
    for b, c in zip(BINS, ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]):
        r = L[L.period_bin == b].groupby("abin", observed=False).in_pool.mean()
        ax.plot(mids, r.to_numpy(), "o-", lw=2, ms=6, color=c, label=b)
    ax.set_xscale("log")
    ax.set_xlabel("amplitude proxy (octiles of searchable rotators)")
    ax.set_ylabel("share in the missing pool")
    ax.set_title("(b) the pool is the low-amplitude tail, in every bin", fontsize=10)
    ax.legend(fontsize=8, frameon=False, title="period bin", title_fontsize=8)
    _style(ax)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "amplitude.png"), dpi=110)
    plt.close(fig)


def main():
    """Make every summary figure."""
    os.makedirs(FIG, exist_ok=True)
    pool = pd.read_csv(os.path.join(DATA, "causes.csv"))
    ctrl = pd.read_csv(os.path.join(DATA, "control_flags.csv"))
    causes_by_bin(pool)
    detection_evidence(pool, ctrl)
    amplitude(pool, ctrl)


if __name__ == "__main__":
    main()
