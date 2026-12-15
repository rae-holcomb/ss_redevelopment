"""P91 step 1: training rotators per period bin and per dex, before and after log-flat weighting. Seconds.

Rotator queries the ranker trains on: `train_3k` (assigned) + `train_1k_fullyear` (the same stars' nested 1k, full year).
Weights are `ranking_model.log_flat_weights` with the trainer's defaults (range 0.1-180 d, 0.1 dex kernel, clip 10x).
Writes data/train_per_bin.csv, data/train_per_dex.csv and figures/fig_train_per_dex.png.
Usage (repo root): python reports/2026-12-15_p91-period-prior/train_distribution.py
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

import ranking_model as rm  # noqa: E402
import train_ranker_v1 as tr  # noqa: E402

DATA, FIG = os.path.join(HERE, "data"), os.path.join(HERE, "figures")
P91_EDGES = [0.1, 1, 3, 10, 30, 60, 120, 180]
BLUE, ORANGE, GREY = "#2a6f97", "#c2571a", "#9aa5ab"


def main():
    s3 = pd.read_csv(os.path.join(tr.TT, "train_3k", "stars.csv.gz"))
    s1 = pd.read_csv(os.path.join(tr.TT, "train_1k_fullyear", "stars.csv.gz"))
    P = np.concatenate([s3.true_period, s1.true_period]).astype(float)
    w = rm.log_flat_weights(P)
    mode = np.r_[np.full(len(s3), "assigned"), np.full(len(s1), "fullyear")]
    b = pd.cut(P, P91_EDGES, right=False)
    dex = np.diff(np.log10(P91_EDGES))
    t = pd.DataFrame(dict(b=b, w=w, mode=mode)).groupby("b", observed=False).agg(
        n=("w", "size"), n_assigned=("mode", lambda m: int((m == "assigned").sum())), w_sum=("w", "sum"))
    t["dex"] = dex
    t["per_dex"] = t.n / t.dex
    t["weighted_per_dex"] = t.w_sum / t.dex
    t["per_dex_rel_to_lt1d"] = t.per_dex / t.per_dex.iloc[0]
    t.to_csv(os.path.join(DATA, "train_per_bin.csv"))
    print(t.round(2).to_string())

    edges = np.arange(-1.0, np.log10(180) + 0.1, 0.1)
    h, _ = np.histogram(np.log10(P), edges)
    hw, _ = np.histogram(np.log10(P), edges, weights=w)
    d = pd.DataFrame(dict(lo=edges[:-1], hi=edges[1:], per_dex=h / 0.1, weighted_per_dex=hw / 0.1))
    d.to_csv(os.path.join(DATA, "train_per_dex.csv"), index=False)
    print("weight range", w.min().round(3), np.median(w).round(3), w.max().round(3),
          "effective n", round(w.sum() ** 2 / (w ** 2).sum()), "of", len(w))

    fig, ax = plt.subplots(1, 2, figsize=(13, 4.3))
    ax[0].stairs(h / 0.1, 10 ** edges, color=GREY, lw=2, label="training rotators, unweighted (as trained now)")
    ax[0].stairs(hw / 0.1, 10 ** edges, color=ORANGE, lw=2, label="log-flat weighted (P91)")
    lin = len(P) / (180 - 0.1) * np.log(10) * 10 ** ((edges[:-1] + edges[1:]) / 2)  # SMARTS corpus: uniform in P
    ax[0].plot(10 ** ((edges[:-1] + edges[1:]) / 2), lin, ":", color=BLUE, label="uniform in linear P (SMARTS corpus), same total")
    for e in P91_EDGES:
        ax[0].axvline(e, color="k", lw=0.4, alpha=0.4)
    ax[0].set(xscale="log", yscale="log", xlabel="true period (d)", ylabel="rotator queries per dex",
              title=f"Ranker training rotators (train_3k + train_1k_fullyear, n={len(P)})")
    ax[0].legend(fontsize=7)
    order = np.argsort(P)
    ax[1].plot(P[order], w[order], color=ORANGE)
    ax[1].set(xscale="log", yscale="log", xlabel="true period (d)", ylabel="query weight (mean 1)",
              title="Log-flat weights (0.1 dex kernel, reflected at 0.1 and 180 d)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_train_per_dex.png"), dpi=120)


if __name__ == "__main__":
    main()
