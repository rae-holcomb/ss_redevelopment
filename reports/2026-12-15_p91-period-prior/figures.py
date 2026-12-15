"""P91 figures from data/compare/ (tools/compare_ranker_variants.py output) and data/train_per_bin.csv. Seconds.

fig_asymmetry_by_bin.png: P/2-vs-2P asymmetry and success per fine bin, base vs A (no `period`), B (+log-flat), C (no
  period columns), ranker only (always answers), four dev tables pooled.
fig_prior_shift.png: the prior-shift test. Left: training weight per dex for tilt -1/0/+1. Right: per-bin success of
  models trained with those tilts (B and C families).
fig_operating_points.png: two-set operating points (success vs wrong on the judged set) per variant, seed reruns shown.
Also writes data/test_reweight.csv: overall ranker-only success under the dev sets' own mix vs log-flat reweighting.
"""
from __future__ import annotations

import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA, FIG = os.path.join(HERE, "data"), os.path.join(HERE, "figures")
CMP = os.path.join(DATA, "compare")
BINS = ["0.1-0.2d", "0.2-1d", "1-3d", "3-10d", "10-30d", "30-60d", "60-90d", "90-120d", "120-180d"]
EDGES = [0.1, 0.2, 1, 3, 10, 30, 60, 90, 120, 180]
COL = dict(base="#333333", A="#2a6f97", B="#c2571a", C="#6a994e")


def pooled(pb, point="ranker_only"):
    r = pb[pb.point == point]
    g = r.assign(s=r.success * r.n, w=r.wrong * r.n, d=r.declined * r.n).groupby(["run", "bin"])[
        ["n", "s", "w", "d", "n_half", "n_double"]].sum()
    for c in ("s", "w", "d"):
        g[c] /= g.n
    g["asym"] = (g.n_double - g.n_half) / (g.n_double + g.n_half).replace(0, np.nan)
    return g.reset_index()


def main():
    pb = pd.read_csv(os.path.join(CMP, "perbin.csv"))
    ro = pooled(pb)

    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
    x = np.arange(len(BINS))
    for k, (name, c) in enumerate(COL.items()):
        t = ro[ro.run == name].set_index("bin").reindex(BINS)
        ax[0].plot(x, t.asym, "o-", color=c, label=name)
        ax[1].bar(x + (k - 1.5) * 0.2, t.n_double - t.n_half, 0.2, color=c, label=name)
        ax[2].plot(x, t.s, "o-", color=c, label=name)
    ax[0].axhline(0, color="k", lw=0.7)
    ax[0].set(ylabel="asymmetry (n_2P - n_P/2) / (n_2P + n_P/2)", ylim=(-1.1, 1.1),
              title="P/2-vs-2P asymmetry, ranker top-1 (+1 = all 2P errors)")
    ax[1].axhline(0, color="k", lw=0.7)
    ax[1].set(ylabel="n_2P - n_P/2 (star-tables)", title="the same as counts")
    ax[2].set(ylabel="top-1 success", title="ranker top-1 success (always answers)")
    for a in ax:
        a.set_xticks(x, BINS, rotation=45, fontsize=8)
        a.set_xlabel("true period bin")
        a.legend(fontsize=8)
    fig.suptitle("base = shipped model; A = drop `period`; B = A + log-flat query weights; C = drop all four "
                 "period-only columns. Four dev tables pooled (dev_medium_clean_v2, dev_medium_b_clean; both modes)",
                 fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_asymmetry_by_bin.png"), dpi=120)

    # prior-shift test
    tb = pd.read_csv(os.path.join(DATA, "train_per_dex.csv"))
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
    if {"bin_lo", "bin_hi"} <= set(tb.columns):
        mid = np.sqrt(tb.bin_lo * tb.bin_hi)
    else:
        mid = None
    lp = np.linspace(-1, np.log10(180), 200)
    for tilt, ls in ((-1, ":"), (0, "-"), (1, "--")):
        w = 10 ** (tilt * lp)
        ax[0].plot(10 ** lp, w / w.mean(), ls, color="k", label=f"tilt {tilt:+d}")
    ax[0].set(xscale="log", yscale="log", xlabel="true period (d)",
              ylabel="relative training weight per dex (x log-flat)",
              title="training prior: log-flat x P^tilt (clip 10x median)")
    ax[0].legend(fontsize=8)
    for a, fam in zip(ax[1:], ("B", "C")):
        for name, ls, lab in ((f"{fam}_tiltm1", ":", "tilt -1 (favours short)"), (fam, "-", "tilt 0 (log-flat)"),
                              (f"{fam}_tiltp1", "--", "tilt +1 (favours long)")):
            if fam == "C" and name == "C":
                name, lab = "C", "C, no weights (SMARTS prior)"
            t = ro[ro.run == name].set_index("bin").reindex(BINS)
            a.plot(x, t.s, "o" + ls, color=COL[fam], label=lab)
        t = ro[ro.run == "base"].set_index("bin").reindex(BINS)
        a.plot(x, t.s, "o-", color="#999999", lw=1, label="base")
        a.set_xticks(x, BINS, rotation=45, fontsize=8)
        a.set(xlabel="true period bin", ylabel="ranker top-1 success",
              title=f"{fam} family" + (" (log-flat x tilt)" if fam == "B" else " (no period columns; tilts on log-flat)"))
        a.legend(fontsize=8)
    fig.suptitle("Prior-shift test: tilt the training prior and see whether per-bin success follows it. "
                 "It does, with or without the period columns.", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_prior_shift.png"), dpi=120)

    # literal test-set reweighting: overall success under the dev mix vs a log-flat mix of the same per-bin rates
    width = np.diff(np.log10(EDGES))
    rows = []
    for name in sorted(ro.run.unique()):
        t = ro[ro.run == name].set_index("bin").reindex(BINS)
        rows.append(dict(run=name, success_dev_mix=(t.s * t.n).sum() / t.n.sum(),
                         success_logflat_mix=(t.s * width).sum() / width.sum(),
                         wrong_dev_mix=(t.w * t.n).sum() / t.n.sum(),
                         wrong_logflat_mix=(t.w * width).sum() / width.sum()))
    tr = pd.DataFrame(rows)
    tr.to_csv(os.path.join(DATA, "test_reweight.csv"), index=False)
    print(tr.round(3).to_string(index=False))

    # operating points
    ts = pd.read_csv(os.path.join(CMP, "two_set.csv"))
    fig, ax = plt.subplots(2, 2, figsize=(12, 9))
    for a, ((tun, jud, mode), g) in zip(ax.ravel(), ts.groupby(["tuned_on", "judged_on", "mode"])):
        a.axvline(g.ref_wrong.iloc[0], color="#999999", lw=0.8)
        a.axhline(g.ref_success.iloc[0], color="#999999", lw=0.8)
        for _, r in g.iterrows():
            fam = r.run.split("_")[0]
            c = COL.get(fam, "#888888")
            m = "o" if r.run in COL else ("s" if r.run.endswith("_s1") else ("^" if "tilt" in r.run else "D"))
            a.plot(r.wrong, r.success, m, color=c, ms=7, mfc=c if r.no_regression else "white")
            a.annotate(f"{r.run} ({r.pick:.2f})", (r.wrong, r.success), fontsize=7, xytext=(3, 2),
                       textcoords="offset points")
        a.set(xlabel=f"wrong rate on {jud}", ylabel=f"success on {jud}",
              title=f"tuned on {tun}, judged on {jud}, {mode}")
    fig.suptitle("Two-set rule: each variant's precision-target pick (in brackets) judged on the other set. Grey lines = "
                 "base at 0.85. Filled = no regression (success >= and wrong <= base); squares = seed-1 reruns.",
                 fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_operating_points.png"), dpi=120)


if __name__ == "__main__":
    main()
