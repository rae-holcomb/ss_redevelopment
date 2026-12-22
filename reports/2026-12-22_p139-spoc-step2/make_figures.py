"""Figures of the step 2 report, from data/ (and light curves of quiet stars from data/p139 in the main checkout). Usage: python make_figures.py"""
import pickle
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1] / "tools" / "spoc_training"), str(HERE.parents[1] / "claude_files")]
import judge as j  # noqa: E402  pins BLAS threads
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from tess_lc import _regrid_mean  # noqa: E402

GOOD = ("correct", "diffrot")
W = [("hand", "hand rules", "#7f7f7f"), ("same", "current ranker", "#1f77b4"), ("new", "new ranker", "#c1272d")]
FL = (("sap", "SAP"), ("pdcsap", "PDCSAP"))
D = {f: pd.read_csv(HERE / f"data/per_star_{f}.csv.gz", low_memory=False) for f, _ in FL}
R = {f: D[f][D[f].set == "real"] for f, _ in FL}


def n(o):
    o = o.fillna("none")
    return int(o.isin(GOOD).sum()), int((~o.isin([*GOOD, "none"])).sum())


fig, ax = plt.subplots(1, 2, figsize=(12, 4.3))
for k, (f, name) in enumerate(FL):
    for i, (w, lab, c) in enumerate(W):
        v = np.array([n(R[f][f"{u}_outcome"]) for u in (["new0", "new1", "new2"] if w == "new" else [w])])
        for m, sg in ((0, 1), (1, -1)):
            ax[0].bar(k * 4 + i, sg * v[:, m].mean(), color=c, alpha=1 if m == 0 else .45, label=lab if k == 0 and m == 0 else None)
            ax[0].text(k * 4 + i, sg * v[:, m].mean() + sg * 1.5, f"{v[:, m].mean():.0f}", ha="center", va="bottom" if sg > 0 else "top")
    c = pd.read_csv(HERE / f"data/curve_{f}.csv").groupby("size").agg(right=("right", "mean"), wrong=("wrong", "mean"))
    col = "#e08214" if f == "sap" else "#542788"
    ax[1].plot(c.index, c.right, "o-", color=col, label=f"{name}: right"); ax[1].plot(c.index, c.wrong, "s--", color=col, label=f"{name}: wrong", mfc="white")
ax[0].axhline(0, color="k", lw=.8); ax[0].set(xticks=[1, 5], ylim=(-32, 80), ylabel="real rotators: right (up), wrong (down)", title="Same quiet-star limit for both rankers, 130 real rotators"); ax[0].set_xticklabels(["SAP", "PDCSAP"]); ax[0].legend(fontsize=8, loc="upper left", ncol=3)
ax[1].set(xlabel="quiet stars used for training", ylabel="real rotators", title="New ranker: more training stars", ylim=(0, 80), xticks=[300, 750, 1500]); ax[1].legend(fontsize=8, loc="center right")
fig.tight_layout(); fig.savefig(HERE / "figures/fig_main.png", dpi=150); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(12, 4.3), sharey=True)
for a, (f, name) in zip(ax, FL):
    t = pd.read_csv(HERE / f"data/tradeoff_{f}.csv"); t["share"] = t.right / t.answered
    for w, lab, c in (("current", "current ranker", "#1f77b4"), ("new", "new ranker (3 seeds)", "#c1272d")):
        for i, (_, g) in enumerate(t[t.who.str.startswith(w) & t.answered.ge(10)].groupby("who")):
            a.plot(g.answered, 100 * g.share, color=c, lw=2 if w == "current" else 1.1, label=lab if i == 0 else None)
    a.set(title=name, xlabel="stars given a period, most confident first (of 130)", ylim=(50, 101)); a.axhline(90, color="k", lw=.6, ls=":"); a.legend(fontsize=8)
ax[0].set_ylabel("share of those periods that are right (%)"); fig.tight_layout(); fig.savefig(HERE / "figures/fig_tradeoff.png", dpi=150); plt.close(fig)

fig, ax = plt.subplots(2, 2, figsize=(12, 8.2)); b = np.geomspace(.1, 100, 31)
for k, (f, name) in enumerate(FL):
    a, r = ax[0, k], R[f]
    for w, lab, c, m in (("same", "current ranker", "#1f77b4", "o"), ("new0", "new ranker (seed 0)", "#c1272d", "x")):
        g = r[r[f"{w}_period"].notna()]; a.plot(g.true_period, g[f"{w}_period"], m, color=c, mfc="none", ms=6, label=lab)
    x = np.array([.1, 100]); a.plot(x, x, "k-", lw=.7); a.plot(x, x / 2, "k:", lw=.7); a.plot(x, 2 * x, "k:", lw=.7)
    a.set(xscale="log", yscale="log", xlim=(.1, 100), ylim=(.05, 100), xlabel="known period (d)", ylabel="reported period (d)", title=f"{name}: real rotators (dotted: half and double)"); a.legend(fontsize=8)
    a, q = ax[1, k], D[f][(D[f].set == "train") & ~D[f].is_rotator.astype(str).eq("True")]
    a.hist([q.same_period.dropna(), q.new0_period.dropna()], b, color=["#1f77b4", "#c1272d"], label=["current ranker", "new ranker (seed 0)"]); a.axvline(13.7, color="k", ls="--", lw=.8)
    a.set(xscale="log", xlabel="period reported (d); dashed: 13.7 d", ylabel="quiet stars", title=f"{name}: periods reported for quiet stars ({len(q)} stars)"); a.legend(fontsize=8)
fig.tight_layout(); fig.savefig(HERE / "figures/fig_failures.png", dpi=150); plt.close(fig)

# the SAP quiet stars given a period below 1 d by all three seeds: folded on it, the first eight by TIC number
q = D["sap"][(D["sap"].set == "train") & ~D["sap"].is_rotator.astype(str).eq("True")]
P = q[["new0_period", "new1_period", "new2_period"]]
g = q[P.lt(1).all(axis=1)].sort_values("noise_tic")
print("SAP quiet stars with a period < 1 d from all seeds:", len(g), "| also from the current ranker:", int(g.same_period.notna().sum()))
g.assign(tic=g.noise_tic)[["tic", "p_max", "hand_period", "same_period", "new0_period"]].to_csv(HERE / "data/quiet_short_sap.csv", index=False)
fig, ax = plt.subplots(2, 4, figsize=(14, 6))
for a, r in zip(ax.flat, g.itertuples()):
    d = pickle.load(open(j.RUNS.parent / "data/p139/lc" / f"{int(r.noise_tic)}.pkl", "rb"))
    for f, c, off in (("sap", "#7f7f7f", 0), ("pdcsap", "#c1272d", 1)):
        T, F = [], []
        for s in d[f]:
            t, y = _regrid_mean(s["t"], s["f"] / np.median(s["f"]) - 1, 1800); ok = np.isfinite(y); t, y = t[ok], y[ok]
            y = y - pd.Series(y).rolling(max(int(2 * r.new0_period * 48), 5), center=True, min_periods=1).median().to_numpy(); T.append(t); F.append(y)
        ph = (np.concatenate(T) / r.new0_period) % 1; F = np.concatenate(F); i = np.minimum((ph * 20).astype(int), 19)
        m = np.array([np.median(F[i == k]) if (i == k).any() else np.nan for k in range(20)]) * 1e6; e = np.array([1.25 * 1.48 * np.median(np.abs(F[i == k] - np.median(F[i == k]))) / (i == k).sum() ** .5 if (i == k).any() else np.nan for k in range(20)]) * 1e6
        a.errorbar((np.arange(20) + .5) / 20, m, e, fmt="o-", ms=3, lw=.8, color=c, label=f.upper())
    a.set_title(f"TIC {int(r.noise_tic)}, P = {r.new0_period:.3f} d", fontsize=9)
ax[0, 0].legend(fontsize=8); ax[0, 0].set_ylabel("flux (ppm)"); ax[1, 0].set_ylabel("flux (ppm)"); fig.supxlabel("phase"); fig.tight_layout(); fig.savefig(HERE / "figures/fig_quiet_short.png", dpi=150)
