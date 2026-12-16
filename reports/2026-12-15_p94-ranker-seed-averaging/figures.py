"""P94 figures and the null test (default model against itself).

fig_operating_points.png: success / wrong / declined at the two-set pick, mean and seed range, 2 judged sets x 2 modes.
fig_noise_floor.png: 8 seeds of the default model at the shipped target 0.85, success vs wrong per judged table.
fig_null_test.png: two disjoint 3-seed groups of the default model compared with each other, all 560 ordered splits.
Also writes data/noise_floor_summary.csv and data/null_test.csv.
"""
import itertools
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import compare_ranker_variants as cv  # noqa: E402

ROOT = "/Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs/p94_seeds"
FIG, DATA = os.path.join(HERE, "figures"), os.path.join(HERE, "data")
SHORT = {"dev_medium": "dev_medium_clean_v2", "dev_medium_b": "dev_medium_b_clean"}
ORDER = [("dev_medium", "fullyear"), ("dev_medium", "assigned"),
         ("dev_medium_b", "fullyear"), ("dev_medium_b", "assigned")]
COL = {"base": "#4d4d4d", "B": "#d95f02"}
LABEL = {"base": "default", "B": "log-flat (B)"}

# ---- operating points
ts = pd.read_csv(os.path.join(DATA, "compare", "two_set_seeds.csv"))
per = pd.read_csv(os.path.join(DATA, "compare", "seed_runs.csv"))
fig, axes = plt.subplots(3, 4, figsize=(15, 8.5), sharey="row")
for j, (s, m) in enumerate(ORDER):
    for i, k in enumerate(cv.METRICS):
        ax = axes[i, j]
        for x, run in enumerate(["base", "B"]):
            r = ts[(ts.run == run) & (ts.judged_on == s) & (ts["mode"] == m)].iloc[0]
            v = per[(per.run == run) & (per.judged_on == s) & (per["mode"] == m)][k]
            ax.errorbar(x, r[k], yerr=[[r[k] - r[k + "_min"]], [r[k + "_max"] - r[k]]], fmt="_", ms=28,
                        color=COL[run], capsize=6, lw=1.5)
            ax.scatter(x + np.array([-0.14, 0, 0.14]), v, s=22, color=COL[run], zorder=3)
            if run == "B":
                note = "resolved" if r[f"{k}_resolved"] else "not resolved"
                ax.set_xlabel(f"B − default: {r[f'd_{k}']:+.3f}\n{note}", fontsize=9)
        picks = ts[(ts.judged_on == s) & (ts["mode"] == m)].set_index("run").pick
        ax.set_xticks([0, 1], [f"{LABEL[n]}\ntarget {picks[n]:.2f}" for n in ("base", "B")], fontsize=8)
        ax.set_xlim(-0.5, 1.5)
        ax.grid(axis="y", alpha=0.3)
        if i == 0:
            ax.set_title(f"judged on {SHORT[s]}\n{m}", fontsize=10)
        if j == 0:
            ax.set_ylabel(k)
fig.suptitle("Two-set operating points, 3 seeds per variant: points = seeds, bar = mean, whiskers = min and max")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig_operating_points.png"), dpi=120)
plt.close(fig)

# ---- noise floor: 8 default seeds at the shipped target
base = [cv.summary(os.path.join(ROOT, f"base_s{k}")) for k in range(8)]
rows = []
fig, axes = plt.subplots(1, 4, figsize=(16, 4))
for ax, (s, m) in zip(axes, ORDER):
    o = pd.DataFrame([cv.overall(x, cv.rule(0.85), s, m)[list(cv.METRICS)].astype(float) for x in base])
    n = int(cv.overall(base[0], cv.rule(0.85), s, m).n)
    ax.scatter(o.wrong, o.success, color=COL["base"])
    for k, (w, y) in enumerate(zip(o.wrong, o.success)):
        ax.annotate(str(k), (w, y), xytext=(3, 3), textcoords="offset points", fontsize=8)
    ax.axhspan(o.success.min(), o.success.max(), color=COL["base"], alpha=0.08)
    ax.set_title(f"{SHORT[s]}, {m}\nn = {n}; success std {o.success.std():.4f}, range {np.ptp(o.success):.3f}", fontsize=9)
    ax.set_xlabel("wrong")
    c = o.success.mean()
    ax.set_ylim(c - 0.022, c + 0.022)  # same vertical span in every panel
    ax.grid(alpha=0.3)
    for k in cv.METRICS:
        rows.append(dict(set=s, mode=m, n_stars=n, metric=k, n_seeds=8, mean=o[k].mean(), std=o[k].std(),
                         min=o[k].min(), max=o[k].max(), range=np.ptp(o[k])))
axes[0].set_ylabel("success")
fig.suptitle("Noise floor: the unchanged default model, seeds 0–7, precision target 0.85 (only --seed differs)")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig_noise_floor.png"), dpi=120)
plt.close(fig)
pd.DataFrame(rows).to_csv(os.path.join(DATA, "noise_floor_summary.csv"), index=False)

# ---- null test: the same model against itself
null = []
for n_seeds in (1, 3):
    for a in itertools.combinations(range(8), n_seeds):
        for b in itertools.combinations([k for k in range(8) if k not in a], n_seeds):
            t = cv.two_set_seeds([base[k] for k in a], [base[k] for k in b])
            for r in t.itertuples():
                null.append(dict(n_seeds=n_seeds, var="".join(map(str, a)), ref="".join(map(str, b)),
                                 set=r.judged_on, mode=r.mode, pick=r.pick, d_success=r.d_success, d_wrong=r.d_wrong,
                                 success_resolved=r.success_resolved, passes_wrong=r.passes_wrong,
                                 no_regression=r.no_regression))
null = pd.DataFrame(null)
agg = []
for (ns, s, m), g in null.groupby(["n_seeds", "set", "mode"], sort=False):
    d = g.d_success.abs().dropna()
    agg.append(dict(n_seeds=ns, judged_on=s, mode=m, n_splits=len(g), abs_d_success_median=d.median(),
                    abs_d_success_p95=d.quantile(0.95), frac_success_resolved=g.success_resolved.mean(),
                    frac_passes_wrong=g.passes_wrong.mean(), frac_no_regression=g.no_regression.mean(),
                    frac_no_pick=g.pick.isna().mean()))
agg = pd.DataFrame(agg)
agg.to_csv(os.path.join(DATA, "null_test.csv"), index=False)

fig, axes = plt.subplots(1, 4, figsize=(16, 3.6), sharex=True)
bins = np.arange(-0.04, 0.0401, 0.002)
for ax, (s, m) in zip(axes, ORDER):
    for ns, c in ((1, "#9ecae1"), (3, "#08519c")):
        g = null[(null.n_seeds == ns) & (null.set == s) & (null["mode"] == m)].d_success.dropna()
        p95 = g.abs().quantile(0.95)
        ax.hist(g, bins=bins, density=True, alpha=0.65, color=c, label=f"{ns} seed{'s' if ns > 1 else ''} per side")
        if ns == 3:
            for sign in (-1, 1):
                ax.axvline(sign * p95, color=c, ls="--", lw=1)
            ax.text(0.97, 0.95, f"95% of |Δ| < {p95:.3f}", transform=ax.transAxes, ha="right", va="top", fontsize=8)
    ax.set_title(f"judged on {SHORT[s]}\n{m}", fontsize=9)
    ax.set_xlabel("Δ success (default − default)")
    ax.set_yticks([])
    ax.set_ylim(top=ax.get_ylim()[1] * 1.45)
axes[0].legend(fontsize=8, loc="upper left")
fig.suptitle("Null test: the default model against itself through the full two-set rule (true difference = 0)")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig_null_test.png"), dpi=120)
print(agg.round(3).to_string(index=False))
print(pd.DataFrame(rows).round(4).to_string(index=False))
