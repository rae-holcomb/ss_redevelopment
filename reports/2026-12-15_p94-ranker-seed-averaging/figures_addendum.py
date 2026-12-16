"""P94 addendum: null test before / after the fix, and default vs log-flat under the tolerance rule.

fig_null_centred.png: default-minus-default success differences, 3 vs 3 seeds, old procedure and fixed procedure.
fig_tolerance_verdict.png: log-flat minus default (success, wrong) against the null 95% ranges.
Also writes data/null_fix.csv (bias, width and verdict rates on the 560 null splits, both procedures).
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
ORDER = [("dev_medium", "fullyear"), ("dev_medium", "assigned"), ("dev_medium_b", "fullyear"), ("dev_medium_b", "assigned")]
base = [cv.summary(os.path.join(ROOT, f"base_s{k}")) for k in range(8)]
null = pd.read_csv(cv.NULL_TABLE)
cap = {s: {m: null[(null.judged_on == s) & (null["mode"] == m)].cap_wrong.iloc[0] for m in cv.MODES} for s, _ in cv.DIRECTIONS}

groups = list(itertools.combinations(range(8), 3))
stats = {}  # (group, target, set, mode) -> seed stats


def st(g, p, s, m):
    if (g, p, s, m) not in stats:
        stats[g, p, s, m] = cv.seed_stats([base[i] for i in g], cv.rule(p), s, m)
    return stats[g, p, s, m]


def pick(g, tune, c):
    ok = [p for p in cv.GRID if all(st(g, p, tune, m)["wrong"] <= c[m] + 1e-12 for m in cv.MODES)]
    return max(ok, key=lambda p: (round(sum(st(g, p, tune, m)["success"] for m in cv.MODES), 12), -p))


shared = {(g, t): pick(g, t, cap[t]) for g in groups for t, _ in cv.DIRECTIONS}
rows = []
for a in groups:
    for b in groups:
        if set(a) & set(b):
            continue
        for tune, judge in cv.DIRECTIONS:
            old_p = pick(a, tune, {m: st(b, 0.85, tune, m)["wrong"] for m in cv.MODES})
            for proc, pa, pb in (("old", old_p, 0.85), ("fixed", shared[a, tune], shared[b, tune])):
                for m in cv.MODES:
                    x, y = st(a, pa, judge, m), st(b, pb, judge, m)
                    rows.append(dict(procedure=proc, split=f"{a}{b}", judged_on=judge, mode=m,
                                     d_success=x["success"] - y["success"], d_wrong=x["wrong"] - y["wrong"]))
d = pd.DataFrame(rows)
agg = []
for (proc, s, m), g in d.groupby(["procedure", "judged_on", "mode"], sort=False):
    t = null[(null.n_var == 3) & (null.n_ref == 3) & (null.judged_on == s) & (null["mode"] == m)].iloc[0]
    agg.append(dict(procedure=proc, judged_on=s, mode=m, n_splits=len(g), mean_d_success=g.d_success.mean(),
                    p95_abs_d_success=g.d_success.abs().quantile(0.95), mean_d_wrong=g.d_wrong.mean(),
                    p95_abs_d_wrong=g.d_wrong.abs().quantile(0.95)))
    if proc == "fixed":
        agg[-1]["frac_success_resolved"] = (g.d_success.abs() > t.success_p95 + 1e-12).mean()
        agg[-1]["frac_wrong_resolved"] = (g.d_wrong.abs() > t.wrong_p95 + 1e-12).mean()
agg = pd.DataFrame(agg)

# verdict rates for the unchanged model under the new rule
f = d[d.procedure == "fixed"].merge(null[(null.n_var == 3) & (null.n_ref == 3)], on=["judged_on", "mode"])
f["wrong_ok"] = f.d_wrong <= f.wrong_p95 + 1e-12
f["both_ok"] = f.wrong_ok & (f.d_success >= -f.success_p95 - 1e-12)
dirs = f.groupby(["split", "judged_on"])[["wrong_ok", "both_ok"]].all()
rates = dirs.groupby("judged_on").mean()
agg["null_passes_wrong"] = np.where(agg.procedure == "fixed", agg.judged_on.map(rates.wrong_ok), np.nan)
agg["null_no_regression"] = np.where(agg.procedure == "fixed", agg.judged_on.map(rates.both_ok), np.nan)
agg["null_no_regression_both_directions"] = np.where(agg.procedure == "fixed", dirs.both_ok.groupby("split").all().mean(), np.nan)
agg.to_csv(os.path.join(DATA, "null_fix.csv"), index=False)
print(agg.round(4).to_string(index=False))

fig, axes = plt.subplots(2, 4, figsize=(16, 6), sharex=True)
bins = np.arange(-0.0365, 0.0375, 0.002)
for i, (proc, label, c) in enumerate((("old", "before: only the variant re-picks", "#9e9e9e"), ("fixed", "after: same pick on both sides", "#08519c"))):
    for j, (s, m) in enumerate(ORDER):
        ax = axes[i, j]
        v = d[(d.procedure == proc) & (d.judged_on == s) & (d["mode"] == m)].d_success
        ax.hist(v, bins=bins, color=c, alpha=0.8)
        ax.axvline(0, color="k", lw=0.8)
        ax.axvline(v.mean(), color="#d95f02", lw=1.5)
        p95 = v.abs().quantile(0.95)
        for sign in (-1, 1):
            ax.axvline(sign * p95, color=c, ls="--", lw=1)
        ax.set_ylim(top=ax.get_ylim()[1] * 1.35)
        ax.text(0.03, 0.96, f"mean {v.mean() + 0:+.4f}\n95% |Δ| < {p95:.3f}", transform=ax.transAxes, va="top", fontsize=8)
        ax.set_yticks([])
        if i == 0:
            ax.set_title(f"judged on {SHORT[s]}\n{m}", fontsize=9)
        else:
            ax.set_xlabel("Δ success (default − default)")
        if j == 0:
            ax.set_ylabel(label, fontsize=9)
fig.suptitle("Null test, 3 vs 3 seeds of the unchanged default model (orange = mean, dashed = 95% range)")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig_null_centred.png"), dpi=120)
plt.close(fig)

t = pd.read_csv(os.path.join(DATA, "compare_tolerance", "two_set_seeds.csv"))
t = t[t.run == "B"].set_index(["judged_on", "mode"]).loc[ORDER]
fig, axes = plt.subplots(1, 2, figsize=(13, 3.8), sharey=True)
y = np.arange(4)[::-1]
for ax, k, bad in zip(axes, ("success", "wrong"), (-1, 1)):
    p95, dv = t[f"null95_{k}"].to_numpy(), t[f"d_{k}"].to_numpy()
    ax.barh(y, 2 * p95, left=-p95, height=0.55, color="#d0d0d0", label="null 95% range")
    fails = bad * dv > p95
    ax.scatter(dv[~fails], y[~fails], color="#08519c", zorder=3, label="within tolerance or better")
    ax.scatter(dv[fails], y[fails], color="#d62728", zorder=3, label="worse by more than the range")
    ax.axvline(0, color="k", lw=0.8)
    ax.set_xlabel(f"Δ {k}, log-flat − default   (worse {'←' if bad < 0 else '→'})")
    lim = 1.3 * max(p95.max(), np.abs(dv).max())
    ax.set_xlim(-lim, lim)
axes[0].set_yticks(y, [f"{SHORT[s]}\n{m}" for s, m in ORDER], fontsize=8)
h = {l: x for ax in axes for x, l in zip(*ax.get_legend_handles_labels())}
fig.legend(h.values(), h.keys(), loc="lower center", ncol=3, fontsize=8)
fig.suptitle("Log-flat (B) against the default, 3 seeds each, judged with the noise tolerance")
fig.tight_layout(rect=(0, 0.08, 1, 1))
fig.savefig(os.path.join(FIG, "fig_tolerance_verdict.png"), dpi=120)
