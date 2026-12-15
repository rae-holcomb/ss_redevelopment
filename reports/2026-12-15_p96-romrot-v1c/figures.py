"""P96 figures from datasets/romrot_v1c.csv, v1b, and data/rehearsal.csv. Writes figures/*.png and data/summary.json."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "claude_files"), str(ROOT / "tools")]
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import make_romrot_v1c as c

FIG = HERE / "figures"
M = c.load()
B = pd.read_csv(ROOT / "datasets" / "romrot_v1b.csv", float_precision="round_trip").set_index("seed")
ROT, DAYS = M[M.lifetime_mode == "rotations"].set_index("seed"), M[M.lifetime_mode == "days"].set_index("seed")
S = {}

# 1. coverage cap
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
g, gb = ROT[ROT.stype == "giant"], B.loc[ROT.index][ROT.stype == "giant"]
bins = np.logspace(-2, 0.6, 40)
ax[0].hist(gb.covering_peak, bins, alpha=.5, label="v1b giants", color="C3")
ax[0].hist(g.covering_peak, bins, alpha=.6, label="v1c giants (cap 50%)", color="C0")
ax[0].axvline(c.COVERAGE_CAP, color="k", ls="--"); ax[0].set_xscale("log"); ax[0].set_xlabel("peak spot coverage of the season"); ax[0].set_ylabel("giants"); ax[0].legend()
oth = ROT[ROT.stype != "giant"]
ax[1].scatter(gb.spots_at_once, gb.covering_peak, s=6, c="C3", alpha=.5, label="v1b giants")
ax[1].scatter(g.spots_at_once, g.covering_peak, s=6, c="C0", alpha=.5, label="v1c giants")
ax[1].scatter(oth.spots_at_once, B.loc[oth.index].covering_peak, s=3, c="grey", alpha=.3, label="other types (unchanged)")
ax[1].axhline(c.COVERAGE_CAP, color="k", ls="--"); ax[1].set_xscale("log"); ax[1].set_yscale("log"); ax[1].set_xlabel("spots at once"); ax[1].set_ylabel("peak coverage"); ax[1].legend(fontsize=7)
fig.tight_layout(); fig.savefig(FIG / "coverage_cap.png", dpi=130); plt.close(fig)
cap = M[M.coverage_capped.astype(bool)]
S["giants_v1b_frac_above_50"] = float((gb.covering_peak > .5).mean()); S["giants_v1b_median_p90_max"] = [float(gb.covering_peak.median()), float(gb.covering_peak.quantile(.9)), float(gb.covering_peak.max())]
S["giants_v1c_median_p90_max"] = [float(g.covering_peak.median()), float(g.covering_peak.quantile(.9)), float(g.covering_peak.max())]
S["n_capped_rows"] = int(len(cap)); S["capped_types"] = sorted(cap.stype.unique()); S["cap_factor_median_min"] = [float(cap.cap_factor.median()), float(cap.cap_factor.min())]
S["n_giant_rows"] = int((M.stype == "giant").sum()); S["other_max_coverage_v1b"] = float(B[B.stype != "giant"].covering_peak.max())

# 2. lifetimes
m = DAYS.join(ROT, rsuffix="_r")
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].scatter(ROT.P_eq, ROT.decay_days, s=3, alpha=.3, label="rotations mode")
ax[0].scatter(DAYS.P_eq, DAYS.decay_days, s=3, alpha=.3, c="C1", label="days mode")
ax[0].axvline(c.P_SLOW_DAYS, color="k", ls="--"); ax[0].set(xscale="log", yscale="log", xlabel="P_eq (d)", ylabel="spot decay time (d)"); ax[0].legend()
ax[1].scatter(m.P_eq, m.decay_days / m.decay_days_r, s=3, alpha=.4); ax[1].set(xscale="log", xlabel="P_eq (d)", ylabel="decay (days mode) / decay (rotations mode)")
fig.tight_layout(); fig.savefig(FIG / "lifetimes.png", dpi=130); plt.close(fig)
S["decay_ratio_median_by_Pbin"] = {f"{a}-{b}": float(np.median((m.decay_days / m.decay_days_r)[(m.P_eq > a) & (m.P_eq <= b)])) for a, b in ((10, 15), (15, 23), (23, 35.5), (35.5, 71))}

# 3-4. rehearsal
f = HERE / "data" / "rehearsal.csv"
if f.exists():
    r = pd.read_csv(f)
    r["ok"] = r.final_outcome.isin(["correct", "diffrot"])
    r["P"] = r.true_period if "true_period" in r else r.meta_P_eq
    order = ["v1b", "v1c_rotations", "v1c_days"]
    edges = [10, 15, 20, 27, 35.5]
    fig, axs = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
    for ax, mg in zip(axs, (17, 19, 21)):
        for v, col in zip(order, ("grey", "C0", "C1")):
            d = r[(r.version == v) & (r.meta_f146 == mg)]
            x, y, e = [], [], []
            for a, b in zip(edges[:-1], edges[1:]):
                s = d[(d.P > a) & (d.P <= b)]
                if len(s):
                    p = s.ok.mean(); x.append(np.sqrt(a * b)); y.append(p); e.append(np.sqrt(p * (1 - p) / len(s)))
            ax.errorbar(x, y, e, marker="o", label=v, color=col, capsize=2)
        ax.set(title=f"F146 = {mg}", xlabel="true period (d)", xscale="log"); ax.set_ylim(-.02, 1.02)
    axs[0].set_ylabel("correct or diffrot"); axs[0].legend(); fig.tight_layout(); fig.savefig(FIG / "success_vs_period.png", dpi=130); plt.close(fig)
    S["success"] = {f"{v}_m{mg}": [int(r[(r.version == v) & (r.meta_f146 == mg)].ok.sum()), int(((r.version == v) & (r.meta_f146 == mg)).sum())] for v in order for mg in (17, 19, 21)}
    r["seed"] = r.star_id.str.extract(r"-(\d+)d?$")[0].astype(int)
    w = r.pivot_table(index=["seed", "meta_f146"], columns="version", values="ok", aggfunc="first").dropna()
    w["P"] = r.drop_duplicates("seed").set_index("seed").P.reindex(w.index.get_level_values(0)).to_numpy()
    cats = {"both": (w.v1c_rotations & w.v1c_days), "rotations only": (w.v1c_rotations & ~w.v1c_days), "days only": (~w.v1c_rotations & w.v1c_days), "neither": (~w.v1c_rotations & ~w.v1c_days)}
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    bw = [(10, 15), (15, 20), (20, 27), (27, 35.5)]
    bottom = np.zeros(len(bw))
    for (k, msk), col in zip(cats.items(), ("C2", "C0", "C1", "lightgrey")):
        h = np.array([(msk & (w.P > a) & (w.P <= b)).sum() for a, b in bw]); ax[0].bar([f"{a}-{b}" for a, b in bw], h, bottom=bottom, label=k, color=col); bottom += h
    ax[0].set(xlabel="true period (d)", ylabel="star-seasons (pooled over F146)"); ax[0].legend(fontsize=8)
    sd = r[r.version == "v1c_days"].drop_duplicates("seed")
    ok_any = w.groupby(level=0).any()
    S["paired_counts"] = {k: int(v.sum()) for k, v in cats.items()}
    dd = DAYS.loc[w.index.get_level_values(0).unique()]
    for k, col in (("v1c_rotations", "C0"), ("v1c_days", "C1")):
        s = w[k].groupby(level=0).mean()
        ax[1].scatter(dd.decay_rot.reindex(s.index), s + (0.02 if k == "v1c_days" else -0.02), c=col, s=12, alpha=.6, label=k)
    ax[1].set(xscale="log", xlabel="decay time / P in days mode", ylabel="fraction of 3 magnitudes correct"); ax[1].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(FIG / "paired.png", dpi=130); plt.close(fig)

# 5. examples: the slow stars whose outcomes differ in rehearsal, else the first of three mid periods
import make_romrot_v1c as mod
ids = []
if f.exists():
    cand = w[(w.v1c_rotations != w.v1c_days)].reset_index().drop_duplicates("seed").head(3).seed.tolist()
    ids = cand
if len(ids) < 3:
    ids += [int(s) for s in DAYS[(DAYS.P_eq > 15) & (DAYS.P_eq < 30) & (DAYS.stype.isin(["K", "G", "M"]))].index[:3 - len(ids)]]
fig, axs = plt.subplots(len(ids), 2, figsize=(12, 2.6 * len(ids)), sharex=True)
for i, sd_ in enumerate(ids):
    for j, (tbl, name) in enumerate(((ROT, "rotations"), (DAYS, "days"))):
        row = tbl.loc[sd_].to_dict(); row["seed"] = sd_
        lc = mod.make_romrot(row, 19)
        axs[i, j].plot(lc.time, lc.flux * 1000, lw=.5)
        axs[i, j].set_title(f"seed {sd_} {row['stype']} P={row['P_eq']:.1f} d, {name}: decay {row['decay_days']:.0f} d, {row['spots_at_once']:.0f} spots", fontsize=8)
        axs[i, j].axvline(0, c="w")
axs[-1, 0].set_xlabel("time (d)"); axs[-1, 1].set_xlabel("time (d)"); axs[0, 0].set_ylabel("flux (ppt), F146=19")
fig.tight_layout(); fig.savefig(FIG / "examples.png", dpi=130); plt.close(fig)
S["example_seeds"] = ids
json.dump(S, open(HERE / "data" / "summary.json", "w"), indent=1)
print(json.dumps(S, indent=1))
