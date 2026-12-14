"""Do SMARTS stars without differential rotation come out short when spots are short-lived?

Uses the existing full-year _v9 scorecards (runs/v9_dmfy, runs/v9_bfy; gitignored). Prints the table and, with data/pilot_growth.csv, writes
figures/fig_bias_check.png.
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
parts = []
for run, man in (("v9_dmfy", "dev_medium_clean_v2.csv"), ("v9_bfy", "dev_medium_b_clean.csv")):
    m = pd.read_csv(ROOT / "datasets" / man)[["star_id", "true_period", "shear", "tspot"]]
    p = pd.read_csv(ROOT / "runs" / run / "per_star.csv")[["star_id", "final_period", "final_outcome"]]
    m["star_id"], p["star_id"] = m.star_id.astype(str), p.star_id.astype(str)
    j = m.merge(p, on="star_id", validate="one_to_one")
    print(run, "manifest", len(m), "joined", len(j))
    parts.append(j)
d = pd.concat(parts)
d = d[(d.shear == 0) & d.final_period.notna()]
d["err"] = 100 * (d.final_period / d.true_period - 1)
n_all = len(d)
d = d[d.err.abs() < 15]
print(f"no-shear stars answered: {n_all}; within 15% of truth: {len(d)}")
rng = np.random.default_rng(0)
d["life"] = pd.cut(d.tspot, [0, 3, 7, 10.1], labels=["1-3", "3-7", "7-10"])
d["pbin"] = pd.cut(d.true_period, [0, 10, 30, 200], labels=["<10", "10-30", ">30"])
for key in ("life", "pbin"):
    for k, g in d.groupby(key, observed=True):
        e = g.err.to_numpy()
        ci = np.percentile([np.median(rng.choice(e, len(e))) for _ in range(4000)], [2.5, 97.5])
        print(f"{key:5s} {k:6s} n={len(e):3d} median {np.median(e):+.2f}% CI [{ci[0]:+.2f}, {ci[1]:+.2f}] "
              f"5-95% [{np.percentile(e, 5):+.1f}, {np.percentile(e, 95):+.1f}] std {e.std():.1f}")

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
sim = pd.read_csv(HERE / "data" / "pilot_growth.csv")
sim = sim[(sim.rule == "smarts") & (sim.err_pct.abs() < 15)]
groups = [("sim: 5 rot.\nfirst 8", sim[(sim.tau == 5) & (sim.seed < 8)].err_pct, "#c2571a"),
          ("sim: 5 rot.\nother 32", sim[(sim.tau == 5) & (sim.seed >= 8)].err_pct, "#c2571a"),
          ("SMARTS:\n3-7 rot.", d[d.life == "3-7"].err, "#2a6f97"),
          ("sim: 10 rot.\nall 40", sim[sim.tau == 10].err_pct, "#c2571a"),
          ("SMARTS:\n7-10 rot.", d[d.life == "7-10"].err, "#2a6f97")]
fig, ax = plt.subplots(figsize=(9, 4.4))
for i, (name, e, c) in enumerate(groups):
    ax.scatter(i + rng.uniform(-0.18, 0.18, len(e)), e, s=18, color=c, alpha=0.6)
    ax.hlines(np.median(e), i - 0.3, i + 0.3, color="k", lw=2)
ax.axhline(0, color="k", lw=0.8, ls=":")
ax.set_xticks(range(len(groups)), [g[0] for g in groups])
ax.set(ylabel="error in fitted period (%)", title="No differential rotation: the short bias disappears with more stars, the scatter stays")
ax.text(0.99, 0.02, "black bar: median. orange: noise-free, P = 10 d. blue: SMARTS dev stars with noise, all periods",
        transform=ax.transAxes, ha="right", fontsize=8)
fig.tight_layout()
fig.savefig(HERE / "figures" / "fig_bias_check.png", dpi=130)
