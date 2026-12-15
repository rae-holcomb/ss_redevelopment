"""Compare the romrot per-type period and amplitude priors with McQuillan, Mazeh & Aigrain (2014), Table 1.

Usage: python mcquillan_check.py <table1.tsv>
The table is VizieR J/ApJS/211/24/table1 (not committed), e.g.
  curl -o table1.tsv 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/211/24/table1&-out.max=unlimited&-out.all'
"""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1] / "claude_files"), str(HERE.parents[1] / "tools")]
from make_roman_rotators import TYPE_PRIORS  # noqa: E402

t = pd.read_csv(sys.argv[1], sep="\t", comment="#", skiprows=lambda i: False, skipinitialspace=True, dtype=str)
t = t.apply(lambda c: pd.to_numeric(c, errors="coerce"))
t = t.dropna(subset=["KIC", "Teff", "Prot", "Rper"])
t["rvar"] = t["Rper"] * 1e-6 * 2.5 / np.log(10) * 1000  # ppm -> mmag
assert len(t) == 34030, len(t)

out = {}
fig, axes = plt.subplots(2, 2, figsize=(10, 7.5), sharex=True, sharey=True)
for ax, k in zip(axes.flat, "FGKM"):
    pr = TYPE_PRIORS[k]
    lo, hi = pr["teff"]
    s = t[(t.Teff >= lo) & (t.Teff < hi)]
    med, dex = pr["rvar_kep"]
    (p0, p1), (a0, a1) = pr["P"], (med * 10 ** (-2 * dex), med * 10 ** (2 * dex))
    in_p, in_a = s.Prot.between(p0, p1), s.rvar.between(a0, a1)
    out[k] = dict(n=len(s), teff=[lo, min(hi, 6500)], P_p1_p50_p99=np.percentile(s.Prot, [1, 50, 99]).tolist(),
                  rvar_p1_p50_p99=np.percentile(s.rvar, [1, 50, 99]).tolist(), prior_P=[p0, p1], prior_rvar_median=med,
                  prior_rvar_2sigma=[a0, a1], frac_in_P=float(in_p.mean()), frac_in_rvar=float(in_a.mean()),
                  frac_in_both=float((in_p & in_a).mean()), frac_rvar_above=float((s.rvar > a1).mean()),
                  frac_P_below=float((s.Prot < p0).mean()), frac_P_above=float((s.Prot > p1).mean()))
    ax.hexbin(s.Prot, s.rvar, xscale="log", yscale="log", gridsize=40, mincnt=1, bins="log", cmap="Greys",
              extent=(-1, np.log10(200), -1.3, 2.7))
    ax.add_patch(Rectangle((p0, a0), p1 - p0, a1 - a0, fill=False, color="C3", lw=2))
    ax.hlines(med, p0, p1, color="C3", ls="--", lw=1.2)
    ax.hlines(np.median(s.rvar), s.Prot.min(), s.Prot.max(), color="C0", lw=1.2)
    ax.set_title(f"{k}  ({lo}-{min(hi, 6500)} K, n = {len(s):,})\n{out[k]['frac_in_both']:.0%} of measured stars inside our prior box")
for ax in axes[1]:
    ax.set_xlabel("rotation period (d)")
for ax in axes[:, 0]:
    ax.set_ylabel("Kepler-band Rvar (mmag)")
axes[0, 0].plot([], [], color="C3", label="our prior: period range, amplitude median and ±2σ")
axes[0, 0].plot([], [], color="C0", label="McQuillan median amplitude")
axes[0, 0].legend(fontsize=7, loc="lower left")
fig.suptitle("Our per-type priors (red) against 34,030 rotators from McQuillan+2014 (grey)")
fig.tight_layout()
fig.savefig(HERE / "figures" / "mcquillan_check.png", dpi=130)
out["all"] = dict(n=len(t), P_min_p1_p50_p99_max=[t.Prot.min(), *np.percentile(t.Prot, [1, 50, 99]), t.Prot.max()],
                  rvar_min_p1_p50_p99_max=[t.rvar.min(), *np.percentile(t.rvar, [1, 50, 99]), t.rvar.max()])
(HERE / "data" / "mcquillan_check.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))

# The proposed type-free period-amplitude range, over the same stars.
fig, ax = plt.subplots(figsize=(8, 5.5))
ax.hexbin(t.Prot, t.rvar, xscale="log", yscale="log", gridsize=55, mincnt=1, bins="log", cmap="Greys")
for k in ("F", "G", "K", "M", "giant", "active"):
    pr = TYPE_PRIORS[k]
    med, dex = pr["rvar_kep"]
    a0, a1 = med * 10 ** (-2 * dex), med * 10 ** (2 * dex)
    ax.add_patch(Rectangle((pr["P"][0], a0), pr["P"][1] - pr["P"][0], a1 - a0, fill=False, color="C3", lw=1, alpha=.7))
ax.add_patch(Rectangle((0.1, 0.05), 199.9, 499.95, fill=False, color="C0", lw=2.5))
ax.plot([], [], color="C3", label="current: six per-type boxes (amplitude ±2σ)")
ax.plot([], [], color="C0", label="proposed: one range, log-uniform, 0.1-200 d × 0.05-500 mmag\n(upper amplitude further limited per star by 50% coverage)")
ax.set(xlim=(0.06, 400), ylim=(0.02, 2500), xlabel="rotation period (d)", ylabel="Kepler-band Rvar (mmag)",
       title="Proposed type-free range against McQuillan+2014 rotators (grey)")
ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(.5, -.14))
fig.tight_layout()
fig.savefig(HERE / "figures" / "typefree_proposal.png", dpi=130)
