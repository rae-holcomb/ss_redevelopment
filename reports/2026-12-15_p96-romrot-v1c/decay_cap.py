"""Runaway spot decay times in romrot_v1c: decay / tau_ACF target against shear, for stars whose decay was set by the inversion
(lifetime_set_in == "acf"; floored stars excluded). Writes figures/decay_cap.png."""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1] / "claude_files"), str(HERE.parents[1] / "tools")]
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import make_romrot_v1c as c

M = c.load()
M = M[M.lifetime_set_in == "acf"]
fig, axs = plt.subplots(1, 2, figsize=(11, 4), sharex=True, sharey=True)
for ax, mode in zip(axs, c.MODES):
    g = M[M.lifetime_mode == mode]
    r = g.decay_days / g.tau_acf_target_days
    ax.scatter(g["shear"], r, s=5, alpha=.4, c=(r > 3).map({True: "C3", False: "C0"}))
    ax.axhline(3, color="k", ls="--")
    ax.set(yscale="log", xlabel="shear", title=f"{mode} mode: {int((r > 3).sum())} of {len(g)} stars above 3x")
axs[0].set_ylabel("spot decay time / target tau_ACF")
fig.tight_layout(); fig.savefig(HERE / "figures" / "decay_cap.png", dpi=130)
