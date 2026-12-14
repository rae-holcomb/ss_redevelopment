"""Pilot for the noise-free experiment plan: does the ACF drift with no noise and no differential rotation?

Run from anywhere: nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python pilot.py   (~30 s, 16 light curves)
Writes data/pilot.csv and figures/fig_pilot_drift.png next to this file.
"""
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "claude_files"), str(ROOT / "benchmarks")]
import determinism  # noqa: E402

determinism.pin_blas_threads()
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from butterpy import Surface  # noqa: E402

import evaluation as ev  # noqa: E402
import scorecard as sc  # noqa: E402
from acf_utils import compute_acf  # noqa: E402
from synthetic import SyntheticLightCurve, tess_like_time_grid  # noqa: E402

warnings.simplefilter("ignore")
P, SHEAR, MINLAT, MAXLAT, INCL, N_CYC = 10.0, 0.0, 10, 40, 80, 8


def make(tau, seed):
    """13-sector noise-free butterpy star: P = 10 d, no shear, steady emergence, spot decay time tau * P."""
    burn = int(3 * tau * P) + 1  # days simulated before t = 0, so spots are already present at the start
    np.random.seed(seed)  # butterpy draws from numpy's global generator
    s = Surface()
    s.emerge_regions(ndays=365 + burn, butterfly=True, vary_emergence=False, min_lat=MINLAT, max_lat=MAXLAT)
    t, valid, _ = tess_like_time_grid(n_sectors=13)
    s.evolve_spots(time=np.array([0.0]), period=P, shear=SHEAR, tau_evol=tau, inclination=INCL)
    f = np.ones_like(t)
    for i in range(s.nspots):  # summed here in float64; butterpy's own sum is float32
        f = f + s.calc_i(t + burn, i)
    f = f / np.mean(f) - 1
    f[~valid] = np.nan
    prange = ev.active_band_period_range(P, SHEAR, MINLAT, MAXLAT)
    return SyntheticLightCurve(time=t, flux=f, true_period=P, params=dict(period_range=prange), star_id=f"{tau}_{seed}")


rows = []
for tau in (5, 10):
    for seed in range(8):
        lc = make(tau, seed)
        r = sc.score_one_star(dict(kind="synthetic", lc=lc), sc.DEFAULT_PIPELINE_METHODS, 0.1)
        lags, acf = compute_acf(lc.time, lc.flux)
        row = dict(tau=tau, seed=seed, final_period=r["final_period"], outcome=r["final_outcome"], seconds=r["seconds"])
        for n in range(1, N_CYC + 1):
            m = (lags > P * (n - 0.45)) & (lags < P * (n + 0.45))
            row[f"drift_{n}"] = lags[m][np.argmax(acf[m])] - n * P  # highest ACF point near n * P, minus n * P
        rows.append(row)
df = pd.DataFrame(rows)
df.to_csv(HERE / "data" / "pilot.csv", index=False)

fig, axes = plt.subplots(1, 3, figsize=(13, 4), gridspec_kw=dict(width_ratios=[1, 1, 0.8]))
n = np.arange(1, N_CYC + 1)
for ax, tau, c in zip(axes, (5, 10), ("#c2571a", "#2a6f97")):
    for _, r in df[df.tau == tau].iterrows():
        ax.plot(n, [r[f"drift_{k}"] for k in n], "-o", ms=3, lw=1, color=c, alpha=0.7)
    ax.axhline(0, color="k", lw=0.8)
    ax.set(title=f"Spot decay time = {tau} rotations", xlabel="ACF peak number n", ylim=(-6.5, 6.5))
axes[0].set_ylabel("peak lag − n × 10 d  (days)")
for tau, c in ((5, "#c2571a"), (10, "#2a6f97")):
    d = df[df.tau == tau]
    axes[2].scatter([str(tau)] * len(d), 100 * (d.final_period / P - 1), color=c, alpha=0.7)
axes[2].axhline(0, color="k", lw=0.8)
axes[2].set(title="Final fitted period", xlabel="spot decay time (rotations)", ylabel="error (%)", ylim=(-10.5, 10.5))
fig.suptitle("Noise-free stars, true P = 10 d at every latitude (8 random spot histories each)")
fig.tight_layout()
fig.savefig(HERE / "figures" / "fig_pilot_drift.png", dpi=130)
e = 100 * (df.final_period / P - 1)
print(df[["tau", "seed", "final_period", "outcome", "seconds"]].round(2).to_string())
print(e.groupby(df.tau).describe().round(2))
