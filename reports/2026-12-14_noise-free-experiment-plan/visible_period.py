"""How the "visible-spot period" truth is computed, tried on butterpy stars with differential rotation.

nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python visible_period.py   (~1 min, 32 light curves)
Writes data/visible_period.csv and figures/fig_visible_period.png next to this file.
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
from synthetic import SyntheticLightCurve, tess_like_time_grid  # noqa: E402

warnings.simplefilter("ignore")
P, TAU, MINLAT, MAXLAT, INCL = 10.0, 5, 10, 40, 70


def visible_spot_period(t_obs, p_eq, shear, incl_deg, lat_rad, area_of_t):
    """Period carried by the visible spots, from the simulation inputs only (no period search).

    Spot k rotates at f_k = (1 - shear sin^2 lat_k) / p_eq. Its weight is the power it puts into the rotational
    signal over the observed cadences: w_k = sum_t area_k(t)^2 * g_k^2, where g_k is the standard deviation, over
    one full rotation, of the foreshortening max(0, cos i sin lat + sin i cos lat cos phase). A spot that never sets
    or rises, or that lives in a gap, gets little or no weight, and growth/decay itself adds none.

    Parameters
    ----------
    t_obs : observed (non-gap) times, days. area_of_t : callable (k, t) -> spot area (any units).
    lat_rad : spot latitudes, radians.

    Returns
    -------
    (period, spread, lo, hi) : 1 / <f>; the weighted std of f divided by <f>; and the periods that bracket the
    middle 90% of the weight. Under strong shear the average can fall where few spots are, so the range matters.
    """
    lat = np.asarray(lat_rad, dtype=float)
    f = (1 - shear * np.sin(lat) ** 2) / p_eq
    phase = np.linspace(0, 2 * np.pi, 720, endpoint=False)
    inc = np.radians(incl_deg)
    mu = np.cos(inc) * np.sin(lat)[:, None] + np.sin(inc) * np.cos(lat)[:, None] * np.cos(phase)
    g = np.clip(mu, 0, None).std(axis=1)
    w = np.array([np.sum(area_of_t(k, t_obs) ** 2) for k in range(len(lat))]) * g ** 2
    w = w / w.sum()
    fbar = np.sum(w * f)
    order = np.argsort(1 / f)
    cum = np.cumsum(w[order])
    lo, hi = (1 / f)[order][np.searchsorted(cum, [0.05, 0.95])]
    return 1 / fbar, np.sqrt(np.sum(w * (f - fbar) ** 2)) / fbar, lo, hi


rows = []
for shear in (-0.3, 0.1, 0.3, 0.6):
    for seed in range(8):
        burn = int(3 * TAU * P) + 1
        np.random.seed(seed)
        s = Surface()
        s.emerge_regions(ndays=365 + burn, butterfly=True, vary_emergence=False, min_lat=MINLAT, max_lat=MAXLAT)
        t, valid, _ = tess_like_time_grid(n_sectors=13)
        s.evolve_spots(time=np.array([0.0]), period=P, shear=shear, tau_evol=TAU, inclination=INCL)
        f = np.ones_like(t)
        for i in range(s.nspots):
            f = f + s.calc_i(t + burn, i)
        f = f / np.mean(f) - 1
        f[~valid] = np.nan
        pv, spread, lo, hi = visible_spot_period(
            t[valid] + burn, P, shear, INCL, s.lat,
            lambda k, tt: s.amax[k] * s.spot_func(tt - s.tmax[k], s.tau_emerge, s.tau_decay))
        lc = SyntheticLightCurve(time=t, flux=f, true_period=P, star_id=f"{shear}_{seed}",
                                 params=dict(period_range=ev.active_band_period_range(P, shear, MINLAT, MAXLAT)))
        r = sc.score_one_star(dict(kind="synthetic", lc=lc), sc.DEFAULT_PIPELINE_METHODS, 0.1)
        rows.append(dict(shear=shear, seed=seed, p_eq=P, p_visible=pv, spread=spread, p_lo=lo, p_hi=hi,
                         final_period=r["final_period"], outcome=r["final_outcome"]))
df = pd.DataFrame(rows)
df["err_eq_pct"] = 100 * (df.final_period / P - 1)
df["err_visible_pct"] = 100 * (df.final_period / df.p_visible - 1)
df.to_csv(HERE / "data" / "visible_period.csv", index=False)
print(df.round(3).to_string())
print(df.groupby("shear")[["p_visible", "spread", "err_eq_pct", "err_visible_pct"]].median().round(3))
print("answered", df.final_period.notna().sum(), "of", len(df))

df_ans = df.dropna(subset=["final_period"])
inside = (df_ans.final_period >= df_ans.p_lo) & (df_ans.final_period <= df_ans.p_hi)
print("final period inside the 90% range, by shear:")
print(inside.groupby(df_ans.shear).agg(["sum", "count"]))

fig, ax = plt.subplots(figsize=(11, 4.4))
x = df.seed + df.shear.rank(method="dense").sub(1) * 10
ax.vlines(x, df.p_lo, df.p_hi, color="#9db8c6", lw=7, label="visible spots: middle 90%")
ax.scatter(x, df.p_visible, marker="_", s=110, color="k", zorder=3, label="visible-spot period (average)")
ax.scatter(x, df.final_period, s=30, color="#c2571a", zorder=4, label="pipeline answer")
none = df.final_period.isna()
ax.scatter(x[none], np.full(none.sum(), 8.3), marker="x", color="#c2571a", label="pipeline declined")
ax.axhline(P, color="k", lw=0.8, ls=":", label="equatorial period")
ax.set_xticks([3.5 + 10 * j for j in range(4)], [f"shear {v:+.1f}" for v in sorted(df.shear.unique())])
ax.set(ylabel="period (days)", title="Noise-free stars, 8 random spot histories per shear (positive shear: poles rotate slower)")
ax.legend(ncols=3, fontsize=8, loc="upper left")
ax.set_ylim(8, 15)
fig.tight_layout()
fig.savefig(HERE / "figures" / "fig_visible_period.png", dpi=130)
