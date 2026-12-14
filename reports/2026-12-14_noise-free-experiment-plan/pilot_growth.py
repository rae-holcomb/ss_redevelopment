"""Pilot 2: is the short-period bias of pilot.py caused by butterpy's fast spot growth? Same stars, two growth rules.

Run from anywhere: nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python pilot_growth.py   (~5 min, 160 light curves)
Writes data/pilot_growth.csv next to this file.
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


RULES = {
    "butterpy": lambda tau: min(2.0, P * tau / 10),  # butterpy 1.1.0 default
    "smarts": lambda tau: max(2.0, P * tau / 5),  # what SMARTS used (docs/SMARTS_REFERENCE.md)
}


def make(tau, seed):
    """{rule: light curve} for one random spot history; only the growth time differs between rules."""
    burn = int(3 * tau * P) + 1
    np.random.seed(seed)
    s = Surface()
    s.emerge_regions(ndays=365 + burn + int(3 * tau * P / 5), butterfly=True, vary_emergence=False,
                     min_lat=MINLAT, max_lat=MAXLAT)
    t, valid, _ = tess_like_time_grid(n_sectors=13)
    s.evolve_spots(time=np.array([0.0]), period=P, shear=SHEAR, tau_evol=tau, inclination=INCL)
    prange = ev.active_band_period_range(P, SHEAR, MINLAT, MAXLAT)
    out = {}
    for rule, grow in RULES.items():
        s.tau_emerge = grow(tau)
        f = np.ones_like(t)
        for i in range(s.nspots):
            f = f + s.calc_i(t + burn, i)
        f = f / np.mean(f) - 1
        f[~valid] = np.nan
        out[rule] = SyntheticLightCurve(time=t, flux=f, true_period=P, params=dict(period_range=prange))
    return out


rows = []
for tau in (5, 10):
    for seed in range(40):
        for rule, lc in make(tau, seed).items():
            r = sc.score_one_star(dict(kind="synthetic", lc=lc), sc.DEFAULT_PIPELINE_METHODS, 0.1)
            lags, acf = compute_acf(lc.time, lc.flux)
            m = (lags > 0.55 * P) & (lags < 1.45 * P)
            rows.append(dict(tau=tau, seed=seed, rule=rule, final_period=r["final_period"], outcome=r["final_outcome"],
                             err_pct=100 * (r["final_period"] / P - 1) if r["final_period"] else np.nan,
                             acf1_err_pct=100 * (lags[m][np.argmax(acf[m])] / P - 1)))
df = pd.DataFrame(rows)
df.to_csv(HERE / "data" / "pilot_growth.csv", index=False)
print(df.groupby(["tau", "rule", "outcome"]).size().unstack(fill_value=0))
rng = np.random.default_rng(0)
for (tau, rule), g in df.groupby(["tau", "rule"]):
    for name, sub in (("all 40", g), ("seeds 0-7", g[g.seed < 8])):
        e = sub.err_pct[sub.err_pct.abs() < 15].to_numpy()
        ci = np.percentile([np.median(rng.choice(e, len(e))) for _ in range(4000)], [2.5, 97.5])
        print(f"tau={tau} {rule:8s} {name:9s} n={len(e):2d} median={np.median(e):+.2f}% 95% CI [{ci[0]:+.2f}, {ci[1]:+.2f}] "
              f"short: {np.mean(e < 0):.0%} IQR [{np.percentile(e, 25):+.1f}, {np.percentile(e, 75):+.1f}] first ACF peak {sub.acf1_err_pct.median():+.2f}%")
