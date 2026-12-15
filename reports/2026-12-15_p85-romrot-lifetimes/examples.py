"""Example light curves for the spot-count figure: one star (P = 10 d, decay 3 rotations, v1 growth, no shear, i = 60 deg,
latitudes 10-40 deg) with 3, 20 and 100 spots present at once, each scaled to the same season Rvar (10 mmag), over one
71-d season, plus their ACFs and Giles fits. Writes data/examples_count.csv (light curves) and data/examples_count_acf.csv.
Light: a few seconds.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "claude_files")]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import spot_sim as ss  # noqa: E402

P, DROT, SEASON, DT = 10.0, 3.0, 71.0, 0.02
lc, ac = {"t": np.arange(0, SEASON, DT)}, {}
for n in (3, 20, 100):
    s = ss.butterpy_spots(P, SEASON, 4242, decay_rot=DROT, spots_at_once=float(n), minlat_deg=10, maxlat_deg=40,
                          grow_days=max(2.0, P * DROT / 5))
    f = ss.spot_flux(s, lc["t"], P, 0.0, 60.0)
    f = f / np.subtract(*np.percentile(f, [95, 5])) * 10.0  # 10 mmag season Rvar
    lc[f"flux_n{n}"] = f - np.median(f)
    m = int(35.5 / DT)
    a = ss.acf_even(f, m)
    r = ss.fit_giles_acf(a, DT, P)
    ac["lag"] = np.arange(m + 1) * DT
    ac[f"acf_n{n}"] = a
    print(n, len(s), f"tau_ACF season {r['tau_acf']:.1f} d, B/A {r['b'] / r['a']:.2f}")
pd.DataFrame(lc).to_csv(HERE / "data" / "examples_count.csv", index=False, float_format="%.6g")
pd.DataFrame(ac).to_csv(HERE / "data" / "examples_count_acf.csv", index=False, float_format="%.6g")
