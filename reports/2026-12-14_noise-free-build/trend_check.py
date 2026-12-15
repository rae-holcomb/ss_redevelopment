"""Does a slow brightness trend make the pipeline decline noise-free 40 d stars? 8 standard stars, as is and detrended. ~20 s.

"Detrended" subtracts a straight line or a cubic fitted to the whole light curve. A quick diagnostic, not a proposed method.
Writes data/trend_check.csv.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
import run_noise_free as rnf  # noqa: E402  (pins BLAS before numpy)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

stars = {s["sim_id"]: s for s in rnf.build_design()}
rows = []
for P in (15, 40):
    for rep in range(8):
        star = stars[f"A_P{P}_standard_r{rep:02d}"]
        time, valid, orbits, spots, incl = rnf.simulate(star)
        t, f = rnf.observe(star, dict(view="full", noise=0.0, limb_darkening=False), time, valid, orbits, spots, incl)
        ok = np.isfinite(f)
        vis = rnf.ss.visible_spot_period(spots, t[ok], star["period"], star["shear"], incl)
        for name, deg in (("as is", None), ("line removed", 1), ("cubic removed", 3)):
            x = (t - t.mean()) / np.ptp(t)
            g = f if deg is None else f - np.polyval(np.polyfit(x[ok], f[ok], deg), x)
            r = rnf.analyze(t, g, star["period"], None, vis)
            rows.append(dict(period=P, rep=rep, version=name, final_period=r["final_period"], outcome=r["outcome_visible"],
                             err_visible_pct=r["err_visible_pct"], gates=r["decline_gates"]))
d = pd.DataFrame(rows)
d.to_csv(HERE / "data" / "trend_check.csv", index=False)
print(d.groupby(["period", "version"]).outcome.value_counts().unstack(fill_value=0))
print(d[d.period == 40].round(2).to_string())
