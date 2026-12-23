"""Do the published K2 tables list the second periods found in cluster rotators with TESS? (P174; added after the K2 test, see PROTOCOL.md)

Usage: python tools/two_signals/k2_lookup.py <cache of VizieR tables>   -> runs/p174/k2_lookup.csv: every cluster rotator that K2 measured
"""
import sys
from pathlib import Path

import search as s
import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

from k2_fetch import ROOT
from k2_test import same

sys.path.insert(0, str(ROOT / "reports" / "2026-12-22_p174-two-signal-literature"))
import make_tables as mt  # noqa: E402

out = []
for k in ("pleiades", "praesepe", "usco", "taurus"):
    d, pc = mt.read(Path(sys.argv[1]), k), mt.CLUSTERS[k][0]
    c = SkyCoord(d.RAJ2000.astype(float).to_numpy(), d.DEJ2000.astype(float).to_numpy(), unit="deg") if k == "pleiades" else SkyCoord(d.RAJ2000, d.DEJ2000, unit=(u.hourangle, u.deg))
    out.append(pd.DataFrame(dict(k_ra=c.ra.deg, k_dec=c.dec.deg) | {f"k2_p{i + 1}": mt.num(d[x]).to_numpy() for i, x in enumerate(pc)}))
k = pd.concat(out, ignore_index=True)
k = k[k.k2_p1.notna()].reset_index(drop=True)
r = s.rotators().query("source != 'Kepler'").reset_index(drop=True)
i, sep, _ = SkyCoord(r.ra.to_numpy(), r.dec.to_numpy(), unit="deg").match_to_catalog_sky(SkyCoord(k.k_ra.to_numpy(), k.k_dec.to_numpy(), unit="deg"))
r = pd.concat([r[["tic", "source", "p1", "Tmag"]], k.iloc[i].reset_index(drop=True).filter(like="k2_")], axis=1)[sep.arcsec < 3]
g = pd.read_csv(s.RUN / "grades.csv").query("flux == 'pdcsap'")[["tic", "p2", "isolation", "clear"]]
r = r.merge(g, on="tic", how="left")
P = [f"k2_p{n}" for n in (1, 2, 3, 4)]
r["in_k2"] = [np.nan if np.isnan(a.p2) else any(same(a.p2, getattr(a, c)) for c in P if np.isfinite(getattr(a, c))) for a in r.itertuples()]
r["k2_separate"] = [any(s.period_class(getattr(a, c), a.p1, span=27.0) == "separate" and .1 <= getattr(a, c) <= 9 for c in P if np.isfinite(getattr(a, c))) for a in r.itertuples()]
r.to_csv(s.RUN / "k2_lookup.csv", index=False, float_format="%.6g")
print(len(r), "cluster rotators measured with K2;", int(r.k2_separate.sum()), "with a separate second period there;", r.p2.notna().sum(), "with one in TESS")
print(r[r.p2.notna() | r.k2_separate].round(3).to_string())
print("clear cluster cases not in the K2 tables:", sorted(set(g[g.clear].tic) & set(s.rotators().query("source != 'Kepler'").tic) - set(r.tic)))
