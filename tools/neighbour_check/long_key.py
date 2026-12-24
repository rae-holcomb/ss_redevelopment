"""Answer key for the wrong periods of 1 d and longer: does a listed variable within 4 arcmin share the period? Opened after both halves were counted (P180).

Usage: python tools/neighbour_check/long_key.py <report data folder>    -> long_matches.csv, long_chance.json
Same tables, factors (P, P/2, 2P) and tolerance (0.2%) as P164. Chance: the periods of the other stars tried on each star.
"""
import json
import sys
from pathlib import Path

import cases as c
import neighbours as nb
import numpy as np
import pandas as pd
import sp_catalogs as sc


def around(r) -> pd.DataFrame:
    v = pd.concat([sc.vsx(r.ra, r.dec), *(sc.mirrored(t, r.ra, r.dec) for t in sc.MIRRORED)], ignore_index=True)
    return v.assign(tic=r.tic)


if __name__ == "__main__":
    d = pd.read_csv(c.RUN / "cases.csv").query("group == 'wrong, 1 d or longer'").reset_index(drop=True)
    V = pd.concat(sc.many(around, [(r,) for r in d.itertuples()], 6), ignore_index=True)
    G = pd.concat([c.gaia(r.tic, r.ra, r.dec).assign(tic=r.tic) for r in d.itertuples()])
    G = G[G.g_mag < 19]
    p = sc.gaia_periods(set(G.source_id))
    p = p.merge(G, on="source_id")
    V = pd.concat([V, pd.DataFrame(dict(name="Gaia DR3 " + p.source_id.astype(str), period=p.period, kind=p.kind, mag=p.g_mag, ra=p.ra, dec=p.dec, table="Gaia DR3", tic=p.tic))], ignore_index=True)
    V["mag"], pos = nb.number(V.mag), d.set_index("tic")
    ra, dec = V.tic.map(pos.ra).to_numpy(), V.tic.map(pos.dec).to_numpy()
    V["sep"] = 3600 * np.hypot((V.ra - ra) * np.cos(np.radians(dec)), V.dec - dec)
    V = V[(V.sep > 10) & (V.sep < c.REACH) & (V.period > 0)]

    def hits(P, v):
        return v[np.abs(v.period.to_numpy()[:, None] / (P * np.array([1, 2, 0.5])) - 1).min(1) < 0.01]
    M = pd.concat([hits(r.period, V[V.tic == r.tic]).assign(P=r.period, set=r.set, P_known=r.P_known) for r in d.itertuples()])
    M["mismatch"] = np.abs(M.period.to_numpy()[:, None] / (M.P.to_numpy()[:, None] * np.array([1, 2, 0.5])) - 1).min(1)
    M.to_csv(Path(sys.argv[1]) / "long_matches.csv", index=False)
    ch = np.mean([[len(hits(q, V[V.tic == t])) > 0 for q, u in zip(d.period, d.tic) if u != t] for t in d.tic]) * len(d)
    out = dict(stars=len(d), variables_listed=len(V), stars_with_match_1pc=int(M.tic.nunique()), stars_with_match_0p2pc=int(M.tic[M.mismatch < 0.002].nunique()), expected_by_chance_1pc=round(float(ch), 2))
    json.dump(out, open(Path(sys.argv[1]) / "long_chance.json", "w"), indent=1)
    print(out)
    print(M.to_string())
