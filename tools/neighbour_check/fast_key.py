"""Answer key for the fast rotators seen in TESS: does a listed variable within 4 arcmin share the period? Opened after the count (P181; FAST_PROTOCOL.md, section 4).

Usage: python tools/neighbour_check/fast_key.py <report data folder>    -> fast_matches.csv
Gaia's own variable tables are left out: the archive did not answer on 2026-12-23. Other tables and factors (P, P/2, 2P) as in long_key.py; tolerance 1%, chance from the other stars' periods.
"""
import sys
from pathlib import Path

import cases as c  # noqa: I001
import long_key as lk
import numpy as np
import pandas as pd
import sp_catalogs as sc

if __name__ == "__main__":
    out = Path(sys.argv[1])
    d = pd.read_csv(out / "fast_outcomes.csv").query("seen").reset_index(drop=True)
    V = pd.concat(sc.many(lk.around, [(r,) for r in d.itertuples()], 6), ignore_index=True)
    pos = d.set_index("tic")
    ra, dec = V.tic.map(pos.ra).to_numpy(), V.tic.map(pos.dec).to_numpy()
    V["sep"] = 3600 * np.hypot((V.ra - ra) * np.cos(np.radians(dec)), V.dec - dec)
    V = V[(V.sep < c.REACH) & (V.period > 0)]
    off = lambda P, v: np.abs(v.period.to_numpy()[:, None] / (P * np.array([1, 2, 0.5])) - 1).min(1) if len(v) else np.array([])  # noqa: E731
    M = pd.concat([V[V.tic == r.tic].assign(P=r.period, score=r.score, mismatch=off(r.period, V[V.tic == r.tic])) for r in d.itertuples()])
    M = M[M.mismatch < 0.01].sort_values(["tic", "sep"])
    M.to_csv(out / "fast_matches.csv", index=False)
    chance = np.mean([[(off(q, V[(V.tic == t) & (V.sep > 10)]) < 0.01).any() for q, u in zip(d.period, d.tic) if u != t] for t in d.tic]) * len(d)
    print(len(V), "listed variables;", M[M.sep > 10].tic.nunique(), "stars with a neighbour matching within 1%;", round(chance, 2), "expected by chance")
    print(M[["tic", "P", "score", "name", "kind", "period", "mag", "sep", "table", "mismatch"]].round(4).to_string())
