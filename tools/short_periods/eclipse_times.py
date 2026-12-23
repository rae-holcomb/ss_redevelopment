"""Does the TESS wave dip when the matched neighbour's catalogued eclipses are due? (P164, amendment 2: a second direct test for a neighbour)

Usage: python tools/short_periods/eclipse_times.py    -> runs/p164/eclipse_times.csv (one row per star, sector and catalogue epoch)
Only neighbours with a published epoch and P_orb = 2 P. By chance the wave would be within 0.1 of a cycle in 1 of 5 stars.
"""
import urllib.parse

import sp_catalogs as c
import sp_measure as me  # pins BLAS threads before numpy
import numpy as np
import pandas as pd

BTJD = 2457000.0


def rows(table, cols, ra, dec):
    q = urllib.parse.urlencode({"-source": table, "-c": f"{ra:.5f}{dec:+.5f}", "-c.rm": "3", "-out": cols, "-out.max": "500"})
    txt = c.fetch(c.MIRROR + "?" + q).decode()
    r = [x.split("\t") for x in txt[txt.index("#"):].splitlines() if x and not x.startswith("#")]
    return pd.DataFrame(r[3:], columns=[y.strip() for y in r[0]]).apply(lambda s: s.str.strip()) if len(r) > 3 else pd.DataFrame(columns=cols.split(","))


def epochs(s) -> list:
    """(catalogue, period, time of an eclipse in BTJD) of variables with P_orb = 2 P."""
    out = []
    for t, cols, name, off in (("J/ApJS/249/18/table2", "ID,Per,T0,Type", "ZTF", 2400000.5), ("J/AJ/151/68/catalog", "KIC,Per,BJD0", "Kepler EB", 2400000.0)):
        d = rows(t, cols, s.ra, s.dec)
        out += [(name, float(r.Per), float(r[3]) + off - BTJD) for r in d.itertuples() if r.Per and r[3]]
    import json
    x = json.loads(c.fetch(c.VSX + "?" + urllib.parse.urlencode(dict(view="api.list", ra=f"{s.ra:.5f}", dec=f"{s.dec:.5f}", radius=f"{c.WIDE:.4f}", format="json"))))["VSXObjects"]["VSXObject"]
    for o in [x] if isinstance(x, dict) else x:
        if o.get("Epoch") and o.get("Period") and o.get("VariabilityType", "")[:1] == "E":
            out.append(("VSX", float(c.re.findall(r"^[\d.]+", o["Period"])[0]), float(c.re.findall(r"^[\d.]+", o["Epoch"])[0]) - BTJD))
    ids = gaia_ids(s.star_id)
    if ids:  # Gaia's epoch: reference time (BJD - 2455197.5) plus the phase of the deeper eclipse
        g = c.tap(f"SELECT source_id, frequency, reference_time, derived_primary_ecl_phase AS ph FROM gaiadr3.vari_eclipsing_binary WHERE source_id IN ({','.join(ids)})").dropna()
        out += [("Gaia DR3", 1 / r.frequency, r.reference_time + r.ph / r.frequency + 2455197.5 - BTJD) for r in g.itertuples()]
    return [e for e in out if abs(e[1] / (2 * s.P_fit) - 1) < 0.002]


def gaia_ids(star_id) -> list:
    m = pd.read_csv(me.RUN / "matches.csv")
    return sorted({n.split()[-1] for n in m[(m.star_id == star_id) & m.table.eq("Gaia DR3")].name})


def dip(s, P):
    """Time of the wave's minimum in one sector (two harmonics at P) and the strength of the wave over its error."""
    X = me.waves(s["t"], 1 / P, 2)
    R = X - s["q"] @ (s["q"].T @ X)
    co, *_ = np.linalg.lstsq(R, s["r_pdcsap"], rcond=1e-8)
    g = np.linspace(0, P, 400, endpoint=False) + s["t"].mean()
    w = me.waves(g, 1 / P, 2) @ co
    noise = np.std(s["r_pdcsap"] - R @ co) * np.sqrt(2 / len(s["t"]))
    return g[w.argmin()], np.hypot(co[0], co[2]) / noise


if __name__ == "__main__":
    s = pd.read_csv(me.RUN / "stars.csv").merge(pd.read_csv(me.RUN / "measures.csv"), on="star_id")
    M = pd.read_csv(me.RUN / "matches.csv")
    s = s[s.star_id.isin(M[(M.factor == 2) & ~M.table.eq("TARS")].star_id)]
    E = c.many(epochs, [(x,) for x in s.itertuples()], 8)
    out = []
    for x, ep in zip(s.itertuples(), E):
        S = me.prepare([me.read(p) for p in me.files(x.tic, x.sample)])
        for name, P, t0 in ep:
            for k in S:
                t, z = dip(k, P / 2)
                d = (t - t0) / (P / 2)
                out.append(dict(star_id=x.star_id, set=x.set, catalogue=name, P_orb=P, sector=k["sector"], day=t, cycles=round(d), late=d - round(d), wave_sigma=z))
    o = pd.DataFrame(out)
    o.to_csv(me.RUN / "eclipse_times.csv", index=False, float_format="%.7g")
    for (i, n), g in o.groupby(["star_id", "catalogue"]):
        z = (g.wave_sigma * np.exp(2j * np.pi * g.late)).sum() / g.wave_sigma.sum()
        print(i, g.set.iloc[0], n, g.P_orb.iloc[0], "mean", round(np.angle(z) / 2 / np.pi, 3), "agreement", round(abs(z), 2), "|", " ".join(f"{a}:{b:+.2f}" for a, b in zip(g.sector, g.late)))
