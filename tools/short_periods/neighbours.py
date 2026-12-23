"""Catalogued variables near every short-period star that share its period, and how often that happens by chance (P164; PROTOCOL.md).

Usage: python tools/short_periods/neighbours.py    -> runs/p164/gaia.csv (the star itself), variables.csv (every variable within 10 arcmin), matches.csv, chance.json
"""
import json
import sys

import catalogs as c
import numpy as np
import pandas as pd

RUN = c.MAIN / "runs" / "p164"
TOL, FACTORS = 0.01, (1.0, 2.0, 0.5)  # catalogue period / our period
BRIGHT = 12.0  # G or similar; the magnitude down to which variables count beyond 3 arcmin
KIC_TABLES = {"McQuillan 2014": "7763b4eb3fad5eb1", "Santos 2021": "d6c032f0fef5a6fe", "Santos 2019": "55ee1e18e9af58c2"}


def number(x):
    return pd.to_numeric(pd.Series(x).astype(str).str.extract(r"([\d.]+)")[0], errors="coerce").to_numpy()


def big_tables() -> pd.DataFrame:
    """TARS and the Kepler rotation tables, already on disk."""
    t = pd.read_csv(c.MAIN / "data/p107/tars_table_2.csv.zip", usecols=["TICID", "ra", "dec", "phot_g_mean_mag", "adopted_period"])
    out = [pd.DataFrame(dict(name="TIC " + t.TICID.astype(str), period=t.adopted_period, kind="rotation", mag=t.phot_g_mean_mag, ra=t.ra, dec=t.dec, table="TARS"))]
    for n, f in KIC_TABLES.items():
        k = pd.read_csv(c.MAIN / f"data/p140/catalog_cache/{f}.csv")
        k = k[k.Prot.notna()]
        out.append(pd.DataFrame(dict(name="KIC " + k.KIC.astype(str), period=k.Prot, kind="rotation", mag=k.get("Kpmag", np.nan), ra=k._RA, dec=k._DE, table=n)))
    return pd.concat(out, ignore_index=True)


def around(s, big, periods) -> tuple:
    """(Gaia row of the star, every catalogued variable within 10 arcmin) of one star."""
    g = c.gaia(s.ra, s.dec)
    near = g[g.sep < 6 / 3600].sort_values("G")
    me = (near if len(near) else g).iloc[0]
    oth = g[(g.source_id != me.source_id)]
    var = g[g.varflag.eq("VARIABLE")]
    gp = periods.merge(var[["source_id", "G", "ra", "dec"]], on="source_id")
    v = [pd.DataFrame(dict(name="Gaia DR3 " + gp.source_id.astype(str), period=gp.period, kind=gp.kind.str[5:], mag=gp.G, ra=gp.ra, dec=gp.dec, table="Gaia DR3"))]
    v += [c.vsx(s.ra, s.dec)] + [c.mirrored(t, s.ra, s.dec) for t in c.MIRRORED]
    b = big[(np.abs(big.dec - s.dec) < c.WIDE)]
    v.append(b[c.offset(s.ra, s.dec, b.ra, b.dec) < c.WIDE])
    v = pd.concat([x for x in v if len(x)], ignore_index=True)
    v["mag"] = number(v.mag)
    v["period"] = pd.to_numeric(v.period, errors="coerce")
    v["sep"] = 3600 * c.offset(s.ra, s.dec, v.ra, v.dec)
    v["east"], v["north"] = 3600 * (v.ra - s.ra) * np.cos(np.radians(s.dec)), 3600 * (v.dec - s.dec)
    # the same object in Gaia, for a magnitude on one scale
    gi = [int(np.argmin(c.offset(r.ra, r.dec, g.ra, g.dec))) if len(g) else -1 for r in v.itertuples()]
    dist = np.array([3600 * c.offset(r.ra, r.dec, g.ra.iloc[i], g.dec.iloc[i]) for r, i in zip(v.itertuples(), gi)], float)
    v["G"] = np.where(dist < 3, g.G.to_numpy()[gi], np.nan)
    v["itself"] = v.sep < 6
    star = dict(star_id=s.star_id, source_id=int(me.source_id), G=me.G, bp_rp=me.bp_rp, M_G=me.G + 5 * np.log10(me.parallax / 100) if me.parallax > 0 else np.nan, parallax=me.parallax, ruwe=me.ruwe, nss=me.nss, gaia_varflag=me.varflag, teff_gaia=me.teff,
                n_nb_1arcmin=int((oth.sep < 1 / 60).sum()), n_nb_3arcmin=len(oth), nb_light_1arcmin=float((10 ** (-0.4 * (oth[oth.sep < 1 / 60].G - me.G))).sum()), nb_light_3arcmin=float((10 ** (-0.4 * (oth.G - me.G))).sum()))
    return star, v[v.period.notna() & (v.period > 0)].assign(star_id=s.star_id)


def match(P: float, v: pd.DataFrame) -> pd.DataFrame:
    """Variables, not the star itself, with our period, half or twice it."""
    r = v.period.to_numpy()[:, None] / (np.array(FACTORS)[None, :] * P) - 1
    k = np.abs(r).argmin(1)
    off = r[np.arange(len(v)), k]
    reach = (v.sep <= 180) | (v.mag < BRIGHT)
    return v.assign(factor=np.array(FACTORS)[k], mismatch=off)[(np.abs(off) <= TOL) & reach & ~v.itself]


if __name__ == "__main__":
    s = pd.read_csv(RUN / "stars.csv").merge(pd.read_csv(RUN / "measures.csv"), on="star_id")
    big = big_tables()
    G = pd.concat(c.many(lambda x: c.gaia(x.ra, x.dec), [(x,) for x in s.itertuples()], 6))
    periods = c.gaia_periods(set(G[G.varflag.eq("VARIABLE")].source_id))  # one query per table for all stars
    r = [around(x, big, periods) for x in s.itertuples()]
    star, V = pd.DataFrame([a for a, _ in r]), {x.star_id: v for x, (_, v) in zip(s.itertuples(), r)}
    star.to_csv(RUN / "gaia.csv", index=False)
    pd.concat(V.values()).to_csv(RUN / "variables.csv", index=False)
    M = pd.concat([match(x.P_fit, V[x.star_id]) for x in s.itertuples()]).merge(s[["star_id", "sample", "set", "field", "right", "P_fit", "size_pdcsap"]], on="star_id")
    M = M.merge(star[["star_id", "G"]].rename(columns=dict(G="G_star")), on="star_id")
    M["light_share"] = 10 ** (-0.4 * (M.G.fillna(M.mag) - M.G_star))  # all its light, as a share of the star's
    M["possible"] = M.light_share > M.size_pdcsap
    M.to_csv(RUN / "matches.csv", index=False)
    # chance: our periods shuffled among the stars of the same field
    rng, ch = np.random.default_rng(164), {}
    for f, g in s.groupby("field"):
        ids, P = g.star_id.to_list(), g.P_fit.to_numpy()
        hit = np.array([[len(match(p, V[i])) > 0 for p in P] for i in ids])
        n = [hit[np.arange(len(P)), rng.permutation(len(P))].mean() for _ in range(1000)]
        off = hit[~np.eye(len(P), dtype=bool)]
        ch[f] = dict(stars=len(P), matched=int(np.diag(hit).sum()), by_chance_shuffled=float(np.mean(n) * len(P)), by_chance_other_stars_periods=float(off.mean() * len(P)))
    json.dump(ch, open(RUN / "chance.json", "w"), indent=1)
    print(json.dumps(ch))
    print(M.sort_values(["right", "star_id", "sep"])[["star_id", "set", "right", "P_fit", "name", "table", "kind", "mag", "G", "G_star", "sep", "factor", "mismatch", "possible"]].round(4).to_string())
