"""Catalogue hints for the cause of each second signal (PROTOCOL.md). Hints are not proof.

Usage: python tools/two_signals/causes.py <folder with known_rotators.csv>   -> hints.csv there
Small position queries to the Gaia archive (cached in <main>/data/p174/gaia); TARS comes from data/p107.
"""
import hashlib
import io
import sys
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import search as s
import numpy as np
import pandas as pd
from astropy.io import fits

TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
CACHE = s.MAIN / "data" / "p174" / "gaia"
RADIUS = 3 / 60  # deg
Q = ("SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, ruwe, non_single_star, phot_variable_flag, teff_gspphot, "
     "DISTANCE(POINT({ra:.6f},{dec:.6f}), POINT(ra,dec)) AS sep FROM gaiadr3.gaia_source "
     "WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE({ra:.6f},{dec:.6f},{r})) AND phot_g_mean_mag < 18")


def gaia(tic, ra, dec) -> pd.DataFrame:
    f = CACHE / f"{tic}.csv"
    if not f.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        body = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=Q.format(ra=ra, dec=dec, r=RADIUS))).encode()
        with urllib.request.urlopen(urllib.request.Request(TAP, data=body), timeout=50) as r:
            d = pd.read_csv(io.BytesIO(r.read()))
        tmp = f.with_suffix(".part")
        d.to_csv(tmp, index=False)
        tmp.replace(f)
    return pd.read_csv(f)


VARI = dict(vari_eclipsing_binary="1/frequency", vari_rrlyrae="COALESCE(pf, p1_o)", vari_cepheid="COALESCE(pf, p1_o)", vari_rotation_modulation="best_rotation_period",
            vari_short_timescale="1/frequency", vari_ms_oscillator="1/frequency1", vari_compact_companion="period")


def gaia_periods(ids) -> pd.DataFrame:
    """Published Gaia DR3 periods of variable stars (added after the rules were written; not in PROTOCOL.md's first version)."""
    key = hashlib.sha1(",".join(map(str, sorted(ids))).encode()).hexdigest()[:12]
    f = CACHE / f"vari_{key}.csv"
    if not f.exists():
        def one(kv):
            q = f"SELECT source_id, {kv[1]} AS period FROM gaiadr3.{kv[0]} WHERE source_id IN ({','.join(map(str, ids))})"
            body = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q)).encode()
            with urllib.request.urlopen(urllib.request.Request(TAP, data=body), timeout=80) as r:
                return pd.read_csv(io.BytesIO(r.read())).assign(table=kv[0][5:])
        with ThreadPoolExecutor(4) as ex:
            pd.concat(list(ex.map(one, VARI.items()))).dropna().to_csv(f, index=False)
    return pd.read_csv(f)


def matches(p2, neighbours) -> list:
    """Neighbours whose TARS period is P2, half or twice it, within 3%."""
    return [i for i, p in zip(neighbours.index, neighbours.adopted_period) if any(abs(p / (m * p2) - 1) <= 0.03 for m in (0.5, 1, 2))]


def main(folder: Path):
    d = pd.read_csv(folder / "known_rotators.csv")
    d = d[d.pdcsap_separate.eq(True) | d.sap_separate.eq(True)].reset_index(drop=True)
    d["p2"] = np.where(d.pdcsap_separate.eq(True), d.pdcsap_p2_separate, d.sap_p2_separate)
    k = pd.read_csv(s.HERE.parent / "spoc_training" / "kepler_stars.csv").set_index("tic")
    t = pd.read_csv(s.MAIN / "data/p107/tars_table_2.csv.zip", usecols=["TICID", "ra", "dec", "Tmag", "adopted_period", "teff", "median_amplitude"])
    pos = {}
    for r in d.itertuples():
        # the 195 Kepler stars carry no position in their list: take it from the light-curve file
        pos[r.tic] = (r.ra, r.dec)
        if not np.isfinite(r.ra):
            h = fits.getheader(sorted((s.MAIN / f"data/p140/spoc/TIC{r.tic}").glob("*.fits"))[0])
            pos[r.tic] = (h["RA_OBJ"], h["DEC_OBJ"])
    with ThreadPoolExecutor(4) as ex:  # the archive takes several seconds per query
        list(ex.map(lambda x: gaia(x[0], *x[1]), pos.items()))
    nb, rows = [], []
    for r in d.itertuples():
        ra, dec = pos[r.tic]
        dx = np.hypot((t.ra - ra) * np.cos(np.radians(dec)), t.dec - dec)
        near_t = (dx <= RADIUS) & (t.TICID != r.tic)
        nb.append(t[near_t].assign(sep=60 * dx[near_t].to_numpy()))  # not a Series: on an empty table pandas would add every row of it
        g = gaia(r.tic, ra, dec).sort_values("sep")
        near = g[g.sep < 5 / 3600].sort_values("phot_g_mean_mag")
        me = near.iloc[0] if len(near) else g.iloc[0]
        oth = g[g.source_id != me.source_id]
        teff = k.Teff.get(r.tic, np.nan) if r.set == "kepler195" else me.teff_gspphot
        rows.append(dict(tic=r.tic, ra=ra, dec=dec, G=me.phot_g_mean_mag, bp_rp=me.bp_rp, M_G=me.phot_g_mean_mag + 5 * np.log10(me.parallax / 100) if me.parallax > 0 else np.nan,
                         ruwe=me.ruwe, nss=me.non_single_star, teff=teff, n_nb_1arcmin=int((oth.sep < 1 / 60).sum()),
                         light_nb_1arcmin=float((10 ** (-0.4 * (oth[oth.sep < 1 / 60].phot_g_mean_mag - me.phot_g_mean_mag))).sum()),
                         gaia_variable_nb=int(((oth.phot_variable_flag == "VARIABLE")).sum())))
    h = d[["tic", "source", "set", "Tmag", "contratio", "p1", "p2", "pdcsap_separate", "sap_separate", "pdcsap_S_separate", "sap_S_separate", "pdcsap_amp2_separate", "pdcsap_amp1", "pdcsap_p1_visible"]].merge(pd.DataFrame(rows), on="tic")
    m = [matches(p, n) for p, n in zip(h.p2, nb)]
    h["n_tars_nb"], h["neighbour_hint"] = [len(n) for n in nb], [len(x) > 0 for x in m]
    h["match"] = ["; ".join(f"TIC {int(n.TICID[i])} at {n.sep[i]:.2f}' P={n.adopted_period[i]:.3f} T={n.Tmag[i]:.1f}" for i in x) for x, n in zip(m, nb)]
    var = {r.tic: (lambda g: g[(g.phot_variable_flag == "VARIABLE")])(gaia(r.tic, *pos[r.tic])) for r in h.itertuples()}
    gp = gaia_periods(sorted({int(i) for g in var.values() for i in g.source_id}))
    gnb = [var[i].merge(gp, on="source_id").rename(columns=dict(period="adopted_period")).assign(sep=lambda x: 60 * x.sep) for i in h.tic]
    m = [matches(p, n) for p, n in zip(h.p2, gnb)]
    h["gaia_hint"] = [len(x) > 0 for x in m]
    h["gaia_match"] = ["; ".join(f"{n.table[i]} G={n.phot_g_mean_mag[i]:.1f} at {n.sep[i]:.2f}' P={n.adopted_period[i]:.4f}" for i in x) for x, n in zip(m, gnb)]
    h["companion_hint"] = (h.ruwe > 1.4) | (h.nss > 0)
    h["pulsation_hint"] = (h.teff >= 6500) & (h.p2 < 3)
    rng = np.random.default_rng(s.SEED)
    chance = np.mean([[len(matches(p, n)) > 0 for p, n in zip(rng.permutation(h.p2), nb)] for _ in range(200)])
    chance_g = np.mean([[len(matches(p, n)) > 0 for p, n in zip(rng.permutation(h.p2), gnb)] for _ in range(200)])
    print(f"Gaia variables with the same period: {h.gaia_hint.sum()} (chance would give {chance_g * len(h):.1f}); stars with any Gaia period nearby {sum(len(n) > 0 for n in gnb)}")
    h.to_csv(folder / "hints.csv", index=False, float_format="%.6g")
    print(f"{len(h)} stars; neighbour hint {h.neighbour_hint.sum()} (chance would give {chance * len(h):.1f}), companion {h.companion_hint.sum()}, pulsation {h.pulsation_hint.sum()}, none {(~(h.neighbour_hint | h.companion_hint | h.pulsation_hint)).sum()}")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
