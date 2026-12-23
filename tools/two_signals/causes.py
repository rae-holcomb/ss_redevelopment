"""Catalogue hints for the cause of each second signal (PROTOCOL.md). Hints are not proof.

Usage: python tools/two_signals/causes.py <folder with known_rotators.csv>   -> hints.csv there
Small position queries to the Gaia archive (cached in <main>/data/p174/gaia); TARS comes from data/p107.
"""
import io
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import search as s
import numpy as np
import pandas as pd

TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
CACHE = s.pl.MAIN / "data" / "p174" / "gaia"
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
        d.to_csv(f, index=False)
        time.sleep(0.3)
    return pd.read_csv(f)


def matches(p2, neighbours) -> list:
    """Neighbours whose TARS period is P2, half or twice it, within 3%."""
    return [i for i, p in zip(neighbours.index, neighbours.adopted_period) if any(abs(p / (m * p2) - 1) <= 0.03 for m in (0.5, 1, 2))]


def main(folder: Path):
    d = pd.read_csv(folder / "known_rotators.csv")
    d = d[d.pdcsap_separate.eq(True) | d.sap_separate.eq(True)].reset_index(drop=True)
    d["p2"] = np.where(d.pdcsap_separate.eq(True), d.pdcsap_p2_separate, d.sap_p2_separate)
    k = pd.read_csv(s.HERE.parent / "spoc_training" / "kepler_stars.csv").set_index("tic")
    t = pd.read_csv(s.pl.MAIN / "data/p107/tars_table_2.csv.zip", usecols=["TICID", "ra", "dec", "Tmag", "adopted_period", "teff", "median_amplitude"])
    nb, rows = [], []
    for r in d.itertuples():
        # the 195 Kepler stars carry no position in their list: take it from the light-curve file
        ra, dec = r.ra, r.dec
        if not np.isfinite(ra):
            from astropy.io import fits
            h = fits.getheader(sorted((s.pl.MAIN / f"data/p140/spoc/TIC{r.tic}").glob("*.fits"))[0])
            ra, dec = h["RA_OBJ"], h["DEC_OBJ"]
        dx = np.hypot((t.ra - ra) * np.cos(np.radians(dec)), t.dec - dec)
        nb.append(t[(dx <= RADIUS) & (t.TICID != r.tic)].assign(sep=60 * dx))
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
    h["companion_hint"] = (h.ruwe > 1.4) | (h.nss > 0)
    h["pulsation_hint"] = (h.teff >= 6500) & (h.p2 < 3)
    rng = np.random.default_rng(s.SEED)
    chance = np.mean([[len(matches(p, n)) > 0 for p, n in zip(rng.permutation(h.p2), nb)] for _ in range(200)])
    h.to_csv(folder / "hints.csv", index=False, float_format="%.6g")
    print(f"{len(h)} stars; neighbour hint {h.neighbour_hint.sum()} (chance would give {chance * len(h):.1f}), companion {h.companion_hint.sum()}, pulsation {h.pulsation_hint.sum()}, none {(~(h.neighbour_hint | h.companion_hint | h.pulsation_hint)).sum()}")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
