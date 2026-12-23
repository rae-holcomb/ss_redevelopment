"""Small catalogue lookups around the short-period stars (P164). Every answer is cached in <main>/data/p164/cache.

The request header is generic on purpose: no project or personal name leaves this machine.
"""
import hashlib
import io
import json
import re
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

MAIN = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment")
CACHE = MAIN / "data" / "p164" / "cache"
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"
VSX = "https://vsx.aavso.org/index.php"
MIRROR = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"  # the VizieR home site was down on 2026-12-22
WIDE = 10 / 60  # deg; only bright variables count beyond RADIUS
RADIUS = 3 / 60  # deg

GAIA_Q = ("SELECT source_id, ra, dec, phot_g_mean_mag AS G, bp_rp, phot_rp_mean_mag AS RP, parallax, ruwe, non_single_star AS nss, phot_variable_flag AS varflag, teff_gspphot AS teff, "
          "DISTANCE(POINT({ra:.6f},{dec:.6f}), POINT(ra,dec)) AS sep FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE({ra:.6f},{dec:.6f},{r:.4f})) AND phot_g_mean_mag < {g}")
GAIA_VARI = dict(vari_eclipsing_binary="1/frequency", vari_rrlyrae="COALESCE(pf, p1_o)", vari_cepheid="COALESCE(pf, p1_o)", vari_rotation_modulation="best_rotation_period",
                 vari_short_timescale="1/frequency", vari_ms_oscillator="1/frequency1", vari_compact_companion="period")


def fetch(url: str, data=None) -> bytes:
    """The answer to a GET or POST, cached."""
    f = CACHE / hashlib.sha1((url + repr(data)).encode()).hexdigest()[:20]
    if f.exists():
        return f.read_bytes()
    CACHE.mkdir(parents=True, exist_ok=True)
    body = urllib.parse.urlencode(data).encode() if data else None
    for k in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=body, headers={"User-Agent": "python-urllib"}), timeout=25) as r:
                raw = r.read()
            break
        except OSError:
            if k == 3:
                raise
            time.sleep(2 * (k + 1))
    tmp = f.with_suffix(".part")
    tmp.write_bytes(raw)
    tmp.replace(f)
    return raw


def tap(q: str) -> pd.DataFrame:
    return pd.read_csv(io.BytesIO(fetch(GAIA, dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q))))


def gaia(ra, dec, r=RADIUS, g=20.5) -> pd.DataFrame:
    return tap(GAIA_Q.format(ra=ra, dec=dec, r=r, g=g)).rename(columns=dict(g="G", rp="RP")).sort_values("sep").reset_index(drop=True)


def gaia_periods(ids) -> pd.DataFrame:
    """Published Gaia DR3 periods of these stars."""
    ids = sorted(int(i) for i in ids)
    if not ids:
        return pd.DataFrame(columns=["source_id", "period", "kind"])
    out = many(lambda t, k: tap(f"SELECT source_id, {k} AS period FROM gaiadr3.{t} WHERE source_id IN ({','.join(map(str, ids))})").assign(kind="Gaia " + t[5:]), list(GAIA_VARI.items()), 7)
    return pd.concat([x for x in out if len(x)] or [pd.DataFrame(columns=["source_id", "period", "kind"])]).dropna(subset=["period"])


def offset(ra0, dec0, ra, dec):
    return np.hypot((np.asarray(ra, float) - ra0) * np.cos(np.radians(dec0)), np.asarray(dec, float) - dec0)


COLS = ["name", "period", "kind", "mag", "ra", "dec", "table"]


def vsx(ra, dec, r=WIDE) -> pd.DataFrame:
    """The AAVSO variable star index, from its own interface (the VizieR copy has the same content)."""
    x = json.loads(fetch(VSX + "?" + urllib.parse.urlencode(dict(view="api.list", ra=f"{ra:.5f}", dec=f"{dec:.5f}", radius=f"{r:.4f}", format="json"))))
    x = (x.get("VSXObjects") or {}).get("VSXObject", []) if isinstance(x, dict) else []
    d = pd.DataFrame([dict(name=o["Name"], period=float((re.findall(r"^[\d.]+", o.get("Period") or "") or ["nan"])[0]), kind=o.get("VariabilityType", ""), mag=o.get("MaxMag", ""), ra=float(o["RA2000"]), dec=float(o["Declination2000"]), table="VSX") for o in ([x] if isinstance(x, dict) else x)], columns=COLS)
    return d


MIRRORED = {"ZTF": ("J/ApJS/249/18/table2", "ID,Per,Type,gmag"), "Kepler EB": ("J/AJ/151/68/catalog", "KIC,Per,Morph,Kpmag")}


def mirrored(table: str, ra, dec, r=WIDE) -> pd.DataFrame:
    src, cols = MIRRORED[table]
    q = urllib.parse.urlencode({"-source": src, "-c": f"{ra:.5f}{dec:+.5f}", "-c.rm": f"{60 * r:.2f}", "-out": cols, "-out.add": "_RAJ,_DEJ", "-out.max": "500"})
    txt = fetch(MIRROR + "?" + q).decode()
    if "VizieR Astronomical Server" not in txt or "#INFO\tERROR" in txt:
        raise RuntimeError(txt[:300])
    txt = txt[txt.index("#"):]  # one answer came with stray header lines in front
    rows = [x.split("\t") for x in txt.splitlines() if x and not x.startswith("#")]
    if len(rows) < 4:
        return pd.DataFrame(columns=COLS)
    d = pd.DataFrame(rows[3:], columns=[c.strip() for c in rows[0]])
    n, p, k, m = cols.split(",")
    num = lambda c: pd.to_numeric(d[c].str.strip(), errors="coerce")  # noqa: E731
    return pd.DataFrame(dict(name=d[n].str.strip(), period=num(p), kind=d[k].str.strip(), mag=d[m].str.strip(), ra=num("_RAJ2000" if "_RAJ2000" in d else "_RAJ"), dec=num("_DEJ2000" if "_DEJ2000" in d else "_DEJ"), table=table))


def many(f, jobs, n=4) -> list:
    with ThreadPoolExecutor(n) as ex:
        return list(ex.map(lambda a: f(*a), jobs))


if __name__ == "__main__":  # fill the cache for every short-period star; a second run is free
    import sys
    s = pd.read_csv(MAIN / "runs/p164/stars.csv")
    pos = list(zip(s.ra, s.dec))
    jobs = [(f, a) for a in pos for f in (gaia, vsx, lambda r, d: mirrored("ZTF", r, d), lambda r, d: mirrored("Kepler EB", r, d))]
    bad = 0

    def one(f, a):
        try:
            return len(f(*a))
        except Exception as e:  # noqa: BLE001
            return repr(e)[:150]
    t0, r = time.time(), many(one, jobs, 10)
    for k, name in enumerate(("gaia", "vsx", "ztf", "keb")):
        x = r[k::4]
        print(name, "rows", sum(i for i in x if isinstance(i, int)), "failed", sum(isinstance(i, str) for i in x), [i for i in x if isinstance(i, str)][:2])
    print(f"{time.time() - t0:.0f} s")
