"""P102 catalogue clients (network; stdlib + pandas; every query cached as CSV).

Mirrors used, and why: the CDS VizieR TAP service hung on 2026-12-16, the MAST TIC cone search took ~45 s per 0.2 deg cone,
the CfA VizieR ASU mirror answers the same TIC v8.2 cone in ~2 s. So:

* TIC v8.2 cones and VSX cones: CfA VizieR ASU-TSV (``IV/39/tic82``, ``B/vsx/vsx``);
* Gaia DR3 cones: CfA VizieR ASU (``I/355/gaiadr3``); Gaia DR3 variability tables: ESA Gaia archive TAP;
* TOIs and confirmed-planet hosts: NASA Exoplanet Archive TAP;
* Prsa et al. (2022) TESS EBs: whole VizieR table via ``tools/validation_set/vo.vizier_table``.

Cache: ``$P102_CACHE``, else ``<main checkout>/data/p102_cache`` (never inside a worktree; CLAUDE.md).
"""
from __future__ import annotations

import hashlib
import io
import os
import subprocess
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd


def main_checkout() -> Path:
    """The main checkout of this repository (the parent of git's common dir), so worktrees share one cache."""
    here = Path(__file__).resolve().parent
    try:
        common = subprocess.run(["git", "rev-parse", "--git-common-dir"], cwd=here, capture_output=True, text=True,
                                check=True).stdout.strip()
        return (here / common).resolve().parent
    except Exception:  # noqa: BLE001
        return here.parents[1]


CACHE = Path(os.environ.get("P102_CACHE", main_checkout() / "data" / "p102_cache"))
os.environ.setdefault("P27_CACHE", str(CACHE / "vo"))  # tools/validation_set/vo.py cache

CFA_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
EXOARCH_TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
UA = {"User-Agent": "ss-redevelopment-p102/0.1"}

TIC_COLS = ("TIC,RAJ2000,DEJ2000,GAIA,S/G,Disp,GLAT,ELON,ELAT,Gmag,BPmag,RPmag,Tmag,Teff,logg,Rad,LClass,"
            "Rcont,Ncont,WDFl,Plx,Dist")


def _cached(key: str, fetch, ext: str = "csv") -> pd.DataFrame:
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / (hashlib.sha1(key.encode()).hexdigest()[:16] + "." + ext)
    if path.exists():
        if path.stat().st_size <= 2:  # an empty result (no rows, no header) was cached
            return pd.DataFrame()
        return pd.read_csv(path, low_memory=False)
    df = fetch()
    tmp = path.with_suffix(".tmp")
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return df


def _get(url: str, data: dict | None = None, timeout: int = 300) -> bytes:
    body = urllib.parse.urlencode(data).encode() if data is not None else None
    last = None
    for attempt in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=body, headers=UA), timeout=timeout) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001 - flaky services; retry with backoff
            last = e
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"{url[:80]}: {last}")


def parse_asu_tsv(txt: str) -> pd.DataFrame:
    """ASU-TSV text (header, units, dashes, rows) -> DataFrame of strings, stripped; numeric columns converted."""
    lines = [ln for ln in txt.splitlines() if ln and not ln.startswith("#")]
    if len(lines) < 3:
        return pd.DataFrame()
    header = lines[0].split("\t")
    rows = [ln.split("\t") for ln in lines[3:]]
    df = pd.DataFrame(rows, columns=header).apply(lambda s: s.str.strip())
    for c in df.columns:
        if c.upper() in ("TIC", "GAIA", "OID", "SOURCE"):
            df[c] = pd.array([int(x) if x else pd.NA for x in df[c]], dtype="Int64")
            continue
        conv = pd.to_numeric(df[c], errors="coerce")
        if conv.notna().sum() >= 0.9 * max(1, (df[c] != "").sum()):
            df[c] = conv
    return df


def asu_cone(source: str, ra: float, dec: float, radius_deg: float, columns: str, extra: str = "") -> pd.DataFrame:
    """Cone query of a VizieR table on the CfA ASU mirror (cached)."""
    q = (f"{CFA_ASU}?-source={urllib.parse.quote(source)}&-c={ra:.5f}%20{dec:+.5f}&-c.rd={radius_deg}"
         f"&-out={urllib.parse.quote(columns)}&-out.max=unlimited{extra}")

    def fetch():
        txt = _get(q).decode("utf-8", "replace")
        if txt.lstrip().startswith("<"):
            raise RuntimeError("ASU returned HTML")
        return parse_asu_tsv(txt)
    return _cached("asu:" + q, fetch)


def tic_cone(ra: float, dec: float, radius_deg: float, tmin: float = 8.0, tmax: float = 15.0) -> pd.DataFrame:
    """TIC v8.2 rows with ``tmin <= Tmag <= tmax`` in a cone, renamed to MAST-like names."""
    d = asu_cone("IV/39/tic82", ra, dec, radius_deg, TIC_COLS, extra=f"&Tmag={tmin}..{tmax}")
    return d.rename(columns={"TIC": "tic", "RAJ2000": "ra", "DEJ2000": "dec", "GAIA": "gaia_dr2", "S/G": "objType",
                             "Disp": "disposition", "GLAT": "gal_lat", "ELON": "ecl_lon", "ELAT": "ecl_lat",
                             "LClass": "lumclass", "Rcont": "contratio", "Ncont": "numcont", "WDFl": "wdflag"})


def vsx_cone(ra: float, dec: float, radius_deg: float) -> pd.DataFrame:
    """VSX entries in a cone (OID, position, type, period)."""
    d = asu_cone("B/vsx/vsx", ra, dec, radius_deg, "OID,Name,RAJ2000,DEJ2000,Type,max,min,Period")
    return d.rename(columns={"RAJ2000": "ra", "DEJ2000": "dec"})


def gaia_adql(query: str) -> pd.DataFrame:
    """Synchronous ADQL on the ESA Gaia archive (cached)."""
    def fetch():
        raw = _get(GAIA_TAP, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query})
        return pd.read_csv(io.BytesIO(raw), dtype={"source_id": "Int64"})
    return _cached("gaia:" + query, fetch)


def gaia_cone(ra: float, dec: float, radius_deg: float, gmax: float = 19.0) -> pd.DataFrame:
    """Gaia DR3 sources (G < gmax) in a cone: id, position, G, BP-RP, RUWE, phot_variable_flag.

    From the CfA VizieR mirror of I/355/gaiadr3 (~5 s for a dense plane cone; the ESA archive took 11-21 s per cone).
    """
    d = asu_cone("I/355/gaiadr3", ra, dec, radius_deg, "Source,RA_ICRS,DE_ICRS,Gmag,BP-RP,RUWE,VarFlag",
                 extra=f"&Gmag=%3C{gmax}")
    if d.empty:
        return pd.DataFrame(columns=["source_id", "ra", "dec", "phot_g_mean_mag", "bp_rp", "ruwe",
                                     "phot_variable_flag"])
    d = d.rename(columns={"Source": "source_id", "RA_ICRS": "ra", "DE_ICRS": "dec", "Gmag": "phot_g_mean_mag",
                          "BP-RP": "bp_rp", "RUWE": "ruwe", "VarFlag": "phot_variable_flag"})
    d["source_id"] = pd.array([int(x) for x in d.source_id], dtype="Int64")
    return d


def gaia_vari_by_id(table: str, cols: str, ids, chunk: int = 400) -> pd.DataFrame:
    """Rows of a Gaia DR3 variability table (e.g. ``vari_classifier_result``) for a list of source ids."""
    ids = sorted({int(i) for i in ids})
    out = [gaia_adql(f"SELECT {cols} FROM gaiadr3.{table} WHERE source_id IN "
                     f"({','.join(str(i) for i in ids[k:k + chunk])})") for k in range(0, len(ids), chunk)]
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=cols.split(", "))


def exoarchive(query: str) -> pd.DataFrame:
    """NASA Exoplanet Archive TAP query (cached)."""
    def fetch():
        return pd.read_csv(io.BytesIO(_get(f"{EXOARCH_TAP}?query={urllib.parse.quote(query)}&format=csv")))
    return _cached("exo:" + query, fetch)


def toi_and_host_tics() -> set:
    """TIC IDs of every TOI (any disposition, false positives included: removed to be safe) and confirmed hosts."""
    toi = exoarchive("select tid from toi")
    ps = exoarchive("select distinct tic_id from pscomppars where tic_id is not null")
    hosts = pd.to_numeric(ps["tic_id"].astype(str).str.replace("TIC", "").str.strip(), errors="coerce")
    return set(toi["tid"].dropna().astype(np.int64)) | set(hosts.dropna().astype(np.int64))


def prsa_eb_tics() -> set:
    """TIC IDs in the Prsa et al. (2022) TESS EB catalogue (VizieR J/ApJS/258/16)."""
    q = f"{CFA_ASU}?-source=J/ApJS/258/16/tess-ebs&-out=TIC,Per,Morph&-out.max=unlimited"
    d = _cached("asu:" + q, lambda: parse_asu_tsv(_get(q).decode("utf-8", "replace")))
    return set(pd.to_numeric(d["TIC"], errors="coerce").dropna().astype(np.int64))


def angsep_deg(ra1, dec1, ra2, dec2):
    """Great-circle separation (deg), vectorised."""
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    a = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(a, 0, 1))))
