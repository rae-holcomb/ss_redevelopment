"""P142: the bulk catalogue tables used to check periods, and fast position matching. Tables are cached under <main>/data/p142 (about 60 MB in all).

VSX and ASAS-SN rows brighter than 15 mag with a period, and every Gaia DR3 eclipsing-binary solution brighter than 15 mag, come from the CfA VizieR mirror.
Usage (fills the cache, one table per process): python tools/periodic_training/bulk.py vsx | asassn | gaia
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
DATA = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p142")
os.environ["P27_CACHE"], os.environ["P102_CACHE"] = str(DATA / "vizier_cache"), str(DATA / "cone_cache")
sys.path[:0] = [str(REPO / "tools" / d) for d in ("eb_second_look", "validation_set", "quiet_stars", "")]
import vo  # noqa: E402

TABLES = {"vsx": ("B/vsx/vsx", "OID,Name,RAJ2000,DEJ2000,Type,max,min,Period", "&max=<15&Period=>0", 100_000),
          "asassn": ("II/366/catv2021", "ASASSN-V,OName,RAJ2000,DEJ2000,Vmag,Amp,Per,Type,Prob", "&Vmag=<15&Per=>0", 80_000),
          "gaia": ("I/358/veb", "Source,Freq,magModRef,DepthE1,DepthE2,PhaseE1,PhaseE2,RA_ICRS,DE_ICRS", "&magModRef=<15", 50_000)}


def load(name: str) -> pd.DataFrame:
    src, cols, extra, least = TABLES[name]
    d = vo.vizier_table(src, cols, extra=extra)
    if len(d) < least:
        raise RuntimeError(f"{name}: only {len(d)} rows, the table is incomplete")
    return d.rename(columns={"RAJ2000": "ra", "DEJ2000": "dec", "RA_ICRS": "ra", "DE_ICRS": "dec"})


def xyz(ra, dec) -> np.ndarray:
    a, d = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float))
    return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]


def within(ra, dec, cat: pd.DataFrame, arcsec: float) -> list:
    """For each position, the rows of ``cat`` inside ``arcsec``, nearest first, as (row numbers, separations in arcsec)."""
    from scipy.spatial import cKDTree
    tree, p = cKDTree(xyz(cat.ra, cat.dec)), xyz(ra, dec)
    out = []
    for q, ix in zip(p, tree.query_ball_point(p, 2 * np.sin(np.radians(arcsec / 3600) / 2))):
        sep = 2 * np.degrees(np.arcsin(np.linalg.norm(tree.data[ix] - q, axis=1) / 2)) * 3600 if ix else np.array([])
        o = np.argsort(sep)
        out.append((np.asarray(ix, int)[o], sep[o]))
    return out


if __name__ == "__main__":
    t = load(sys.argv[1])
    print(sys.argv[1], len(t), t.head(3).to_string(), sep="\n")
