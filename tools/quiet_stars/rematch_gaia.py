#!/usr/bin/env python3
"""Redo the Gaia source matching and neighbour columns of the P102/P110 catalogue tables, and add expected contamination.

Why: until 2026-12-21 ``build_parent.target_gaia`` trusted the TIC's Gaia DR2 id, which in DR3 can belong to another star, and
otherwise looked only 2" around the J2000 position. Some stars got a wrong source, or none and were counted as their own
neighbour. This reruns the fixed matching on every star of the three catalogue tables, from the cached cones only (a cache
miss is an error; no network, no drive).

Expected contamination (``neighbour_light``): neighbour light / total light in a 3 x 3 px box centred on the star, for a round
Gaussian PSF of sigma 0.8 px (FWHM 1.9 px; 21"/px), from Gaia neighbours within 42" (G < 19). A rough aperture number, not a
pipeline's; brighter light from beyond 42" is not included.

Output (gitignored): ``<main checkout>/data/p102/gaia_rematch.csv.gz``, one row per TIC.
Usage: python tools/quiet_stars/rematch_gaia.py [--n-workers 3]
"""
from __future__ import annotations

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1] / "claude_files"), str(HERE)]
import determinism  # noqa: E402

determinism.pin_blas_threads()
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.special import erf  # noqa: E402

import build_parent as bp  # noqa: E402
import catalogs as cat  # noqa: E402

OUT = bp.OUT / "gaia_rematch.csv.gz"
TABLES = ("revet_8_15.csv.gz", "parent_catalog.csv.gz", "faint_15_16.csv.gz")  # re-vetted rows win
IN_COLS = ["tic", "ra", "dec", "Tmag", "Gmag", "gaia_dr2", "cone"]
PX, SIGMA_PX, NB_RADIUS = 21.0, 0.8, 42.0


def box_weight(dx, dy) -> np.ndarray:
    """Share of a source's light at offset (dx, dy) arcsec that lands in the 3 x 3 px box, relative to a centred source."""
    h, s = 1.5 * PX, SIGMA_PX * PX * np.sqrt(2)
    one = lambda x: 0.5 * (erf((h - x) / s) - erf((-h - x) / s))  # noqa: E731
    return one(np.asarray(dx, float)) * one(np.asarray(dy, float)) / one(0.0) ** 2


def neighbour_light(ra, dec, tmag, j, g_ra, g_dec, g_tess, radius=NB_RADIUS) -> dict:
    """Expected neighbour share of the aperture light and the brightest neighbour's dT, for a star whose own source is j."""
    if j >= 0:
        ra, dec = g_ra[j], g_dec[j]
    near = np.flatnonzero(np.abs(g_dec - dec) < radius / 3600)
    near = near[(cat.angsep_deg(ra, dec, g_ra[near], g_dec[near]) * 3600 < radius) & (near != j)]
    if not near.size:
        return dict(neighbour_light=0.0, brightest_nb_dT=np.nan, n_nb_42as=0)
    dt = g_tess[near] - (g_tess[j] if j >= 0 else tmag)
    w = box_weight((g_ra[near] - ra) * np.cos(np.radians(dec)) * 3600, (g_dec[near] - dec) * 3600)
    r = float(np.sum(10 ** (-0.4 * dt) * w))
    return dict(neighbour_light=r / (1 + r), brightest_nb_dT=float(dt.min()), n_nb_42as=int(near.size))


def _no_network(*_a, **_k):
    raise RuntimeError("not in the catalogue cache")


def one_cone(job) -> pd.DataFrame:
    cone, t = job
    cat._get = _no_network
    g = cat.gaia_cone(cone.ra, cone.dec, cone.radius + NB_RADIUS / 3600)
    v = cat.vsx_cone(cone.ra, cone.dec, cone.radius + NB_RADIUS / 3600)
    f = bp.cone_flags(t, g, v, NB_RADIUS)
    if g.empty:
        return pd.concat([t[["tic", "cone"]], f], axis=1)
    gt = bp.gaia_tmag(g.phot_g_mean_mag.values, g.bp_rp.values)
    j = bp.target_gaia(t, g)
    c = [neighbour_light(r.ra, r.dec, r.Tmag, jj, g.ra.values, g.dec.values, gt) for r, jj in zip(t.itertuples(), j.values)]
    return pd.concat([t[["tic", "cone"]], f, pd.DataFrame(c, index=t.index)], axis=1)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n-workers", type=int, default=3)
    a = ap.parse_args(argv)
    t = pd.concat([pd.read_csv(bp.OUT / f, usecols=IN_COLS, dtype={"gaia_dr2": "string"}, low_memory=False) for f in TABLES],
                  ignore_index=True).drop_duplicates("tic", keep="first")
    rounded = t.gaia_dr2.str.contains("[.e]", regex=True, na=False)  # ids once saved as floats: match those by position
    t["gaia_dr2"] = pd.to_numeric(t.gaia_dr2.where(~rounded)).astype("Int64")
    cones = pd.read_csv(bp.OUT / "cones.csv").set_index("cone", drop=False)
    jobs = [(cones.loc[k], g) for k, g in t.groupby("cone")]
    with ProcessPoolExecutor(a.n_workers, initializer=determinism.init_worker) as ex:
        out = pd.concat(ex.map(one_cone, jobs, chunksize=4), ignore_index=True)
    tmp = OUT.with_name("tmp_" + OUT.name)
    out.to_csv(tmp, index=False)
    tmp.replace(OUT)
    print(f"{len(out)} stars, {len(jobs)} cones; {int(rounded.sum())} rounded DR2 ids; no Gaia match "
          f"{int(out.gaia_dr3.isna().sum())}; Tmag mismatch {int(out.tmag_mismatch.sum())}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
