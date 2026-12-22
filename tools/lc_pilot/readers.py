"""P112 light-curve pilot: one reader for every pipeline's files -> the sector list ``measure.py`` works on.

``read_star(paths, pipeline, keep_levels)`` returns ``[dict(sector, time [BTJD], flux [relative - 1], camera, ccd), ...]``.

Which pipelines carry the star's level from sector to sector (checked on real files, P112)
--------------------------------------------------------------------------------------
============= ======================= =============================================================================
name          flux                    levels between sectors
============= ======================= =============================================================================
spoc_sap      SAP_FLUX                yes, after the aperture correction (``tess_lc``)
spoc_pdcsap   PDCSAP_FLUX             yes (SPOC's own correction); long trends inside a sector are removed
qlp           SAP_FLUX                no: stored divided by the sector median
tars          FLUX                    no: stored divided by the sector median
tglc_aper     aperture_flux           only from files that keep ``aperture_flux_raw`` (tglc >= 0.8). The published column is shifted so
                                      that every sector's median equals the catalogue Tmag; the shift is undone here
tglc_psf      psf_flux                as above (``psf_flux_raw``). Published files keep only the offset ``LOC_BG``; adding it back does not give stellar
                                      levels (P112: -800 to +30 e-/s on a 1,542 e-/s cluster rotator), so they are refused
cdips_raw     IRM1 (magnitudes)       no: measured on image differences against one reference per sector, scaled to the catalogue magnitude
cdips_pca     PCA1                    no, as above
unpopular     our .npz (time, flux)   yes: CPM-corrected pixels times their own medians, summed (``rescale``), in e-/s
============= ======================= =============================================================================

``keep_levels=True`` raises ``LevelsNotAvailable`` for the pipelines marked "no".
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Sequence

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "claude_files"))
import tess_lc  # noqa: E402

from measure import normalise  # noqa: E402

PIPELINES = ("spoc_sap", "spoc_pdcsap", "qlp", "tars", "tglc_aper", "tglc_psf", "cdips_raw", "cdips_pca", "unpopular")
NO_LEVELS = ("qlp", "tars", "cdips_raw", "cdips_pca")


class LevelsNotAvailable(ValueError):
    """The file does not carry the star's brightness relative to other sectors."""


def _tglc(path, column: str, keep_levels: bool) -> dict:
    from astropy.io import fits
    with fits.open(path) as h:
        p, d, hd = h[0].header, h[1].data, h[1].header
        names = set(d.columns.names)
        ok = (np.asarray(d["TESS_flags"]) == 0) & (np.asarray(d["TGLC_flags"]) == 0)
        f = np.asarray(d[column], float)
        if keep_levels:
            if f"{column}_raw" in names:
                f = np.asarray(d[f"{column}_raw"], float)
                if column == "aperture_flux":
                    f = f / float(hd["PORTION"])
            else:
                raise LevelsNotAvailable(f"{Path(path).name}: {column} is shifted to the catalogue magnitude and the raw flux is not in the file")
        t = np.asarray(d["time"], float)
        meta = dict(sector=int(p["SECTOR"]), camera=p.get("CAMERA"), ccd=p.get("CCD"))
    ok &= np.isfinite(t) & np.isfinite(f)
    return dict(meta, time=t[ok], flux=f[ok])


def _cdips(path, column: str) -> dict:
    from astropy.io import fits
    with fits.open(path) as h:
        p, d = h[0].header, h[1].data
        t, m = np.asarray(d["TMID_BJD"], float), np.asarray(d[column], float)
        good = np.array([str(q).strip() in ("G", "0") for q in d["IRQ1"]])
        meta = dict(sector=int(p["SECTOR"]), camera=p.get("CAMERA"), ccd=p.get("CCD"))
    ok = good & np.isfinite(t) & np.isfinite(m)
    return dict(meta, time=t[ok] - 2457000.0, flux=10 ** (-0.4 * (m[ok] - 20.0)))


def read_sector(path, pipeline: str, keep_levels: bool = False) -> dict:
    """One file, flux > 0 in the file's own units (only comparable between sectors when levels are available)."""
    if pipeline not in PIPELINES:
        raise ValueError(f"pipeline must be one of {PIPELINES}, got {pipeline!r}")
    if keep_levels and pipeline in NO_LEVELS:
        raise LevelsNotAvailable(f"{pipeline} files do not carry the level between sectors")
    if pipeline == "unpopular":
        z = np.load(path)
        ok = np.isfinite(z["time"]) & np.isfinite(z["flux"])
        return dict(sector=int(z["sector"]), camera=int(z["camera"]), ccd=int(z["ccd"]), time=z["time"][ok], flux=z["flux"][ok])
    if pipeline.startswith("tglc"):
        return _tglc(path, {"tglc_aper": "aperture_flux", "tglc_psf": "psf_flux"}[pipeline], keep_levels)
    if pipeline.startswith("cdips"):
        return _cdips(path, {"cdips_raw": "IRM1", "cdips_pca": "PCA1"}[pipeline])
    col = "PDCSAP_FLUX" if pipeline == "spoc_pdcsap" else "SAP_FLUX"
    s = tess_lc.load_tess_sector(path, flux_column=col, keep_levels=pipeline.startswith("spoc"))
    f = s["flux"] if pipeline.startswith("spoc") else s["flux"] + 1.0
    return dict(sector=s["sector"], camera=s.get("camera"), ccd=s.get("ccd"), time=s["time"], flux=f)


def read_star(paths: Sequence, pipeline: str, keep_levels: bool = False) -> list:
    """All sectors of one star, relative flux - 1: one constant for the star (``keep_levels``) or one per sector."""
    secs = [read_sector(p, pipeline, keep_levels) for p in sorted(map(str, paths))]
    secs = sorted((s for s in secs if s["time"].size), key=lambda s: s["time"][0])
    if len({s["sector"] for s in secs}) != len(secs):
        raise ValueError("the same sector appears twice")
    return normalise(secs, keep_levels) if secs else []
