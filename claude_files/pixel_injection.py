"""Put known signals into TESS cutouts *before* light curves are extracted, and measure what survives (P126).

A correction can erase or distort slow rotation. To find out, add a known signal to a star's pixels, extract the light curve with and without it,
and compare. This module does the pixels, the bookkeeping and the comparison. It knows nothing about any extraction pipeline: those sit behind
``Extractor`` (one adapter each, in ``tools/injection/``; usage example in ``tools/injection/README.md``).

    cut = read_cutout(path)                                             # or Cutout(time, flux) from your own arrays
    row, col = cut.pixel_of(ra, dec)
    star = Star(Sinusoid(period=30, amplitude=0.02), row, col, tmag=12.4)
    injected = with_injection(cut, [star])                              # new Cutout; ``cut`` is unchanged
    before, after = extractor.extract(cut, row, col), extractor.extract(injected, row, col)

Conventions
-----------
- Times are BTJD days. A signal is a function of absolute time, so using the *same* signal object in every sector gives one signal that runs on
  across the gaps.
- Signals are relative flux changes (0.01 = 1 per cent of the star's own light). ``amplitude`` is always the semi-amplitude.
- Rows and columns are 0-based and an integer is a pixel centre. Fluxes are e-/s.
- What is added is ``star flux (from Tmag) x signal x PRF``. Neighbours, background, noise and systematics stay as observed. Not modelled:
  pointing jitter of the added light, photon noise of the added light, saturation.

A plain sinusoid with ``psf=GaussianPSF(), zero_point=PILOT_TMAG10_E_PER_S`` reproduces the P112 pilot (``tools/lc_pilot/measure.inject_cube``) bit for bit; ``transfer`` and
``kept_fraction`` are the pilot's. Moving the pilot onto this module is a later step.
"""
from __future__ import annotations

import contextlib
import hashlib
import json
import os
import sys
from dataclasses import dataclass, field, replace
from functools import lru_cache
from math import erf
from pathlib import Path
from typing import Callable, Optional, Protocol, Sequence

import numpy as np

TMAG10_E_PER_S = 16300.0  # e-/s of a Tmag = 10 star: median of 176 stars fitted with the real TESS PRF, ~3% star to star (P131; default since 2026-12-22, Rae)
PILOT_TMAG10_E_PER_S = 15000.0  # the official round number, used by the P112 pilot and TGLC. With GaussianPSF() it reproduces the pilot
RECORD_VERSION = 1
FITS_RECORD_EXT = "INJECTION"
_CHUNK = 2000  # cadences handled at once, to keep 200-s cutouts from doubling as float64


def _hash(*arrays) -> str:
    h = hashlib.sha256()
    for a in arrays:
        a = np.ascontiguousarray(a, dtype=np.float64)
        h.update(str(a.shape).encode() + a.tobytes())
    return h.hexdigest()[:16]


@contextlib.contextmanager
def _sibling_imports():
    """Import from ``claude_files/`` only while needed: left on the path, our ``coverage.py`` shadows the package numba imports (env ss_lcpipe)."""
    here, before = str(Path(__file__).resolve().parent), list(sys.path)
    sys.path.insert(0, here)
    try:
        yield
    finally:
        sys.path[:] = before


# --- signals -----------------------------------------------------------------------------------------------------------
# A signal is any callable: BTJD array -> relative flux change. The classes below also describe themselves for the record.

@dataclass(frozen=True)
class Sinusoid:
    """``amplitude * sin(2 pi ((t - t_ref) / period + phase))``; ``phase`` in cycles."""
    period: float
    amplitude: float
    phase: float = 0.0
    t_ref: float = 0.0

    def __call__(self, time) -> np.ndarray:
        return self.amplitude * np.sin(2 * np.pi * ((np.asarray(time, float) - self.t_ref) / self.period + self.phase))

    def describe(self) -> dict:
        return dict(kind="sinusoid", period=self.period, amplitude=self.amplitude, phase=self.phase, t_ref=self.t_ref)


class EvolvingSpots:
    """A star with spots that grow, fade and rotate, from ``spot_sim`` (spots drawn by ``synthetic.spot_signal``).

    The star is defined once for ``t_start <= t <= t_start + duration`` (choose a window that covers every sector) and scaled there so that half its
    peak-to-peak range is ``amplitude`` and its mean is zero. Asking for times outside the window is an error, never an extrapolation.
    ``synthetic.spot_signal`` itself can't be called sector by sector: it rescales, and draws spot times, over whatever times it is given.

    ``period`` is the equatorial period; ``shear``, ``decay_rot`` (spot lifetime in rotations), ``spots_at_once`` and the latitudes are as in
    ``spot_sim.synthetic_spots``. Pass ``spots`` (a ``spot_sim.SpotSet``, times counted from ``t_start``) to use your own, e.g. from butterpy.
    """

    def __init__(self, period: float, amplitude: float, seed: Optional[int], t_start: float, duration: float, shear: float = 0.0, decay_rot: float = 5.0,
                 incl_deg: float = 90.0, spots_at_once: Optional[float] = None, minlat_deg: float = 10.0, maxlat_deg: float = 40.0, spots=None):
        with _sibling_imports():
            import spot_sim
            if spots is None:
                if seed is None:
                    raise ValueError("give a seed, or your own spots")
                spots_at_once = float(spot_sim.SPOTS_AT_ONCE if spots_at_once is None else spots_at_once)
                self.spots = spot_sim.synthetic_spots(period, duration, seed, shear, decay_rot, spots_at_once, minlat_deg, maxlat_deg)
            else:
                self.spots = spots
        self._flux = spot_sim.spot_flux
        self.period, self.amplitude, self.t_start, self.duration = float(period), float(amplitude), float(t_start), float(duration)
        self.shear, self.incl_deg = float(shear), float(incl_deg)
        self._drawn = None if spots is not None else dict(seed=int(seed), decay_rot=float(decay_rot), spots_at_once=spots_at_once,
                                                          minlat_deg=float(minlat_deg), maxlat_deg=float(maxlat_deg))
        grid = np.linspace(0.0, self.duration, max(200, int(np.ceil(40 * self.duration / self.period))) + 1)  # fixed: the scale can't depend on the sector
        f = self._flux(self.spots, grid, self.period, self.shear, self.incl_deg)
        if not np.ptp(f) > 0:
            raise ValueError("these spots never change the star's brightness in the window; use another seed or inclination")
        self._mean, self._scale = float(f.mean()), 2 * self.amplitude / float(np.ptp(f))

    def __call__(self, time) -> np.ndarray:
        t = np.asarray(time, float) - self.t_start
        out, ok = np.full(t.shape, np.nan), np.isfinite(t)
        if ok.any() and (t[ok].min() < 0 or t[ok].max() > self.duration):
            raise ValueError(f"times outside the star's window [{self.t_start}, {self.t_start + self.duration}]")
        x = t[ok]
        o = np.argsort(x, kind="stable")  # spot_flux needs sorted times
        y = np.empty(x.size)
        y[o] = (self._flux(self.spots, x[o], self.period, self.shear, self.incl_deg) - self._mean) * self._scale
        out[ok] = y
        return out

    _TABLE = ("lat", "lon0", "t_peak", "area", "tau_grow", "tau_decay")

    def describe(self) -> dict:
        d = dict(kind="evolving_spots", period=self.period, amplitude=self.amplitude, t_start=self.t_start, duration=self.duration, shear=self.shear,
                 incl_deg=self.incl_deg, n_spots=len(self.spots), spots_sha=_hash(*(getattr(self.spots, k) for k in self._TABLE)))
        return d | (self._drawn or dict(seed=None, spot_table={k: getattr(self.spots, k).tolist() for k in self._TABLE}))


class Tabulated:
    """Any light curve you already have: (time, relative flux change), interpolated linearly. Times outside the table are an error."""

    def __init__(self, time, flux, name: str, **notes):
        self.time, self.flux, self.name, self.notes = np.asarray(time, float), np.asarray(flux, float), name, notes
        if self.time.ndim != 1 or self.time.shape != self.flux.shape or not (np.diff(self.time) > 0).all() or not np.isfinite(self.flux).all():
            raise ValueError("need matching 1-D arrays, increasing times and finite fluxes")

    def __call__(self, time) -> np.ndarray:
        t = np.asarray(time, float)
        ok = np.isfinite(t)
        if ok.any() and (t[ok].min() < self.time[0] or t[ok].max() > self.time[-1]):
            raise ValueError(f"times outside the table '{self.name}'")
        out = np.full(t.shape, np.nan)
        out[ok] = np.interp(t[ok], self.time, self.flux)
        return out

    def describe(self) -> dict:
        return dict(kind="tabulated", name=self.name, n=self.time.size, sha=_hash(self.time, self.flux), **self.notes)


def _describe(obj) -> dict:
    if hasattr(obj, "describe"):
        return obj.describe()
    return dict(kind="unrecorded_function", name=getattr(obj, "__qualname__", repr(obj)))  # injected, but can't be rebuilt from the record


def signal_from_record(d: dict) -> Callable:
    """The signal described by ``record["stars"][i]["signal"]``, rebuilt. Tables and bare functions can't be: only their name or hash is stored."""
    d = dict(d)
    kind = d.pop("kind")
    if kind == "sinusoid":
        return Sinusoid(**d)
    if kind == "evolving_spots":
        sha, table = d.pop("spots_sha"), d.pop("spot_table", None)
        d.pop("n_spots")
        if table is not None:
            with _sibling_imports():
                from spot_sim import SpotSet
            d["spots"] = SpotSet(**{k: np.array(v) for k, v in table.items()})
        s = EvolvingSpots(**d)
        if s.describe()["spots_sha"] != sha:
            raise ValueError("the spot generator has changed since this was injected: same seed, different spots")
        return s
    raise ValueError(f"a '{kind}' signal can't be rebuilt from its record")


# --- PRFs --------------------------------------------------------------------------------------------------------------
# A PRF (argument ``psf``) is any callable (shape, row, col) -> 2-D array: the share of the star's light in each pixel. It sums to 1 over an unlimited
# image, so light that falls off the cutout is lost, not squeezed back in.

@dataclass(frozen=True)
class GaussianPSF:
    """Round Gaussian integrated over pixels: the pilot's stand-in for the TESS PRF. For comparing with the pilot; ``TessPRF`` matches real stars better."""
    sigma: float = 0.8

    def __call__(self, shape: tuple, row: float, col: float) -> np.ndarray:
        def share(n, c):
            return 0.5 * np.diff([erf((k - 0.5 - c) / (np.sqrt(2) * self.sigma)) for k in range(n + 1)])
        return np.outer(share(shape[0], row), share(shape[1], col))

    def describe(self) -> dict:
        return dict(kind="gaussian", sigma=self.sigma)


class GridPSF:
    """An effective PSF (already integrated over a pixel) tabulated on a fine grid, read off by bilinear interpolation.

    ``grid[i, j]`` is the light in a pixel whose centre lies ``(i - ni // 2) / oversample`` rows and ``(j - nj // 2) / oversample`` columns from the star.
    Odd sizes only, so that the star sits on a node. The image is normalised over the whole grid at each position.
    """

    def __init__(self, grid, oversample: float, name: str = "", **notes):
        self.grid, self.oversample, self.name, self.notes = np.asarray(grid, float), float(oversample), name, notes
        if self.grid.ndim != 2 or any(n % 2 == 0 for n in self.grid.shape) or not np.isfinite(self.grid).all():
            raise ValueError("need a finite 2-D grid with odd sizes")

    @staticmethod
    def _weights(pixels, c, n, over) -> np.ndarray:
        """(pixels, grid nodes) matrix of linear-interpolation weights; zero off the grid."""
        x = (pixels - c) * over + n // 2
        w = 1.0 - np.abs(x[:, None] - np.arange(n)[None])
        return np.where((x >= 0) & (x <= n - 1), 1.0, 0.0)[:, None] * np.clip(w, 0.0, None)

    def __call__(self, shape: tuple, row: float, col: float) -> np.ndarray:
        def w(n_pix, c, n):
            reach = n // 2 / self.oversample
            return self._weights(np.arange(n_pix), c, n, self.oversample), self._weights(np.arange(np.floor(c - reach), np.ceil(c + reach) + 1), c, n, self.oversample)
        (wr, fr), (wc, fc) = w(shape[0], row, self.grid.shape[0]), w(shape[1], col, self.grid.shape[1])
        total = (fr @ self.grid @ fc.T).sum()
        if not total > 0:
            raise ValueError("this PSF has no net light at this position")
        return wr @ self.grid @ wc.T / total

    def describe(self) -> dict:
        return dict(kind="grid", name=self.name, oversample=self.oversample, shape=list(self.grid.shape), sha=_hash(self.grid), **self.notes)

    @classmethod
    def from_tglc(cls, path) -> "GridPSF":
        """The effective PSF that ``tglc`` 0.8 fitted to one cutout (its ``epsf/*.npz``): median over cadences, background terms dropped.
        It is measured from the stars in that field, so it applies to that camera, CCD, sector and neighbourhood."""
        with np.load(path) as z:
            meta, e = json.loads(str(z["metadata"])), z["e_psf"]
        n = meta["psf_size"] * meta["factor"] + 1
        return cls(np.nanmedian(e[:, :n * n], axis=0).reshape(n, n), meta["factor"], name=f"tglc:{Path(path).name}")


@lru_cache(maxsize=32)
def _prf_grids(folder: str) -> tuple:
    """(rows, columns, grids, samples per pixel) of one CCD's PRF files. Kept in memory (2.7 MB each): the same CCD is asked for once per injection."""
    from astropy.io import fits
    grids, over = {}, 0.0
    for p in sorted(Path(folder).glob("*-prf-[0-9]*.fits")):  # not the stray "-prf-phot-" files of camera 4
        with fits.open(p, memmap=False) as h:
            grids[int(h[0].header["CCD_RREF"]), int(h[0].header["CCD_CREF"])] = np.array(h[0].data, float)
            over = float(h[0].header["NSAMP"])
    rows, cols = (np.array(sorted({k[i] for k in grids})) for i in (0, 1))
    if not grids or len(grids) != rows.size * cols.size:
        raise FileNotFoundError(f"no complete set of TESS PRF files in {folder}. Link or download them (tools/injection/README.md), set TESS_PRF_ROOT, "
                                "or pass another PRF, e.g. psf=GaussianPSF()")
    return rows, cols, np.array([[grids[r, c] for c in cols] for r in rows]), over


class TessPRF:
    """The official TESS pixel response function (SPOC models at MAST), interpolated to each star's place on the CCD.

    MAST gives it at 5 x 5 places per CCD, 9 samples per pixel over 13 x 13 pixels, with one set for sectors 1-3 and one for sector 4 on. Between places it is
    interpolated bilinearly (good to 1-5 per cent, MAST's README); beyond the outermost places the edge values are used. It includes the pointing jitter of a
    2-minute exposure and doesn't change with time within a set.

    ``corner`` : 1-based CCD (row, column) of the cutout's pixel [0, 0], in the numbering of FFIs and TESScut, where science columns are 45-2092. The PRF files
    use the same numbering, so no 44-column shift is applied. Use ``for_cutout`` to fill everything in.
    ``root`` : folder with ``start_s0001/`` and ``start_s0004/`` (from https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/, unpacked). Default:
    ``$TESS_PRF_ROOT``, else ``data/tess_prf`` in the repo.
    """

    def __init__(self, sector: int, camera: int, ccd: int, corner: tuple, root=None):
        self.set, self.camera, self.ccd = "start_s0001" if sector < 4 else "start_s0004", int(camera), int(ccd)
        self.corner = float(corner[0]), float(corner[1])
        root = Path(root or os.environ.get("TESS_PRF_ROOT") or Path(__file__).resolve().parents[1] / "data" / "tess_prf")
        folder = root / self.set / f"cam{self.camera}_ccd{self.ccd}"
        self.rows, self.cols, self.grids, self.oversample = _prf_grids(str(folder))

    @classmethod
    def for_cutout(cls, cutout: "Cutout", root=None) -> "TessPRF":
        if cutout.corner is None or cutout.camera is None or cutout.ccd is None:
            raise ValueError("this cutout doesn't say where on which CCD it is, so its TESS PRF is unknown; pass psf= yourself")
        return cls(cutout.sector, cutout.camera, cutout.ccd, cutout.corner, root)

    def at(self, row: float, col: float) -> GridPSF:
        """The PRF for a star at (row, col) of the cutout."""
        def place(x, nodes):
            x = float(np.clip(x, nodes[0], nodes[-1]))
            i = min(int(np.searchsorted(nodes, x, side="right")) - 1, nodes.size - 2)
            return i, (x - nodes[i]) / (nodes[i + 1] - nodes[i])
        (i, u), (j, v) = place(self.corner[0] + row, self.rows), place(self.corner[1] + col, self.cols)
        g = self.grids
        return GridPSF((1 - u) * ((1 - v) * g[i, j] + v * g[i, j + 1]) + u * ((1 - v) * g[i + 1, j] + v * g[i + 1, j + 1]), self.oversample, "tess_prf")

    def __call__(self, shape: tuple, row: float, col: float) -> np.ndarray:
        return self.at(row, col)(shape, row, col)

    def describe(self) -> dict:
        return dict(kind="tess_prf", set=self.set, camera=self.camera, ccd=self.ccd, corner_row=self.corner[0], corner_col=self.corner[1], sha=_hash(self.grids))


# --- injection ---------------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class Star:
    """One star to change. ``signal``: see above. It may sit near or just off the edge; only the light that reaches the cutout is added."""
    signal: Callable
    row: float
    col: float
    tmag: float
    label: str = ""


def star_flux(tmag: float, zero_point: float = TMAG10_E_PER_S) -> float:
    """e-/s of a star of TESS magnitude ``tmag``."""
    return zero_point * 10 ** (-0.4 * (tmag - 10.0))


def _sample(signal, time, exposure_days) -> np.ndarray:
    """The signal at every cadence, 0 where the time is NaN; averaged over the exposure if one is given."""
    ok = np.isfinite(time)
    t = time[ok]
    if exposure_days:
        s = np.mean([np.asarray(signal(t + exposure_days * x), float) for x in (np.arange(8) - 3.5) / 8], axis=0)
    else:
        s = np.asarray(signal(t), float)
    if s.shape != t.shape or not np.isfinite(s).all():
        raise ValueError("the signal must give one finite value per time")
    out = np.zeros(time.shape)
    out[ok] = s
    return out


def inject(time, flux, stars: Sequence[Star], psf: Optional[Callable] = None, exposure_days: Optional[float] = None,
           zero_point: float = TMAG10_E_PER_S) -> tuple:
    """``(injected copy of flux, record)``. The inputs are not changed.

    Parameters
    ----------
    time : BTJD at mid-exposure, one per cadence. Cadences with a NaN time get no signal.
    flux : (time, row, col), e-/s, floating point. NaN pixels stay NaN. The copy has the same dtype.
    stars : every star to change in this cutout, in one call.
    psf : PRF, required here because bare arrays don't say where on which CCD they are. ``with_injection`` uses the real TESS PRF unless told otherwise.
    exposure_days : average the signal over an exposure this long. None takes it at mid-exposure, as the pilot did; a 30-min exposure weakens a
        0.5-d sinusoid by 0.3 per cent and a 0.1-d one by 7 per cent.

    The record is a plain dict that ``json`` can write: every star's signal, magnitude, position and share of light on the cutout, the PSF, zero point,
    exposure and module version.
    """
    if psf is None:
        raise ValueError("give a PRF: arrays alone don't say where on which CCD they are (with_injection on a Cutout works it out)")
    time, flux = np.asarray(time, float), np.asarray(flux)
    if flux.ndim != 3 or time.shape != flux.shape[:1]:
        raise ValueError(f"need time (n,) and flux (n, rows, cols), got {time.shape} and {flux.shape}")
    if flux.dtype.kind != "f":
        raise ValueError("flux must be floating point: an integer cube would round the signal away")
    stars, parts, rec = list(stars), [], []
    if not stars:
        raise ValueError("no stars given")
    for s in stars:
        image = np.asarray(psf(flux.shape[1:], s.row, s.col), float)
        if image.shape != flux.shape[1:] or not np.isfinite(image).all():
            raise ValueError("the PSF must return one finite value per pixel")
        on = float(image.sum())
        if on < 1e-4:
            raise ValueError(f"star '{s.label}' at row {s.row}, col {s.col} puts no light on this {flux.shape[1:]} cutout")
        f = star_flux(s.tmag, zero_point)
        parts.append((f * _sample(s.signal, time, exposure_days), image))
        rec.append(dict(label=s.label, tmag=float(s.tmag), flux_e_per_s=f, row=float(s.row), col=float(s.col), light_on_cutout=on, signal=_describe(s.signal)))
    out = np.empty_like(flux)
    for a in range(0, time.size, _CHUNK):
        sl = slice(a, a + _CHUNK)
        add = sum(x[sl, None, None] * image[None] for x, image in parts)
        out[sl] = flux[sl] + add
    record = dict(version=RECORD_VERSION, module="pixel_injection", stars=rec, psf=_describe(psf), zero_point_tmag10=float(zero_point),
                  exposure_days=exposure_days, n_cadences=int(time.size), n_injected=int(np.isfinite(time).sum()))
    return out, json.loads(record_json(record))


def record_json(record: dict) -> str:
    """The record as text, for a npz field or a FITS table."""
    return json.dumps(record, default=lambda x: x.item() if isinstance(x, np.generic) else x.tolist(), sort_keys=True)


# --- cutouts -----------------------------------------------------------------------------------------------------------

@dataclass
class Cutout:
    """A cutout in memory. Only ``time`` and ``flux`` are always there. ``offset``: rows and columns cropped off each side of the original.
    ``corner``: 1-based CCD (row, column) of pixel [0, 0] of ``flux``, cropping included.
    ``record`` is None for observed pixels and the injection record otherwise; extractors copy it to their output."""
    time: np.ndarray
    flux: np.ndarray
    flux_err: Optional[np.ndarray] = None
    quality: Optional[np.ndarray] = None
    name: str = ""
    wcs_header: object = None
    offset: int = 0
    record: Optional[dict] = field(default=None)
    camera: Optional[int] = None
    ccd: Optional[int] = None
    corner: Optional[tuple] = None

    @property
    def sector(self) -> int:
        """From the TESScut file name (``tess-s0021-4-2_...``)."""
        return int(self.name.split("-")[1].lstrip("s"))

    def pixel_of(self, ra: float, dec: float) -> tuple:
        """(row, col) of a sky position (degrees) in this, possibly cropped, frame."""
        from astropy.wcs import WCS
        x, y = WCS(self.wcs_header).all_world2pix(ra, dec, 0)
        return float(y) - self.offset, float(x) - self.offset


def read_cutout(path, crop: Optional[int] = None) -> Cutout:
    """A TESScut file, optionally only its central ``crop`` x ``crop`` pixels."""
    from astropy.io import fits
    with fits.open(path, memmap=False) as h:
        d = h[1].data
        n = d["FLUX"].shape[1]
        off = 0 if crop is None else (n - crop) // 2
        if off < 0:
            raise ValueError(f"can't crop {n} pixels to {crop}")
        sl = slice(off, off + (crop or n))
        k = h[1].columns.names.index("FLUX") + 1  # its physical coordinates: axis 1 is the CCD column, axis 2 the row, at reference pixel 1
        where = h[1].header.get(f"2CRV{k}P"), h[1].header.get(f"1CRV{k}P")
        corner = None if None in where else (where[0] + off, where[1] + off)
        return Cutout(np.array(d["TIME"], float), np.array(d["FLUX"][:, sl, sl], np.float32), np.array(d["FLUX_ERR"][:, sl, sl], np.float32),
                      np.array(d["QUALITY"]), Path(path).name, h[2].header.copy(), off,
                      camera=h[0].header.get("CAMERA"), ccd=h[0].header.get("CCD"), corner=corner)


def with_injection(cutout: Cutout, stars: Sequence[Star], psf: Optional[Callable] = None, exposure_days: Optional[float] = None,
                   zero_point: float = TMAG10_E_PER_S) -> Cutout:
    """``inject`` on a ``Cutout``: a new one with changed pixels and the record attached.

    ``psf`` : None (default) is the real TESS PRF for this cutout's sector, camera and CCD (Rae, 2026-12-22). If its files or the cutout's place on the CCD are
    missing, that is an error: it never falls back to the Gaussian. ``GaussianPSF()`` with
    ``zero_point=PILOT_TMAG10_E_PER_S`` gives the P112 pilot's injections. Don't mix: the pilot's two errors cancel in 3x3 pixels only as a pair (P131).
    """
    if cutout.record is not None:
        raise ValueError("this cutout already holds an injection; give all stars in one call so that one record describes it")
    if psf is None:
        psf = TessPRF.for_cutout(cutout)
    flux, record = inject(cutout.time, cutout.flux, stars, psf, exposure_days, zero_point)
    return replace(cutout, flux=flux, record=record | dict(cutout=cutout.name, offset=cutout.offset))


def write_injected_fits(source, out_dir, cutout: Cutout) -> Path:
    """Write ``cutout`` as a copy of the TESScut file ``source`` with only the FLUX column replaced, for pipelines that read cutout files.

    Same file name (pipelines read the sector from it), same first three HDUs, plus ``INJECTED = T`` in the primary header and the record in a last
    extension named INJECTION. RAW_CNTS and FLUX_BKG stay as observed. The original is never overwritten.
    """
    from astropy.io import fits
    source, dst = Path(source), Path(out_dir) / Path(source).name
    if cutout.record is None:
        raise ValueError("this cutout holds no injection")
    if dst.resolve() == source.resolve():
        raise ValueError("out_dir is the original's own folder; that would overwrite it")
    with fits.open(source, memmap=False) as h:
        d = h[1].data
        if d["FLUX"].shape != cutout.flux.shape or not np.array_equal(d["TIME"], cutout.time, equal_nan=True):
            raise ValueError("the cutout was cropped or comes from another file; read the whole file without crop")
        d["FLUX"] = cutout.flux
        h[0].header["INJECTED"] = (True, "signal added to FLUX, see extension INJECTION")
        text = record_json(cutout.record)
        h.append(fits.BinTableHDU.from_columns([fits.Column(name="RECORD", format=f"{len(text)}A", array=[text])], name=FITS_RECORD_EXT))
        dst.parent.mkdir(parents=True, exist_ok=True)
        tmp = dst.with_name(f".tmp_{os.getpid()}_{dst.name}")
        try:
            h.writeto(tmp, checksum=True, overwrite=True)
            os.replace(tmp, dst)
        finally:
            tmp.unlink(missing_ok=True)
    return dst


def read_fits_record(path) -> Optional[dict]:
    """The injection record of a cutout file, or None if it holds observed pixels."""
    from astropy.io import fits
    with fits.open(path) as h:
        return json.loads(h[FITS_RECORD_EXT].data["RECORD"][0]) if FITS_RECORD_EXT in h else None


# --- what a pipeline must provide --------------------------------------------------------------------------------------

@dataclass
class LightCurves:
    """What an extractor returns for one star and sector. ``flux``: name -> *absolute* flux on the shared ``time`` (one name per aperture or setting).
    ``settings`` is whatever defines the run. ``record`` is copied from the cutout: None means observed pixels."""
    sector: int
    time: np.ndarray
    flux: dict
    settings: dict
    record: Optional[dict] = None

    def save(self, path) -> None:
        """One npz, written atomically: ``time``, one array per light curve (float32), and the settings and record as JSON text."""
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_name(f".tmp_{os.getpid()}_{path.name}")
        with open(tmp, "wb") as f:
            np.savez(f, sector=self.sector, time=self.time, settings=record_json(self.settings), record=record_json(self.record),
                     **{f"flux_{k}": np.asarray(v, np.float32) for k, v in self.flux.items()})
        os.replace(tmp, path)

    @classmethod
    def load(cls, path) -> "LightCurves":
        with np.load(path) as z:
            return cls(int(z["sector"]), z["time"], {k[5:]: z[k] for k in z.files if k.startswith("flux_")}, json.loads(str(z["settings"])), json.loads(str(z["record"])))


class Extractor(Protocol):
    """The one method a pipeline's adapter must have. ``row``, ``col``: the star in the cutout's own frame.

    It must (1) use the pixels it is given, never fetch or cache its own by star or sector; (2) choose apertures, reference pixels and flags without being told
    whether a signal was injected; (3) return absolute flux, or say in ``settings`` that levels are normalised; (4) copy ``cutout.record``. A pipeline that
    only reads files can call ``write_injected_fits`` and work from the path.
    """

    def extract(self, cutout: Cutout, row: float, col: float) -> LightCurves: ...


# --- how much survived -------------------------------------------------------------------------------------------------
# Here a light curve is a list of sectors, each dict(sector=int, time=BTJD, flux=array), as in the pilot.

def sectors_of(light_curves: Sequence[LightCurves], name: str) -> list:
    """The light curve called ``name`` from one ``LightCurves`` per sector, in the form ``survival`` and ``transfer`` take."""
    return [dict(sector=x.sector, time=np.asarray(x.time, float), flux=np.asarray(x.flux[name], float)) for x in light_curves]


def _slope(x, y) -> float:
    x = x - x.mean()
    d = float(x @ x)
    return float(x @ (y - y.mean()) / d) if d > 0 else float("nan")


def _match(a: list, b: list, max_lost: int) -> tuple:
    """Both reductions cut to the cadences they share; an error if either loses more than ``max_lost`` in a sector."""
    A, B, other = [], [], {s["sector"]: s for s in b}
    for x in a:
        y = other[x["sector"]]
        _, i, j = np.intersect1d(np.round(x["time"], 5), np.round(y["time"], 5), return_indices=True)
        if max(len(x["time"]), len(y["time"])) - i.size > max_lost:
            raise ValueError(f"sector {x['sector']}: the two reductions kept different cadences (more than {max_lost})")
        A.append(dict(x, time=x["time"][i], flux=x["flux"][i]))
        B.append(dict(y, time=y["time"][j], flux=y["flux"][j]))
    return A, B


def transfer(injected: Sequence[dict], original: Sequence[dict], signal_of_time: Callable, min_level_range: float = 0.0) -> dict:
    """How much of the injected signal is in the light curve, from the same star reduced with and without it (relative fluxes). From the pilot.

    ``within`` : slope of (injected - original) on the signal after removing each sector's mean from both: 1 = kept, 0 = removed.
    ``within_by_sector`` : the same, sector by sector.
    ``between`` : the same slope for the sector medians, 1 only if the levels between sectors survive too. NaN with fewer than 3 sectors
        or if the signal's sector medians span no more than ``min_level_range``. This is the pilot's number: it subtracts
        the median of one version from the median of the other, and trends or steps inside a sector disturb that.
    ``between_paired`` : the same from each sector's median of (injected - original), point by point. Prefer it: on plain aperture sums, where nothing is
        removed and it must equal ``within``, it was off by 0.7 per cent typically and 4 at worst, against 9 and 90 for the pilot's number (P126).
    ``total`` : the slope using everything. ``shape_residual`` : rms of what the slope does not explain, in units of the signal's rms.
    """
    orig = {s["sector"]: s for s in original}
    xs, ds, x_mean, d_mean, x_lev, d_lev, d_pair = [], [], [], [], [], [], []
    for s in injected:
        o = orig[s["sector"]]
        t = np.asarray(s["time"], float)
        if t.shape != np.shape(o["time"]) or not np.allclose(t, o["time"], equal_nan=True, atol=1e-6):
            raise ValueError(f"sector {s['sector']}: the two reductions kept different cadences")
        d = np.asarray(s["flux"], float) - np.asarray(o["flux"], float)
        x = np.asarray(signal_of_time(t), float)
        ok = np.isfinite(t) & np.isfinite(d)
        if not ok.any():
            raise ValueError(f"sector {s['sector']}: no usable cadences")
        xs.append(x[ok] - x[ok].mean())
        ds.append(d[ok] - d[ok].mean())
        x_mean.append(x[ok].mean())
        d_mean.append(d[ok].mean())
        x_lev.append(np.median(x[ok]))
        d_pair.append(np.median(d[ok]))
        d_lev.append(np.median(np.asarray(s["flux"], float)[ok]) - np.median(np.asarray(o["flux"], float)[ok]))
    x_lev, d_lev = np.array(x_lev), np.array(d_lev)
    xw, dw = np.concatenate(xs), np.concatenate(ds)
    xa = np.concatenate([x + m for x, m in zip(xs, x_mean)])
    da = np.concatenate([d + m for d, m in zip(ds, d_mean)])
    wide = x_lev.size >= 3 and np.ptp(x_lev) > min_level_range
    b = _slope(xa, da)
    r = (da - da.mean()) - b * (xa - xa.mean())
    return dict(within=_slope(xw, dw), between=_slope(x_lev, d_lev) if wide else float("nan"),
                between_paired=_slope(x_lev, np.array(d_pair)) if wide else float("nan"),
                total=b, shape_residual=float(np.std(r) / np.std(xa)) if np.std(xa) > 0 else float("nan"), n_sectors=int(x_lev.size),
                within_by_sector={int(s["sector"]): _slope(x, d) for s, x, d in zip(injected, xs, ds)})


def kept_fraction(corrected: dict, uncorrected: dict) -> dict:
    """``transfer`` of a correction divided by that of the plain aperture sum on the same pixels: what the *correction* removed. From the pilot.

    Neighbours' light in the aperture dilutes a signal before any correction sees it, and the aperture misses part of the star, so ``transfer`` alone is
    not 1 even when nothing was removed. 1 here = nothing removed.
    """
    return {k: corrected[k] / uncorrected[k] for k in ("within", "between", "total")}


def survival(injected: Sequence[dict], original: Sequence[dict], signal_of_time: Callable, plain: Optional[tuple] = None, min_level_range: Optional[float] = None,
             max_lost: int = 0) -> dict:
    """``transfer`` from *absolute* fluxes, plus ``kept_within``, ``kept_between`` and ``kept_total`` if ``plain = (injected, original)`` gives the
    uncorrected aperture sums (see ``kept_fraction``; ``kept_between`` uses ``between_paired``).

    ``min_level_range``: how much the signal's sector levels must differ for a between-sector number, else NaN. Default: a quarter of the signal's full
    range over the data (half its semi-amplitude, the pilot's rule). A signal whose sectors all average the same can't test levels.

    Both versions are divided by one number, the original's median over all sectors, so that the signal is not divided out. ``max_lost``: how many cadences per
    sector the two versions may disagree on (some pipelines flag a few differently once a signal is in).
    """
    if min_level_range is None:
        x = np.concatenate([np.asarray(signal_of_time(np.asarray(s["time"], float)), float) for s in original])
        min_level_range = float(np.nanmax(x) - np.nanmin(x)) / 4

    def one(a, b):
        a, b = _match(a, b, max_lost) if max_lost else (a, b)
        c = float(np.nanmedian(np.concatenate([np.asarray(s["flux"], float) for s in b])))
        rel = lambda L: [dict(s, flux=np.asarray(s["flux"], float) / c) for s in L]  # noqa: E731
        return transfer(rel(a), rel(b), signal_of_time, min_level_range)
    out = one(injected, original)
    if plain is not None:
        ref = one(*plain)
        out |= dict(kept_within=out["within"] / ref["within"], kept_between=out["between_paired"] / ref["between_paired"], kept_total=out["total"] / ref["total"])
    return out
