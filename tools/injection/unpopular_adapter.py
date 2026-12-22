"""``unpopular`` behind the ``pixel_injection.Extractor`` interface (P126). Env ``ss_lcpipe``. Pixels are served from memory, no temporary files.

Set the BLAS thread variables before importing this (or numpy); ``example_unpopular.py`` shows the order.
The defaults are the P112 pilot's three settings and give its light curves exactly.
"""
from __future__ import annotations

import contextlib
import io
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

_CF = str(Path(__file__).resolve().parents[2] / "claude_files")
sys.path.insert(0, _CF)
import pixel_injection as P  # noqa: E402
sys.path.remove(_CF)  # claude_files/coverage.py would shadow the `coverage` package that numba imports


@dataclass(frozen=True)
class Setting:
    """One way to run ``unpopular``. Defaults as TARS: 100 predictor pixels of similar brightness more than 5 pixels away, L2 0.1, 100 segments.

    ``half`` : the aperture is (2 half + 1) pixels square. ``poly`` : add the package's polynomial term; its prediction is not subtracted, it is there to
    absorb slow stellar signals.
    """
    name: str
    half: int
    poly: bool = False
    reg: float = 0.1
    poly_reg: float = 0.1
    n_predictors: int = 100
    exclusion: int = 5
    n_segments: int = 100


PILOT = (Setting("cpm1", 0), Setting("cpm3", 1), Setting("poly3", 1, poly=True))


class _HDU:
    def __init__(self, data=None, header=None):
        self.data, self.header = data, header


class _FitsStandIn:
    """Replaces ``astropy.io.fits`` inside ``unpopular.cutout_data`` for one call. Fresh copies: the package subtracts the background in place."""

    def __init__(self, cut: P.Cutout):
        self.cut = cut

    def open(self, *a, **k):
        c = self.cut
        data = dict(TIME=c.time.copy(), FLUX=c.flux.copy(), FLUX_ERR=c.flux_err.copy(), QUALITY=c.quality)
        return contextlib.nullcontext([_HDU(), _HDU(data), _HDU(header=c.wcs_header)])


class Unpopular:
    """``extract`` returns one CPM-corrected light curve per setting, and the plain aperture sums ``raw1``, ``raw3``, ... of the same pixels.

    Bad-quality cadences are dropped and the median of the ``bkg_n`` faintest pixels is subtracted first, as in the pilot. Not thread-safe (it swaps a module
    attribute while the package reads the cutout); separate processes are fine.
    """

    def __init__(self, settings=PILOT, bkg_n: int = 300):
        self.settings, self.bkg_n = tuple(settings), bkg_n
        names = [s.name for s in self.settings]
        if len(set(names)) < len(names) or any(n.startswith("raw") for n in names):
            raise ValueError("setting names must differ and not start with 'raw'")

    def extract(self, cutout: P.Cutout, row: float, col: float) -> P.LightCurves:
        import unpopular
        import unpopular.cutout_data as cd
        if cutout.flux_err is None or cutout.quality is None or not cutout.name:
            raise ValueError("unpopular needs flux errors, quality flags and a TESScut-style file name")
        r, c = int(round(row)), int(round(col))
        n_r, n_c = cutout.flux.shape[1:]
        if any(not (s.half <= r < n_r - s.half and s.half <= c < n_c - s.half) for s in self.settings):
            raise ValueError(f"the aperture around row {r}, col {c} leaves the cutout")
        keep, cd.fits = cd.fits, _FitsStandIn(cutout)
        out = {}
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                src = unpopular.Source(cutout.name, remove_bad=True, verbose=False, bkg_subtract=True, bkg_n=self.bkg_n)
                for s in self.settings:
                    src.set_aperture(rowlims=[r - s.half, r + s.half], collims=[c - s.half, c + s.half])
                    src.add_cpm_model(exclusion_size=s.exclusion, n=s.n_predictors, predictor_method="similar_brightness")
                    if s.poly:
                        src.add_poly_model()
                    src.set_regs([s.reg, s.poly_reg] if s.poly else [s.reg])
                    src.holdout_fit_predict(k=s.n_segments)
                    out[s.name] = np.asarray(src.get_aperture_lc(data_type="rescaled_cpm_subtracted_flux", verbose=False), np.float32)
                    raw = f"raw{2 * s.half + 1}"
                    if raw not in out:
                        out[raw] = np.asarray(src.get_aperture_lc(data_type="raw", verbose=False), np.float32)
        finally:
            cd.fits = keep
        return P.LightCurves(cutout.sector, np.asarray(src.time, float), out,
                             dict(pipeline="unpopular", bkg_n=self.bkg_n, row=r, col=c, settings=[asdict(s) for s in self.settings]), cutout.record)
