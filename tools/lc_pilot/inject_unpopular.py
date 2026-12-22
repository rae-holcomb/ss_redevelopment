"""P112: put a slow signal into a TESScut cutout, run the real ``unpopular`` with and without it, save both light curves.

Runs in the ``ss_lcpipe`` env (needs ``unpopular``). One cutout, one sector per call; the comparison
is ``measure.transfer``. This is the pilot's injection test. So far it has run only on P107's public benchmark star, not on pilot stars.

Usage: python -I tools/lc_pilot/inject_unpopular.py CUTOUT.fits OUTDIR --tmag 11.64 --ra 261.348 --dec 53.3202
           [--periods 15,30,60,120] [--phases 0,0.25] [--amp 0.02]
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"  # before numpy: this env's OpenBLAS is an OpenMP build and ignores OPENBLAS_NUM_THREADS alone

import argparse  # noqa: E402
import shutil  # noqa: E402
import sys  # noqa: E402
import tempfile  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from astropy.io import fits  # noqa: E402
from astropy.wcs import WCS  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import measure as M  # noqa: E402


def target_pixel(path, ra: float, dec: float) -> tuple:
    """(row, col), 0-based, of a sky position in the cutout."""
    with fits.open(path) as h:
        x, y = WCS(h[2].header).all_world2pix(ra, dec, 0)
    return float(y), float(x)


def write_injected(src, dst, signal_of_time, tmag: float, row: float, col: float) -> None:
    """Copy of a cutout with the signal added to the target's pixels. The file name must stay: unpopular reads the sector from it."""
    shutil.copy(src, dst)
    with fits.open(dst, mode="update") as h:
        d = h[1].data
        d["FLUX"] = M.inject_cube(d["FLUX"], d["TIME"], signal_of_time(d["TIME"]), tmag, row, col)


def run_unpopular(path, row: float, col: float, half: int = 1, poly: bool = False) -> dict:
    """``(2 half + 1)``-pixel square aperture. Settings as TARS (HLSP readme): background from the 300 faintest pixels, 100 predictors
    more than 5 pixels away, L2 0.1, 100 segments. ``poly`` adds unpopular's own polynomial term (package defaults: 4 terms) to the fit, and its
    prediction is *not* subtracted: it is there to absorb slow stellar signals. Returns absolute fluxes: CPM-corrected and plain aperture sum."""
    import unpopular
    s = unpopular.Source(str(path), remove_bad=True, verbose=False, bkg_subtract=True, bkg_n=300)
    r, c = int(round(row)), int(round(col))
    s.set_aperture(rowlims=[r - half, r + half], collims=[c - half, c + half])
    s.add_cpm_model(exclusion_size=5, n=100, predictor_method="similar_brightness")
    if poly:
        s.add_poly_model()
    s.set_regs([0.1, 0.1] if poly else [0.1])
    s.holdout_fit_predict(k=100)
    return dict(time=np.asarray(s.time, float), cpm=np.asarray(s.get_aperture_lc(data_type="rescaled_cpm_subtracted_flux", verbose=False), float),
                raw=np.asarray(s.get_aperture_lc(data_type="raw", verbose=False), float))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("cutout")
    ap.add_argument("outdir")
    for k in ("tmag", "ra", "dec"):
        ap.add_argument(f"--{k}", type=float, required=True)
    ap.add_argument("--periods", default="15,30,60,120")
    ap.add_argument("--phases", default="0,0.25")
    ap.add_argument("--amp", type=float, default=0.02)
    a = ap.parse_args(argv)
    src, out = Path(a.cutout), Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    row, col = target_pixel(src, a.ra, a.dec)
    sector = int(src.name.split("-")[1].strip("s"))
    for half, poly in ((0, False), (1, False), (1, True)):
        tag = f"s{sector:04d}_ap{2 * half + 1}{'poly' if poly else ''}"
        base = run_unpopular(src, row, col, half, poly)
        np.savez(out / f"{tag}_none.npz", sector=sector, **base)
        for P in map(float, a.periods.split(",")):
            for ph in map(float, a.phases.split(",")):
                with tempfile.TemporaryDirectory() as tmp:
                    dst = Path(tmp) / src.name
                    write_injected(src, dst, lambda t: M.slow_signal(t, P, a.amp, ph), a.tmag, row, col)
                    t0 = time.perf_counter()
                    r = run_unpopular(dst, row, col, half, poly)
                np.savez(out / f"{tag}_P{P:g}_ph{ph:g}.npz", sector=sector, period=P, phase=ph, amp=a.amp, **r)
                print(tag, P, ph, round(time.perf_counter() - t0, 2), "s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
