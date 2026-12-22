"""P112 pilot: run ``tglc`` (0.8.1) on the 90x90 cutouts of the three crowded rotators, without and with one injected slow signal. Env ``ss_lcpipe``.

The image comes from our cutout, not from TESScut again; only the Gaia and TIC queries use the network. The per-cadence ePSF fits run in parallel as in
P109's ``bench_tglc.py``. The injected signal (30 d, phase 0, 2 per cent) is one of those given to ``unpopular``, so the two can be compared.

Output: ``<main checkout>/data/p112/pilot/tglc/<tic>/{none,P30_ph0}/...fits`` and ``log.jsonl``. Resumable.

Usage: nice -n 15 python tools/lc_pilot/run_tglc.py [--n-workers 6] [--limit 1]
"""
import json
import multiprocessing as mp
import os
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "claude_files"))
import determinism  # noqa: E402
sys.path.pop(0)  # claude_files/coverage.py would shadow the `coverage` package that numba imports
determinism.pin_blas_threads()
warnings.filterwarnings("ignore")
import argparse  # noqa: E402
import csv  # noqa: E402

import numpy as np  # noqa: E402
import tglc.ffi_cut as fc  # noqa: E402
import tglc.target_lightcurve as tl  # noqa: E402
from astropy.io import fits  # noqa: E402
from threadpoolctl import threadpool_info  # noqa: E402

determinism.pin_blas_threads()  # again: tglc sets thread variables to 8 on import
assert all(d["num_threads"] == 1 for d in threadpool_info()), threadpool_info()
sys.path.insert(0, str(HERE))
import measure as M  # noqa: E402
from inject_unpopular import target_pixel  # noqa: E402
from run_unpopular import CUT, MAIN, ROOT  # noqa: E402

OUT = MAIN / "data" / "p112" / "pilot" / "tglc"
SIZE, P_INJ, PH_INJ, AMP = 90, 30.0, 0.0, 0.02
FIT = tl.fit_psf
_S = {}


def one(j):
    """One cadence's ePSF fit with epsf()'s own arguments, and its CPU time."""
    b = time.process_time()
    r = FIT(_S["A"], _S["src"], _S["over"], power=1.4, time=j, saturation_limit=80000.0, saturation_dilation=1)
    return r, time.process_time() - b


def reduce(src, name: str, sector: int, out: Path, workers: int) -> dict:
    A, _, over, _, _ = tl.get_psf(src, psf_size=11, factor=2, edge_compression=1e-4)
    _S.update(A=A, src=src, over=over)
    js = [j for j in range(len(src.time)) if np.isfinite(src.time[j])]
    t0 = time.time()
    with mp.get_context("fork").Pool(workers, initializer=determinism.init_worker) as pool:
        done = dict(zip(js, pool.imap(one, js, chunksize=10)))
    wall = time.time() - t0
    tl.fit_psf = lambda A_, s_, o_, power=None, time=None, **k: done[time][0]
    out.mkdir(parents=True, exist_ok=True)
    try:
        paths = tl.epsf(src, factor=2, sector=sector, target="p112", local_directory=str(out), name=name, limit_mag=16, no_progress_bar=True)
    finally:
        tl.fit_psf = FIT
    return dict(fits_cpu_s=round(sum(v[1] for v in done.values()), 1), fits_wall_s=round(wall, 1), total_wall_s=round(time.time() - t0, 1), files=[str(p) for p in paths])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--n-workers", type=int, default=6)
    ap.add_argument("--limit", type=int, default=99)
    a = ap.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    log = OUT / "log.jsonl"
    finished = {(r["tic"], r["sector"], r["variant"]) for r in map(json.loads, log.read_text().splitlines()) if "error" not in r} if log.exists() else set()
    with open(ROOT / "datasets" / "proposed" / "p112_pilot_stars.csv") as f:
        stars = sorted((r for r in csv.DictReader(f) if r["group"] == "rotator"), key=lambda r: -float(r["nb_frac"]))[:3]
    n = 0
    for r in stars:
        tic, ra, dec, tmag = int(r["tic"]), float(r["ra"]), float(r["dec"]), float(r["Tmag"])
        for sector in map(int, r["sectors"].split()):
            if {(tic, sector, v) for v in ("none", "P30_ph0")} <= finished:
                continue
            if n >= a.limit:
                return 0
            n += 1
            path = sorted((CUT / str(tic)).glob(f"tess-s{sector:04d}-*_{SIZE}x{SIZE}_astrocut.fits"))
            if not path:
                print("no cutout", tic, sector, flush=True)
                continue
            for attempt in range(5):  # Gaia, the TIC and MAST each drop out for minutes at a time
                try:
                    hdul = fits.open(path[0], memmap=False)

                    def local(coordinates=None, size=None, product=None, sector=None, _h=hdul, _s=sector, **kw):
                        assert int(sector) == _s and size == SIZE
                        return [_h]
                    fc.Tesscut.get_cutouts = local
                    t0 = time.time()
                    src = fc.Source_cut(f"{ra} {dec}", size=SIZE, sector=sector, limit_mag=16, ffi="SPOC", mast_timeout=300)
                    cat = time.time() - t0
                    break
                except Exception as e:  # noqa: BLE001
                    print("retry", tic, sector, attempt, type(e).__name__, str(e)[:200], flush=True)
                    time.sleep(120)
            else:
                with open(log, "a") as g:
                    g.write(json.dumps(dict(tic=tic, sector=sector, variant="none", error="catalogue queries failed")) + "\n")
                continue
            d = np.hypot((np.asarray(src.gaia["ra"]) - ra) * np.cos(np.radians(dec)), np.asarray(src.gaia["dec"]) - dec) * 3600
            i = int(np.argmin(d + 100 * (np.abs(np.asarray(src.gaia["tess_mag"], float) - tmag) > 1)))
            name, base = str(src.gaia["DESIGNATION"][i]), np.array(src.flux, copy=True)
            row, col = target_pixel(path[0], ra, dec)
            for variant in ("none", "P30_ph0"):
                if (tic, sector, variant) in finished:
                    continue
                rec = dict(tic=tic, sector=sector, variant=variant, catalogues_s=round(cat, 1), n_cad=len(src.time), n_gaia=len(src.gaia), match_arcsec=round(float(d[i]), 2),
                           match_tmag=round(float(src.gaia["tess_mag"][i]), 3), tmag=tmag)
                try:
                    src.flux = base.copy() if variant == "none" else M.inject_cube(base, np.asarray(src.time, float), M.slow_signal(src.time, P_INJ, AMP, PH_INJ), tmag, row, col)
                    rec |= reduce(src, name, sector, OUT / str(tic) / variant / f"s{sector:04d}", a.n_workers)
                except Exception as e:  # noqa: BLE001
                    rec["error"] = f"{type(e).__name__}: {e}"[:300]
                print(rec, flush=True)
                with open(log, "a") as g:
                    g.write(json.dumps(rec) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
