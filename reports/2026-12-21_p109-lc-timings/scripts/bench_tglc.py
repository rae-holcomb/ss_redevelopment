"""P109: time the real `tglc` package on one P107 cutout (env ss_lcpipe, one core).

    python bench_tglc.py <cutout.fits> <out_dir> [workers]

TESScut's download is replaced by the local 50x50 file (TGLC's default is 90x90), so only the Gaia/TIC catalogue queries use the network.
With workers > 1 the per-cadence ePSF fits run in parallel first; `t_psf_fits` is then the summed CPU time, comparable to one core.
"""
import json, multiprocessing as mp, os, resource, sys, time, warnings
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "claude_files"))
import determinism
sys.path.pop(0)  # claude_files/coverage.py would shadow the `coverage` package that numba imports
determinism.pin_blas_threads()  # sets OMP_NUM_THREADS too: this env's OpenBLAS is an OpenMP build and ignores OPENBLAS_NUM_THREADS
warnings.filterwarnings("ignore")
import numpy as np
from astropy.io import fits
import tglc.ffi_cut as fc
import tglc.target_lightcurve as tl
from threadpoolctl import threadpool_info
determinism.pin_blas_threads()  # again: tglc sets thread variables to 8 on import
assert all(d["num_threads"] == 1 for d in threadpool_info()), threadpool_info()

RA, DEC = 261.348, 53.320192
path, out = sys.argv[1], sys.argv[2]
workers = int(sys.argv[3]) if len(sys.argv) > 3 else 1
sec = int(os.path.basename(path).split("-")[1][1:])
work = f"{out}/tglc_s{sec}"
os.makedirs(work, exist_ok=True)
hdul = fits.open(path, memmap=False)
rec = dict(tool="tglc", sector=sec)


def local(coordinates=None, size=None, product=None, sector=None, **kw):
    """Stand-in for Tesscut.get_cutouts: the file already on disk."""
    assert int(sector) == sec and size == 50
    return [hdul]


fc.Tesscut.get_cutouts = local
t0 = time.perf_counter()
src = fc.Source_cut(f"{RA} {DEC}", size=50, sector=sec, limit_mag=16, ffi="SPOC", mast_timeout=300)
rec.update(t_catalogs=time.perf_counter() - t0, n_cad=int(len(src.time)), n_gaia=len(src.gaia))
d = np.hypot((np.asarray(src.gaia["ra"]) - RA) * np.cos(np.radians(DEC)), np.asarray(src.gaia["dec"]) - DEC) * 3600
i = int(np.argmin(d))
rec.update(match_arcsec=float(d[i]), match_tmag=float(src.gaia["tess_mag"][i]))
name = str(src.gaia["DESIGNATION"][i])
orig = tl.fit_psf
n = [0, 0.0]


def timed(*a, **k):
    """Accumulate the time spent in the per-cadence ePSF fits."""
    b = time.perf_counter(); r = orig(*a, **k); n[0] += 1; n[1] += time.perf_counter() - b
    return r


def one(j):
    """One cadence's ePSF fit with epsf()'s own arguments, and its CPU time."""
    b = time.process_time()
    r = orig(A, src, over, power=1.4, time=j, saturation_limit=80000.0, saturation_dilation=1)
    return r, time.process_time() - b


tl.fit_psf = timed
if workers > 1:
    A, _, over, _, _ = tl.get_psf(src, psf_size=11, factor=2, edge_compression=1e-4)
    js = [j for j in range(len(src.time)) if np.isfinite(src.time[j])]
    t0 = time.perf_counter()
    with mp.get_context("fork").Pool(workers, initializer=determinism.init_worker) as pool:
        done = dict(zip(js, pool.imap(one, js, chunksize=20)))
    rec.update(workers=workers, wall_parallel_fits=time.perf_counter() - t0)
    n[:] = [len(js), sum(v[1] for v in done.values())]
    tl.fit_psf = lambda A_, s_, o_, power=None, time=None, **k: done[time][0]
t0 = time.perf_counter()
paths = tl.epsf(src, factor=2, sector=sec, target="bench", local_directory=work, name=name, limit_mag=16, no_progress_bar=True)
rec.update(t_epsf_total=time.perf_counter() - t0, t_psf_fits=n[1], n_psf_fits=n[0], outputs=len(paths))
t0 = time.perf_counter()
allp = tl.epsf(src, factor=2, sector=sec, target="bench", local_directory=work + "/all", limit_mag=13.5, no_progress_bar=True) if sec == 24 else []
rec.update(t_all_tmag13p5=time.perf_counter() - t0 if allp else None, n_all=len(allp))
rec["maxrss_mb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
json.dump(dict(rec, path=[str(p) for p in paths]), open(f"{out}/tglc_s{sec}.json", "w"), indent=1)
print(json.dumps(rec))
