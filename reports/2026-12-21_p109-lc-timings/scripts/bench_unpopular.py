"""P109: time the real `unpopular` package on one P107 cutout (env ss_lcpipe, one core).

    python bench_unpopular.py <cutout.fits> <out_dir>

Two set-ups: `tars1px` (1 target pixel, 100 predictors, regularisation 0.1, 100 segments: P107's proxy settings) and
`ap3x3` (3x3 aperture, 256 predictors, 100 segments), each on the brightest pixel near the target.
"""
import json, os, resource, sys, time, warnings
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "claude_files"))
import determinism
sys.path.pop(0)  # claude_files/coverage.py would shadow the `coverage` package that numba imports
determinism.pin_blas_threads()  # sets OMP_NUM_THREADS too: this env's OpenBLAS is an OpenMP build and ignores OPENBLAS_NUM_THREADS
warnings.filterwarnings("ignore")
import numpy as np
from astropy.wcs import WCS
import unpopular
from threadpoolctl import threadpool_info
determinism.pin_blas_threads()  # again: tglc sets thread variables to 8 on import
assert all(d["num_threads"] == 1 for d in threadpool_info()), threadpool_info()

RA, DEC = 261.348, 53.320192
path, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
sec = int(os.path.basename(path).split("-")[1][1:])
t0 = time.perf_counter()
s = unpopular.Source(path, remove_bad=True, verbose=False, bkg_subtract=True, bkg_n=300)
rec = dict(tool="unpopular", sector=sec, n_cad=int(s.time.size), t_load=time.perf_counter() - t0)
x, y = s.cutout_data.wcs_info.all_world2pix([[RA, DEC]], 0)[0]
r0, c0 = int(round(y)), int(round(x))
rec.update(target_rowcol=[float(y), float(x)], nan_pixels=int(np.isnan(s.cutout_data.fluxes).any(axis=0).sum()),
           nan_times=int(np.isnan(s.time).sum()))
save = dict(time=s.time, raw3x3=s.cutout_data.fluxes[:, r0-1:r0+2, c0-1:c0+2].sum(axis=(1, 2)))
for name, half, n, reps in [("tars1px", 0, 100, 3), ("ap3x3", 1, 256, 1)]:
    ts = []
    for _ in range(reps):
        a = time.perf_counter()
        s.set_aperture([r0 - half, r0 + half], [c0 - half, c0 + half])
        s.add_cpm_model(exclusion_size=5, n=n)
        s.set_regs([0.1])
        s.holdout_fit_predict(k=100)
        ts.append(time.perf_counter() - a)
    save[name] = s.get_aperture_lc(data_type="rescaled_cpm_subtracted_flux", verbose=False)
    rec[name] = float(np.median(ts))
rec["maxrss_mb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
np.savez(f"{out}/unpopular_s{sec}.npz", **save)
json.dump(rec, open(f"{out}/unpopular_s{sec}.json", "w"), indent=1)
print(json.dumps(rec))
