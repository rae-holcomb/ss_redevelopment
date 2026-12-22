"""P112 pilot: run ``unpopular`` on every pilot cutout, without and with known slow signals injected into the pixels. Env ``ss_lcpipe``.

Per star-sector: 1-pixel aperture with TARS settings, 3x3 with TARS settings, 3x3 with unpopular's polynomial term, and the plain aperture sums,
for the observed pixels and for 8 injections (15, 30, 60, 120 d; two phases; 2 per cent semi-amplitude; the phase runs on across sectors).
Same settings as ``inject_unpopular.run_unpopular``; the cutout is read once and handed to the package from memory.
90x90 cutouts are cropped to their central 50x50, so every star is reduced the same way.

Output: ``<main checkout>/data/p112/pilot/unpopular/<tic>/sNNNN_{none,P30_ph0,...}.npz`` (float32). Resumable, atomic; one line per star-sector in ``log.jsonl``.

Usage: nice -n 15 python -I tools/lc_pilot/run_unpopular.py [--n-workers 6] [--tics 1,2] [--wait]   (--wait: keep going until all cutouts are there)
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"  # before numpy (see inject_unpopular.py)

import argparse  # noqa: E402
import contextlib  # noqa: E402
import csv  # noqa: E402
import io  # noqa: E402
import json  # noqa: E402
import subprocess  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from astropy.io import fits  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import measure as M  # noqa: E402
from inject_unpopular import target_pixel  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
MAIN = Path(subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--path-format=absolute", "--git-common-dir"], capture_output=True, text=True,
                           check=True).stdout.strip()).parent
CUT, OUT = MAIN / "data" / "p112" / "cutouts", MAIN / "data" / "p112" / "pilot" / "unpopular"
PERIODS, PHASES, AMP = (15.0, 30.0, 60.0, 120.0), (0.0, 0.25), 0.02
CONFIGS = (("cpm1", 0, False), ("cpm3", 1, False), ("poly3", 1, True))


class _HDU:
    def __init__(self, data=None, header=None):
        self.data, self.header = data, header


class Memory:
    """What ``unpopular`` needs of an opened cutout, served from memory (fresh copies: the package subtracts the background in place)."""

    def __init__(self, path, crop: int = 50):
        with fits.open(path, memmap=False) as h:
            d = h[1].data
            n = d["FLUX"].shape[1]
            self.off = (n - crop) // 2
            sl = slice(self.off, self.off + crop)
            self.time, self.quality = np.array(d["TIME"], float), np.array(d["QUALITY"])
            self.flux, self.err = np.array(d["FLUX"][:, sl, sl], np.float32), np.array(d["FLUX_ERR"][:, sl, sl], np.float32)
            self.header = h[2].header.copy()
        self.signal = None

    def __call__(self, *a, **k):
        f = self.flux.copy() if self.signal is None else M.inject_cube(self.flux, self.time, *self.signal)
        return contextlib.nullcontext([_HDU(), _HDU(dict(TIME=self.time.copy(), FLUX=f, FLUX_ERR=self.err.copy(), QUALITY=self.quality)), _HDU(header=self.header)])


class _FitsStandIn:
    def __init__(self, opener):
        self.open = opener


def reduce(mem: Memory, name: str, row: float, col: float, signal=None) -> dict:
    """All configurations on one version of the pixels. ``row``, ``col`` in the cropped frame."""
    import unpopular
    import unpopular.cutout_data as cd
    mem.signal = signal
    keep, cd.fits = cd.fits, _FitsStandIn(mem)
    out = {}
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            s = unpopular.Source(name, remove_bad=True, verbose=False, bkg_subtract=True, bkg_n=300)
            r, c = int(round(row)), int(round(col))
            for key, half, poly in CONFIGS:
                s.set_aperture(rowlims=[r - half, r + half], collims=[c - half, c + half])
                s.add_cpm_model(exclusion_size=5, n=100, predictor_method="similar_brightness")
                if poly:
                    s.add_poly_model()
                s.set_regs([0.1, 0.1] if poly else [0.1])
                s.holdout_fit_predict(k=100)
                out[key] = np.asarray(s.get_aperture_lc(data_type="rescaled_cpm_subtracted_flux", verbose=False), np.float32)
                if not poly:
                    out[f"raw{2 * half + 1}"] = np.asarray(s.get_aperture_lc(data_type="raw", verbose=False), np.float32)
            out["time"] = np.asarray(s.time, float)
    finally:
        cd.fits = keep
    return out


def variants() -> list:
    return [("none", None)] + [(f"P{P:g}_ph{ph:g}", (P, ph)) for P in PERIODS for ph in PHASES]


def one(job: tuple) -> dict:
    tic, sector, ra, dec, tmag, path = job
    t0, c0 = time.time(), time.process_time()
    d = OUT / str(tic)
    d.mkdir(parents=True, exist_ok=True)
    todo = [(n, v) for n, v in variants() if not (d / f"s{sector:04d}_{n}.npz").exists()]
    if not todo:
        return dict(tic=tic, sector=sector, skipped=True)
    mem = Memory(path)
    y, x = target_pixel(path, ra, dec)
    row, col = y - mem.off, x - mem.off
    p = Path(path).name.split("-")
    for name, v in todo:
        sig = None if v is None else (M.slow_signal(mem.time, v[0], AMP, v[1]), tmag, row, col)
        r = reduce(mem, Path(path).name, row, col, sig)
        tmp = d / f".tmp_{sector}_{name}.npz"
        np.savez(tmp, sector=sector, camera=int(p[2]), ccd=int(p[3][0]), row=row, col=col, period=v[0] if v else np.nan, phase=v[1] if v else np.nan,
                 amp=AMP if v else 0.0, **r)
        os.replace(tmp, d / f"s{sector:04d}_{name}.npz")
    return dict(tic=tic, sector=sector, n_cad=int(mem.time.size), runs=len(todo), cpu_s=round(time.process_time() - c0, 1), wall_s=round(time.time() - t0, 1))


def jobs(tics=None) -> tuple:
    """(ready, waiting for a cutout)."""
    ready, wait = [], []
    with open(ROOT / "datasets" / "proposed" / "p112_pilot_stars.csv") as f:
        for r in csv.DictReader(f):
            if tics and int(r["tic"]) not in tics:
                continue
            for s in map(int, r["sectors"].split()):
                if all((OUT / r["tic"] / f"s{s:04d}_{n}.npz").exists() for n, _ in variants()):
                    continue
                p = sorted((CUT / r["tic"]).glob(f"tess-s{s:04d}-*_astrocut.fits"))
                j = (int(r["tic"]), s, float(r["ra"]), float(r["dec"]), float(r["Tmag"]), str(p[0]) if p else "")
                (ready if p else wait).append(j)
    return ready, wait


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--n-workers", type=int, default=6)
    ap.add_argument("--tics")
    ap.add_argument("--wait", action="store_true")
    a = ap.parse_args(argv)
    tics = {int(x) for x in a.tics.split(",")} if a.tics else None
    OUT.mkdir(parents=True, exist_ok=True)
    fails: dict = {}
    while True:
        ready, wait = jobs(tics)
        ready = [j for j in ready if fails.get(j[:2], 0) < 2]
        print(f"{len(ready)} ready, {len(wait)} waiting for cutouts", flush=True)
        if ready:
            with ProcessPoolExecutor(min(a.n_workers, len(ready))) as ex:
                fs = {ex.submit(one, j): j for j in ready}
                for f in as_completed(fs):
                    try:
                        rec = f.result()
                    except Exception as e:  # noqa: BLE001
                        fails[fs[f][:2]] = fails.get(fs[f][:2], 0) + 1
                        rec = dict(tic=fs[f][0], sector=fs[f][1], error=f"{type(e).__name__}: {e}"[:300])
                        traceback.print_exception(e, limit=-2)
                    print(rec, flush=True)
                    with open(OUT / "log.jsonl", "a") as g:
                        g.write(json.dumps(rec) + "\n")
        elif not wait or not a.wait:
            break
        else:
            time.sleep(60)
    print("DONE; failed:", [k for k, v in fails.items() if v >= 2], "no cutout:", [j[:2] for j in wait], flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
