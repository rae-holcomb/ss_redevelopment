"""P126 checks on real cutouts (env ss_lcpipe, one process): same light curves as the pilot; Gaussian against TGLC star images through unpopular.
Usage: nice -n 15 python -I scripts/real_checks.py {pilot|psf|pixels}   -> ../data/pilot_match.csv, ../data/psf_unpopular.csv"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import csv  # noqa: E402
import sys  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve()
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "tools" / "injection"))
from unpopular_adapter import P, Unpopular  # noqa: E402

DATA = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p112")
STARS = {int(r["tic"]): r for r in csv.DictReader(open(ROOT / "datasets/proposed/p112_pilot_stars.csv"))}


def load(tic, sector):
    p, = (DATA / "cutouts" / str(tic)).glob(f"tess-s{sector:04d}-*_astrocut.fits")
    c, s = P.read_cutout(p, 50), STARS[tic]
    return c, *c.pixel_of(float(s["ra"]), float(s["dec"])), float(s["Tmag"])


def write(name, rows):
    with open(HERE.parents[1] / "data" / name, "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(r)


def pilot():
    rows = []
    for tic, sector in ((198518002, 22), (308307384, 8), (141609745, 27)):  # a quiet star, a crowded rotator (90x90 cropped), 10-min cadence
        c, row, col, tmag = load(tic, sector)
        for tag, sig in (("none", None), ("P15_ph0.25", P.Sinusoid(15, 0.02, 0.25)), ("P120_ph0", P.Sinusoid(120, 0.02))):
            got = Unpopular().extract(c if sig is None else P.with_injection(c, [P.Star(sig, row, col, tmag)], P.GaussianPSF(), zero_point=P.PILOT_TMAG10_E_PER_S), row, col)
            with np.load(DATA / "pilot" / "unpopular" / str(tic) / f"s{sector:04d}_{tag}.npz") as z:
                for k, v in got.flux.items():
                    rows.append(dict(tic=tic, sector=sector, injected=tag, light_curve=k, n=v.size, same_times=np.array_equal(z["time"], got.time),
                                     identical=np.array_equal(z[k], v, equal_nan=True), max_rel_diff=float(np.nanmax(np.abs(z[k] - v)) / np.nanmedian(np.abs(z[k])))))
    write("pilot_match.csv", rows)


def psf():
    rows, tic = [], 308307384  # its four sectors have TGLC star images from the pilot
    sigs, res = {p: P.Sinusoid(p, 0.02) for p in (15.0, 30.0, 60.0)}, {}
    for sector in (7, 8, 9, 10):
        c, row, col, tmag = load(tic, sector)
        e, = (DATA / "pilot/tglc" / str(tic) / "none" / f"s{sector:04d}" / "epsf").rglob("*.npz")
        res.setdefault("none", []).append(Unpopular().extract(c, row, col))
        for k, p in (("gaussian", P.GaussianPSF()), ("tglc", P.GridPSF.from_tglc(e)), ("tess_prf", P.TessPRF.for_cutout(c))):
            for P0, sig in sigs.items():
                res.setdefault((k, P0), []).append(Unpopular().extract(P.with_injection(c, [P.Star(sig, row, col, tmag)], p, zero_point=P.PILOT_TMAG10_E_PER_S), row, col))
    for P0, sig in sigs.items():
        for k in ("gaussian", "tglc", "tess_prf"):
            for name, raw in (("cpm1", "raw1"), ("cpm3", "raw3"), ("poly3", "raw3")):
                s = P.survival(P.sectors_of(res[k, P0], name), P.sectors_of(res["none"], name), sig, (P.sectors_of(res[k, P0], raw), P.sectors_of(res["none"], raw)))
                rows.append(dict(tic=tic, period=P0, psf=k, setting=name, **{x: round(s[x], 4) for x in ("within", "between_paired", "kept_within", "kept_between")}))
    write("psf_unpopular.csv", rows)


def pixels():
    """Central 7x7 pixels of one sector before and after the injection made by example_unpopular.py (its record is read back), for the figure."""
    tic, sector = 198518002, 22
    c, row, col, tmag = load(tic, sector)
    rec = P.LightCurves.load(HERE.parents[1] / "data" / "example" / f"s{sector:04d}_spots.npz").record["stars"][0]
    inj = P.with_injection(c, [P.Star(P.signal_from_record(rec["signal"]), row, col, tmag)], P.GaussianPSF(), zero_point=P.PILOT_TMAG10_E_PER_S)
    r, k = int(round(row)), int(round(col))
    sl = (slice(None), slice(r - 3, r + 4), slice(k - 3, k + 4))
    np.savez_compressed(HERE.parents[1] / "data" / "example_pixels.npz", time=c.time, quality=c.quality, before=c.flux[sl], after=inj.flux[sl], row=row - r + 3, col=col - k + 3)


{"pilot": pilot, "psf": psf, "pixels": pixels}[sys.argv[1]]()
