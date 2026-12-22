"""Usage example (P126): one star, several sectors, a sinusoid or an evolving-spot star, through ``unpopular`` with and without the signal. Env ``ss_lcpipe``.

Usage: nice -n 15 python -I tools/injection/example_unpopular.py OUTDIR CUTOUT.fits [CUTOUT.fits ...] --ra 236.7357 --dec 61.5972 --tmag 12.899
           [--signal spots|sine] [--period 20] [--amp 0.01] [--seed 1] [--psf tess|gaussian | --epsf TGLC_EPSF.npz] [--crop 50]
Writes sNNNN_none.npz and sNNNN_<signal>.npz (each carries its injection record) and prints how much of the signal survived.
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"  # before numpy: this env's OpenBLAS is an OpenMP build and ignores OPENBLAS_NUM_THREADS alone

import argparse  # noqa: E402
import sys  # noqa: E402
from pathlib import Path  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from unpopular_adapter import P, Unpopular  # noqa: E402


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("outdir", type=Path)
    ap.add_argument("cutouts", nargs="+")
    for k in ("ra", "dec", "tmag"):
        ap.add_argument(f"--{k}", type=float, required=True)
    ap.add_argument("--signal", choices=("spots", "sine"), default="spots")
    ap.add_argument("--period", type=float, default=20.0)
    ap.add_argument("--amp", type=float, default=0.01)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--psf", choices=("gaussian", "tess"), default="tess", help="gaussian: exactly as the P112 pilot, brightness included")
    ap.add_argument("--epsf")
    ap.add_argument("--crop", type=int, default=50)
    a = ap.parse_args(argv)
    cuts = sorted((P.read_cutout(p, a.crop) for p in a.cutouts), key=lambda c: c.sector)
    start = min(float(c.time[c.time > 0].min()) for c in cuts) - 1
    span = max(float(c.time[c.time > 0].max()) for c in cuts) + 1 - start
    # one signal object for all sectors: that is what makes it run on across the gaps
    signal = P.Sinusoid(a.period, a.amp) if a.signal == "sine" else P.EvolvingSpots(a.period, a.amp, a.seed, t_start=start, duration=span)
    pipe, before, after = Unpopular(), [], []
    for c in cuts:
        row, col = c.pixel_of(a.ra, a.dec)
        psf = P.GridPSF.from_tglc(a.epsf) if a.epsf else P.GaussianPSF() if a.psf == "gaussian" else None  # None: the real TESS PRF for this sector and CCD
        injected = P.with_injection(c, [P.Star(signal, row, col, a.tmag, "target")], psf,
                                    zero_point=P.PILOT_TMAG10_E_PER_S if a.psf == "gaussian" and not a.epsf else P.TMAG10_E_PER_S)  # the pilot's pair
        for tag, cut, keep in (("none", c, before), (a.signal, injected, after)):
            keep.append(pipe.extract(cut, row, col))
            keep[-1].save(a.outdir / f"s{c.sector:04d}_{tag}.npz")
    plain = P.sectors_of(after, "raw3"), P.sectors_of(before, "raw3")
    for name in ("cpm3", "poly3"):
        s = P.survival(P.sectors_of(after, name), P.sectors_of(before, name), signal, plain)
        print(f"{name}: kept within sectors {s['kept_within']:.2f}, between sectors {s['kept_between']:.2f} (nan: this signal's sector levels differ too little)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
