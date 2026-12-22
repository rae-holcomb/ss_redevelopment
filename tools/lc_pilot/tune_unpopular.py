"""P122: run and score ``unpopular`` settings on the pilot's stars with injected 1-30 d signals. Protocol: reports/2026-12-22_p122-unpopular-tuning/PROTOCOL.md

python tools/lc_pilot/tune_unpopular.py --check                                      fast solver against stored package runs (one star-sector per era)
python tools/lc_pilot/tune_unpopular.py --set tune --configs FILE.json --out NAME    -> data/NAME_answers.csv, data/NAME_stars.csv
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import evaluate as E  # noqa: E402  (pins BLAS threads before numpy)
import fast_unpopular as F  # noqa: E402
import measure as M  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

REPORT = Path(__file__).resolve().parents[2] / "reports" / "2026-12-22_p122-unpopular-tuning"
PERIODS, PHASES, AMPS = (1.0, 7.0, 10.0, 15.0, 20.0, 25.0, 30.0), (0.0, 0.25), (0.005, 0.01, 0.02)
SIGNALS = [(P, ph) for P in PERIODS for ph in PHASES]


def answer(lc: list) -> tuple:
    """(period, half-lag contrast) from our pipeline; (nan, nan) if it declines."""
    from acf_utils import STAGE1_MAX_LAG_FRAC, compute_acf
    from comb_fit import fit_rotation_period
    from guesses import gather_initial_guesses
    t, f = M.stitch(lc)
    lags, acf, n = compute_acf(t, f, return_counts=True)
    l1, a1 = compute_acf(t, f, max_lag_frac=STAGE1_MAX_LAG_FRAC)
    g, _ = gather_initial_guesses(t, f, l1, a1, n_guesses=5, long_view=(lags, acf))
    r = fit_rotation_period(lags, acf, g, acf_counts=n)
    return (float(r.best_fit.P), float(r.candidates[0].diagnostics["acf_half_lag_contrast"])) if r.success else (np.nan, np.nan)


def cutout(tic: int, sector: int) -> Path:
    return sorted((E.BASE / "cutouts" / str(tic)).glob(f"tess-s{sector:04d}-*_astrocut.fits"))[0]


def solved(s, sector: int, configs: list, signals=SIGNALS) -> tuple:
    z = np.load(E.BASE / "pilot" / "unpopular" / str(s.tic) / f"s{sector:04d}_none.npz")
    t, f = F.load(cutout(s.tic, sector))
    sig = np.array([M.slow_signal(t, P, 1.0, ph) for P, ph in signals])
    return t, F.solve(t, f, float(z["row"]), float(z["col"]), s.Tmag, sig, configs)


def star(job: tuple) -> tuple:
    row, configs, inject = job
    warnings.simplefilter("ignore")
    import evaluation as ev
    s, t0 = pd.Series(row), time.process_time()
    secs = list(map(int, s.sectors.split()))
    sol = [(k, *solved(s, k, configs, SIGNALS if inject else SIGNALS[:1])) for k in secs]
    cpu_fit = time.process_time() - t0
    lc = lambda c, i=None, a=0.0: [dict(sector=k, camera=0, ccd=0, time=t[g], flux=v[g]) for k, t, q in sol for v in [F.version(q, c, i, a)] for g in [np.isfinite(v)]]  # noqa: E731
    ans, met, raw_slope = [], [], {}
    for c in [None] + [F.name(q) for q in configs]:
        nm = c or "plain"
        none = lc(c)
        flat = M.normalise(none, False)
        j = M.joins(flat)
        med = lambda kind: float(np.median([abs(x["jump_slope"]) for x in j if x["kind"] == kind and np.isfinite(x["jump_slope"])] or [np.nan]))  # noqa: E731
        met.append(dict(tic=s.tic, setting=nm, noise_ppt=1e3 * np.median([x["p2p_30min"] for x in M.p2p_noise(flat)]), jump_sector=med("sector"), jump_orbit=med("orbit")))
        P0, q0 = answer(flat)
        ans.append(dict(tic=s.tic, setting=nm, period=0.0, phase=np.nan, amp=0.0, found=P0, contrast=q0, kept=np.nan, outcome="none" if np.isnan(P0) else "false"))
        for i, (P, ph) in enumerate(SIGNALS if inject else []):
            x = np.concatenate([q["signals"][i] - q["signals"][i].mean() for _, _, q in sol])
            hi = lc(c, i, AMPS[-1])
            d = np.concatenate([a["flux"] - b["flux"] - np.mean(a["flux"] - b["flux"]) for a, b in zip(hi, none)])
            sl = float(x @ d / (x @ x))
            raw_slope.setdefault(i, sl)                                  # the first setting is the plain aperture
            for a in AMPS:
                p, q1 = answer(M.normalise(lc(c, i, a), False))
                ans.append(dict(tic=s.tic, setting=nm, period=P, phase=ph, amp=a, found=p, contrast=q1, kept=sl / raw_slope[i], outcome=ev.classify_period(p, P)))
    print(f"{s.tic} fit {cpu_fit:.0f} s, all {time.process_time() - t0:.0f} s CPU", flush=True)
    return ans, met


def check() -> None:
    """Fast solver against the package's stored runs: rms difference relative to the light curve's own 30-min noise, and to the injected signal."""
    m = pd.read_csv(E.S.OUTFILE).set_index("tic", drop=False)
    m = m[(m.group == "quiet")]
    sig = [(15.0, 0.0), (30.0, 0.25)]
    for s in [m[m.era == e].iloc[0] for e in ("30min", "10min", "200s")]:
        sec = int(s.sectors.split()[0])
        t, sol = solved(s, sec, [F.BASE_NOPOLY, F.BASE_POLY], sig)
        for key, c in (("cpm3", F.BASE_NOPOLY), ("poly3", F.BASE_POLY), ("raw3", None)):
            for v, i in (("none", None), ("P15_ph0", 0), ("P30_ph0.25", 1)):
                z = np.load(E.BASE / "pilot" / "unpopular" / str(s.tic) / f"s{sec:04d}_{v}.npz")
                a, b = F.version(sol, F.name(c) if c else None, i, 0.02), z[key].astype(float)
                p = M.p2p_noise([dict(sector=sec, time=t, flux=b / np.median(b) - 1)])[0]["p2p_30min"]
                print(s.tic, sec, s.era, key, v, f"rms difference {1e6 * np.std(a - b) / np.median(b):.2f} ppm, noise {1e6 * p:.0f} ppm")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--set", choices=("tune", "judge", "rotator"))
    ap.add_argument("--configs")
    ap.add_argument("--out")
    ap.add_argument("--tics")
    ap.add_argument("--n-workers", type=int, default=6)
    a = ap.parse_args(argv)
    if a.check:
        check()
        return 0
    import determinism
    m = pd.read_csv(E.S.OUTFILE)
    split = pd.read_csv(REPORT / "data" / "split.csv").set_index("tic").part
    m = m[m.group == "rotator"] if a.set == "rotator" else m[m.tic.map(split) == a.set]
    if a.tics:
        m = m[m.tic.isin(map(int, a.tics.split(",")))]
    configs = json.load(open(a.configs))
    t0 = time.time()
    with ProcessPoolExecutor(min(a.n_workers, len(m)), initializer=determinism.init_worker) as ex:
        res = list(ex.map(star, [(r, configs, a.set != "rotator") for r in m.to_dict("records")]))
    for i, n in enumerate(("answers", "stars")):
        pd.DataFrame([x for r in res for x in r[i]]).to_csv(REPORT / "data" / f"{a.out}_{n}.csv", index=False, float_format="%.6g")
    print(f"DONE {len(configs)} settings, {len(m)} stars, {time.time() - t0:.0f} s wall", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
