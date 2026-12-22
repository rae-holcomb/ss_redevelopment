"""P124: the P122 shortlist on evolving, drifting spots. Protocol: reports/2026-12-22_p124-evolving-spots/PROTOCOL.md

python tools/lc_pilot/spots_unpopular.py --part sinusoids | spots [--tics 1,2] [--n-workers 4]     -> data/PART_answers.csv[.gz] (one row per light curve)

Every signal goes through six ``unpopular`` settings (on the star's real pixels) and through two references without pixels: the signal at the same cadences plus
white noise at the star's own level, with the sector medians divided out as for the real light curves (``ref``) and left in (``ref_levels``).
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tune_unpopular as T  # noqa: E402  (pins BLAS threads before numpy)
import fast_unpopular as F  # noqa: E402
import measure as M  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

REPORT = Path(__file__).resolve().parents[2] / "reports" / "2026-12-22_p124-evolving-spots"
SETTINGS = {"NP": F.BASE_NOPOLY, "PO": F.BASE_POLY, "A": dict(n=100, reg=1.0, k=200, terms=0, preg=0.0), "B": dict(n=25, reg=1.0, k=5, terms=5, preg=10.0),
            "C": dict(n=100, reg=1.0, k=100, terms=0, preg=0.0), "D": dict(n=100, reg=1.0, k=5, terms=8, preg=0.1)}
PERIODS, LIVES, N_PATTERNS, AMPS = (1.0, 3.0, 7.0, 10.0, 15.0, 20.0, 25.0, 30.0), (1.0, 4.0, 1000.0), 8, (0.005, 0.01, 0.02)
SHEAR, LATS = 0.2, (10.0, 40.0)


def seed_of(tic: int, i_period: int, i_life: int, pattern: int) -> int:
    return int(np.random.SeedSequence([tic, i_period, i_life, pattern]).generate_state(1)[0])


def signals(part: str, tic: int, t0: float, t1: float) -> list:
    """(description, function of BTJD) with unit amplitude: half the peak-to-peak range over the star's whole window."""
    import pixel_injection as PI
    if part == "sinusoids":
        return [(dict(kind="sinusoid", period=P, life=np.inf, pattern=ph), PI.Sinusoid(P, 1.0, ph)) for P in PERIODS for ph in (0.0, 0.25)]
    return [(dict(kind="spots", period=P, life=L, pattern=j),
             PI.EvolvingSpots(P, 1.0, seed_of(tic, i, k, j), t0 - 1, t1 - t0 + 2, shear=SHEAR, decay_rot=L, minlat_deg=LATS[0], maxlat_deg=LATS[1]))
            for i, P in enumerate(PERIODS) for k, L in enumerate(LIVES) for j in range(N_PATTERNS)]


def star(job: tuple) -> list:
    row, part = job
    warnings.simplefilter("ignore")
    import evaluation as ev
    s, c0 = pd.Series(row), time.process_time()
    secs = list(map(int, s.sectors.split()))
    raw = [(k, *F.load(T.cutout(s.tic, k))) for k in secs]
    sig = signals(part, s.tic, min(t.min() for _, t, _ in raw), max(t.max() for _, t, _ in raw))
    sol = []
    for k, t, f in raw:
        z = np.load(T.E.BASE / "pilot" / "unpopular" / str(s.tic) / f"s{k:04d}_none.npz")
        sol.append((k, t, F.solve(t, f, float(z["row"]), float(z["col"]), s.Tmag, np.array([g(t) for _, g in sig]), list(SETTINGS.values()))))
    del raw
    lc = lambda c, i=None, a=0.0: [dict(sector=k, camera=0, ccd=0, time=t[g], flux=v[g]) for k, t, q in sol for v in [F.version(q, c, i, a)] for g in [np.isfinite(v)]]  # noqa: E731
    names = {k: F.name(c) for k, c in SETTINGS.items()}
    # white noise per sector: the current version's 30-min scatter, scaled to the cadence (30-min data keep it as it is)
    p2p = [x["p2p_30min"] for x in M.p2p_noise(M.normalise(lc(names["NP"]), False))]
    sd = [p * np.sqrt(max(1.0, 1800 / (86400 * np.median(np.diff(t))))) for p, (_, t, _) in zip(p2p, sol)]
    band = ev.active_band_period_range
    out = []

    def add(d, amp, setting, curve):
        p, q = T.answer(curve)
        P = d["period"]
        o = ("none" if np.isnan(p) else "false") if P == 0 else ev.classify_period(None if np.isnan(p) else p, P, period_range=band(P, SHEAR, *LATS) if d["kind"] == "spots" else None)
        out.append(dict(tic=s.tic, **d, amp=amp, setting=setting, found=p, contrast=q, outcome=o))

    none = dict(kind="none", period=0.0, life=np.nan, pattern=0)
    for i in [None] + list(range(len(sig))):
        d = none if i is None else sig[i][0]
        for a in (0.0,) if i is None else AMPS:
            for k, nm in names.items():
                add(d, a, k, M.normalise(lc(nm, i, a), False))
            rng = np.random.default_rng([int(s.tic), 0 if i is None else i + 1, int(1e4 * a), int(part == "spots")])
            ref = [dict(sector=k, camera=0, ccd=0, time=t, flux=1 + (0.0 if i is None else a * q["signals"][i]) + rng.normal(0, e, t.size)) for (k, t, q), e in zip(sol, sd)]
            add(d, a, "ref", M.normalise(ref, False))
            add(d, a, "ref_levels", [dict(x, flux=x["flux"] - 1) for x in ref])
    print(f"{s.tic} {len(out)} light curves, {time.process_time() - c0:.0f} s CPU", flush=True)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--part", choices=("sinusoids", "spots"), required=True)
    ap.add_argument("--tics")
    ap.add_argument("--out")
    ap.add_argument("--n-workers", type=int, default=4)
    a = ap.parse_args(argv)
    import determinism
    m = pd.read_csv(T.E.S.OUTFILE)
    m = m[m.group == "quiet"]
    if a.tics:
        m = m[m.tic.isin(map(int, a.tics.split(",")))]
    t0 = time.time()
    with ProcessPoolExecutor(min(a.n_workers, len(m)), initializer=determinism.init_worker) as ex:
        r = [x for y in ex.map(star, [(r, a.part) for r in m.to_dict("records")]) for x in y]
    pd.DataFrame(r).to_csv(a.out or REPORT / "data" / f"{a.part}_answers.csv{'.gz' if a.part == 'spots' else ''}", index=False, float_format="%.6g")
    print(f"DONE {a.part}: {len(m)} stars, {len(r)} light curves, {time.time() - t0:.0f} s wall", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
