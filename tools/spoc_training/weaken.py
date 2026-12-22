"""Weaken injected signals the way PDCSAP weakens real ones (PROTOCOL_STEP3.md, test 2).

Usage: python tools/spoc_training/weaken.py check   -> prints the intended and the measured strength; reads quiet stars' observing times only
"""
import sys
from concurrent.futures import ProcessPoolExecutor

import pilot as pl  # pins BLAS threads before numpy
import numpy as np
import pandas as pd

import determinism
import inject as inj
import spot_sim as ss

P_KEPT, KEPT = [5, 6.5, 10, 14, 20, 29], [1, 0.90, 0.77, 0.25, 0.25, 0.12]
P_SCAT, SCAT = [5, 6.5, 10, 14], [1, 1.4, 1.4, 1.8]
STEP, PAD = 1 / 72, 100.0  # 20-min grid; days mirrored at each end


def kept(P, z: float = 0.0) -> np.ndarray:
    """Fraction kept at period(s) P for a signal whose random deviation is z (standard normal)."""
    x = np.log(np.maximum(np.asarray(P, float), 1e-9))
    return np.minimum(1.0, np.interp(x, np.log(P_KEPT), KEPT) * np.exp(z * np.interp(x, np.log(P_SCAT), np.log(SCAT))))


def removed(f: np.ndarray, z: float, step: float = STEP) -> np.ndarray:
    """The part of an evenly sampled signal that is taken away (only periods above 5 d)."""
    n = min(int(PAD / step), len(f) - 1)
    x = np.pad(f - f.mean(), n, mode="reflect")
    fr = np.fft.rfftfreq(len(x), step)
    with np.errstate(divide="ignore"):
        lost = 1 - kept(np.where(fr > 0, 1 / np.maximum(fr, 1e-12), 1e9), z)
    return np.fft.irfft(np.fft.rfft(x) * lost, len(x))[n:n + len(f)]


def weaken(d: dict, g: np.ndarray, s: np.ndarray, z: float) -> np.ndarray:
    """The signal s (inject.make_signal's grid g, parameters d) after PDCSAP-like loss. The star is simulated again without gaps."""
    sp = ss.random_spots(d["p_eq"], g[-1] + 1, d["spot_seed"], d["shear"], d["decay_d"], d["n_spots"], 3e-4, d["minlat"], d["maxlat"])
    t = np.arange(0, g[-1] + STEP, STEP)
    f = ss.spot_flux(sp, t, d["p_eq"], d["shear"], d["incl"])
    f0 = ss.spot_flux(sp, g[::25], d["p_eq"], d["shear"], d["incl"])
    k, c = np.polyfit(f0, s[::25], 1)  # s is an exact straight line in f0
    if np.abs(k * f0 + c - s[::25]).max() > 1e-6 * np.ptp(s):
        raise RuntimeError("the signal could not be simulated again")
    return s - np.interp(g, t, removed(k * f, z))


def signal(tic: int, k: int, p_max: float, tobs: np.ndarray) -> tuple:
    """Step 2's signal k of a star, and its weakened version: (parameters, grid, full, weakened)."""
    d, g, s = inj.make_signal(np.random.default_rng([pl.SEED, tic, k]), p_max, tobs)
    d["kept_z"] = float(np.random.default_rng([pl.SEED, tic, k, 3]).standard_normal())
    d["kept_at_label"] = float(kept(d["label_period"], d["kept_z"]))
    return d, g, s, weaken(d, g, s, d["kept_z"])


def load(tic: int) -> tuple:
    """Pieces of both fluxes in days from the first cadence, and all observed times (as pilot.one)."""
    import pickle
    d = pickle.load(open(pl.LC / f"{tic}.pkl", "rb"))
    t0 = min(s["t"][0] for k in pl.FLUXES for s in d[k])
    for k in pl.FLUXES:
        d[k] = sorted((dict(s, t=s["t"] - t0) for s in d[k]), key=lambda s: s["t"][0])
    return d, np.unique(np.concatenate([s["t"] for k in pl.FLUXES for s in d[k]]))


def measured(tic: int) -> list:
    """Intended and measured strength of every signal of one star with a label of 8-30 d; per sector, as kepler_measure.py does."""
    import coverage as cov
    from kepler_measure import amp
    d, tobs = load(tic)
    p_max, out = float(cov.searchable_range(*inj.light_curve(d["sap"]))["p_max"]), []
    for k in range(1, 7):
        par, g, s = inj.make_signal(np.random.default_rng([pl.SEED, tic, k]), p_max, tobs)
        P = par["label_period"]
        if not 8 <= P <= 30:
            continue
        par, g, s, w = signal(tic, k, p_max, tobs)
        a = [np.sqrt(np.mean([amp(q["t"], np.interp(q["t"], g, x), [P])[0] ** 2 for q in d["pdcsap"]])) for x in (s, w)]
        out.append(dict(tic=tic, k=k, P=P, decay_d=par["decay_d"], intended=par["kept_at_label"], measured=a[1] / a[0]))
    return out


def check() -> None:
    t = np.arange(0, 400, STEP)
    print("sine waves (period, intended, measured):")
    for P in (3, 6.5, 8, 10, 12, 16, 22, 29, 40):
        for z in (0, -1):
            f = np.sin(2 * np.pi * t / P)
            m = np.std((f - removed(f, z))[7200:-7200]) / np.std(f[7200:-7200])
            assert abs(m / kept(P, z) - 1) < 0.03, (P, z, m, float(kept(P, z)))
            print(f"  {P:5} {float(kept(P, z)):.3f} {m:.3f}", end="" if z == 0 else "\n")
    q = pd.read_csv(pl.HERE / "step2_stars.csv")
    tics = [int(x) for x in q[q.group.eq("many")].sample(60, random_state=3).tic]
    with ProcessPoolExecutor(5, initializer=determinism.init_worker) as ex:
        r = pd.DataFrame([x for y in ex.map(measured, tics) for x in y])
    r["ratio"] = r.measured / r.intended
    print(r.groupby(pd.cut(r.P, [8, 12, 16, 24, 30])).agg(n=("ratio", "size"), intended=("intended", "median"), measured=("measured", "median"), ratio=("ratio", "median"), lo=("ratio", lambda x: x.quantile(.16)), hi=("ratio", lambda x: x.quantile(.84))).round(3).to_string())
    print(f"{len(r)} spot signals, median measured / intended {r.ratio.median():.3f}")
    r.to_csv(pl.MAIN / "runs" / "p139c_check.csv", index=False)
    assert len(r) >= 40 and abs(r.ratio.median() - 1) < 0.10


if __name__ == "__main__":
    check()
