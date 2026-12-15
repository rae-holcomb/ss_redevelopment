"""P85 step 1: measure how a spot_sim star's spot decay time maps to Giles+2017's ACF e-folding time tau_ACF.

Noise-free butterpy stars (spot_sim.butterpy_spots + spot_flux), no pipeline runs. Four grids:

- A_period : P in 0.3-60 d x decay in rotations, growth = max(2 d, decay / 5) (the romrot_v1 rule), 20 spots, no shear.
- B_shear  : P = 10 d, shear 0.05-0.4 (A has shear 0).
- C_growth : P = 10 and 40 d, growth fixed at 2 d, decay / 2 or = decay (A has the v1 rule).
- D_count  : 3, 10, 50 and 100 spots present at once (A has 20), P = 1, 10, 30 d.

Each run: one long noise-free light curve (>= 150 rotations, >= 15 decay times, >= 365 d) sampled at P / 60, fitted with
Giles' Eq. 2 up to lag 2.5 P (tau_long). Runs that would hold over 3,000 spots are cut into independent segments
(each >= 10 rotations and >= 71 d) whose ACFs are averaged, weighted by variance x length; up to 5 consecutive 71-d windows of it, each fitted up to lag min(2.5 P, 35.5 d)
(tau_season: median and spread); light-curve shape: Giles' interpulse ratio B / A, the periodogram power at 2f over f,
the raw Rvar at unit spot area. Inclination isotropic, latitudes as v0 draws them; 3 seeds (2 in C).

Resumable: rows are appended to data/mapping.csv as they finish; a rerun skips finished configs.
    nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-15_p85-romrot-lifetimes/mapping.py   # ~20 min, 3 workers
"""
import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "claude_files"), str(ROOT / "tools")]
import determinism  # noqa: E402

if __name__ == "__main__":
    determinism.pin_blas_threads()
import numpy as np  # noqa: E402

import spot_sim as ss  # noqa: E402

OUT = HERE / "data" / "mapping.csv"
SEASON = 71.0
DECAYS = [0.3, 0.5, 0.75, 1, 1.5, 2, 3, 5, 7, 10, 15, 20, 30]


def configs():
    out = []

    def add(grid, P, drot, n=20.0, shear=0.0, grow="v1", seeds=3):
        for s in range(seeds):
            out.append(dict(grid=grid, P=P, decay_rot=drot, spots_at_once=n, shear=shear, grow_rule=grow, rep=s))
    for P in (0.3, 1, 3, 10, 20, 40, 60):
        for d in DECAYS:
            add("A_period", P, d)
    for sh in (0.05, 0.1, 0.2, 0.4):
        for d in DECAYS:
            add("B_shear", 10.0, d, shear=sh)
    for P in (10.0, 40.0):
        for g in ("2d", "half", "equal"):
            for d in DECAYS:
                add("C_growth", P, d, grow=g, seeds=2)
    for n in (3.0, 10.0, 50.0, 100.0):
        for P in (1.0, 10.0, 30.0):
            for d in (0.5, 1, 2, 3, 5, 10, 20):
                add("D_count", P, d, n=n)
    for i, c in enumerate(out):
        c["cid"] = i
        c["seed"] = 850000 + i
    return out


def grow_days(rule, decay):
    return {"v1": max(2.0, decay / 5.0), "2d": 2.0, "half": max(2.0, decay / 2.0), "equal": max(2.0, decay)}[rule]


def band_power(f, dt, f0, width=0.1):
    """Periodogram power summed within +-width x f0 of f0."""
    x = f - f.mean()
    p = np.abs(np.fft.rfft(x)) ** 2
    nu = np.fft.rfftfreq(len(x), dt)
    m = (nu > (1 - width) * f0) & (nu < (1 + width) * f0)
    return float(p[m].sum())


MAX_SPOTS_PER_SEGMENT = 3000  # butterpy slows down sharply with many spots, so long runs are cut into independent segments


def run(c):
    rng = np.random.default_rng([c["seed"], 1])
    incl = float(np.degrees(np.arccos(rng.uniform())))
    minlat = float(rng.uniform(0, 30))
    maxlat = float(rng.uniform(minlat + 5, 60))
    P, d = c["P"], c["P"] * c["decay_rot"]
    g = grow_days(c["grow_rule"], d)
    L = max(150 * P, 15 * d, 365.0)
    n_exp = ss.emergence_rate(c["spots_at_once"], g, d) * L
    k_seg = int(max(1, min(np.ceil(n_exp / MAX_SPOTS_PER_SEGMENT), L / max(10 * P, SEASON))))
    dt = P / 60.0
    m = int(2.5 * P / dt)
    acfs, w, seas, p1, p2, rv, n_sp, present = [], [], [], 0.0, 0.0, [], 0, np.nan
    nwin = int(SEASON / dt)
    for k in range(k_seg):
        Lk = L / k_seg
        s = ss.butterpy_spots(P, Lk, c["seed"] * 100 + k, shear=c["shear"], decay_rot=c["decay_rot"],
                              spots_at_once=c["spots_at_once"], minlat_deg=minlat, maxlat_deg=maxlat, butterfly=False,
                              grow_days=g)
        t = np.arange(int(Lk / dt)) * dt
        f = ss.spot_flux(s, t, P, c["shear"], incl)
        n_sp += len(s)
        if k == 0:
            present = ss.spots_present(s, t[t < SEASON])
        x = f - f.mean()
        acfs.append(ss.acf_even(f, min(m, len(f) - 2)))
        w.append(np.var(x) * len(x))  # segments weighted by variance x length, as one long ACF would
        if P <= SEASON / 2:
            for q in range(len(t) // nwin):
                if len(seas) < 5:
                    rs = ss.acf_efold_time(f[q * nwin:(q + 1) * nwin], dt, P, max_lag_days=SEASON / 2)
                    seas.append(rs["tau_acf"] if rs["ok"] else np.nan)
        p1 += band_power(f, dt, 1 / P)
        p2 += band_power(f, dt, 2 / P)
        rv.append(float(np.subtract(*np.percentile(f, [95, 5]))))
    mm = min(len(a) for a in acfs)
    acf = np.sum([a[:mm] * wi for a, wi in zip(acfs, w)], axis=0) / np.sum(w)
    acf = acf / acf[0]
    r = ss.fit_giles_acf(acf, dt, P)
    seas = np.array(seas, float)
    fin = np.isfinite(seas).any()
    return dict(c, incl_deg=incl, minlat=minlat, maxlat=maxlat, decay_days=d, grow_days=g, long_days=L, n_segments=k_seg,
                n_spots=n_sp, spots_present=present,
                tau_long=r["tau_acf"], p_acf_long=r["p_acf"], a_long=r["a"], b_long=r["b"], y0_long=r["y0"],
                rms_long=r["rms"], at_bound=r["at_bound"],
                tau_season_med=float(np.nanmedian(seas)) if fin else np.nan,
                tau_season_lo=float(np.nanmin(seas)) if fin else np.nan,
                tau_season_hi=float(np.nanmax(seas)) if fin else np.nan,
                n_seasons=int(np.isfinite(seas).sum()),
                harm2=p2 / p1 if p1 > 0 else np.nan, rvar_unit=float(np.median(rv)))


if __name__ == "__main__":
    cfg = configs()
    done = set()
    if OUT.exists():
        with open(OUT) as fh:
            done = {int(r["cid"]) for r in csv.DictReader(fh)}
    todo = [c for c in cfg if c["cid"] not in done]
    todo.sort(key=lambda c: -c["spots_at_once"] / c["decay_rot"])  # most spots first
    print(f"{len(cfg)} configs, {len(todo)} to run", flush=True)
    keys = None
    with ProcessPoolExecutor(3, initializer=determinism.init_worker) as ex:
        for i, row in enumerate(ex.map(run, todo, chunksize=1)):
            new = not OUT.exists()
            with open(OUT, "a", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(row))
                if new:
                    w.writeheader()
                w.writerow(row)
            if i % 50 == 0:
                print(i, row["grid"], row["P"], row["decay_rot"], row["spots_at_once"], f"tau/P={row['tau_long'] / row['P']:.2f}", flush=True)
    print("done")
