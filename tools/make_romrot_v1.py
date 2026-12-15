"""romrot_v1: the Roman rotator development set on physical spots (P34 rebuild, 2026-12-14).

What changed from romrot_v0
---------------------------
v0 drew each star's spot signal from a celerite2 ``RotationTerm`` Gaussian process with spot lifetimes set in rotations,
so its fastest stars' spots lived hours (on hold, never scored). v1 emerges real spots with butterpy through
``spot_sim.butterpy_spots`` and turns them into flux with ``spot_sim.spot_flux``, as the noise-free experiment (P77) did:

- **Constant spot count.** ``spot_sim.SPOTS_AT_ONCE`` spots present on average at every period and lifetime, so the
  SMARTS artefact of spot counts growing with period (P81) cannot return.
- **Growth >= 2 d.** Growth time is max(2 d, decay / 5) (the SMARTS rule, kept by Rae for P77).
- **Lifetime.** Each star draws a lifetime in rotations from v0's per-type prior (``TYPE_PRIORS[type]['tau_P']``) and a
  floor in days, log-uniform in ``DECAY_FLOOR_DAYS``. The decay time is the longer of the two: fast rotators' spots live
  days (AB Dor, Speedy Mic, GJ 65), not a fixed number of rotations, and the decay can never fall below the growth.
  ``lifetime_set_in`` records which one won.
- **Amplitude.** Each star keeps v0's target Rvar (Kepler-band prior x 0.7 for F146). It is reached by scaling the spot
  areas (``area_scale``), never the number of spots. The scale makes the noise-free 71-d season's Rvar equal the target,
  so amplitude has no trend with period by construction (the Kepler-band priors are themselves measured over finite
  spans). Scaling on a long run instead was tried: a season then holds few rotations of a slow star, and its Rvar fell
  to 0.69 of the target at 23-35 d (vs 1.00 at 0.1-1 d), a period trend. The long run's Rvar is kept as a diagnostic.
- **Geometry.** Inclination is isotropic (cos i uniform), spot latitudes are filled evenly between MINLAT and MAXLAT
  in both hemispheres (butterpy, no butterfly), shear as v0.

Kept from v0, unchanged: the 27 type x period cells, 100 dev + 25 holdout stars per cell, the seeds (each v1 star has
the seed, and so the period, shear, latitudes, target Rvar, noise scatter and neighbours, of the v0 star with that seed,
which pairs the two sets star by star), the 71-d season grid, WG6-improved noise with the 1.3 ppt floor, blending from
Penny+2019, the three magnitudes (same spots and neighbours, different noise), and the holdout having no dataset string.

Dataset strings (``benchmarks/scorecard.py``): ``romrot_v1_m<17|19|21>``, ``romrot_quick_v1_m<k>``, ``romrot_beyond_v1_m<k>``.
Light curves are regenerated from ``datasets/romrot_v1.csv``; nothing else is stored.

CLI
---
    python tools/make_romrot_v1.py --build             # ~25 min at 3 workers; writes datasets/romrot_v1.csv
    python tools/make_romrot_v1.py --build --check     # rebuilds and compares with the committed file
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "claude_files"), str(ROOT / "tools")]
import determinism  # noqa: E402

if __name__ == "__main__":
    determinism.pin_blas_threads()

import numpy as np  # noqa: E402

import make_roman_rotators as mr  # noqa: E402
import spot_sim as ss  # noqa: E402
from evaluation import active_band_period_range  # noqa: E402

VERSION = "romrot_v1"
MANIFEST = ROOT / "datasets" / "romrot_v1.csv"
MAGS = mr.ROMROT_MAGS
SEED = mr.ROMROT_SEED
N_DEV, N_HOLDOUT, N_QUICK = mr.ROMROT_N_DEV, mr.ROMROT_N_HOLDOUT, mr.ROMROT_N_QUICK
REACH_DAYS = mr.REACH_DAYS

MIN_GROW_DAYS = 2.0                 # spots take at least 2 d to grow (Rae, 2026-12-14; Weber+2023, Norton+2017)
DECAY_FLOOR_DAYS = (3.0, 20.0)      # per-star floor on the decay time, log-uniform: GJ 65 ~3 d, Speedy Mic >5 d, AB Dor 10-20 d
LONG_CYCLES = 200                   # long noise-free run for the diagnostics and the amplitude scale: >= this many rotations
LONG_LIFETIMES = 10                 # ... and >= this many decay times
LONG_SAMPLES_PER_P = 60
# Columns computed from light curves are stored to 10 significant digits. Unrounded, a rebuild in another process differed in the
# last bits of one p_best_achievable in 92 rows checked (an ACF peak refined by a parabola; numpy's float reductions depend on
# memory alignment, as in T14), which broke --check. Light curves use the stored area_scale, so they are bit-identical either way.
STORE_DIGITS = 10


def _store(x):
    """Round a float to STORE_DIGITS significant digits (NaN, inf and non-floats unchanged)."""
    if isinstance(x, (float, np.floating)) and np.isfinite(x) and x != 0:
        return float(f"{x:.{STORE_DIGITS - 1}e}")
    return x


def grow_days(decay_days: float) -> float:
    """Spot growth time: max(2 d, decay / 5), as in SMARTS and P77."""
    return max(MIN_GROW_DAYS, decay_days / 5.0)


def season_grid() -> np.ndarray:
    """The 71-d F146 season (8,450 points at 12.1 min), never read from the drive: bit-identical everywhere."""
    return np.arange(mr.SEASON_POINTS) * mr.CADENCE_DAYS


def draw_row(split: str, ic: int, j: int, cell: tuple) -> dict:
    """Truth parameters of one star (no light-curve quantities). The v0 draws come first, from the same stream."""
    st, b = cell
    seed = SEED[split] + ic * 1000 + j
    rng = np.random.default_rng([seed, 0])
    p = mr.draw_params(st, rng, p_bin=b, f146=19.0)               # identical to the v0 star with this seed
    scatter, fn = float(10 ** rng.normal(0, mr.SIGMA_STAR_SCATTER_DEX)), mr.neighbour_flux(rng)
    r3 = np.random.default_rng([seed, 3])                         # v1-only draws: a new stream, so v0's are untouched
    incl = float(np.degrees(np.arccos(r3.uniform(0.0, 1.0))))
    floor = float(np.exp(r3.uniform(*np.log(DECAY_FLOOR_DAYS))))
    P = p["P_eq"]
    by_rot = p["tau_spot_P"] * P
    decay = max(by_rot, floor)
    r = dict(star_id=f"romrot1-{seed}", seed=seed, eval_set=split, quick=split == "dev" and j < N_QUICK,
             stype=st, p_bin=f"{b[0]:g}-{b[1]:g}", P_eq=P, beyond_reach=P > REACH_DAYS,
             shear=p["shear"], minlat=p["minlat"], maxlat=p["maxlat"], incl_deg=incl,
             tau_rot_drawn=p["tau_spot_P"], decay_floor_days=floor, decay_days=decay, decay_rot=decay / P,
             grow_days=grow_days(decay), lifetime_set_in="rotations" if by_rot >= floor else "days",
             spots_at_once=ss.SPOTS_AT_ONCE, rvar_kep_mmag=p["rvar_kep_mmag"], rvar_f146_mmag=p["rvar_f146_mmag"],
             sigma_scatter=scatter)
    for m in MAGS:
        r[f"f_blend_m{m}"] = mr.blend_fraction(m, fn)
    for m in MAGS:
        r[f"sigma_mmag_m{m}"] = float(mr.noise_mmag(m, scatter))
    return r


def spots(row, duration: float = mr.SEASON_DAYS) -> ss.SpotSet:
    """The star's spots covering 0 <= t <= duration, at unit area scale. Longer runs extend the same spots (same seed)."""
    return ss.butterpy_spots(float(row["P_eq"]), float(duration), int(row["seed"]), shear=float(row["shear"]),
                             decay_rot=float(row["decay_rot"]), spots_at_once=float(row["spots_at_once"]),
                             minlat_deg=float(row["minlat"]), maxlat_deg=float(row["maxlat"]), butterfly=False,
                             grow_days=float(row["grow_days"]))


def raw_flux(row, s: ss.SpotSet, t: np.ndarray) -> np.ndarray:
    """Relative flux change (<= 0) of spots ``s`` at times ``t``, before the area scale."""
    return ss.spot_flux(s, t, float(row["P_eq"]), float(row["shear"]), float(row["incl_deg"]))


def rvar_mmag(x: np.ndarray) -> float:
    """5-95% range x 1000 (v0's convention: relative flux in ppt, quoted as mmag)."""
    return float(1000 * np.subtract(*np.percentile(x, [95, 5])))


def romrot_signal(row, t: np.ndarray | None = None) -> np.ndarray:
    """Noise-free, undiluted relative flux - 1 on the season grid (default) or ``t`` within it."""
    t = season_grid() if t is None else np.asarray(t, float)
    return float(row["area_scale"]) * raw_flux(row, spots(row, max(mr.SEASON_DAYS, float(t[-1]))), t)


def make_romrot(row, f146: int) -> mr.RomanRotator:
    """Light curve of one romrot_v1 row at one of MAGS: v0's noise and dilution applied to the spot signal."""
    if int(f146) not in MAGS:
        raise ValueError(f"f146 must be one of {MAGS}, got {f146}")
    t = season_grid()
    sig = romrot_signal(row, t)
    fb, sn = float(row[f"f_blend_m{f146}"]), float(row[f"sigma_mmag_m{f146}"])
    rng = np.random.default_rng([int(row["seed"]), 2, int(f146)])
    rel = np.clip(1.0 + fb * sig, 1e-3, None)
    mag = -2.5 * np.log10(rel) + rng.normal(0.0, sn / 1000.0, t.size)
    flux = 10 ** (-0.4 * (mag - np.median(mag))) - 1.0
    P = float(row["P_eq"])
    prange = active_band_period_range(P, float(row["shear"]), float(row["minlat"]), float(row["maxlat"]))
    return mr.RomanRotator(time=t, flux=flux, true_period=P, star_id=str(row["star_id"]),
                           params=dict(period=P, period_range=prange, f146=int(f146), seed=int(row["seed"]),
                                       sectors=[1], n_sectors=1))


def long_duration(row) -> float:
    return max(LONG_CYCLES * float(row["P_eq"]), LONG_LIFETIMES * float(row["decay_days"]), mr.SEASON_DAYS)


def light_curve_columns(row) -> dict:
    """Amplitude scale, realised Rvar and the never-scored period diagnostics, from one long noise-free run.

    area_scale: target Rvar / Rvar of the noise-free season at unit area. rvar_season_mmag: the season's Rvar after
    scaling (= the target). rvar_long_mmag: the long run's Rvar at the same scale (larger for slow stars).
    p_best_achievable: ACF period of the long run (the same spots, continued). p_season_noisefree: ACF period of the
    season without noise. Both search 0.7 P_lo to 1.4 P_hi of the active band; NaN when there is no interior peak or
    (season only) P_lo > 35.5 d. p_visible*: spot_sim.visible_spot_period on the season.
    """
    P = float(row["P_eq"])
    p_lo, p_hi = active_band_period_range(P, float(row["shear"]), float(row["minlat"]), float(row["maxlat"]))
    lo, hi = 0.7 * p_lo, 1.4 * min(p_hi, 10 * P)
    L = long_duration(row)
    s_long = spots(row, L)
    dt = P / LONG_SAMPLES_PER_P
    tl = np.arange(int(L / dt)) * dt
    fl = raw_flux(row, s_long, tl)
    ts = season_grid()
    s_season = spots(row)
    fs = raw_flux(row, s_season, ts)
    rv_season = rvar_mmag(fs)
    scale = float(row["rvar_f146_mmag"]) / rv_season if rv_season > 0 else float("nan")
    out = dict(n_spots_season=len(s_season), spots_present=ss.spots_present(s_season, ts),
               long_days=L, area_scale=scale, rvar_long_mmag=rvar_mmag(fl) * scale, rvar_season_mmag=rv_season * scale,
               covering_peak=float(np.max(ss.covering_fraction(s_season, ts)) * scale),
               p_best_achievable=mr._acf_peak(fl, dt, lo, hi), p_season_noisefree=float("nan"))
    if p_lo <= REACH_DAYS:
        out["p_season_noisefree"] = mr._acf_peak(fs, mr.CADENCE_DAYS, lo, min(hi, REACH_DAYS))
    vis = ss.visible_spot_period(s_season, ts, P, float(row["shear"]), float(row["incl_deg"]))
    out.update(p_visible=vis["p_visible"], p_visible_lo=vis["p_visible_lo"], p_visible_hi=vis["p_visible_hi"])
    return {k: _store(v) for k, v in out.items()}


def _full_row(args) -> dict:
    r = draw_row(*args)
    r.update(light_curve_columns(r))
    r["generator_version"] = VERSION
    return r


def row_args(n_dev: int = N_DEV, n_holdout: int = N_HOLDOUT) -> list:
    """(split, cell index, star index, cell) for every star, dev then holdout, in cell order (v0's order)."""
    return [(split, ic, j, cell) for split, n in (("dev", n_dev), ("holdout", n_holdout))
            for ic, cell in enumerate(mr.romrot_cells()) for j in range(n)]


def build(n_dev: int = N_DEV, n_holdout: int = N_HOLDOUT, n_workers: int = 1):
    """The romrot_v1 table. Deterministic: each row depends only on its own seed, whatever the number of workers."""
    import pandas as pd
    args = row_args(n_dev, n_holdout)
    if n_workers <= 1:
        rows = [_full_row(a) for a in args]
    else:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(n_workers, initializer=determinism.init_worker) as ex:
            rows = list(ex.map(_full_row, args, chunksize=8))
    return pd.DataFrame(rows)


def load():
    """datasets/romrot_v1.csv with floats read back exactly (needed for bit-identical light curves)."""
    import pandas as pd
    return pd.read_csv(MANIFEST, float_precision="round_trip")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--build", action="store_true", help="write datasets/romrot_v1.csv (or --out)")
    ap.add_argument("--check", action="store_true", help="with --build: compare with the committed file, write nothing")
    ap.add_argument("--out", default=None)
    ap.add_argument("--n-workers", type=int, default=3)
    a = ap.parse_args(argv)
    if not a.build:
        ap.error("nothing to do: pass --build")
    df = build(n_workers=a.n_workers)
    text = df.to_csv(index=False)
    out = Path(a.out or MANIFEST)
    if a.check:
        ok = out.exists() and out.read_text() == text
        msg = "ok"
        if not ok and out.exists():
            old, new = out.read_text().splitlines(), text.splitlines()
            bad = [i for i, (a, b) in enumerate(zip(old, new)) if a != b]
            msg = f"DIFFERS: {len(bad)} rows (+{abs(len(old) - len(new))} length), first at line {bad[0] + 1 if bad else '-'}"
        print(f"{out}: {msg}")
        return 0 if ok else 1
    tmp = Path(str(out) + ".tmp")
    tmp.write_text(text)
    tmp.replace(out)
    print(f"wrote {len(df)} stars -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
