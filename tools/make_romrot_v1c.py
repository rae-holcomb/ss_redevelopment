"""romrot_v1c: romrot_v1b with a cap on spot coverage and a second lifetime mode for slow rotators (P96, 2026-12-15).

What changed from romrot_v1b
----------------------------
1. **Coverage cap** (Rae, 2026-12-15). At fixed Rvar the spot area needed grows as sqrt(N) with the spot count N, which Rae
   keeps log-uniform in 3-100. v1b giants (large Rvar prior) therefore reached a peak spot coverage with median 22%, 90th
   percentile 70% and maximum 333%; 18% were above 50%, where the small-spot formula no longer means anything. Every other type
   stays at or below 43%. v1c keeps the season's peak coverage (``covering_peak``) at or below ``COVERAGE_CAP`` = 50%: a star
   above it gets a new amplitude, drawn from its type's Rvar prior truncated at the largest value its spots allow (equivalent to
   rejection sampling; clipping to the cap would pile stars up at exactly 50%). ``area_scale`` scales with it. Spot count, spot geometry, lifetimes and noise are untouched. In practice only giants are capped.
   ``rvar_f146_drawn_mmag`` keeps the drawn Rvar, ``rvar_f146_mmag`` is the amplitude actually simulated (equal to
   ``rvar_season_mmag``), ``cap_factor`` (<= 1) is the ratio, ``coverage_capped`` flags it.
2. **Lifetime mode** ``lifetime_mode`` (column). ``rotations`` is v1b's rule: the per-type draw (``tau_rot_drawn``) is a target
   tau_ACF of ``tau_rot_drawn`` rotations, so a slow rotator's spots live longer in days in proportion to P. ``days`` holds the
   lifetime constant in days beyond ``P_SLOW_DAYS`` = 10 d: the target tau_ACF is ``tau_rot_drawn * P_SLOW_DAYS`` days (the
   value the star would have if it rotated in 10 d). Giles+2017 Fig. 5 (digitised in P85) shows the same tau_AR in days at 10 and
   20 d (K median 73 vs 69 d), and Basri+2022 Sec. 3.2 find lifetimes roughly constant in days (50-250 d). Stars at P <= 10 d
   are identical in both modes. At 20 d the days mode halves the lifetime, at 35 d it divides it by 3.5.
   Everything after the target (inversion to a decay time, the 3-20 d floor, growth) is v1b's.

Table layout: one row per star in ``rotations`` mode (star_id ``romrot1c-<seed>``) plus, for every star with P > 10 d, a second
row on the same seed in ``days`` mode (``romrot1c-<seed>d``). Same seed, geometry, spot count, noise stream and blending, so
the two light curves differ only by lifetime (and by the cap factor, which depends on the realised spots). v1b's rows are
reproduced by the ``rotations`` rows except where the cap acts.

Dataset strings (``benchmarks/scorecard.py``): ``romrot[_quick|_beyond]_v1c_m<17|19|21>`` (all stars, ``rotations`` mode) and
``romrot[_quick|_beyond]_v1c_days_m<k>`` (the slow stars only, ``days`` mode).

CLI
---
    python tools/make_romrot_v1c.py --build             # ~40 min at 3 workers; writes datasets/romrot_v1c.csv
    python tools/make_romrot_v1c.py --build --check     # rebuilds and compares with the committed file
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

import make_romrot_v1 as v1  # noqa: E402
import make_romrot_v1b as v1b  # noqa: E402

VERSION = "romrot_v1c"
MANIFEST = ROOT / "datasets" / "romrot_v1c.csv"
MAGS, SEED, REACH_DAYS = v1.MAGS, v1.SEED, v1.REACH_DAYS
N_DEV, N_HOLDOUT, N_QUICK = v1.N_DEV, v1.N_HOLDOUT, v1.N_QUICK
COVERAGE_CAP = 0.5      # ceiling on the season's peak spot coverage (fraction of the projected disc); v1b giants reached 3.3
P_SLOW_DAYS = 10.0      # "slow" starts here: Giles+2017 tau_AR is constant in days from 10 d (see the module docstring)
MODES = ("rotations", "days")

# Re-exported: light curves are built the same way from the row (decay_days, grow_days, area_scale, ...).
spots, raw_flux, romrot_signal, make_romrot, season_grid, rvar_mmag, grow_days = (
    v1b.spots, v1b.raw_flux, v1b.romrot_signal, v1b.make_romrot, v1b.season_grid, v1b.rvar_mmag, v1b.grow_days)


def draw_row(split: str, ic: int, j: int, cell: tuple, mode: str = "rotations") -> dict:
    """v1b's row for this star, with the lifetime recomputed in ``days`` mode (only valid for P > P_SLOW_DAYS)."""
    r = v1b.draw_row(split, ic, j, cell)
    P = r["P_eq"]
    out = {k: v for k, v in r.items()}
    out["star_id"] = f"romrot1c-{r['seed']}"
    if mode == "days":
        if not P > P_SLOW_DAYS:
            raise ValueError(f"days mode only applies to P > {P_SLOW_DAYS} d, got {P}")
        target = r["tau_rot_drawn"] * P_SLOW_DAYS
        d_acf, ok = v1b.decay_for_tau_acf(target, P, r["shear"], r["minlat"], r["maxlat"])
        decay = max(d_acf, r["decay_floor_days"])
        out.update(star_id=out["star_id"] + "d", tau_acf_target_rot=target / P, tau_acf_target_days=target,
                   decay_acf_days=d_acf, acf_target_reachable=ok, decay_days=decay, decay_rot=decay / P,
                   grow_days=grow_days(decay), lifetime_set_in="acf" if d_acf >= r["decay_floor_days"] else "days",
                   tau_acf_predicted_days=v1b._round(
                       v1b.tau_acf_of_decay(decay, P, r["shear"], r["minlat"], r["maxlat"]), v1b.TAU_DIGITS))
    out["lifetime_mode"] = mode
    return out


def redrawn_rvar(row: dict, max_factor: float) -> float:
    """F146 Rvar for a star whose first draw breaks the cap: the type's lognormal prior truncated at the largest Rvar its spots
    allow (drawn * max_factor). Same distribution as rejection sampling, so nothing piles up at the cap. Both lifetime modes of a
    star use the same uniform deviate."""
    from scipy.stats import truncnorm
    median_kep, dex = v1.mr.TYPE_PRIORS[row["stype"]]["rvar_kep"]
    mu = np.log10(median_kep * v1.mr.F146_AMP_FACTOR)
    hi = (np.log10(float(row["rvar_f146_mmag"]) * max_factor) - mu) / dex
    u = np.random.default_rng([int(row["seed"]), 96]).uniform()
    return float(10 ** (mu + dex * truncnorm.ppf(u, -np.inf, hi)))


def apply_cap(row: dict, cols: dict) -> dict:
    """Light-curve columns with the coverage cap applied: area_scale and the Rvar and coverage columns scale together."""
    peak = float(cols["covering_peak"])
    f = 1.0
    if peak > COVERAGE_CAP:
        f = redrawn_rvar(row, COVERAGE_CAP / peak) / float(row["rvar_f146_mmag"])
    cols = dict(cols)
    for k in ("area_scale", "rvar_long_mmag", "rvar_season_mmag", "covering_peak"):
        cols[k] = v1._store(float(cols[k]) * f)
    cols.update(rvar_f146_drawn_mmag=float(row["rvar_f146_mmag"]), cap_factor=v1._store(f), coverage_capped=f < 1.0,
                rvar_f146_mmag=v1._store(float(row["rvar_f146_mmag"]) * f))
    return cols


def _full_row(args) -> dict:
    r = draw_row(*args)
    r.update(apply_cap(r, v1b.light_curve_columns(r)))
    r["generator_version"] = VERSION
    return r


def row_args(n_dev: int = N_DEV, n_holdout: int = N_HOLDOUT) -> list:
    """(split, cell index, star index, cell, mode): every star in rotations mode (v1's order), then P > P_SLOW_DAYS stars in days mode."""
    base = v1.row_args(n_dev, n_holdout)
    slow = [a + ("days",) for a in base if _period(a) > P_SLOW_DAYS]
    return [a + ("rotations",) for a in base] + slow


def _period(a) -> float:
    return float(v1.draw_row(*a[:4])["P_eq"])


def build(n_dev: int = N_DEV, n_holdout: int = N_HOLDOUT, n_workers: int = 1):
    """The romrot_v1c table. Deterministic: each row depends only on its own seed and mode, whatever the number of workers."""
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
    """datasets/romrot_v1c.csv with floats read back exactly (needed for bit-identical light curves)."""
    import pandas as pd
    return pd.read_csv(MANIFEST, float_precision="round_trip")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--build", action="store_true", help="write datasets/romrot_v1c.csv (or --out)")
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
            bad = [i for i, (x, y) in enumerate(zip(old, new)) if x != y]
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
