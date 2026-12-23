"""romrot_v2a: the Roman rotator development set drawn from broad, type-free parameter ranges (P104, Rae 2026-12-15).

There are no stellar types. Every parameter is drawn independently, from a range meant to cover and exceed what the
literature vouches for (comparison with McQuillan+2014: reports/2026-12-15_p96-romrot-v1c/README.md, Results 8):

- **Period** log-uniform 0.1-200 d, stratified within each split.
- **Amplitude** Kepler-band Rvar log-uniform from 0.05 mmag to the smaller of 500 mmag and the largest Rvar the star's own
  spots can produce with a peak coverage of 50%. The upper end is a *truncation* of the draw, so no star is clipped to the
  limit. F146 Rvar = 0.7 x Kepler band, as in v0-v1c. ``rvar_f146_max_mmag`` is the star's upper end.
- **Spot lifetime**: the e-folding time of each spot's area decay, drawn directly, log-uniform over 0.3-30 rotations for
  P >= 10 d and over 3-300 d for faster stars (where 0.3 rotations would be hours). Growth is max(2 d, decay / 5), as before.
  There is no inversion to a target ACF lifetime (v1b, v1c), so no unreachable targets and no runaway decay times; the
  ACF e-folding time each star ends up with is recorded (``tau_acf_predicted_days``, ``tau_acf_long_days``).
- **Shear** uniform -0.3 to +0.6 (negative = anti-solar). Not yet checked against measurements.
- **Spot latitude band**: two edges uniform in 0-80 deg, at least 5 deg apart. Not yet checked against measurements.
- **Spots at once** log-uniform 3-100 (Rae). **Inclination** isotropic.
- **Noise and blending** as v0-v1c; every star exists at F146 17, 19 and 21.

Flux, noise and the light-curve diagnostics are v1's / v1b's code, unchanged.

Dataset strings (``benchmarks/scorecard.py``): ``romrot_v2a_m<17|19|21>`` (dev, P <= 35.5 d), ``romrot_quick_v2a_m<k>`` (every 10th
of them), ``romrot_beyond_v2a_m<k>`` (dev, P > 35.5 d). The holdout has no dataset string.

CLI
---
    python tools/make_romrot_v2a.py --build             # writes datasets/romrot_v2a.csv; resumable (re-run after a kill)
    python tools/make_romrot_v2a.py --build --check     # rebuilds from scratch and compares with the committed file
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "claude_files"), str(ROOT / "tools")]
import determinism  # noqa: E402

if __name__ == "__main__":
    determinism.pin_blas_threads()

import numpy as np  # noqa: E402

import make_roman_rotators as mr  # noqa: E402
import make_romrot_v1 as v1  # noqa: E402
import make_romrot_v1b as v1b  # noqa: E402

VERSION = "romrot_v2a"
MANIFEST = ROOT / "datasets" / "romrot_v2a.csv"
PARTIAL = ROOT / "runs" / "romrot_v2a_build.jsonl"   # finished rows of an interrupted build
MAGS, REACH_DAYS = v1.MAGS, v1.REACH_DAYS
SEED = {"dev": 20_000_000, "holdout": 21_000_000,
        "train": 22_000_000, "validation": 23_000_000,   # from here on: ranker stars (tools/roman_ranker), never in this set's table
        "ranker_test": 26_000_000}   # 24 M and 25 M: tools/roman_ranker/unseen.py
N_DEV, N_HOLDOUT = 3000, 750
QUICK_EVERY = 10

P_RANGE = (0.1, 200.0)
P_BIN_EDGES = (0.1, 0.3, 1, 3, 10, 35.5, 70, 200)   # for reporting only
RVAR_KEP_RANGE = (0.05, 500.0)
COVERAGE_CAP = 0.5
DECAY_ROT = (0.3, 30.0)
DECAY_SLOW_FROM = 10.0                              # below this period the decay range is fixed in days (3-300 d)
SHEAR_RANGE = (-0.3, 0.6)
LAT_MAX, LAT_MIN_WIDTH = 80.0, 5.0
SPOTS_AT_ONCE_RANGE = v1b.SPOTS_AT_ONCE_RANGE

# Re-exported: light curves are built from the row exactly as in v1.
spots, raw_flux, romrot_signal, make_romrot, season_grid, rvar_mmag, grow_days = (
    v1.spots, v1.raw_flux, v1.romrot_signal, v1.make_romrot, v1.season_grid, v1.rvar_mmag, v1.grow_days)


def _loguniform(lo: float, hi: float, u: float) -> float:
    return float(lo * (hi / lo) ** u)


def p_bin(P: float) -> str:
    e = P_BIN_EDGES
    k = int(np.clip(np.searchsorted(e, P, side="right") - 1, 0, len(e) - 2))
    return f"{e[k]:g}-{e[k + 1]:g}"


def _tau_acf_predicted(decay: float, P: float, shear: float, minlat: float, maxlat: float) -> float:
    """Diagnostic only; NaN where the e-folding fit does not converge (some extreme shears)."""
    try:
        return v1b._round(v1b.tau_acf_of_decay(decay, P, shear, minlat, maxlat), v1b.TAU_DIGITS)
    except RuntimeError:
        return float("nan")


def draw_row(split: str, j: int, n: int | None = None) -> dict:
    """Truth parameters of one star. ``rvar_u`` is the amplitude's quantile; the amplitude itself needs the star's spots.
    ``n``: stars in the split, for the period strata; required for the ranker splits ("train", "validation", "ranker_test")."""
    if n is None:
        n = {"dev": N_DEV, "holdout": N_HOLDOUT}[split]
    seed = SEED[split] + j
    rng = np.random.default_rng([seed, 0])
    P = _loguniform(*P_RANGE, (j + rng.uniform()) / n)
    scale = max(P, DECAY_SLOW_FROM)
    decay = v1._store(_loguniform(DECAY_ROT[0] * scale, DECAY_ROT[1] * scale, rng.uniform()))
    shear = float(rng.uniform(*SHEAR_RANGE))
    while True:
        minlat, maxlat = sorted(rng.uniform(0.0, LAT_MAX, 2))
        if maxlat - minlat >= LAT_MIN_WIDTH:
            break
    incl = float(np.degrees(np.arccos(rng.uniform())))
    n_spots = _loguniform(*SPOTS_AT_ONCE_RANGE, rng.uniform())
    rvar_u = float(rng.uniform())
    scatter, fn = float(10 ** rng.normal(0, mr.SIGMA_STAR_SCATTER_DEX)), mr.neighbour_flux(rng)
    r = dict(star_id=f"romrot2-{seed}", seed=seed, eval_set=split, quick=split == "dev" and j % QUICK_EVERY == 0,
             p_bin=p_bin(P), P_eq=P, beyond_reach=P > REACH_DAYS,
             shear=shear, minlat=float(minlat), maxlat=float(maxlat), incl_deg=incl,
             decay_days=decay, decay_rot=decay / P, grow_days=grow_days(decay),
             tau_acf_predicted_days=_tau_acf_predicted(decay, P, shear, minlat, maxlat),
             spots_at_once=n_spots, rvar_u=rvar_u, sigma_scatter=scatter)
    for m in MAGS:
        r[f"f_blend_m{m}"] = mr.blend_fraction(m, fn)
    for m in MAGS:
        r[f"sigma_mmag_m{m}"] = float(mr.noise_mmag(m, scatter))
    return r


def set_amplitude(row: dict, cols: dict, nominal: float) -> dict:
    """Draw the star's Rvar below its coverage limit and rescale the columns computed at the ``nominal`` F146 Rvar."""
    lo, hi = (x * mr.F146_AMP_FACTOR for x in RVAR_KEP_RANGE)
    peak = float(cols["covering_peak"])
    if peak > 0:
        hi = min(hi, nominal * COVERAGE_CAP / peak)
    rvar = v1._store(_loguniform(min(lo, hi), hi, row["rvar_u"]))
    f = rvar / nominal
    cols = dict(cols)
    for k in ("area_scale", "rvar_long_mmag", "rvar_season_mmag", "covering_peak"):
        cols[k] = v1._store(float(cols[k]) * f)
    cols.update(rvar_kep_mmag=v1._store(rvar / mr.F146_AMP_FACTOR), rvar_f146_mmag=rvar, rvar_f146_max_mmag=v1._store(hi))
    return cols


def full_row(args) -> dict:
    r = draw_row(*args)
    nominal = 1.0
    cols = v1b.light_curve_columns(dict(r, rvar_f146_mmag=nominal))
    r.update(set_amplitude(r, cols, nominal))
    r["generator_version"] = VERSION
    return r


def row_args(n_dev: int = N_DEV, n_holdout: int = N_HOLDOUT) -> list:
    return [(split, j) for split, n in (("dev", n_dev), ("holdout", n_holdout)) for j in range(n)]


def build(args: list, n_workers: int = 1, partial: Path | None = None):
    """Rows for ``args``. With ``partial``, each finished row is appended there and a re-run skips it."""
    import pandas as pd
    done = {}
    if partial is not None and partial.exists():
        for line in partial.read_text().splitlines():
            try:
                r = json.loads(line)
            except json.JSONDecodeError:   # a kill mid-write leaves one short line
                continue
            done[r["star_id"]] = r
    sid = lambda a: f"romrot2-{SEED[a[0]] + a[1]}"  # noqa: E731
    todo = [a for a in args if sid(a) not in done]
    # slowest stars are the fastest rotators (many samples in the long run): interleave them so workers stay balanced
    todo.sort(key=lambda a: (a[1] % 37, a))
    fh = None
    if partial is not None:
        partial.parent.mkdir(parents=True, exist_ok=True)
        fh = partial.open("a")
        fh.write("\n")
    t0 = time.time()

    def take(k, r):
        done[r["star_id"]] = r
        if fh is not None:
            fh.write(json.dumps(r, default=lambda x: x.item()) + "\n")
            fh.flush()
            if k % 50 == 0 or k == len(todo):
                print(f"{k}/{len(todo)} rows, {(time.time() - t0) / 60:.1f} min", flush=True)

    if n_workers <= 1:
        for k, a in enumerate(todo, 1):
            take(k, full_row(a))
    else:
        from concurrent.futures import ProcessPoolExecutor, as_completed
        with ProcessPoolExecutor(n_workers, initializer=determinism.init_worker) as ex:
            for k, f in enumerate(as_completed([ex.submit(full_row, a) for a in todo]), 1):
                take(k, f.result())
    if fh is not None:
        fh.close()
    return pd.DataFrame([done[sid(a)] for a in args])


def load():
    """datasets/romrot_v2a.csv with floats read back exactly (needed for bit-identical light curves)."""
    import pandas as pd
    return pd.read_csv(MANIFEST, float_precision="round_trip")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--build", action="store_true", help="write datasets/romrot_v2a.csv (or --out)")
    ap.add_argument("--check", action="store_true", help="with --build: rebuild from scratch, compare, write nothing")
    ap.add_argument("--out", default=None)
    ap.add_argument("--n-workers", type=int, default=3)
    a = ap.parse_args(argv)
    if not a.build:
        ap.error("nothing to do: pass --build")
    df = build(row_args(), a.n_workers, None if a.check else PARTIAL)
    text = df.to_csv(index=False)
    out = Path(a.out or MANIFEST)
    if a.check:
        ok = out.exists() and out.read_text() == text
        print(f"{out}: {'ok' if ok else 'DIFFERS'}")
        return 0 if ok else 1
    tmp = Path(str(out) + ".tmp")
    tmp.write_text(text)
    tmp.replace(out)
    PARTIAL.unlink(missing_ok=True)
    print(f"wrote {len(df)} stars -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
