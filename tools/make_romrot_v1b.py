"""romrot_v1b: romrot_v1 with spot lifetimes calibrated to Giles+2017's ACF e-folding time (P85, 2026-12-15).

What changed from romrot_v1
---------------------------
v1 drew each star's lifetime in rotations from v0's per-type prior (Giles, Collier Cameron & Haywood 2017) and used it as
the e-folding time of each spot's area decay. Giles' lifetimes are something else: tau_AR, the e-folding time of the
light curve's ACF envelope, fitted with their Eq. 2 up to a lag of 2.5 P. On spot_sim stars the two differ by a factor that
depends on the lifetime itself (reports/2026-12-15_p85-romrot-lifetimes/): a decay of 1 rotation gives an ACF e-folding of
~0.6 rotations, 3 rotations gives ~3, 10 gives ~19 (no shear, growth max(2 d, decay / 5)).

v1b therefore reads the same per-star draw as a *target* tau_ACF in rotations and converts it to the spot decay time
that produces it:

- ``tau_acf_target_rot`` = v0's draw (``tau_rot_drawn``, the same number v1 used as decay), ``tau_acf_target_days`` = x P.
- ``decay_acf_days``: the decay whose predicted tau_ACF (``spot_sim.predicted_tau_acf``: envelope ACF x latitude
  dephasing from the star's own shear and latitude band, fitted with Giles' Eq. 2) equals the target, with growth
  max(2 d, decay / 5). Where the target exceeds what the star's shear allows, the decay reaching 95% of the largest
  reachable tau_ACF is used and ``acf_target_reachable`` is False.
- ``decay_days`` = max(``decay_acf_days``, the v1 per-star floor in days), so the floor (3-20 d) is unchanged;
  ``lifetime_set_in`` is "acf" or "days".
- New light-curve columns, never scored: ``tau_acf_long_days`` (Giles' fit on the long noise-free run) and
  ``tau_acf_season_days`` (on the noise-free season, lags <= 35.5 d), the realised counterparts of the target.

- **Spot count varies per star** (Rae, 2026-12-15): ``spots_at_once`` is drawn log-uniform in ``SPOTS_AT_ONCE_RANGE``
  (3-100) from its own random stream (``[seed, 5]``), independent of the period, so every other draw stays paired with v1.
  Amplitude is still reached by scaling spot area on the season (``area_scale``), never by the count.
  ``spots_mean_season`` is the realised mean number of spots present over the season (each spot counted for the
  fraction of its Gaussian envelope that falls in the season, as ``spot_sim.emergence_rate`` counts them);
  ``spots_present`` (effective number, area-weighted) is kept from v1.

Everything else is v1's, star by star: seeds, cells, splits, periods, shear, latitudes, inclination, the days floor, target
Rvar, area scaling on the season, noise, blending and magnitudes. Only the decay (and so the growth) and the spot count differ.

Dataset strings (``benchmarks/scorecard.py``): ``romrot_v1b_m<17|19|21>``, ``romrot_quick_v1b_m<k>``, ``romrot_beyond_v1b_m<k>``.

CLI
---
    python tools/make_romrot_v1b.py --build             # ~20 min at 3 workers; writes datasets/romrot_v1b.csv
    python tools/make_romrot_v1b.py --build --check     # rebuilds and compares with the committed file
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
import make_romrot_v1 as v1  # noqa: E402
import spot_sim as ss  # noqa: E402
from evaluation import active_band_period_range  # noqa: E402

VERSION = "romrot_v1b"
MANIFEST = ROOT / "datasets" / "romrot_v1b.csv"
MAGS, SEED, REACH_DAYS = v1.MAGS, v1.SEED, v1.REACH_DAYS
N_DEV, N_HOLDOUT, N_QUICK = v1.N_DEV, v1.N_HOLDOUT, v1.N_QUICK
DECAY_SEARCH_ROT = (0.05, 300.0)   # decay searched over this many rotations
UNREACHABLE_FRACTION = 0.95        # target above the star's largest tau_ACF: use the decay reaching this fraction of it
# Rounding. The solved decay comes from curve_fit evaluations whose last bits differ between processes (a first --check
# found 154 of 3,375 rows off in the 10th digit of the tau_ACF columns, as T14 / romrot_v1 saw with numpy reductions). The decay
# sets the light curve, so it is rounded to 5 digits (a flip needs jitter at the 1e-5 level, ~1e-9 seen); the tau_ACF diagnostics
# to 4 digits (well inside their 0.1-dex scatter).
DECAY_DIGITS = 5
TAU_DIGITS = 4
SEASON_ACF_MAX_LAG = 35.5          # season fits use lags up to half the 71-d season
SPOTS_AT_ONCE_RANGE = (3.0, 100.0)  # per-star spots present at once, log-uniform (Rae, 2026-12-15)

# Re-exported from v1: light curves are built the same way from the row (decay_days, grow_days, area_scale, ...).
spots, raw_flux, romrot_signal, make_romrot, season_grid, rvar_mmag, grow_days = (
    v1.spots, v1.raw_flux, v1.romrot_signal, v1.make_romrot, v1.season_grid, v1.rvar_mmag, v1.grow_days)


def _round(x: float, digits: int = DECAY_DIGITS) -> float:
    return float(f"{x:.{digits - 1}e}")


def tau_acf_of_decay(decay: float, P: float, shear: float, minlat: float, maxlat: float) -> float:
    """Predicted tau_ACF (days) of a star with this decay time and v1's growth rule."""
    return ss.predicted_tau_acf(P, decay, grow_days(decay), shear, minlat, maxlat)


def decay_for_tau_acf(target_days: float, P: float, shear: float, minlat: float, maxlat: float) -> tuple:
    """(decay in days, reachable) whose predicted tau_ACF equals `target_days`; see the module docstring.

    tau_ACF rises with the decay time, and with shear it saturates (spots at different latitudes drift apart in phase).
    Below the smallest reachable value (2-d growth on a fast rotator) the lower search bound is returned, which the
    days floor then overrides.
    """
    from scipy.optimize import brentq

    lo, hi = max(DECAY_SEARCH_ROT[0] * P, 0.1), DECAY_SEARCH_ROT[1] * P
    f = lambda d: np.log(tau_acf_of_decay(d, P, shear, minlat, maxlat))  # noqa: E731
    t = np.log(target_days)
    f_lo, f_hi = f(lo), f(hi)
    reachable = True
    if t <= f_lo:
        return _round(lo), True
    if t >= f_hi:
        reachable = False
        t = f_hi + np.log(UNREACHABLE_FRACTION)
    d = brentq(lambda x: f(np.exp(x)) - t, np.log(lo), np.log(hi), xtol=1e-9, rtol=1e-10)
    return _round(float(np.exp(d))), reachable


def draw_row(split: str, ic: int, j: int, cell: tuple) -> dict:
    """v1's row for this star with the decay recomputed from the tau_ACF target (v1's draws are reused unchanged)."""
    r = v1.draw_row(split, ic, j, cell)
    P = r["P_eq"]
    target_rot = r["tau_rot_drawn"]
    target = target_rot * P
    d_acf, ok = decay_for_tau_acf(target, P, r["shear"], r["minlat"], r["maxlat"])
    floor = r["decay_floor_days"]
    decay = max(d_acf, floor)
    out = dict(star_id=f"romrot1b-{r['seed']}")
    for k, v in r.items():
        if k == "star_id":
            continue
        if k == "decay_floor_days":
            out.update(tau_acf_target_rot=target_rot, tau_acf_target_days=target, decay_acf_days=d_acf,
                       acf_target_reachable=ok)
        out[k] = v
    r5 = np.random.default_rng([int(r["seed"]), 5])                 # v1b-only draw: a new stream, v1's are untouched
    out["spots_at_once"] = float(np.exp(r5.uniform(*np.log(SPOTS_AT_ONCE_RANGE))))
    out.update(decay_days=decay, decay_rot=decay / P, grow_days=grow_days(decay),
               lifetime_set_in="acf" if d_acf >= floor else "days",
               tau_acf_predicted_days=_round(tau_acf_of_decay(decay, P, r["shear"], r["minlat"], r["maxlat"]), TAU_DIGITS))
    return out


def light_curve_columns(row) -> dict:
    """v1's light-curve columns (amplitude scale, Rvar, never-scored period diagnostics) plus the realised tau_ACF.

    tau_acf_long_days: Giles' Eq. 2 fit (to lag 2.5 P) on v1's long noise-free run of the same spots.
    tau_acf_season_days: the same on the noise-free 71-d season, lags <= 35.5 d (NaN when P > 35.5 d).
    Computed in one pass with v1's columns (same long run), so the long run is generated once.
    """
    P = float(row["P_eq"])
    p_lo, p_hi = active_band_period_range(P, float(row["shear"]), float(row["minlat"]), float(row["maxlat"]))
    lo, hi = 0.7 * p_lo, 1.4 * min(p_hi, 10 * P)
    L = v1.long_duration(row)
    s_long = spots(row, L)
    dt = P / v1.LONG_SAMPLES_PER_P
    tl = np.arange(int(L / dt)) * dt
    fl = raw_flux(row, s_long, tl)
    ts = season_grid()
    s_season = spots(row)
    fs = raw_flux(row, s_season, ts)
    rv_season = rvar_mmag(fs)
    scale = float(row["rvar_f146_mmag"]) / rv_season if rv_season > 0 else float("nan")
    out = dict(n_spots_season=len(s_season), spots_present=ss.spots_present(s_season, ts),
               spots_mean_season=spots_mean(s_season, ts),
               long_days=L, area_scale=scale, rvar_long_mmag=rvar_mmag(fl) * scale, rvar_season_mmag=rv_season * scale,
               covering_peak=float(np.max(ss.covering_fraction(s_season, ts)) * scale),
               p_best_achievable=mr._acf_peak(fl, dt, lo, hi), p_season_noisefree=float("nan"))
    if p_lo <= REACH_DAYS:
        out["p_season_noisefree"] = mr._acf_peak(fs, mr.CADENCE_DAYS, lo, min(hi, REACH_DAYS))
    vis = ss.visible_spot_period(s_season, ts, P, float(row["shear"]), float(row["incl_deg"]))
    out.update(p_visible=vis["p_visible"], p_visible_lo=vis["p_visible_lo"], p_visible_hi=vis["p_visible_hi"])
    out["tau_acf_long_days"] = ss.acf_efold_time(fl, dt, P)["tau_acf"]
    out["tau_acf_season_days"] = (ss.acf_efold_time(fs, mr.CADENCE_DAYS, P, max_lag_days=SEASON_ACF_MAX_LAG)["tau_acf"]
                                  if P <= SEASON_ACF_MAX_LAG else float("nan"))
    out = {k: v1._store(v) for k, v in out.items()}
    for k in ("tau_acf_long_days", "tau_acf_season_days"):
        if np.isfinite(out[k]):
            out[k] = _round(out[k], TAU_DIGITS)
    return out


def spots_mean(s: ss.SpotSet, t: np.ndarray) -> float:
    """Mean number of spots present over the span of t: each spot counts its envelope (area / peak area) integrated over t."""
    if len(s) == 0:
        return 0.0
    tot = 0.0
    for k in range(len(s)):
        sl = s.alive(k, t)
        if sl.stop > sl.start:
            tot += float(np.sum(s.area_at(k, t[sl])) / s.area[k])
    return tot / len(t)


def _full_row(args) -> dict:
    r = draw_row(*args)
    r.update(light_curve_columns(r))
    r["generator_version"] = VERSION
    return r


row_args = v1.row_args


def build(n_dev: int = N_DEV, n_holdout: int = N_HOLDOUT, n_workers: int = 1):
    """The romrot_v1b table. Deterministic: each row depends only on its own seed, whatever the number of workers."""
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
    """datasets/romrot_v1b.csv with floats read back exactly (needed for bit-identical light curves)."""
    import pandas as pd
    return pd.read_csv(MANIFEST, float_precision="round_trip")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--build", action="store_true", help="write datasets/romrot_v1b.csv (or --out)")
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
