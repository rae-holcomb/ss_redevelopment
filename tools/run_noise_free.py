#!/usr/bin/env python
"""Run the noise-free simulation experiment (P77): simulate stars, run the pipeline, score against known truths.

Plan: reports/2026-12-14_noise-free-experiment-plan/README.md. Diagnosis only: never tune or train on the output.

    P=/opt/anaconda3/envs/ss_openblas/bin/python
    nice -n 15 $P tools/run_noise_free.py --outdir runs/p77_rehearsal --rehearsal --n-workers 2
    nice -n 15 $P tools/run_noise_free.py --outdir runs/p77_full --n-workers 3      # Rae's local job
    nice -n 15 $P tools/run_noise_free.py --outdir runs/p77_full --stages A B       # only some stages
    $P tools/run_noise_free.py --outdir runs/p77_full --dry-run                     # count stars and runs

Resumable: results are appended to <outdir>/rows.jsonl star by star, and a rerun of the same command skips finished
stars. design.csv records every run; per_run.csv (one row per run) is written at the end.

Stages
  0  limb darkening on (20 standard stars; the same stars without it are in stage A)
  A  one knob at a time around the standard star
  B  hand-placed spot patterns
  C  stage A stars seen through real TESS sector patterns, and as gap-free stretches of N rotations
  D  everything varied at once (Latin hypercube), half with each emergence model
  E  stage A stars with white noise
  F  every stage A star at 15 and 40 d again, with a cubic trend removed (do slow trends cause declines?)
  G  M-dwarf-like stars: long-lived spots, near-solid-body rotation, random inclination, in three patterns --
     many small spots covering 25%, one giant polar spot among small ones, and a high-latitude band
The number of spots present at once is a knob of its own, the same at every period and spot lifetime.
One star is simulated once and reused by every run that needs it, so C, E, F and 0 are paired with A.
Within a period, repeat r uses the same random seed for every setting, so settings are paired too; different
periods use different seeds, so pooling over periods is fair.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "claude_files"), str(ROOT / "benchmarks")]
import determinism  # noqa: E402

determinism.pin_blas_threads()

import argparse  # noqa: E402
import json  # noqa: E402
import time as clock  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import coverage as cov  # noqa: E402
import evaluation as ev  # noqa: E402
import scorecard as sc  # noqa: E402
import spot_sim as ss  # noqa: E402
from acf_utils import STAGE1_MAX_LAG_FRAC, compute_acf  # noqa: E402
from comb_fit import fit_rotation_period  # noqa: E402
from guesses import InitialGuess, guess_lombscargle, two_view_guesses  # noqa: E402
from synthetic import CADENCE_DAYS, _apply_sector_pattern, tess_like_time_grid  # noqa: E402

PERIODS = (0.3, 1.0, 5.0, 15.0, 40.0)
N_REPEATS = 20
N_SECTORS = 13
STANDARD = dict(decay_rot=5.0, shear=0.1, incl_deg=70.0, spots_at_once=ss.SPOTS_AT_ONCE, minlat_deg=10.0, maxlat_deg=40.0)
KNOBS = {
    "decay_rot": (0.5, 1.0, 2.0, 3.0, 5.0, 10.0),
    "shear": (-0.3, 0.0, 0.1, 0.3, 0.6),
    "incl_deg": (10.0, 30.0, 50.0, 70.0, 90.0),
    "spots_at_once": (2.0, 20.0, 60.0, 200.0),
    "lat_band": ((0.0, 20.0), (10.0, 40.0), (40.0, 70.0)),
}
# Spot decay at P <= 1 d is set in days, not rotations (Rae, 2026-12-14). Spots take >= 2 d to grow (the SMARTS rule;
# solar active regions take 1-4 d) and live 10-20 d on the 0.5 d star AB Dor, so a decay of a few rotations would be
# shorter than the growth and much shorter than observed. Same count and order as KNOBS["decay_rot"]; 5 d is standard.
SHORT_PERIOD_MAX = 1.0
SHORT_DECAY_DAYS = (2.0, 3.0, 5.0, 10.0, 20.0, 50.0)
SHORT_STANDARD_DECAY_DAYS = 5.0
MIN_DECAY_DAYS = 2.0  # stage D: decay never faster than the minimum growth time
NOISE_DECAY_RANKS = (1, 3, 5)  # stage E uses the 2nd, 4th and 6th lifetime setting
PATTERNS = ("one_spot", "two_opposite", "two_at_90", "three_even", "six_even", "polar", "two_latitudes_shear",
            "one_long_many_short", "one_dying", "same_longitude")
N_ORIENTATIONS = 5
# the most common real sector pattern of each coverage class, plus a second widely gapped one
COVERAGE = ("single", "consecutive-2", "gapped-2", "consecutive-3-5", "gapped-3-5", "consecutive-6-12", "gapped-6-12")
BASELINE_ROTATIONS = (1, 2, 3, 4, 6, 10)  # gap-free lengths; the plan said 0.5-10, but nothing below 1 can be tested
NOISE_LEVELS = (0.01, 0.1, 0.5)  # white noise per 30-min point / peak-to-peak signal
LIMB_DARKENING = (0.4, 0.2)
DETREND_PERIODS, DETREND_DEGREE = (15.0, 40.0), 3  # stage F
N_RANDOM = 1000
DRIFT_PEAKS = 8
LS_OVERSAMPLING = (1, 5)
# Stage G, M-dwarf-like stars (Rae, 2026-12-14; sources in docs/BIBLIOGRAPHY.md, "Starspots on M dwarfs"). Active M
# dwarfs are 20-50% covered (Cao & Pinsonneault 2022, Fang+2016, Waalkes+2024) yet vary little, which Jackson &
# Jeffries (2013) explain by many small, randomly placed spots; mid-late M dwarfs show high-latitude spots (Barnes+2015);
# TOI-3884 has one giant polar spot (Murray+2026); fully convective V374 Peg barely shears and keeps its pattern for
# a year (Morin+2008). Noise-free, contrast only scales the light curve, so it is not varied here.
MDWARF_PATTERNS = ("many_small", "giant_polar", "high_latitude")
N_MDWARF = 25
MDWARF_SHEAR = 0.02  # about a tenth of the standard star's
MDWARF_DECAY_DAYS, MDWARF_DECAY_ROT_MIN = 50.0, 5.0  # long-lived: 50 d, or 5 rotations if longer
MDWARF_SPOT_FRACTION = 3e-4  # of the surface per spot, radius 2 deg (Jackson & Jeffries 2013's 3.5 deg scale)
MDWARF = {  # pattern: (spots at once, latitude band); giant_polar adds its giant spot to these
    "many_small": (0.25 / MDWARF_SPOT_FRACTION, (0.0, 90.0)),  # 25% covered
    "high_latitude": (0.03 / MDWARF_SPOT_FRACTION, (55.0, 85.0)),  # 3% covered, as in Barnes+2015's Doppler images
    "giant_polar": (ss.SPOTS_AT_ONCE, (10.0, 40.0)),  # standard-sized small spots
}
GIANT_RADIUS_DEG, GIANT_LAT_DEG = 30.0, (70.0, 85.0)  # the small-spot formula is off by ~5% in amplitude at 30 deg


# ---------------------------------------------------------------- design

def standard_star(period: float = 5.0) -> dict:
    """The standard star's parameters at this period."""
    if period <= SHORT_PERIOD_MAX:
        return {**STANDARD, "decay_rot": SHORT_STANDARD_DECAY_DAYS / period}
    return dict(STANDARD)


def decay_settings(period: float = 5.0) -> list:
    """[(label, decay_rot)] for the lifetime knob, in KNOBS order: rotations, or days at P <= 1 d."""
    if period <= SHORT_PERIOD_MAX:
        return [(f"decay_days={d:g}", d / period) for d in SHORT_DECAY_DAYS]
    return [(f"decay_rot={v:g}", v) for v in KNOBS["decay_rot"]]


def knob_settings(period: float = 5.0) -> dict:
    """{label: star parameters}: the standard star plus every one-knob change (19 settings at every period)."""
    base = standard_star(period)
    out = {"standard": base}
    for knob, values in KNOBS.items():
        pairs = (decay_settings(period) if knob == "decay_rot" else
                 [(f"{knob}={v[0]:g}-{v[1]:g}", dict(minlat_deg=v[0], maxlat_deg=v[1])) for v in values] if knob == "lat_band" else
                 [(f"{knob}={v:g}", {knob: v}) for v in values])
        for label, change in pairs:
            star = {**base, **(change if isinstance(change, dict) else {"decay_rot": change})}
            if star != base:
                out[label] = star
    return out


def coverage_patterns() -> dict:
    """{name: sector tuple}, 8 patterns from the real-star library."""
    lib = cov.load_library().sort_values(["n_stars", "pattern"], ascending=[False, True])
    out = {c: cov.parse_pattern(lib[lib["class"] == c]["pattern"].iloc[0]) for c in COVERAGE}
    wide = lib[(lib["class"] == "gapped-3-5")]
    wide = wide[[cov.parse_pattern(p)[-1] - cov.parse_pattern(p)[0] >= 10 for p in wide["pattern"]]]
    out["gapped-3-5-wide"] = cov.parse_pattern(wide["pattern"].iloc[0])
    return out


def _full(stage, **kw):
    return dict(stage=stage, view="full", noise=0.0, limb_darkening=False, detrend=0, **kw)


def build_design() -> list:
    """Every star as a dict (sim_id, kind, period, parameters, seed) with its list of runs."""
    stars, pats = {}, coverage_patterns()
    for ip, P in enumerate(PERIODS):
        noisy = {"standard", "shear=0.3"} | {decay_settings(P)[k][0] for k in NOISE_DECAY_RANKS}
        for label, par in knob_settings(P).items():
            for rep in range(N_REPEATS):
                sid = f"A_P{P:g}_{label}_r{rep:02d}"
                runs = [_full("A")]
                if label == "standard" and rep < 4:
                    runs.append(dict(_full("0"), limb_darkening=True))
                if rep < 5 and (label == "standard" or label.startswith("decay_") or label in ("shear=0.3", "shear=0.6")):
                    runs += [dict(_full("C"), view="sectors:" + cov.format_pattern(p), view_name=n) for n, p in pats.items()]
                    runs += [dict(_full("C"), view=f"rotations:{n}", view_name=f"{n} rotations") for n in BASELINE_ROTATIONS]
                if rep < 9 and label in noisy:
                    runs += [dict(_full("E"), noise=x) for x in NOISE_LEVELS]
                if P in DETREND_PERIODS:
                    runs.append(dict(_full("F"), detrend=DETREND_DEGREE))
                stars[sid] = dict(sim_id=sid, model="butterpy", setting=label, period=P, butterfly=False,
                                  seed=1000 * ip + rep, runs=runs, **par)
        for j, pat in enumerate(PATTERNS):
            for rep in range(N_ORIENTATIONS):
                sid = f"B_P{P:g}_{pat}_r{rep}"
                stars[sid] = dict(sim_id=sid, model="hand", setting=pat, period=P, butterfly=False,
                                  seed=500_000 + 1000 * ip + 10 * j + rep, runs=[_full("B")],
                                  **{**standard_star(P), "shear": 0.3 if pat == "two_latitudes_shear" else 0.0})
    for ip, P in enumerate(PERIODS):
        decay_days = max(MDWARF_DECAY_DAYS, MDWARF_DECAY_ROT_MIN * P)
        for j, pat in enumerate(MDWARF_PATTERNS):
            n_at_once, (lo, hi) = MDWARF[pat]
            for rep in range(N_MDWARF):
                sid = f"G_P{P:g}_{pat}_r{rep:02d}"
                stars[sid] = dict(sim_id=sid, model="mdwarf", setting=pat, period=P, butterfly=False,
                                  seed=700_000 + 1000 * ip + 100 * j + rep, runs=[_full("G")], decay_rot=decay_days / P,
                                  shear=MDWARF_SHEAR, incl_deg=np.nan, spots_at_once=float(n_at_once),
                                  minlat_deg=lo, maxlat_deg=max(hi, GIANT_LAT_DEG[1]) if pat == "giant_polar" else hi)
    from scipy.stats import qmc
    u = qmc.LatinHypercube(d=7, seed=77).random(N_RANDOM)
    for i, x in enumerate(u):
        minlat = 40.0 * x[5]
        sid = f"D_{i:04d}"
        butterpy_model = i % 2 == 0
        stars[sid] = dict(sim_id=sid, model="butterpy" if butterpy_model else "synthetic", setting="random",
                          period=float(0.3 * (80 / 0.3) ** x[0]), decay_rot=float(max(0.5 * 20 ** x[1], MIN_DECAY_DAYS / (0.3 * (80 / 0.3) ** x[0]))),
                          shear=float(-0.6 + 1.2 * x[2]), incl_deg=float(np.degrees(np.arccos(x[3]))),
                          spots_at_once=float(2.0 * 100 ** x[4]), minlat_deg=float(minlat),
                          maxlat_deg=float(minlat + 5 + (75 - minlat) * x[6]), butterfly=butterpy_model and i % 4 == 0,
                          seed=900_000 + i, runs=[_full("D")])
    out = list(stars.values())
    for s in out:
        for r in s["runs"]:
            r.setdefault("view_name", r["view"])
            r["run_id"] = "|".join([s["sim_id"], r["stage"], r["view"], f"noise{r['noise']:g}", f"ld{int(r['limb_darkening'])}",
                                     f"trend{r['detrend']}"])
    return out


def rehearsal(design: list) -> list:
    """About 30 stars touching every stage, setting and pattern once, at rotating periods."""
    by_id, out = {s["sim_id"]: s for s in design}, []
    for i in range(len(knob_settings())):  # setting i of 19, at a rotating period
        P = PERIODS[(i + 2) % 5]
        label = list(knob_settings(P))[i]
        s = dict(by_id[f"A_P{P:g}_{label}_r00"])
        if label not in ("standard", "shear=0.3"):  # C, E and 0 on two stars are enough for a rehearsal
            s["runs"] = [r for r in s["runs"] if r["stage"] in "AF"]
        out.append(s)
    out += [by_id[f"B_P{PERIODS[i % 5]:g}_{p}_r0"] for i, p in enumerate(PATTERNS)]
    out += [by_id[f"G_P{PERIODS[(i + 1) % 5]:g}_{p}_r00"] for i, p in enumerate(MDWARF_PATTERNS)]
    return out + [by_id[f"D_{i:04d}"] for i in range(4)]


# ---------------------------------------------------------------- simulation

def hand_placed(pattern: str, P: float, duration: float, rng: np.random.Generator) -> tuple:
    """(SpotSet, inclination) for one stage B pattern at a random orientation. Spots are permanent unless stated."""
    incl = float(np.degrees(np.arccos(rng.uniform(0, np.cos(np.radians(40))))))  # isotropic, 40-90 deg
    lon = rng.uniform(0, 2 * np.pi)
    inf, deg = np.inf, np.radians
    even = {"one_spot": [0], "two_opposite": [0, 180], "two_at_90": [0, 90], "three_even": [0, 120, 240],
            "six_even": [0, 60, 120, 180, 240, 300]}
    if pattern in even:
        n = len(even[pattern])
        return ss.SpotSet(np.full(n, deg(20)), lon + deg(np.array(even[pattern])), 0.0, 1e-3, inf, inf), incl
    if pattern == "polar":  # never sets below 80 deg inclination, but is slightly off the pole
        return ss.SpotSet(deg(np.array([80.0])), np.array([lon]), 0.0, 1e-3, inf, inf), incl
    if pattern == "two_latitudes_shear":
        return ss.SpotSet(deg(np.array([5.0, 45.0])), lon + np.array([0, np.pi / 2]), 0.0, 1e-3, inf, inf), incl
    if pattern == "one_long_many_short":  # a permanent spot among equal-sized spots that live about one rotation
        n = max(4, int(round(4 * duration / (np.sqrt(np.pi) * P))))  # about 4 short-lived spots at any time
        lat = np.r_[deg(20), np.arcsin(rng.uniform(np.sin(deg(-40)), np.sin(deg(40)), n))]
        return ss.SpotSet(lat, np.r_[lon, rng.uniform(0, 2 * np.pi, n)], np.r_[0, rng.uniform(-3 * P, duration + 3 * P, n)],
                          1e-3, np.r_[inf, np.full(n, P)], np.r_[inf, np.full(n, P)]), incl
    if pattern == "one_dying":  # one spot, mid-observation, fading over one rotation
        return ss.SpotSet(deg(np.array([20.0])), np.array([lon]), 0.4 * duration, 1e-3, P, P), incl
    if pattern == "same_longitude":  # a new spot every 3 rotations at the same longitude, each lasting about one
        t0 = np.arange(-6 * P, duration + 6 * P, 3 * P) + rng.uniform(0, 3 * P)
        return ss.SpotSet(np.full(len(t0), deg(20)), np.full(len(t0), lon), t0, 1e-3, P, P), incl
    raise ValueError(pattern)


def mdwarf_spots(star: dict, duration: float) -> tuple:
    """(SpotSet, inclination) for one stage G star. Inclination is isotropic (0-90 deg)."""
    rng = np.random.default_rng(star["seed"])
    incl = float(np.degrees(np.arccos(rng.uniform(0, 1))))
    P, decay = star["period"], star["period"] * star["decay_rot"]
    n_at_once, (lo, hi) = MDWARF[star["setting"]]
    spots = ss.random_spots(P, duration, star["seed"], star["shear"], decay, n_at_once,
                            MDWARF_SPOT_FRACTION if star["setting"] != "giant_polar" else ss.MEDIAN_AREA / (4 * ss.SPOT_CONTRAST),
                            lo, hi)
    if star["setting"] == "giant_polar":  # a permanent giant spot near one pole
        lat = np.radians(rng.uniform(*GIANT_LAT_DEG)) * rng.choice([-1.0, 1.0])
        giant = 4 * ss.SPOT_CONTRAST * ss.cap_fraction(GIANT_RADIUS_DEG)
        spots = ss.SpotSet(np.r_[lat, spots.lat], np.r_[rng.uniform(0, 2 * np.pi), spots.lon0], np.r_[0.0, spots.t_peak],
                           np.r_[giant, spots.area], np.r_[np.inf, spots.tau_grow], np.r_[np.inf, spots.tau_decay])
    return spots, incl


def simulate(star: dict) -> tuple:
    """(time, valid mask, orbit starts, SpotSet, inclination). The grid outlasts 13 sectors if 10 rotations need it."""
    time, valid, orbits = tess_like_time_grid(n_sectors=N_SECTORS)
    longest = max([int(r["view"].split(":")[1]) for r in star["runs"] if r["view"].startswith("rotations:")] or [0])
    duration = max(time[-1], longest * star["period"])
    incl, par = star["incl_deg"], {k: star[k] for k in ("shear", "decay_rot", "minlat_deg", "maxlat_deg")}
    if star["model"] == "hand":
        spots, incl = hand_placed(star["setting"], star["period"], duration, np.random.default_rng(star["seed"]))
    elif star["model"] == "mdwarf":
        spots, incl = mdwarf_spots(star, duration)
    elif star["model"] == "butterpy":
        spots = ss.butterpy_spots(star["period"], duration, star["seed"], spots_at_once=star["spots_at_once"],
                                  butterfly=star["butterfly"], **par)
    else:
        spots = ss.synthetic_spots(star["period"], duration, star["seed"],
                                   spots_at_once=star["spots_at_once"], **par)
    return time, valid, orbits, spots, incl


def remove_trend(t, f, degree: int) -> np.ndarray:
    """f minus a polynomial fitted to its finite points."""
    x, ok = (t - np.mean(t)) / np.ptp(t), np.isfinite(f)
    return f - np.polyval(np.polyfit(x[ok], f[ok], degree), x)


def observe(star, run, time, valid, orbits, spots, incl) -> tuple:
    """(time, flux with NaN gaps) for one run."""
    ld = LIMB_DARKENING if run["limb_darkening"] else (0.0, 0.0)
    kind, _, arg = run["view"].partition(":")
    t = np.arange(0.0, float(arg) * star["period"], CADENCE_DAYS) if kind == "rotations" else time
    f = ss.spot_flux(spots, t, star["period"], star["shear"], incl, ld)
    keep = np.ones(len(t), dtype=bool) if kind == "rotations" else valid
    if run["noise"] > 0:
        rng = np.random.default_rng([star["seed"], int(round(1000 * run["noise"]))])
        f = f + rng.normal(0.0, run["noise"] * np.ptp(f[keep]), len(f))
    if kind == "sectors":
        t, f, _ = _apply_sector_pattern(t, f, valid, orbits, cov.parse_pattern(arg), N_SECTORS)
        return t, f
    f = f - np.mean(f[keep])
    f[~keep] = np.nan
    if run.get("detrend"):
        f = remove_trend(t, f, run["detrend"])
    return t, f


# ---------------------------------------------------------------- pipeline and scoring

def _pct(p, ref):
    return 100.0 * (p / ref - 1.0) if p and ref and np.isfinite(ref) else None


def _rank(guesses, truth, prange):
    if not np.isfinite(truth):
        return ev.NONE if not guesses else ev.WRONG, None
    return ev.best_outcome([g.P0 for g in guesses], truth, ev.REL_TOL, prange)


def harmonic_number(P, p_vis, rel_tol: float = 0.05):
    """n if the answer is the visible-spot period divided by n = 2..6 (evenly spaced spots do this), else None."""
    if not P or not np.isfinite(p_vis):
        return None
    n = int(round(p_vis / P))
    return n if 2 <= n <= 6 and abs(P * n / p_vis - 1) <= rel_tol else None


def acf_drift(lags, acf, P) -> list:
    """Lag of ACF peak n minus n x P (days) for n = 1..DRIFT_PEAKS, and the ACF there.

    Peak n is the highest point within 0.45 P of n x P. None if that window leaves the ACF, or the
    highest point sits on its edge (no peak there).
    """
    out = []
    for n in range(1, DRIFT_PEAKS + 1):
        i = np.flatnonzero(np.abs(lags - n * P) < 0.45 * P)
        if len(i) < 3 or (n + 0.45) * P > lags[-1]:
            out.append((None, None))
            continue
        k = i[np.argmax(acf[i])]
        out.append((None, None) if k in (i[0], i[-1]) else (float(lags[k] - n * P), float(acf[k])))
    return out


def analyze(t, f, p_eq, band, vis) -> dict:
    """Run the pipeline exactly as scorecard.score_one_star does, and score it against both truths.

    "Hit" columns (hit_*, rank_*) use the visible-spot period: a success is within 10% of p_visible or of its
    90% range. outcome_eq is the scorecard's own outcome, against the equatorial period and active latitude band.
    """
    p_vis, prange = vis["p_visible"], (vis["p_visible_lo"], vis["p_visible_hi"])
    if not np.isfinite(p_vis):
        prange = None
    rec = dict(n_points=int(np.isfinite(f).sum()), amplitude=float(np.nanmax(f) - np.nanmin(f)))
    rec["reach"] = ev.acf_reach(t, f)
    lags, acf, counts = compute_acf(t, f, return_counts=True)
    lags1, acf1 = compute_acf(t, f, max_lag_frac=STAGE1_MAX_LAG_FRAC)
    pooled = []
    for name, fn in sc.discover_guess_functions().items():
        try:
            g = two_view_guesses(fn, t, sc._gap_filled(f) if name == "wavelet" else f, (lags1, acf1), (lags, acf),
                                 n_guesses=sc.N_GUESSES.get(name, sc.N_GUESSES_DEFAULT))
        except Exception as exc:  # noqa: BLE001 -- as in the scorecard: one method's failure is recorded, not fatal
            g, rec[f"error_{name}"] = [], f"{type(exc).__name__}: {exc}"
        if name in sc.DEFAULT_PIPELINE_METHODS:
            pooled.extend(g)
        rec[f"hit_{name}"], rec[f"rank_{name}"] = _rank(g, p_vis, prange)
    res = fit_rotation_period(lags, acf, pooled, acf_counts=counts)
    P = float(res.best_fit.P) if res.success else None
    reason = res.decline_reason or {}
    rec.update(final_period=P, decline_kind=reason.get("kind", ""), decline_gates=";".join(reason.get("gates", [])),
               outcome_eq=ev.classify_period(P, p_eq, ev.REL_TOL, band),
               outcome_visible=(ev.classify_period(P, p_vis, ev.REL_TOL, prange) if np.isfinite(p_vis)
                                else (ev.NONE if P is None else ev.WRONG)),
               harmonic=harmonic_number(P, p_vis), err_eq_pct=_pct(P, p_eq), err_visible_pct=_pct(P, p_vis))
    if P and prange:  # how far outside the range of visible spot periods, signed; 0 inside
        lo, hi = prange
        rec["err_range_pct"] = _pct(P, lo) if P < lo else (_pct(P, hi) if P > hi else 0.0)
    if np.isfinite(p_vis):
        oracle = fit_rotation_period(lags, acf, [InitialGuess(P0=p_vis, method="lombscargle", rank=1)], acf_counts=counts)
        c = oracle.candidates[0] if oracle.candidates else None
        rec.update(oracle_passed=bool(oracle.success), oracle_period=float(c.fit.P) if c and c.fit else None,
                   oracle_failed_gates=";".join(c.failed_gates) if c else (oracle.decline_reason or {}).get("kind", ""))
        for n, (d, h) in enumerate(acf_drift(lags, acf, p_vis), start=1):
            rec[f"drift_{n}"], rec[f"acf_peak_{n}"] = d, h
    for spp in LS_OVERSAMPLING:  # the Lomb-Scargle grid test: same light curve, coarse and fine grid
        kw = dict(samples_per_peak=spp)
        rec[f"ls_top10_spp{spp}"] = _rank(guess_lombscargle(t, f, lags, acf, n_guesses=10, **kw), p_vis, prange)[0]
        g = guess_lombscargle(t, f, lags, acf, n_guesses=10_000, rank_by="power", **kw)
        hit, rank = _rank(g, p_vis, prange)
        rec[f"ls_power_rank_spp{spp}"] = rank if hit in ev.SUCCESS_OUTCOMES else None
        if g and np.isfinite(p_vis):
            per, pw = g[0].info["periodogram"]
            for tag, p0 in (("P", p_vis), ("half", p_vis / 2)):
                near = np.abs(per / p0 - 1) < 0.1
                rec[f"ls_power_{tag}_spp{spp}"] = float(pw[near].max()) if near.any() else None
    return rec


def run_star(star: dict) -> list:
    """Simulate one star and analyze every run of it. Errors are recorded per run, never raised."""
    warnings.simplefilter("ignore")
    base = {k: v for k, v in star.items() if k != "runs"}
    t0, rows = clock.perf_counter(), []
    try:
        time, valid, orbits, spots, incl = simulate(star)
        base.update(incl_deg=incl, n_spots=len(spots))
        sim_error = None
    except Exception:  # noqa: BLE001
        sim_error = traceback.format_exc()[-1500:]
    sim_seconds = clock.perf_counter() - t0
    for run in star["runs"]:
        rec, t1 = {**base, **run, "sim_seconds": sim_seconds, "error": sim_error}, clock.perf_counter()
        if sim_error is None:
            try:
                t, f = observe(star, run, time, valid, orbits, spots, incl)
                vis = ss.visible_spot_period(spots, t[np.isfinite(f)], star["period"], star["shear"], incl)
                band = None if star["model"] == "hand" else ev.active_band_period_range(
                    star["period"], star["shear"], star["minlat_deg"], star["maxlat_deg"])
                seen = t[np.isfinite(f)]
                cover = 100 * ss.covering_fraction(spots, seen[:: max(1, len(seen) // 300)])
                rec.update(vis, spots_present=ss.spots_present(spots, seen), covering_pct=float(cover.mean()),
                           covering_min_pct=float(cover.min()), covering_max_pct=float(cover.max()))
                rec.update(analyze(t, f, star["period"], band, vis))
            except Exception:  # noqa: BLE001
                rec["error"] = traceback.format_exc()[-1500:]
        rec["run_seconds"] = clock.perf_counter() - t1
        rows.append(rec)
    return rows


# ---------------------------------------------------------------- driver

def n_spots_expected(star: dict) -> float:
    """Rough number of spots to simulate, which sets the cost. Hand-placed stars are cheap."""
    if star["model"] == "hand":
        return 0.0
    if star["model"] == "mdwarf":
        decay = star["period"] * star["decay_rot"]
        return ss.emergence_rate(star["spots_at_once"], max(2.0, decay / 5), decay) * (366 + 3 * decay)
    decay, grow = star["period"] * star["decay_rot"], ss.smarts_growth_days(star["period"], star["decay_rot"])
    return ss.emergence_rate(star["spots_at_once"], grow, decay) * (366 + 3 * (decay + grow))


def read_rows(path: Path) -> list:
    """Rows already on disk; a half-written last line (interrupted run) is dropped."""
    rows = []
    if path.exists():
        for line in path.read_text().splitlines():
            try:
                rows.append(json.loads(line))
            except json.JSONDecodeError:
                continue
    return rows


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--stages", nargs="+", choices=list("0ABCDEFG"), help="only these runs (default: all)")
    ap.add_argument("--rehearsal", action="store_true", help="about 30 stars touching every stage")
    ap.add_argument("--n-workers", type=int, default=min(3, determinism.default_n_workers()))
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args(argv)

    design = build_design()
    if args.rehearsal:
        design = rehearsal(design)
    if args.stages:
        design = [dict(s, runs=[r for r in s["runs"] if r["stage"] in args.stages]) for s in design]
        design = [s for s in design if s["runs"]]
    runs = pd.DataFrame([{**{k: v for k, v in s.items() if k != "runs"}, **r} for s in design for r in s["runs"]])
    print(f"{len(design)} stars, {len(runs)} runs;", runs.groupby("stage").size().to_dict(), flush=True)
    if args.dry_run:
        return 0

    args.outdir.mkdir(parents=True, exist_ok=True)
    rows_path = args.outdir / "rows.jsonl"
    rows = {r["run_id"]: r for r in read_rows(rows_path)}
    todo = [s for s in design if any(r["run_id"] not in rows for r in s["runs"])]
    # longest simulations first, so the pool doesn't end on one slow star
    todo.sort(key=lambda s: -n_spots_expected(s))
    runs.to_csv(args.outdir / "design.csv", index=False)
    print(f"{len(design) - len(todo)} stars already done, {len(todo)} to run on {args.n_workers} workers", flush=True)
    # start on a fresh line if an interrupted run left a partial one
    partial = rows_path.exists() and rows_path.stat().st_size > 0 and not rows_path.read_bytes().endswith(b"\n")
    t0 = clock.time()
    with open(rows_path, "a") as fh, ProcessPoolExecutor(args.n_workers, initializer=determinism.init_worker) as pool:
        if partial:
            fh.write("\n")
        futures = [pool.submit(run_star, s) for s in todo]
        for i, fut in enumerate(as_completed(futures), start=1):
            for r in fut.result():
                rows[r["run_id"]] = r
                fh.write(json.dumps(r) + "\n")
            fh.flush()
            if i % 25 == 0 or i == len(todo):
                dt = clock.time() - t0
                print(f"{i}/{len(todo)} stars, {dt / 60:.1f} min, about {dt / i * (len(todo) - i) / 60:.0f} min left", flush=True)
    df = pd.DataFrame([rows[i] for i in runs.run_id if i in rows])
    df.to_csv(args.outdir / "per_run.csv", index=False)
    print(f"wrote {len(df)} rows to {args.outdir / 'per_run.csv'}; {int(df.error.notna().sum())} with errors")
    return 0


if __name__ == "__main__":
    sys.exit(main())
