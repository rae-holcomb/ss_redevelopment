"""
comb_fit.py

Stage 2 of the rotation-period pipeline: joint comb fitting and
multi-candidate arbitration.

Candidate PERIODS are proposed elsewhere (guesses.py -- see its module
docstring for the full Stage 1 discussion: guess_pairwise_histogram,
guess_lombscargle, guess_acf_fft, their short-period-focused variants, and
guess_wavelet). This module is where the real evaluation happens: every
candidate from every method is fed through the same joint least-squares
comb-of-parabolae fit against the actual ACF, and the results are compared
on equal footing. This is the only stage that looks at how well a
candidate's predicted peaks actually match the ACF's shape, height, and
spacing simultaneously -- which is a much stronger test than any single
candidate-generation heuristic, and it's why candidate generation doesn't
need to be clever or "correct" on its own: it just needs to not leave the
right answer off the list.

fit_rotation_period (the main entry point here) is also deliberately
willing to say "I couldn't find a reliable period" (EnsembleResult.success
= False) rather than always returning its best guess. A best guess that
didn't clear basic plausibility checks (enough peaks, peaks that are
genuinely positive bumps rather than noise, peaks tall enough relative to
the ACF's noise floor) is often worse than no answer at all.

This module also owns phase-seeding (_grid_search_t0 and its dependencies,
comb_score/default_comb_weight) and the sanity-filtering helper
(_teeth_count), even though they're relatively small utility functions --
they conceptually belong to fitting/arbitration (picking a starting phase
for, and sanity-checking, a candidate that's actually about to be fit), not
to candidate generation, which never computes a phase at all. See
guesses.py's InitialGuess docstring for the other half of that boundary.

This module was split out of what used to be a single, much longer
comb_fit.py, specifically to keep each file to a manageable size as the
pipeline grew (wavelet and short-period-focused candidate generation in
guesses.py were later additions that pushed the combined file past a
reasonable length). See guesses.py's module docstring for the Stage 1 half
of this same design discussion.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field, replace
from typing import Callable, Optional, Union

import numpy as np
from scipy.optimize import least_squares as scipy_least_squares

from alias_metrics import acf_window_max, half_lag_contrast_terms
from coverage import REACH_PERIOD_FRAC, is_too_short, reach_from_pair_counts, shortest_period
from guesses import InitialGuess


# --------------------------------------------------------------------------
# Comb-fit solver variants (T31, 2026-11-13)
# --------------------------------------------------------------------------
#
# Result-changing speed variants of the Stage 2 comb fit, kept behind a switch
# so they can be scored side by side. "lsq" is the joint least-squares comb of
# parabolae (the pre-T31 fit). The default is DEFAULT_COMB_VARIANT, below the table. The T31 default (2026-11-13) was
# "local_screen2", which reproduces lsq's answers on dev_medium at ~2x the
# production-path speed (see reports/2026-11-13_t31-comb-fit-speed/). Every variant returns the same
# CombFitResult schema (P, P_err, t0, redchi, per_peak center/height/curvature/
# residual_rms/n_points/vertex_in_window, n_peaks_*), so the gates, the
# scorecard and ml_features read them unchanged.
#
# Select one with fit_rotation_period(..., comb_variant=NAME) or, for whole
# runs (scorecard, feature tables, profile harness), the SS_COMB_VARIANT
# environment variable, which spawned workers inherit.
#
# Keys of each spec:
#   solver      "lsq" (scipy least_squares on the joint comb), "local"
#               (independent closed-form per-peak fits, combined afterwards;
#               see _fit_comb_local) or "local_warm" (local, then lsq started
#               from the local solution), or "local_screen" ("local" fit and
#               gates for every candidate, then a cold "lsq" refit of each
#               candidate failing <= screen_max_failed gates).
#   tol         xtol = ftol = gtol for least_squares (default 1e-6).
#   tr_solver   least_squares trust-region solver: "exact" (dense SVD) or
#               "lsmr" (iterative, with a sparse Jacobian).
#   max_points  override for max_points_per_window (default 100).
# local_tol's spec (T32), shared by the P43 variants built on it
# P44: mean_height_snr cutoff for the lag-0-free variants (*_l0x), set on dev_medium_b_clean full-year
# (matching its _v8 wrong rate, maximizing success); see reports/2026-11-20_p44-lag0-out/.
P44_SNR_CUTOFF = 1.02  # B full-year: 0.272 success / 0.032 wrong (_v8 0.274 / 0.034); assigned alone would pick 1.00
# P83 (2026-12-15): the early-peaks route of local_evo_l0x, set on dev_medium_b_clean (both coverage modes) from the v9
# candidates, judged on dev_medium_clean_v2 (reports/2026-12-15_p83-evolving-spots/).
P83_EVO_HALF_LAG_K = 2
P83_EVO_HALF_LAG_MIN = 0.04
P83_EVO_FIRST_TEETH = 4
DEFAULT_MIN_MEAN_HEIGHT_SNR = 1.0  # the gate's cutoff for variants that don't set their own
# P59: thresholds of the fully lag-0-free variants (*_l0x2), set on dev_medium_b_clean full-year
# (highest success with wrong <= its _v9 wrong); see reports/2026-11-20_p59-lag0-gates/.
# Full-year rule pick (B: 0.284 / 0.032 fy; but 0.188 / 0.029 assigned vs _v9 0.168 / 0.019):
P59_MIN_PEAKS = 2  # = no peak-count gate beyond the 2-tooth floor
P59_MIN_FRAC_POS = 0.6  # every value <= 0.6 gives identical results on B
P59_SNR_CUTOFF = 1.06
# Alternative declared from B before judging: within B's wrong budget in both modes (0.274 / 0.032 fy, 0.176 / 0.017 as)
P59B_MIN_PEAKS, P59B_MIN_FRAC_POS, P59B_SNR_CUTOFF = 3, 0.6, 1.06
DEFAULT_MIN_PEAKS_REQUIRED = 4
DEFAULT_MIN_FRAC_POSITIVE_HEIGHTS = 0.8
_LOCAL_TOL = dict(solver="local", vertex_gate="tol", tol_growth="sqrt", tol_base=0.05, min_frac_tol=0.6)
COMB_VARIANTS = {
    "lsq": dict(solver="lsq"),
    "lsq_tol4": dict(solver="lsq", tol=1e-4),
    "lsq_tol3": dict(solver="lsq", tol=1e-3),
    "lsq_lsmr": dict(solver="lsq", tr_solver="lsmr"),
    "lsq_pts40": dict(solver="lsq", max_points=40),
    "lsq_tol4_pts40": dict(solver="lsq", tol=1e-4, max_points=40),
    "local": dict(solver="local"),
    "local_warm": dict(solver="local_warm"),
    "local_warm_tol4": dict(solver="local_warm", tol=1e-4),
    # screen with "local", refit with "lsq" every candidate failing <= k gates
    # under the local fit (handled in fit_rotation_period, not _solve_comb)
    "local_screen1": dict(solver="local_screen", screen_max_failed=1),
    "local_screen2": dict(solver="local_screen", screen_max_failed=2),
    # T32 (2026-11-13): drift-robust "local" variants (reports/2026-11-13_t32-local-drift/).
    # Rae's five ideas, one switch each, plus combinations:
    #   track         sequential peak tracking: window n is centred on
    #                 (vertex of the last tooth with a vertex) + k * P_est, not
    #                 t0 + n P0 (_build_windows_tracked).
    #   vertex_gate   which vertex test the gates apply:
    #                 "window" (default) frac_vertex_in_window >= 0.8;
    #                 "tol"     frac_vertex_tol >= min_frac_tol: each tooth's free
    #                           local vertex must lie within tol_n of the
    #                           fitted comb, tol_n growing with n (tol_growth:
    #                           "sqrt" tol_base*P*sqrt(n), "linear"
    #                           tol_base*P*n, "width" tol_k * the peak's
    #                           half width at half maximum);
    #                 "scatter" vertex_scatter <= max_scatter: RMS residual of
    #                           the free vertices about the fitted comb (units
    #                           of P), inf with fewer than min_free of the
    #                           teeth carrying a vertex. Replaces
    #                           frac_vertex_in_window (lag-0 tooth excluded
    #                           from both "tol" and "scatter"; _vertex_stats).
    #   drift         quadratic drift term in the vertex line fit,
    #                 c_n = t0 + n P + a n^2 (P, t0 still from the linear fit;
    #                 the quadratic only places the comb centres and the
    #                 residuals). `a` is reported per candidate (drift_a).
    #   weight        "height": the IRLS line fit weights each vertex by its
    #                 peak's fitted height (x its pair-count weight); negative
    #                 heights get zero weight.
    #   Thresholds were set on dev_small's candidates (never on dev_medium):
    #   with fixed windows 30-40% of a correct candidate's teeth have no
    #   in-window vertex, hence min_frac_tol 0.6 untracked vs 0.8 tracked;
    #   scatter <= 0.04 P with >= 50% of teeth carrying a vertex.
    "local_track": dict(solver="local", track=True),
    "local_tol": dict(solver="local", vertex_gate="tol", tol_growth="sqrt", tol_base=0.05, min_frac_tol=0.6),
    "local_tol_lin": dict(solver="local", vertex_gate="tol", tol_growth="linear", tol_base=0.05, min_frac_tol=0.6),
    "local_tol_width": dict(solver="local", vertex_gate="tol", tol_growth="width", tol_k=0.5, min_frac_tol=0.6),
    "local_quad": dict(solver="local", drift=True),
    "local_snrw": dict(solver="local", weight="height"),
    "local_scatter": dict(solver="local", vertex_gate="scatter", max_scatter=0.04, min_free=0.5),
    # combinations (see the T32 report for the reasoning behind each)
    "local_track_tol": dict(solver="local", track=True, vertex_gate="tol", tol_growth="sqrt", tol_base=0.05,
                            min_frac_tol=0.8),
    "local_track_scatter": dict(solver="local", track=True, vertex_gate="scatter", max_scatter=0.04, min_free=0.5),
    "local_robust": dict(solver="local", track=True, weight="height", drift=True, vertex_gate="scatter",
                         max_scatter=0.04, min_free=0.5),
    # P43 (2026-11-16, reports/2026-11-16_p43-clean-rerun/): local_tol's decayed-tail losses. No new
    # thresholds: every variant keeps local_tol's tol_base 0.05 sqrt(n) and min_frac_tol 0.6.
    #   tol_teeth      "all" (default) | "positive": frac_vertex_tol over teeth with fitted height > 0 only.
    #   trim_novertex  the decayed-tail trim (_fit_single_candidate step 4b) also drops a trailing run of
    #                  teeth whose window has no free local vertex, then refits (local solver only).
    "local_tol_pos": dict(_LOCAL_TOL, tol_teeth="positive"),
    "local_tol_trim": dict(_LOCAL_TOL, trim_novertex=True),
    "local_tol_trim_pos": dict(_LOCAL_TOL, trim_novertex=True, tol_teeth="positive"),
    #   center_search  a tooth without a free local vertex (always the lag-0 tooth, often a decayed or
    #                  clipped late one) is centred where it fits best within the existing jitter bound
    #                  (+/- jitter_frac * P0, as the joint lsq fit allows) instead of pinned on the comb
    #                  (_best_center_in_bounds). Diagnosis: the pinned lag-0 tooth fits 2-5x worse than under
    #                  lsq, so outlier rejection drops the tallest teeth and mean_height_snr fails.
    "local_tol_cs": dict(_LOCAL_TOL, center_search=True),
    "local_tol_cs_trim": dict(_LOCAL_TOL, center_search=True, trim_novertex=True),
    #   center_search="t0"  as True, but the lag-0 tooth (n = 0 window clipped by the ACF's start) searches
    #                  lsq's own t0 bound (seed +/- P0/2), cut at the first lag (the ACF is symmetric about 0).
    "local_tol_cs0": dict(_LOCAL_TOL, center_search="t0"),
    "local_tol_cs0_trim": dict(_LOCAL_TOL, center_search="t0", trim_novertex=True),
    # P44 (2026-11-20, reports/2026-11-20_p44-lag0-out/; Rae's OK 2026-11-19): leave the lag-0 tooth out.
    #   lag0_tooth     "include" (default, the old behaviour) | "exclude": the lag-0 tooth (comb centre
    #                  < P/2, as in _vertex_stats) takes no part in the per-window MAD outlier rejection
    #                  (neither as a drop candidate nor in the median/MAD) and is left out of the
    #                  mean_height_snr gate's mean. Works with every solver.
    #   min_mean_height_snr  this variant's mean_height_snr cutoff, used when fit_rotation_period's
    #                  min_mean_height_snr is left at None (an explicit argument wins). The old 1.0 was
    #                  calibrated with the lag-0 tooth inside the mean; P44 re-sets it on dev_medium_b_clean.
    "local_tol_trim_l0x": dict(_LOCAL_TOL, trim_novertex=True, lag0_tooth="exclude", min_mean_height_snr=P44_SNR_CUTOFF),
    "lsq_l0x": dict(solver="lsq", lag0_tooth="exclude", min_mean_height_snr=P44_SNR_CUTOFF),
    # P59 (2026-11-20, reports/2026-11-20_p59-lag0-gates/; Rae's OK 2026-11-20): the lag-0 tooth out of the
    # remaining comb gates too.
    #   lag0_gates     True: n_peaks (and the teeth-available count behind min_peaks_required, the
    #                  rejection floor and the trim floor), frac_positive_heights and frac_vertex_in_window
    #                  count only teeth that are not the lag-0 tooth (_is_lag0_tooth; before the fit, the
    #                  n = 0 window of a comb seeded at t0 < P0/2). Use with lag0_tooth="exclude".
    #   min_peaks_required, min_frac_positive_heights  per-variant thresholds, used when the
    #                  fit_rotation_period arguments are left at None (an explicit argument wins).
    "local_tol_trim_l0x2": dict(_LOCAL_TOL, trim_novertex=True, lag0_tooth="exclude", lag0_gates=True,
                                min_mean_height_snr=P59_SNR_CUTOFF, min_peaks_required=P59_MIN_PEAKS,
                                min_frac_positive_heights=P59_MIN_FRAC_POS),
    "local_tol_trim_l0x2b": dict(_LOCAL_TOL, trim_novertex=True, lag0_tooth="exclude", lag0_gates=True,
                                 min_mean_height_snr=P59B_SNR_CUTOFF, min_peaks_required=P59B_MIN_PEAKS,
                                 min_frac_positive_heights=P59B_MIN_FRAC_POS),
    "lsq_l0x2": dict(solver="lsq", lag0_tooth="exclude", lag0_gates=True, min_mean_height_snr=P59_SNR_CUTOFF,
                     min_peaks_required=P59_MIN_PEAKS, min_frac_positive_heights=P59_MIN_FRAC_POS),
    # P83 (2026-12-15, reports/2026-12-15_p83-evolving-spots/): final checks that tolerate evolving spots. When spots
    # live a few rotations, ACF peak n drifts away from n P and decays, so the late half-lag terms and late teeth fail on
    # correct periods; wrong candidates already fail at the first peak (B full-year v9 candidates failing only these two
    # checks: 2922 of 2980 wrong ones fail the half-lag test at k = 1, against 118 of 291 true-period ones). The variant
    # adds an "early-peaks route": a candidate that fails half_lag_consistency and/or frac_vertex_tol passes both if
    #   evo_half_lag_k / evo_half_lag_min   its first K half-lag terms h(kP) - h((k - 1/2)P) all exceed the margin, and
    #   evo_first_teeth                     frac_vertex_tol over its first K non-lag-0 teeth is >= min_frac_tol.
    # The other comb gates still apply. Every recorded gate value (ranker features) is unchanged; only pass flags move.
    "local_evo_l0x": dict(_LOCAL_TOL, trim_novertex=True, lag0_tooth="exclude", min_mean_height_snr=P44_SNR_CUTOFF,
                          evo_half_lag_k=P83_EVO_HALF_LAG_K, evo_half_lag_min=P83_EVO_HALF_LAG_MIN,
                          evo_first_teeth=P83_EVO_FIRST_TEETH),
}
DEFAULT_COMB_VARIANT = "local_evo_l0x"  # Rae, 2026-12-22 (P83); was "local_tol_trim_l0x" (P44, 2026-11-20), "local_tol_trim" (P43 clean rerun, 2026-11-19), "local_tol" (T32, 2026-11-15), "local_screen2" (T31), "lsq" before
COMB_VARIANT_ENV = "SS_COMB_VARIANT"


def resolve_comb_variant(name: Optional[str] = None) -> tuple:
    """Return (variant_name, spec dict) for `name`, the SS_COMB_VARIANT env var, or the default.

    Raises ValueError for an unknown name, so a typo in a run's environment
    fails loudly instead of silently scoring the default.
    """
    import os
    name = name or os.environ.get(COMB_VARIANT_ENV) or DEFAULT_COMB_VARIANT
    if name not in COMB_VARIANTS:
        raise ValueError(f"unknown comb variant {name!r}; choose from {sorted(COMB_VARIANTS)}")
    return name, dict(COMB_VARIANTS[name])


def _lag0_mode(spec: Optional[dict]) -> bool:
    """True if comb spec `spec` leaves the lag-0 tooth out (P44 key lag0_tooth="exclude")."""
    mode = (spec or {}).get("lag0_tooth", "include")
    if mode not in ("include", "exclude"):
        raise ValueError(f"unknown lag0_tooth {mode!r}; choose 'include' or 'exclude'")
    return mode == "exclude"


def _is_lag0_tooth(center: float, P: float) -> bool:
    """Whether a tooth centred at lag `center` on a comb of period `P` is the lag-0 tooth.

    Same rule as _vertex_stats: the comb centre lies below P/2, i.e. the
    tooth sits on the ACF's trivial lag-0 peak (ACF(0) = 1), whose height says
    nothing about P and whose vertex is pinned against the domain edge.
    """
    return bool(np.isfinite(center) and np.isfinite(P) and center < 0.5 * P)


def lag0_gate_stats(fit: "CombFitResult") -> dict:
    """P59 gate statistics over the surviving teeth that are NOT the lag-0 tooth (_is_lag0_tooth).

    Returns n_peaks_gate (count), frac_positive_gate (fraction with fitted
    height > 0; 0.0 if none) and frac_vertex_in_window_gate (fraction whose
    vertex lies in its frozen window; 0.0 if none).
    """
    pk = [p for p in fit.per_peak.values() if not _is_lag0_tooth(p["center"], fit.P)]
    n = len(pk)
    return dict(n_peaks_gate=n,
                frac_positive_gate=float(np.mean([p["height"] > 0 for p in pk])) if n else 0.0,
                frac_vertex_in_window_gate=float(np.mean([p.get("vertex_in_window", True) for p in pk])) if n else 0.0)


def gate_mean_height_snr(fit: "CombFitResult", diag: dict, spec: Optional[dict] = None) -> float:
    """The mean_height_snr gate's statistic: mean of diag["height_snr"] over the fit's surviving teeth.

    With spec lag0_tooth="exclude" (P44) the lag-0 tooth (_is_lag0_tooth) is
    left out of the mean; NaN if no other tooth survives (the gate then fails).
    diag["height_snr"] is ordered by harmonic index n (assess_rotation_candidate).
    """
    snr = np.asarray(diag["height_snr"], dtype=float)
    if not _lag0_mode(spec):
        return float(np.nanmean(snr)) if snr.size else float("nan")
    ns = sorted(fit.per_peak)
    keep = np.array([not _is_lag0_tooth(fit.per_peak[n]["center"], fit.P) for n in ns], dtype=bool)
    sel = snr[keep] if keep.size == snr.size else snr
    sel = sel[np.isfinite(sel)]
    return float(np.mean(sel)) if sel.size else float("nan")


# --------------------------------------------------------------------------
# Phase-seeding and sanity-filtering utilities
# --------------------------------------------------------------------------
#
# Used by fit_rotation_period (below) to pick a starting phase for a
# candidate that doesn't already have one, and to discard candidates too
# short or too long to plausibly fit. See this module's docstring for why
# these live here rather than in guesses.py, despite superficially looking
# like generic "ACF utilities".

def _teeth_count(P: float, t0: float, lag_max: float) -> int:
    """Number of comb teeth (n=0,1,2,...) that land within [t0, lag_max]
    for period P. Used only as a cheap sanity filter (e.g. discard a
    candidate period so long that fewer than ~2 teeth would even fit in the
    ACF's lag range) -- not for ranking candidates against each other.
    """
    if P <= 0:
        return 0
    return int(np.floor((lag_max - t0) / P)) + 1


def _teeth_in_range(P: float, t0: float, lag_max: float, n_peaks: int, window_frac: float = 0.25) -> int:
    """Number of comb teeth (n < n_peaks) whose fitting window _build_windows
    would actually build, i.e. whose centre t0 + n*P lies at least
    <= lag_max (the same rule _build_windows uses), capped at n_peaks.
    Used for the adaptive peak gate in fit_rotation_period.
    """
    if P <= 0:
        return 0
    edge = lag_max
    return int(min(n_peaks, max(0, int(np.floor((edge - t0) / P)) + 1)))


def default_comb_weight(n: int) -> float:
    """Default per-tooth weight for comb_score: 1/(n+1). Teeth at low n
    (short lags) are weighted more heavily than teeth at high n (long
    lags). This reflects a real physical expectation: starspots evolve
    (grow, decay, migrate in longitude) on timescales that are often not
    much longer than the rotation period itself, so the periodic signal
    typically becomes less coherent -- and the corresponding ACF peaks
    genuinely weaker and less trustworthy -- at longer lags. Weighting the
    early teeth more heavily makes phase/period estimates rely more on the
    part of the ACF where the periodic signal is most likely to still look
    like the star's actual current rotation, rather than being pulled
    around by whatever noise happens to be doing at lag 10P.
    """
    return 1.0 / (n + 1)


def comb_score(
    acf_lags: np.ndarray,
    acf: np.ndarray,
    P: float,
    t0: float,
    n_max: Optional[int] = None,
    lag_max: Optional[float] = None,
    weight_func: Optional[Callable[[int], float]] = None,
) -> float:
    """Score how well a comb of teeth at t0 + n*P (n=0,1,2,...) lines up
    with tall points of the ACF. Larger is better.

    This is a *weighted* average of the (linearly-interpolated) ACF value
    at each comb tooth, using `weight_func(n)` as the weight for tooth n
    (default: default_comb_weight, i.e. 1/(n+1) -- see its docstring for
    why). It is intentionally cheap (no fitting) and is used only for two
    things in this module: (a) picking the best phase t0 for a given
    candidate period during _grid_search_t0, and (b) optional diagnostics.
    It is NOT used to rank candidate periods against each other -- that's
    what the actual joint comb fit in fit_rotation_period is for.
    """
    if weight_func is None:
        weight_func = default_comb_weight
    if lag_max is None:
        lag_max = acf_lags[-1]
    if n_max is None:
        n_max = int(np.floor((lag_max - t0) / P)) if P > 0 else 0
    n_max = max(n_max, 0)

    n = np.arange(0, n_max + 1)
    comb_lags = t0 + n * P
    in_range = comb_lags <= lag_max
    comb_lags = comb_lags[in_range]
    n = n[in_range]
    if len(comb_lags) == 0:
        return -np.inf

    vals = np.interp(comb_lags, acf_lags, acf)
    weights = np.array([weight_func(int(nn)) for nn in n])
    return float(np.sum(weights * vals) / np.sum(weights))


def _short_period_group_key(method: str) -> Optional[str]:
    """Map a candidate's method string to a short-period-family group key,
    or None if it doesn't belong to one of the three known short-period-
    focused families. Used by cap_short_period_candidates to decide which
    candidates the cap applies to.

    All guess_acf_fft_highpass window variants ("acf_fft_hp2d",
    "acf_fft_hp5d", "acf_fft_hp10d", ...) map to the SAME group
    ("acf_fft_highpass"), since every smoothing window in that function
    searches the same [min_period, max_period] band -- they're different
    filtering choices applied to the same underlying period range, not
    different bands, so the cap should apply to their combined output
    rather than separately per window (which would defeat the point: 5
    windows x top_n each would still let the total balloon).
    """
    if method in ("lombscargle_short", "acf_fft_short"):
        return method
    if method.startswith("acf_fft_hp"):
        return "acf_fft_highpass"
    return None


def cap_short_period_candidates(
    guesses: list,
    acf_lags: np.ndarray,
    acf: np.ndarray,
    min_lag: float,
    top_n: int = 3,
    scoring_n_phase: int = 40,
) -> list:
    """Prune the short-period-focused candidate families
    (lombscargle_short, acf_fft_short, acf_fft_highpass) down to their
    top `top_n` candidates each, ranked by comb_score, before they reach
    the expensive joint comb fit. Candidates from every other method pass
    through unchanged.

    Why this exists: these three families exist specifically to search a
    narrow period band more finely than the general-purpose methods do,
    which means they can propose many candidates clustered in a small
    part of parameter space (e.g. acf_fft_highpass alone can return up to
    len(smooth_windows) * n_guesses candidates -- 25 with the defaults).
    Every one of those gets fully joint-fit by fit_rotation_period unless
    pruned first, which (a) is expensive (a single joint fit costs ~2-3
    orders of magnitude more than a comb_score evaluation -- see this
    project's timing notes) and (b) increases the chance that one
    candidate exploits the near-lag-0 comb pitfall purely by having more
    rolls of the dice (see this project's near-lag-0 regression case
    study). We don't need every short-period candidate fit -- just the
    few most promising ones -- so this cheaply ranks them first with the
    same comb_score used to seed t0 elsewhere, and only lets the survivors
    through to the expensive step.

    Parameters
    ----------
    guesses : list[InitialGuess]
        The full candidate pool (typically from gather_initial_guesses
        and/or calling several guess_* functions directly).
    acf_lags, acf : the ACF being fit against.
    min_lag : lower bound for the t0 grid search (see _grid_search_t0),
        for any candidate that doesn't already have a t0.
    top_n : int
        Number of candidates to keep per short-period family (default 3).
    scoring_n_phase : int
        Phase-grid resolution used for the t0 search here (default 40,
        vs. _grid_search_t0's own default of 200). A coarser grid is fine:
        _grid_search_t0 is explicitly documented as "a coarse, cheap
        phase estimate meant to seed the real joint fit -- not a fit in
        itself" regardless of which caller derives it, so there's no
        precision this cap's ranking pass needs that the survivors'
        eventual joint fit doesn't already tolerate. This t0 IS carried
        forward onto survivors (fit_rotation_period reuses it rather than
        re-deriving one), since re-searching at full resolution for the
        few candidates that already have a perfectly adequate seed would
        just re-spend the time this function exists to save.

    Returns
    -------
    list[InitialGuess]
        All non-short-period-family candidates, unchanged, plus up to
        `top_n` per short-period family, each with its t0 filled in (if
        it didn't already have one) and its comb_score recorded in `info`
        (key "comb_score"), sorted highest-score-first within each
        family.
    """
    groups: dict = {}
    passthrough = []
    for g in guesses:
        key = _short_period_group_key(g.method)
        if key is None:
            passthrough.append(g)
        else:
            groups.setdefault(key, []).append(g)

    capped = []
    for group_guesses in groups.values():
        scored = []
        for g in group_guesses:
            t0 = g.t0 if g.t0 is not None else _grid_search_t0(
                acf_lags, acf, g.P0, min_lag=min_lag, n_phase=scoring_n_phase
            )
            score = comb_score(acf_lags, acf, g.P0, t0)
            scored.append((score, replace(g, t0=t0, info={**g.info, "comb_score": score})))
        scored.sort(key=lambda x: x[0], reverse=True)
        capped.extend(g for _, g in scored[:top_n])

    return passthrough + capped


def _grid_search_t0(
    acf_lags: np.ndarray,
    acf: np.ndarray,
    P0: float,
    min_lag: float,
    n_phase: int = 200,
    n_teeth_for_score: int = 5,
    weight_func: Optional[Callable[[int], float]] = None,
    skip_lag0_tooth: bool = False,
) -> float:
    """Given a candidate period P0, grid-search the phase t0 in
    [lo, lo + P0) that maximizes comb_score, where lo = max(min_lag,
    P0/2) if skip_lag0_tooth else min_lag (default). The returned t0 is
    itself the lag of the (n=0) tooth. This is a coarse, cheap phase
    estimate meant to seed the real joint fit -- not a fit in itself.

    Why skip_lag0_tooth (2026-10-13): with lo = min_lag (a few cadences),
    comb_score almost always picks t0 ~ min_lag, because ACF ~ 1 there --
    the trivial lag-0 peak, which every candidate period "matches". The
    n=0 window then sits on the ACF's lag-0 decay, its vertex is pulled
    to negative lag and P gets biased. With 8 teeth that is one bad window
    out of 8 (tolerated by min_frac_vertex_in_window=0.8); for a long
    period with only 2-3 teeth in range it sinks the whole fit. Starting
    the grid at P0/2 makes the first tooth the first genuine peak (~P0).
    fit_rotation_period enables this ONLY for unsaturated combs (fewer than
    n_peaks genuine teeth in range, i.e. P >~ lag_max / n_peaks): for
    saturated, short-period combs the lag-0 window turned out to act as
    an implicit noise filter (with it skipped everywhere, synthetic n=200
    seed 0 gained 5 confidently-wrong ~0.2-0.5 d answers on low-SNR stars --
    the open-issue-10 pathology), so their seeding is left unchanged.
    """
    lo = max(min_lag, 0.5 * P0) if skip_lag0_tooth else min_lag
    trial_t0 = np.linspace(lo, lo + P0, n_phase, endpoint=False)
    scores = _comb_scores_over_t0(acf_lags, acf, P0, trial_t0, n_teeth_for_score, weight_func)
    return float(trial_t0[int(np.argmax(scores))])


def _comb_scores_over_t0(
    acf_lags: np.ndarray,
    acf: np.ndarray,
    P: float,
    trial_t0: np.ndarray,
    n_max: int,
    weight_func: Optional[Callable[[int], float]] = None,
) -> list:
    """comb_score(acf_lags, acf, P, t0, n_max=n_max, weight_func=weight_func)
    for every t0 in `trial_t0`, bit-identical to calling it in a loop.

    T12 (2026-11-12): _grid_search_t0 called comb_score 200 times per
    candidate, ~80 us each, almost all per-call numpy overhead (~8% of a
    star's wall time). Here the tooth lags and the ACF interpolation are
    computed for all trial phases at once (elementwise, so every value is
    the same float as before). The two sums stay per-row np.sum calls on
    contiguous 1-D slices of the in-range teeth, exactly the arrays
    comb_score sums: a single axis=1 reduction over zero-padded rows could
    differ in the last bit (numpy's reduction order), so it is not used.
    tests/test_t12_speedups.py checks equality against comb_score.
    """
    if weight_func is None:
        weight_func = default_comb_weight
    lag_max = acf_lags[-1]
    n = np.arange(0, max(n_max, 0) + 1)
    weights = np.array([weight_func(int(nn)) for nn in n])
    comb_lags = np.asarray(trial_t0, dtype=float)[:, None] + n * P  # same op order as comb_score
    # in-range teeth form a prefix of each row (lags increase with n)
    n_in = np.count_nonzero(comb_lags <= lag_max, axis=1)
    vals = np.interp(comb_lags, acf_lags, acf)
    prod = weights * vals
    wsum = [None] + [np.sum(weights[:k]) for k in range(1, len(n) + 1)]
    scores = []
    for i, k in enumerate(n_in):
        if k == 0:
            scores.append(-np.inf)
        else:
            scores.append(float(np.sum(prod[i, :k]) / wsum[k]))
    return scores


# --------------------------------------------------------------------------
# Joint comb fit (single candidate)
# --------------------------------------------------------------------------

@dataclass
class PeakWindow:
    n: int              # harmonic index (0, 1, 2, ...)
    lag_lo: float
    lag_hi: float
    mask: np.ndarray     # boolean mask into acf_lags/acf
    nominal_hi: Optional[float] = None  # unclipped upper bound if the ACF's end clipped this window


def _build_windows(
    acf_lags: np.ndarray,
    P0: float,
    t0: float,
    n_peaks: int,
    window_frac: float = 0.25,
    max_points_per_window: Optional[int] = None,
) -> list:
    """Build one fitting window per harmonic n=0..n_peaks-1, each spanning
    +/- window_frac * P0 around the expected center t0 + n*P0, clipped to
    the available lag range. Windows are frozen once built: point selection
    happens once, before optimization, rather than being re-derived every
    iteration as P and t0 are refined.

    Upper edge (2026-10-13): a window clipped by the end of the ACF keeps
    its NOMINAL upper bound in `nominal_hi`; the vertex-in-window check uses
    it (see _fit_single_candidate). With only its rising side in range, a
    clipped window's vertex legitimately lands past the data, and judging it
    against the clipped bound failed the vertex gate on 6/12 clean 1-sector
    P = 0.17 B stars (4th tooth at 4P = 0.68 B, right at the ACF's end).
    Dropping clipped windows instead was tried and made P = B/3 unfittable
    (its 2nd tooth is always clipped).

    max_points_per_window: if set, a window with more ACF points than this
    is stride-decimated to at most that many (evenly spaced, both ends
    kept). A 3-parameter parabola over a smooth ACF peak gains nothing from
    hundreds of points, but least_squares' per-iteration SVD cost scales
    with them; long periods on the ~0.7 B ACF otherwise give windows of
    ~P/(2 dt) ~ 1000 points each (profiled 2026-10-13).
    """
    lag_min, lag_max = acf_lags[0], acf_lags[-1]
    half_width = window_frac * P0
    windows = []
    for n in range(n_peaks):
        center = t0 + n * P0
        lo = max(center - half_width, lag_min)
        hi = min(center + half_width, lag_max)
        if lo >= hi or center > lag_max:
            break
        mask = (acf_lags >= lo) & (acf_lags <= hi)
        if max_points_per_window is not None and mask.sum() > max_points_per_window:
            idx = np.flatnonzero(mask)
            keep = idx[np.unique(np.round(np.linspace(0, len(idx) - 1, max_points_per_window)).astype(int))]
            mask = np.zeros_like(mask)
            mask[keep] = True
        if mask.sum() < 4:
            # not enough points to constrain a 3-parameter parabola well
            continue
        windows.append(PeakWindow(n=n, lag_lo=lo, lag_hi=hi, mask=mask,
                                  nominal_hi=(center + half_width) if hi < center + half_width else None))
    return windows


def _local_vertex(lag: np.ndarray, y: np.ndarray, wt: np.ndarray, lo: float, hi: float) -> float:
    """Vertex of a weighted quadratic fit over one window, or NaN (upward, or vertex outside [lo, hi]).

    Same parametrisation as _fit_comb_local's per-window fit (lag scaled to the
    window's half-width), so a tracked window's vertex is the one the local
    solver will find in it.
    """
    mid, hw = 0.5 * (hi + lo), max(0.5 * (hi - lo), 1e-12)
    z = (lag - mid) / hw
    X = np.column_stack([np.ones_like(z), z, z * z]) * wt[:, None]
    coef = np.linalg.lstsq(X, y * wt, rcond=None)[0]
    if coef[2] < 0:
        zv = -coef[1] / (2.0 * coef[2])
        if abs(zv) <= 1.0:
            return float(mid + zv * hw)
    return float("nan")


def _build_windows_tracked(
    acf_lags: np.ndarray,
    acf: np.ndarray,
    P0: float,
    t0: float,
    n_peaks: int,
    window_frac: float = 0.25,
    max_points_per_window: Optional[int] = None,
    weights: Optional[np.ndarray] = None,
) -> list:
    """Windows that follow the ACF's peaks (T32 idea 1, comb variant "local_track").

    Like _build_windows (same half-width window_frac * P0, decimation, clipping
    and nominal_hi rule), but window n is centred where tooth n is expected
    from the teeth already found rather than at t0 + n P0:
        centre_n = v_last + (n - n_last) * P_est,
    v_last being the local vertex (_local_vertex) of the last window that had
    one, and P_est = P0 until two vertices exist, then the slope of a line
    through every vertex so far. A slowly drifting comb (P0 off by a few per
    cent, or a smooth phase drift) therefore stays inside its windows instead
    of walking out of frozen n P0 windows. A window without a vertex keeps
    the prediction and does not move the track. n = 0 is centred on t0 as
    before.
    """
    lag_min, lag_max = acf_lags[0], acf_lags[-1]
    half_width = window_frac * P0
    wts = None if weights is None else np.asarray(weights, dtype=float)
    windows, vn, vc = [], [], []
    for n in range(n_peaks):
        if vc:
            if len(vc) >= 2:
                P_est = float(np.polyfit(vn, vc, 1)[0])
            else:
                P_est = P0
            center = vc[-1] + (n - vn[-1]) * P_est
        else:
            center = t0 + n * P0
        lo = max(center - half_width, lag_min)
        hi = min(center + half_width, lag_max)
        if lo >= hi or center > lag_max:
            break
        mask = (acf_lags >= lo) & (acf_lags <= hi)
        if max_points_per_window is not None and mask.sum() > max_points_per_window:
            idx = np.flatnonzero(mask)
            keep = idx[np.unique(np.round(np.linspace(0, len(idx) - 1, max_points_per_window)).astype(int))]
            mask = np.zeros_like(mask)
            mask[keep] = True
        if mask.sum() < 4:
            continue
        windows.append(PeakWindow(n=n, lag_lo=lo, lag_hi=hi, mask=mask,
                                  nominal_hi=(center + half_width) if hi < center + half_width else None))
        wt = np.ones(int(mask.sum())) if wts is None else wts[mask]
        v = _local_vertex(acf_lags[mask], acf[mask], wt, lo, hi)
        if np.isfinite(v):
            vn.append(float(n))
            vc.append(v)
    return windows


def _comb_model_setup(
    windows: list,
    acf_lags: np.ndarray,
    acf: np.ndarray,
    P0: float,
    t0: float,
    P_bounds_frac: float = 0.3,
    allow_jitter: bool = True,
    jitter_frac: float = 0.05,
    weights: Optional[np.ndarray] = None,
) -> dict:
    """Build the joint comb-of-parabolae least-squares problem for
    _fit_comb_core: starting vector, bounds, parameter-index layout, and the
    residual / analytic-Jacobian closures.

    Split out of _fit_comb_core (2026-10-13) so the weighted residual and its
    Jacobian can be unit-tested against finite differences.

    Parameters
    ----------
    windows : list[PeakWindow] from _build_windows.
    acf_lags, acf : the ACF being fit.
    P0, t0 : starting period and phase.
    P_bounds_frac, allow_jitter, jitter_frac : see _fit_comb_core.
    weights : optional per-lag weights aligned with acf_lags (typically
        sqrt(pair count / pair count at lag 0), see fit_rotation_period's
        acf_counts). The residual for point i becomes w_i * (model - acf);
        the Jacobian rows are scaled by the same w_i. None = unweighted.

    Returns
    -------
    dict with residual, jacobian (callables of the parameter vector), x0,
    lb, ub, and index bookkeeping (idx_P, idx_t0, idx_A0, idx_h0, ns,
    centers (callable), total_pts, n_params).
    """
    m = len(windows)
    ns = [w.n for w in windows]
    lag_subs = [acf_lags[w.mask] for w in windows]
    acf_subs = [acf[w.mask] for w in windows]
    if weights is None:
        w_subs = [np.ones(len(l)) for l in lag_subs]
    else:
        w_subs = [np.asarray(weights, dtype=float)[w.mask] for w in windows]
    n_points = [len(l) for l in lag_subs]
    total_pts = sum(n_points)
    starts = np.cumsum([0] + n_points)  # residual-block start offsets

    delta_positions = [i for i, n in enumerate(ns) if n > 0] if allow_jitter else []
    n_delta = len(delta_positions)
    delta_pos_of = {i: k for k, i in enumerate(delta_positions)}  # window idx -> delta slot

    idx_P, idx_t0 = 0, 1
    idx_delta0 = 2
    idx_A0 = idx_delta0 + n_delta
    idx_h0 = idx_A0 + m
    n_params = idx_h0 + m

    x0 = np.zeros(n_params)
    lb = np.full(n_params, -np.inf)
    ub = np.full(n_params, np.inf)

    x0[idx_P] = P0
    lb[idx_P], ub[idx_P] = P0 * (1 - P_bounds_frac), P0 * (1 + P_bounds_frac)
    x0[idx_t0] = t0
    lb[idx_t0], ub[idx_t0] = t0 - 0.5 * P0, t0 + 0.5 * P0
    for i in delta_positions:
        pos = idx_delta0 + delta_pos_of[i]
        lb[pos], ub[pos] = -jitter_frac * P0, jitter_frac * P0

    for i, w in enumerate(windows):
        acf_sub, lag_sub = acf_subs[i], lag_subs[i]
        h0_guess = float(np.max(acf_sub))
        half_w = 0.5 * (w.lag_hi - w.lag_lo)
        edge_drop = h0_guess - float(np.min(acf_sub))
        A0_guess = max(edge_drop, 1e-6) / max(half_w**2, 1e-6)
        x0[idx_A0 + i] = A0_guess
        lb[idx_A0 + i] = 0.0  # forces downward-opening
        x0[idx_h0 + i] = h0_guess

    ns_arr = np.array(ns, dtype=float)

    def _centers(x):
        P, t0v = x[idx_P], x[idx_t0]
        c = t0v + ns_arr * P
        for i in delta_positions:
            c[i] += x[idx_delta0 + delta_pos_of[i]]
        return c

    # T12 (2026-11-12): residual and jacobian are evaluated over all windows
    # at once on concatenated per-point arrays (each window's A, h, centre and
    # n repeated over its points) instead of a Python loop over windows. Every
    # element goes through the same elementwise operations in the same order
    # as the per-window loop did, so the floats are identical (checked in
    # tests/test_t12_speedups.py); ~2x faster per call (~13k residual and ~9k
    # jacobian calls per 9 stars in the 2026-11-12 profile).
    win_of_pt = np.repeat(np.arange(m), n_points)  # window index of each residual row
    lag_all = np.concatenate(lag_subs) if m else np.empty(0)
    acf_all = np.concatenate(acf_subs) if m else np.empty(0)
    w_all = np.concatenate(w_subs) if m else np.empty(0)
    w2_all = w_all * 2.0
    neg_w_all = -w_all
    n_all = np.asarray(ns, dtype=float)[win_of_pt] if m else np.empty(0)
    rows = np.arange(total_pts)
    col_A = idx_A0 + win_of_pt
    col_h = idx_h0 + win_of_pt
    has_delta = np.array([i in delta_pos_of for i in range(m)], dtype=bool)[win_of_pt] if m else np.empty(0, bool)
    rows_delta = rows[has_delta]
    col_delta = np.array([idx_delta0 + delta_pos_of.get(i, 0) for i in range(m)], dtype=int)[win_of_pt][has_delta] \
        if m else np.empty(0, int)

    def residual(x):
        centers = _centers(x)
        A = x[idx_A0:idx_A0 + m][win_of_pt]
        h = x[idx_h0:idx_h0 + m][win_of_pt]
        c = centers[win_of_pt]
        return w_all * ((h - A * (lag_all - c) ** 2) - acf_all)

    def jacobian(x):
        centers = _centers(x)
        A = x[idx_A0:idx_A0 + m][win_of_pt]
        c = centers[win_of_pt]
        J = np.zeros((total_pts, n_params))
        diff = lag_all - c
        dresid_dc = w2_all * A * diff  # d/dc[w*(h - A*(lag-c)^2)] = 2*w*A*(lag-c)
        J[rows, col_A] = neg_w_all * diff**2
        J[rows, col_h] = w_all
        J[:, idx_P] = dresid_dc * n_all
        J[:, idx_t0] = dresid_dc
        J[rows_delta, col_delta] = dresid_dc[has_delta]
        return J

    # T31: the same Jacobian as a CSR sparse matrix (<= 5 nonzeros per row),
    # for tr_solver="lsmr". Column order inside each row doesn't matter to CSR.
    def jacobian_sparse(x):
        from scipy.sparse import csr_matrix
        centers = _centers(x)
        A = x[idx_A0:idx_A0 + m][win_of_pt]
        c = centers[win_of_pt]
        diff = lag_all - c
        dresid_dc = w2_all * A * diff
        r = np.concatenate([rows, rows, rows, rows, rows_delta])
        cidx = np.concatenate([col_A, col_h, np.full(total_pts, idx_P), np.full(total_pts, idx_t0), col_delta])
        v = np.concatenate([neg_w_all * diff**2, w_all, dresid_dc * n_all, dresid_dc, dresid_dc[has_delta]])
        return csr_matrix((v, (r, cidx)), shape=(total_pts, n_params))

    return dict(residual=residual, jacobian=jacobian, jacobian_sparse=jacobian_sparse, x0=x0, lb=lb, ub=ub,
                idx_P=idx_P, idx_t0=idx_t0, idx_A0=idx_A0, idx_h0=idx_h0,
                ns=ns, centers=_centers, total_pts=total_pts, n_params=n_params,
                idx_delta0=idx_delta0, delta_pos_of=delta_pos_of)


def _warm_start_vector(st: dict, init: dict) -> np.ndarray:
    """Starting vector for _fit_comb_core from a previous solution (`init`: P, t0, centers, A, h keyed by n).

    st is _comb_model_setup's dict. Jitter terms are the init centers' offsets
    from the comb t0 + n*P. Everything is clipped into [lb, ub].
    """
    x0 = st["x0"].copy()
    P, t0 = float(init["P"]), float(init["t0"])
    x0[st["idx_P"]], x0[st["idx_t0"]] = P, t0
    for i, n in enumerate(st["ns"]):
        if i in st["delta_pos_of"]:
            x0[st["idx_delta0"] + st["delta_pos_of"][i]] = init["centers"][n] - (t0 + n * P)
        x0[st["idx_A0"] + i] = init["A"][n]
        x0[st["idx_h0"] + i] = init["h"][n]
    return np.clip(x0, st["lb"], st["ub"])


def _best_center_in_bounds(lag: np.ndarray, y: np.ndarray, wt: np.ndarray, lo: float, hi: float,
                           n_grid: int = 41) -> float:
    """Centre c in [lo, hi] minimising one window's weighted residual of y ~ h - A (lag - c)^2, A >= 0 (P43).

    For each trial centre, (h, A) is the closed-form 2-parameter weighted least-squares solution (A < 0 ->
    A = 0, h = weighted mean), as in _fit_comb_local step 4. The residual sum of squares is evaluated on an
    even grid of n_grid centres over [lo, hi] (a numerical resolution, not a decision threshold), then the
    minimum is refined by one parabola through the best grid point and its neighbours, clipped to [lo, hi].
    This is what the joint lsq fit does for a tooth through its bounded jitter term; the local solver
    otherwise pins a tooth without a free vertex at the comb position.
    """
    if not hi > lo:
        return float(lo)
    cs = np.linspace(lo, hi, n_grid)
    w2 = wt ** 2

    def _ss(c_arr):
        d2 = (lag[None, :] - np.asarray(c_arr, dtype=float)[:, None]) ** 2
        S0 = np.sum(w2)
        S1 = d2 @ w2
        S2 = (d2 * d2) @ w2
        Sy = float(np.sum(w2 * y))
        Sdy = d2 @ (w2 * y)
        det = S0 * S2 - S1 * S1
        with np.errstate(divide="ignore", invalid="ignore"):
            h = (Sy * S2 - S1 * Sdy) / det
            A = (S1 * Sy - S0 * Sdy) / det
        bad = ~(A > 0) | ~np.isfinite(h)
        A = np.where(bad, 0.0, A)
        h = np.where(bad, Sy / max(S0, 1e-300), h)
        r = y[None, :] - (h[:, None] - A[:, None] * d2)
        return (r * r) @ w2

    ss = _ss(cs)
    k = int(np.argmin(ss))
    c = float(cs[k])
    if 0 < k < n_grid - 1:
        y0, y1, y2 = ss[k - 1], ss[k], ss[k + 1]
        den = y0 - 2.0 * y1 + y2
        if den > 0:
            step = cs[1] - cs[0]
            c_ref = float(np.clip(c + 0.5 * step * (y0 - y2) / den, lo, hi))
            if _ss([c_ref])[0] <= y1:
                c = c_ref
    return c


def _fit_comb_local(
    windows: list,
    acf_lags: np.ndarray,
    acf: np.ndarray,
    P0: float,
    t0: float,
    P_bounds_frac: float = 0.3,
    allow_jitter: bool = True,
    jitter_frac: float = 0.05,
    weights: Optional[np.ndarray] = None,
    n_irls: int = 4,
    weight_mode: str = "none",
    drift: bool = False,
    center_search=False,
) -> dict:
    """Comb fit from independent per-peak fits (T31 comb variant "local").

    P43 option: center_search=True places every tooth WITHOUT a usable free
    vertex (including the lag-0 tooth) at the centre within +/- jitter_frac *
    P0 of its comb position that best fits that window
    (_best_center_in_bounds), instead of exactly on the comb position. The
    joint lsq fit gives such teeth the same freedom through its jitter (and,
    for n = 0, its jointly fitted t0). P and t0 still come from the free
    vertices only, so the vertex statistics are unchanged.

    T32 options (defaults reproduce T31's "local" exactly):
    weight_mode="height" multiplies each vertex's IRLS weight by its peak's
    fitted height (vertex value of the free quadratic, clipped at 0) times
    the window's mean pair-count weight, so low, noisy late teeth pull less
    on P and t0. drift=True adds a quadratic term to the vertex fit,
    c_n = t0 + n P + a n^2, when >= 4 vertices on >= 4 distinct n are
    usable: P, t0 (and their errors) still come from the linear fit, but the
    comb centres are placed on the quadratic, and `a` is returned.
    The return dict also carries `local_info` (free vertices and heights per
    n, and the comb model t0/P/a the centres were placed on), read by
    _vertex_stats.

    Same idea as the joint fit -- evenly spaced, downward-opening parabolae on
    the ACF's repeated peaks -- but solved in closed form, without an
    iterative optimizer:

    1. Each window gets its own weighted quadratic fit, y = a0 + a1 z + a2 z^2
       (z = lag scaled to the window's half-width). A window whose parabola
       opens downward (a2 < 0) with its vertex inside the window gives a
       local peak location c_n.
    2. P and t0 come from a robust weighted line fit c_n = t0 + n P over those
       windows (iteratively reweighted with soft-L1 weights, residual scale
       jitter_frac * P0 / 2, like the joint fit's soft_l1 loss), clipped to the
       joint fit's bounds (P0 * (1 +/- P_bounds_frac), t0 +/- P0/2). With fewer
       than two usable windows, P0 and t0 are kept.
    3. Each window's center is the comb position t0 + n P plus its own offset
       c_n - (t0 + n P), clipped to +/- jitter_frac * P0 (the joint fit's
       jitter bound; none for n = 0 or allow_jitter=False, and none for windows
       without a usable local vertex).
    4. With the center fixed, height h and curvature A >= 0 are a 2-parameter
       weighted linear least-squares problem per window (A < 0 -> A = 0 and h
       = the weighted mean).

    Returns the same dict as _fit_comb_core. redchi uses the same weighted
    residuals and degrees of freedom as the joint model; P_err / t0_err come
    from the line fit's covariance (None with only two usable windows).
    `raw` is a small record (solver name, number of usable vertices), not a
    scipy OptimizeResult.
    """
    from types import SimpleNamespace
    m = len(windows)
    ns = np.array([w.n for w in windows], dtype=float)
    subs = []
    c_loc = np.full(m, np.nan)
    h_loc = np.full(m, np.nan)   # T32: vertex value of the free quadratic
    wmean = np.ones(m)           # T32: mean pair-count weight per window
    for i, w in enumerate(windows):
        lag, y = acf_lags[w.mask], acf[w.mask]
        wt = np.ones(len(lag)) if weights is None else np.asarray(weights, dtype=float)[w.mask]
        subs.append((lag, y, wt))
        wmean[i] = float(np.mean(wt)) if len(wt) else 0.0
        mid = 0.5 * (w.lag_hi + w.lag_lo)
        hw = max(0.5 * (w.lag_hi - w.lag_lo), 1e-12)
        z = (lag - mid) / hw
        X = np.column_stack([np.ones_like(z), z, z * z]) * wt[:, None]
        coef = np.linalg.lstsq(X, y * wt, rcond=None)[0]
        if coef[2] < 0:
            zv = -coef[1] / (2.0 * coef[2])
            if abs(zv) <= 1.0:
                c_loc[i] = mid + zv * hw
                h_loc[i] = coef[0] - coef[1] ** 2 / (4.0 * coef[2])

    P, t0f, P_err, t0_err = float(P0), float(t0), None, None
    ok = np.isfinite(c_loc)
    use = ok.copy()
    base_w = None
    if weight_mode == "height":
        use = ok & (np.nan_to_num(h_loc, nan=-1.0) > 0)
    elif weight_mode != "none":
        raise ValueError(f"unknown weight_mode {weight_mode!r}")
    a_drift, model_q = 0.0, None
    if use.sum() >= 2 and np.unique(ns[use]).size >= 2:
        nn, cc = ns[use], c_loc[use]
        if weight_mode == "height":
            base_w = h_loc[use] * wmean[use]
            base_w = base_w / np.max(base_w)
        X = np.column_stack([np.ones_like(nn), nn])
        f = max(0.5 * jitter_frac * P0, 1e-12)
        rw = np.ones(len(nn))
        for _ in range(n_irls):
            sw = np.sqrt(rw) if base_w is None else np.sqrt(rw * base_w)
            b0, b1 = np.linalg.lstsq(X * sw[:, None], cc * sw, rcond=None)[0]
            r = cc - (b0 + b1 * nn)
            rw_used = rw if base_w is None else rw * base_w
            rw = 1.0 / np.sqrt(1.0 + (r / f) ** 2)
        P = float(np.clip(b1, P0 * (1 - P_bounds_frac), P0 * (1 + P_bounds_frac)))
        if P != b1:  # clipped: re-derive t0 for the clipped slope
            b0 = float(np.sum(rw_used * (cc - nn * P)) / np.sum(rw_used))
        t0f = float(np.clip(b0, t0 - 0.5 * P0, t0 + 0.5 * P0))
        if len(nn) > 2:
            r = cc - (t0f + P * nn)
            s2 = float(np.sum(rw_used * r**2) / (len(nn) - 2))
            cov = s2 * np.linalg.pinv((X * rw_used[:, None]).T @ X)
            P_err, t0_err = float(np.sqrt(cov[1, 1])), float(np.sqrt(cov[0, 0]))
        if drift and P == b1 and len(nn) >= 4 and np.unique(nn).size >= 4:
            # T32 idea 3: same IRLS weights, one extra column n^2
            Xq = np.column_stack([np.ones_like(nn), nn, nn * nn])
            q = np.sqrt(rw_used)
            for _ in range(n_irls):
                q0, q1, q2 = np.linalg.lstsq(Xq * q[:, None], cc * q, rcond=None)[0]
                rq = cc - (q0 + q1 * nn + q2 * nn * nn)
                wq = 1.0 / np.sqrt(1.0 + (rq / f) ** 2)
                q = np.sqrt(wq if base_w is None else wq * base_w)
            a_drift, model_q = float(q2), (float(q0), float(q1), float(q2))

    def _model_center(n):
        """Comb centre for tooth n: the linear comb, or the quadratic-drift comb if fit."""
        if model_q is None:
            return t0f + n * P
        return model_q[0] + model_q[1] * n + model_q[2] * n * n

    centers, A_fit, h_fit, resid = {}, {}, {}, []
    n_delta = 0
    for i, w in enumerate(windows):
        lag, y, wt = subs[i]
        c = _model_center(w.n)
        if allow_jitter and w.n > 0:
            n_delta += 1
            if ok[i]:
                c += float(np.clip(c_loc[i] - c, -jitter_frac * P0, jitter_frac * P0))
        if center_search and allow_jitter and not ok[i]:
            if w.n == 0:
                n_delta += 1  # one more fitted parameter (lsq: the lag-0 tooth moves with t0)
                if center_search == "t0" and w.lag_lo <= acf_lags[0]:
                    # the lag-0 tooth (window clipped by the ACF's start): lsq's freedom for it is its
                    # t0 bound, seed +/- P0/2; the ACF is symmetric about lag 0, so its peak cannot
                    # lie before the first lag.
                    lo_c, hi_c = max(t0 - 0.5 * P0, float(acf_lags[0])), t0 + 0.5 * P0
                else:
                    lo_c, hi_c = c - jitter_frac * P0, c + jitter_frac * P0
            else:
                lo_c, hi_c = c - jitter_frac * P0, c + jitter_frac * P0
            c = _best_center_in_bounds(lag, y, wt, lo_c, hi_c)
        d2 = (lag - c) ** 2
        X = np.column_stack([np.ones_like(d2), -d2]) * wt[:, None]
        h, A = np.linalg.lstsq(X, y * wt, rcond=None)[0]
        if not A > 0:
            A = 0.0
            h = float(np.sum(wt**2 * y) / max(np.sum(wt**2), 1e-300))
        centers[w.n], A_fit[w.n], h_fit[w.n] = float(c), float(A), float(h)
        resid.append(wt * ((h - A * d2) - y))
    resid = np.concatenate(resid) if resid else np.empty(0)
    dof = len(resid) - (2 + n_delta + 2 * m)
    redchi = float(np.sum(resid**2) / dof) if dof > 0 else float("nan")
    local_info = dict(free_vertex={w.n: float(c_loc[i]) for i, w in enumerate(windows)},
                      free_height={w.n: float(h_loc[i]) for i, w in enumerate(windows)},
                      model_t0=(model_q[0] if model_q else t0f), model_P=(model_q[1] if model_q else P),
                      drift_a=a_drift, drift_fit=model_q is not None)
    return dict(P=P, P_err=P_err, t0=t0f, t0_err=t0_err, redchi=redchi, success=True,
                centers=centers, A=A_fit, h=h_fit, local_info=local_info,
                raw=SimpleNamespace(solver="local", n_vertices=int(ok.sum()), success=True))


def _comb_model_functions(windows, acf_lags, acf, P0, t0, weights=None, **kwargs):
    """Convenience accessor for tests/diagnostics: (residual, jacobian, x0)
    of the joint comb model built by _comb_model_setup (same arguments)."""
    st = _comb_model_setup(windows, acf_lags, acf, P0, t0, weights=weights, **kwargs)
    return st["residual"], st["jacobian"], st["x0"]


def _fit_comb_core(
    windows: list,
    acf_lags: np.ndarray,
    acf: np.ndarray,
    P0: float,
    t0: float,
    P_bounds_frac: float = 0.3,
    allow_jitter: bool = True,
    jitter_frac: float = 0.05,
    loss: str = "soft_l1",
    weights: Optional[np.ndarray] = None,
    tol: float = 1e-6,
    tr_solver: str = "exact",
    init: Optional[dict] = None,
):
    """Fit the joint comb-of-parabolae model directly via
    scipy.optimize.least_squares with a hand-derived ANALYTIC Jacobian,
    rather than through lmfit.Parameters with a finite-difference Jacobian.

    Why: profiling found two compounding costs in the old lmfit-based
    approach (see this project's fitting-performance notes): (1) tying
    each window's center to the shared P/t0 via an lmfit `expr=` string
    made every residual evaluation re-interpret that expression through
    lmfit's asteval engine -- fixed separately by computing centers with
    plain arithmetic instead; (2) without an analytic Jacobian, scipy
    estimates one by finite differences, which perturbs every one of the
    ~20-30 free parameters separately and re-evaluates the FULL residual
    for each -- roughly 20-30x more residual evaluations than fitting
    needs, per Jacobian estimate, per optimizer iteration. This function
    fixes the second, larger cost: the model is just h - A*(lag-c)**2
    with c = t0 + n*P (+ delta_n), so its Jacobian is a few lines of
    closed-form algebra (see _comb_model_setup's `jacobian` closure) --
    giving scipy the exact Jacobian directly, in one cheap vectorized call,
    instead of estimating an approximate one the expensive way.

    This also drops the lmfit.Parameters layer entirely (not just the
    `expr=` ties within it): the parameter vector here is a plain numpy
    array with plain scipy bounds, with no per-call attribute-lookup
    overhead. CombFitResult.fit_result stores the raw scipy OptimizeResult
    for anyone who needs to inspect the fit directly, in place of the
    lmfit MinimizerResult this field used to hold.

    Weighting (added 2026-10-13): if `weights` (per-lag, aligned with
    acf_lags) is given, every residual is multiplied by its lag's weight.
    fit_rotation_period passes sqrt(pair count / pair count at lag 0): the
    ACF at lag L averages ~N(L) products, so its noise ~ 1/sqrt(N(L)), and
    now that compute_acf reaches ~0.7 B the long-lag windows are several
    times noisier than the short-lag ones. Weights are normalized to <= 1,
    so redchi stays on the same scale as the unweighted fit at short lags.

    Parameter vector layout (built fresh per call, since `windows` can
    change between RANSAC-rejection iterations): [P, t0, delta_n for each
    window with n>0 (only if allow_jitter), A_n for each window in order,
    h_n for each window in order].

    Returns
    -------
    dict with keys: P, P_err, t0, t0_err, redchi, success, centers (dict
    n -> fitted center), A (dict n -> fitted curvature), h (dict n ->
    fitted height), raw (the scipy OptimizeResult).

    T31 options (defaults reproduce the pre-T31 fit exactly): `tol` sets
    xtol = ftol = gtol; `tr_solver="lsmr"` uses scipy's iterative trust-region
    solver with the sparse Jacobian instead of a dense SVD per step; `init`
    (a dict like this function's return value: P, t0, centers, A, h) replaces
    the default starting vector, e.g. with _fit_comb_local's solution
    (comb variant "local_warm"). Values are clipped into the bounds.
    """
    st = _comb_model_setup(windows, acf_lags, acf, P0, t0, P_bounds_frac=P_bounds_frac,
                           allow_jitter=allow_jitter, jitter_frac=jitter_frac, weights=weights)
    residual, jacobian, x0, lb, ub = st["residual"], st["jacobian"], st["x0"], st["lb"], st["ub"]
    idx_P, idx_t0, idx_A0, idx_h0 = st["idx_P"], st["idx_t0"], st["idx_A0"], st["idx_h0"]
    ns, _centers, total_pts, n_params = st["ns"], st["centers"], st["total_pts"], st["n_params"]

    if init is not None:
        x0 = _warm_start_vector(st, init)
    fit_kws = {"loss": loss} if loss != "linear" else {}
    if tr_solver != "exact":
        fit_kws["tr_solver"] = tr_solver
        jacobian = st["jacobian_sparse"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        res = scipy_least_squares(
            residual, x0, jac=jacobian, bounds=(lb, ub),
            # Looser than scipy's 1e-8 defaults: this project only needs
            # ~1% relative period precision out of the comb fit itself
            # (PDM refinement, where used, and the reliability gates both
            # operate at that level, not 1e-8) -- tightening convergence
            # far beyond what anything downstream uses just burns extra
            # trust-region iterations (each one a fresh SVD solve, the
            # single largest remaining cost per fit; see this project's
            # fitting-performance notes) for precision nothing consumes.
            xtol=tol, ftol=tol, gtol=tol,
            **fit_kws,
        )

    centers_fit = _centers(res.x)
    dof = total_pts - n_params
    chisqr = float(np.sum(res.fun ** 2))
    redchi = chisqr / dof if dof > 0 else float("nan")

    P_err, t0_err = None, None
    with warnings.catch_warnings():
        # Same expected case the old lmfit-based code already anticipated:
        # under a robust loss / near-degenerate J^T J, some diagonal
        # covariance entries can come out negative (approximation
        # artifact, not a real fit problem) -- sqrt of those is NaN by
        # design here, not a bug to surface as a warning every call.
        warnings.simplefilter("ignore", category=RuntimeWarning)
        try:
            # Same convention lmfit/scipy.curve_fit use: covariance from
            # the (pseudo-inverted) J^T J, scaled by the residual
            # variance. Only approximate under a robust loss, same
            # caveat as before.
            jac_d = res.jac.toarray() if hasattr(res.jac, "toarray") else res.jac
            JTJ = jac_d.T @ jac_d
            cov = np.linalg.pinv(JTJ) * (redchi if np.isfinite(redchi) else 1.0)
            stderrs = np.sqrt(np.diag(cov))
            if np.isfinite(stderrs[idx_P]):
                P_err = float(stderrs[idx_P])
            if np.isfinite(stderrs[idx_t0]):
                t0_err = float(stderrs[idx_t0])
        except (np.linalg.LinAlgError, ValueError):
            pass

    return dict(
        P=float(res.x[idx_P]), P_err=P_err,
        t0=float(res.x[idx_t0]), t0_err=t0_err,
        redchi=redchi, success=bool(res.success),
        centers={n: float(centers_fit[i]) for i, n in enumerate(ns)},
        A={n: float(res.x[idx_A0 + i]) for i, n in enumerate(ns)},
        h={n: float(res.x[idx_h0 + i]) for i, n in enumerate(ns)},
        raw=res,
    )


def _solve_comb(spec: dict, windows, acf_lags, acf, P0, t0, allow_jitter=True, jitter_frac=0.05,
                loss="soft_l1", weights=None) -> dict:
    """Dispatch one comb fit to the solver named in `spec` (a COMB_VARIANTS entry).

    "lsq" -> _fit_comb_core with spec's tol / tr_solver; "local" ->
    _fit_comb_local; "local_warm" -> _fit_comb_local, then _fit_comb_core
    started from its solution. Returns _fit_comb_core's dict.
    """
    solver = spec.get("solver", "lsq")
    kw = dict(allow_jitter=allow_jitter, jitter_frac=jitter_frac, weights=weights)
    if solver == "local":
        return _fit_comb_local(windows, acf_lags, acf, P0, t0, weight_mode=spec.get("weight", "none"),
                               drift=bool(spec.get("drift", False)),
                               center_search=spec.get("center_search", False), **kw)
    lsq_kw = dict(loss=loss, tol=spec.get("tol", 1e-6), tr_solver=spec.get("tr_solver", "exact"))
    if solver == "local_warm":
        init = _fit_comb_local(windows, acf_lags, acf, P0, t0, **kw)
        return _fit_comb_core(windows, acf_lags, acf, P0, t0, init=init, **kw, **lsq_kw)
    if solver != "lsq":
        raise ValueError(f"unknown comb solver {solver!r}")
    return _fit_comb_core(windows, acf_lags, acf, P0, t0, **kw, **lsq_kw)


@dataclass
class CombFitResult:
    P: float
    P_err: Optional[float]
    t0: float
    t0_err: Optional[float]
    windows: list
    fit_result: object  # raw scipy.optimize.OptimizeResult (was an lmfit MinimizerResult before this project's fitting-performance rework -- see _fit_comb_core)
    per_peak: dict
    n_peaks_used: int
    n_peaks_dropped: int
    redchi: float
    success: bool
    n_peaks_trimmed: int = 0  # trailing decayed teeth removed (see _fit_single_candidate step 4b)
    # T32: local-solver extras (free per-tooth vertices/heights, comb model t0/P/drift a); None for lsq fits.
    local_info: Optional[dict] = None


def _fit_single_candidate(
    acf_lags: np.ndarray,
    acf: np.ndarray,
    P0: float,
    t0: float,
    n_peaks: int = 8,
    window_frac: float = 0.25,
    allow_jitter: bool = True,
    jitter_frac: float = 0.05,
    loss: str = "soft_l1",
    max_reject_iters: int = 3,
    reject_threshold_sigma: float = 4.0,
    min_peaks_required: int = 2,
    weights: Optional[np.ndarray] = None,
    weighted_rejection: bool = False,
    trim_decayed_tail: bool = True,
    min_keep_after_trim: Optional[int] = None,
    max_points_per_window: Optional[int] = None,
    comb_spec: Optional[dict] = None,
) -> CombFitResult:
    """Run the actual joint least-squares comb-of-parabolae fit for ONE
    candidate (P0, t0). This is the expensive, authoritative step that
    fit_rotation_period calls once per candidate; see that function for the
    multi-candidate orchestration and the module docstring for why
    candidate generation and fitting are kept separate.

    What happens here, in order:

    1. Build one fitting window per expected peak (harmonic n = 0, 1, 2,
       ..., n_peaks-1), each a fixed lag range around t0 + n*P0. These
       windows are frozen for the whole fit -- see _build_windows.

    2. Set up the joint parameter set (_build_comb_params): a single shared
       P and t0, with every window's parabola center algebraically tied to
       them (center_n = t0 + n*P [+ small jitter]), each window's own
       curvature/height left free. This is what "evenly spaced" and
       "downward-opening" mean as HARD constraints on the model, rather
       than properties we'd have to check after an unconstrained fit.

    3. Fit with a robust loss (soft_l1 by default, via scipy's
       least_squares under lmfit) rather than plain least-squares, so that
       one badly-behaved window doesn't dominate the fit of the *shared*
       P and t0 that every other window also depends on.

    4. Iteratively drop the worst-fitting window and refit, up to
       `max_reject_iters` times, IF that window's residual RMS is a
       clear outlier (more than `reject_threshold_sigma` robust-sigma above
       the median residual RMS across all currently-fit windows) AND doing
       so wouldn't drop below `min_peaks_required` windows. This is a
       simple RANSAC-style cleanup: real data sometimes has one cycle
       disrupted by a flare, a data gap, or a genuinely anomalous spot
       configuration, and letting that one window silently degrade the fit
       of P and t0 for every other (good) window would be worse than
       excluding it.

    5. Once no more windows are dropped (or the iteration budget runs out),
       summarize each surviving window's fitted center/height/curvature and
       residual RMS into `per_peak`, and package everything into a
       CombFitResult.

    4b. (trim_decayed_tail, added 2026-10-13) If the highest-n windows
       end in a run of non-positive fitted heights, drop that trailing run
       (keeping at least `min_keep_after_trim` windows, default
       min_peaks_required) and refit once. Spot evolution makes ACF peaks
       decay into noise after a few spot lifetimes; teeth beyond that
       coherence time say nothing about whether P is right, but they used
       to sink frac_positive_heights / mean height SNR once compute_acf
       reached ~0.7 B instead of B/3 (the B/3 cap had been hiding this).
       Only a TRAILING run is trimmed, so a comb whose early teeth miss is
       not rescued. Trimmed windows are counted in n_peaks_trimmed.

    `weights` (optional, per-lag, aligned with acf_lags) are forwarded to
    _fit_comb_core. The step-4 outlier test uses UNWEIGHTED residual RMS
    unless weighted_rejection=True: measured on the P/B dev scan
    (2026-10-13), weighted rejection stops dropping noisy long-lag windows,
    which then drag mean height SNR just under fit_rotation_period's 1.0
    gate and cost a few correct stars. per_peak residual_rms is unweighted.

    `comb_spec` (T31) is a COMB_VARIANTS entry choosing the solver for every
    fit in steps 3-4b (None = "lsq" with pre-T31 settings, whatever
    DEFAULT_COMB_VARIANT is: "local_screen" is not a _solve_comb solver; it
    is handled in fit_rotation_period); see _solve_comb.

    Returns
    -------
    CombFitResult for this single candidate.
    """
    spec = comb_spec or COMB_VARIANTS["lsq"]
    if spec.get("track"):
        windows = _build_windows_tracked(acf_lags, acf, P0, t0, n_peaks, window_frac=window_frac,
                                         max_points_per_window=max_points_per_window, weights=weights)
    else:
        windows = _build_windows(acf_lags, P0, t0, n_peaks, window_frac=window_frac,
                                 max_points_per_window=max_points_per_window)
    if len(windows) < min_peaks_required:
        raise RuntimeError(
            f"Only {len(windows)} usable peak window(s) built from "
            f"(P0={P0:.4g}, t0={t0:.4g}); need at least {min_peaks_required}."
        )

    n_dropped_total = 0
    fit = None
    exclude_lag0 = _lag0_mode(spec)

    for iteration in range(max_reject_iters + 1):
        # --- fit with the current set of windows ---
        fit = _solve_comb(
            spec, windows, acf_lags, acf, P0, t0,
            allow_jitter=allow_jitter, jitter_frac=jitter_frac, loss=loss,
            weights=weights,
        )

        # --- compute each window's own residual RMS, to decide what (if
        # anything) is bad enough to drop before the next iteration ---
        per_peak_rms = {}
        for w in windows:
            n = w.n
            lag_sub = acf_lags[w.mask]
            acf_sub = acf[w.mask]
            c = fit["centers"][n]
            A = fit["A"][n]
            h = fit["h"][n]
            model = h - A * (lag_sub - c) ** 2
            w_sub = weights[w.mask] if (weighted_rejection and weights is not None) else 1.0
            per_peak_rms[n] = float(np.sqrt(np.mean((w_sub * (model - acf_sub)) ** 2)))

        if iteration == max_reject_iters or len(windows) <= min_peaks_required:
            break  # out of iterations, or can't afford to drop any more

        # robust (MAD-based) outlier threshold across the current windows'
        # residual RMS values. P44 (lag0_tooth="exclude"): the lag-0 tooth is
        # neither a drop candidate nor part of the median/MAD.
        if exclude_lag0:
            per_peak_rms = {n: r for n, r in per_peak_rms.items()
                            if not _is_lag0_tooth(fit["centers"][n], fit["P"])}
            if len(per_peak_rms) < 2:
                break
        rms_vals = np.array(list(per_peak_rms.values()))
        med = np.median(rms_vals)
        mad = np.median(np.abs(rms_vals - med))
        sigma = 1.4826 * mad if mad > 0 else np.std(rms_vals)
        if sigma == 0:
            break  # everything fits identically well (or there's only 1-2 windows); nothing to reject

        worst_n, worst_rms = max(per_peak_rms.items(), key=lambda kv: kv[1])
        if worst_rms > med + reject_threshold_sigma * sigma and len(windows) > min_peaks_required:
            windows = [w for w in windows if w.n != worst_n]
            n_dropped_total += 1
        else:
            break  # nothing egregious left; stop iterating

    # --- trim a trailing run of decayed (non-positive) teeth, refit once ---
    n_trimmed = 0
    if trim_decayed_tail:
        keep_min = max(min_peaks_required, min_keep_after_trim or 0)
        ordered = sorted(windows, key=lambda w: w.n)
        k = 0
        # P43: with spec trim_novertex, a trailing tooth whose window has no
        # free local vertex (local solver only) also counts as decayed.
        novertex = bool(spec.get("trim_novertex")) and spec.get("solver") == "local"

        def _decayed(n):
            if fit["h"][n] <= 0:
                return True
            if novertex:
                v = (fit.get("local_info") or {}).get("free_vertex", {}).get(n, np.nan)
                return not np.isfinite(v)
            return False

        while k < len(ordered) and _decayed(ordered[len(ordered) - 1 - k].n):
            k += 1
        k = min(k, len(ordered) - keep_min)
        if k > 0:
            windows = ordered[:len(ordered) - k]
            n_trimmed = k
            fit = _solve_comb(
                spec, windows, acf_lags, acf, P0, t0,
                allow_jitter=allow_jitter, jitter_frac=jitter_frac, loss=loss,
                weights=weights,
            )

    # --- final per-peak summary from the surviving windows' last fit ---
    per_peak = {}
    for w in windows:
        n = w.n
        lag_sub = acf_lags[w.mask]
        acf_sub = acf[w.mask]
        c = fit["centers"][n]
        A = fit["A"][n]
        h = fit["h"][n]
        model = h - A * (lag_sub - c) ** 2
        # NOTE: w.lag_lo/w.lag_hi are frozen at candidate-generation time
        # (built from the CANDIDATE's initial P0/t0, before this fit ever
        # ran), but `c` above is the algebraically-tied center from the
        # FINAL fitted (shared) P/t0 -- which allow_jitter, the +/-30% P
        # bound, and the +/-50%*P0 t0 bound can all move well away from
        # where the window was originally built. If the fitted vertex has
        # drifted outside its own window, this window's "fit" isn't
        # actually constrained by a local peak at all -- the parabola is
        # being extrapolated onto data it was never centered on, which can
        # still produce a deceptively small residual on a smooth/shallow
        # stretch of the ACF (e.g. the near-lag-0 decay envelope) without
        # reflecting any real periodic structure there.
        # (upper bound: the nominal one if the ACF's end clipped the window
        # -- see _build_windows)
        vertex_in_window = bool(w.lag_lo <= c <= (w.nominal_hi if w.nominal_hi is not None else w.lag_hi))
        per_peak[n] = dict(
            center=c,
            height=h,
            curvature=A,
            residual_rms=float(np.sqrt(np.mean((model - acf_sub) ** 2))),
            n_points=int(w.mask.sum()),
            vertex_in_window=vertex_in_window,
        )

    return CombFitResult(
        P=fit["P"],
        P_err=fit["P_err"],
        t0=fit["t0"],
        t0_err=fit["t0_err"],
        windows=windows,
        fit_result=fit["raw"],
        per_peak=per_peak,
        n_peaks_used=len(windows),
        n_peaks_dropped=n_dropped_total,
        n_peaks_trimmed=n_trimmed,
        redchi=fit["redchi"],
        success=bool(fit["success"]) and len(windows) >= min_peaks_required,
        local_info=fit.get("local_info"),
    )


# --------------------------------------------------------------------------
# Goodness-of-fit / acceptance helper
# --------------------------------------------------------------------------

# --------------------------------------------------------------------------
# Phase-dispersion and composite-spectrum diagnostics (optional)
# --------------------------------------------------------------------------
#
# These are model-different cross-checks on a candidate that's already been
# through the joint comb fit -- they don't generate new candidates, and
# they're never computed unless assess_rotation_candidate is explicitly
# given the extra data they need (see that function below). Motivation: the
# joint comb fit and its redchi evaluate a candidate against the ACF's
# *shape* in narrow local windows; both of the diagnostics below instead
# check the candidate directly against the light curve's own phase
# coherence (phase_dispersion_stat) or against the raw ACF's local
# prominence rather than a fitted parabola (acf_peak_prominence_diagnostics)
# -- genuinely different failure modes than height/redchi-based checks can
# catch. See this project's half-period-alias case study (two unequal
# starspot groups) for a worked example where every existing method AND the
# joint fit's own redchi confidently prefer a wrong P/2 answer, and
# phase_dispersion_theta is the one diagnostic that isn't fooled.

def phase_dispersion_stat(
    time: np.ndarray,
    flux: np.ndarray,
    P: float,
    n_bins: int = 10,
) -> float:
    """Phase Dispersion Minimization statistic (Stellingwerf 1978) for a
    candidate period P: fold the light curve on P, bin it in phase, and
    compare the scatter *within* phase bins to the scatter of the whole
    (unfolded) light curve.

        theta = [sum_j (n_j - 1) * s_j^2] / [(N - M) * sigma_total^2]

    where s_j^2 is the variance of the points in phase bin j, n_j is the
    number of points in bin j, N is the total number of points, M is the
    number of non-empty bins, and sigma_total^2 is the variance of the
    full (unfolded) light curve.

    Interpretation: if P is (close to) the true period, folding the light
    curve on it lines up points from different cycles that really do
    belong at the same phase, so each phase bin should look tight compared
    to the light curve's overall scatter -- theta << 1. If P is wrong, the
    fold scrambles unrelated points together in every bin, so each bin's
    scatter approaches the light curve's overall scatter -- theta -> 1 (or
    even slightly above 1, since folding on a bad period doesn't reduce
    variance at all). theta is bounded below by 0 for a perfectly periodic,
    noise-free signal correctly folded.

    This is a genuinely different diagnostic from anything else in this
    module: comb_score and the joint fit's redchi both evaluate a
    candidate against the ACF's *shape*, whereas theta evaluates it
    directly against the light curve's phase coherence, with no ACF or
    parabola model involved at all. A candidate that fits the ACF
    reasonably well but is actually a harmonic of the true period (e.g. 2x
    or 0.5x too long/short) will often show a visibly worse (higher) theta
    than the true period, since folding on the wrong multiple misaligns
    the underlying light curve's repeating shape even when the ACF's comb
    of peaks looks superficially plausible -- making theta a useful,
    cheap, independent cross-check on a joint comb fit's winning candidate
    (or on close runner-ups) before trusting it.

    Parameters
    ----------
    time, flux : the light curve (NaNs are dropped automatically).
    P : candidate period to test, same units as `time`.
    n_bins : number of phase bins in [0, 1) to fold into. Default 10,
        following Stellingwerf (1978)'s original recommendation of order
        ~10 bins for typical sampling; too few bins washes out real
        structure, too many starves each bin of points.

    Returns
    -------
    theta : float. Lower is better; theta ~ 0 indicates strong phase
        coherence at this period, theta ~ 1 indicates no more phase
        coherence than a random period would show.
    """
    time = np.asarray(time, dtype=float)
    flux = np.asarray(flux, dtype=float)
    finite = np.isfinite(time) & np.isfinite(flux)
    time, flux = time[finite], flux[finite]

    if len(flux) < n_bins * 2 or P <= 0:
        return float("nan")

    phase = np.mod(time, P) / P
    bin_idx = np.clip((phase * n_bins).astype(int), 0, n_bins - 1)

    sigma_total_sq = np.var(flux, ddof=1)
    if sigma_total_sq == 0:
        return float("nan")

    numerator = 0.0
    n_nonempty_bins = 0
    for j in range(n_bins):
        in_bin = bin_idx == j
        n_j = int(np.sum(in_bin))
        if n_j < 2:
            continue
        numerator += (n_j - 1) * np.var(flux[in_bin], ddof=1)
        n_nonempty_bins += 1

    dof = len(flux) - n_nonempty_bins
    if dof <= 0:
        return float("nan")

    theta = numerator / (dof * sigma_total_sq)
    return float(theta)


def refine_period_by_pdm(
    time: np.ndarray,
    flux: np.ndarray,
    P0: float,
    n_bins: int = 10,
    search_frac: float = 0.02,
    n_trial: int = 201,
) -> dict:
    """Locally refine a candidate period by minimizing phase_dispersion_stat
    over a small grid of trial periods around P0, and return the best one.

    Why this matters (found empirically while adding this diagnostic):
    theta is a much less forgiving function of period precision than the
    joint comb fit's own P is. The comb fit only ever looks at a handful of
    narrow windows near each expected peak, so a fractional-percent error
    in P barely nudges its redchi. Folding the ENTIRE light curve on P,
    however, accumulates that same fractional error over every cycle in
    the baseline -- for a baseline spanning N_cycles = baseline/P rotations,
    a period error of order 1/N_cycles is already enough to smear a phase
    fold into near-total incoherence (theta -> 1) regardless of whether P0
    was close to correct. Concretely, a light curve with ~20 cycles in its
    baseline needs P known to within roughly 1/20 = 5% just to avoid this,
    and considerably better than that to get a theta clean enough to be
    useful as a discriminating statistic.

    Practically: don't hand fit.P from a CombFitResult straight to
    phase_dispersion_stat and expect a reliable answer if the light curve
    spans many cycles -- refine it first, exactly as this function does.
    assess_rotation_candidate below does this automatically.

    Parameters
    ----------
    time, flux : the light curve.
    P0 : starting-point period to refine (e.g. a CombFitResult.P or an
        InitialGuess.P0).
    n_bins : phase bins for phase_dispersion_stat.
    search_frac : half-width of the search grid, as a fraction of P0 (e.g.
        0.02 searches +/- 2% around P0).
    n_trial : number of trial periods in the search grid.

    Returns
    -------
    dict with 'P_refined' (the trial period achieving the lowest theta) and
    'theta_min' (its theta value).
    """
    trial_periods = np.linspace(P0 * (1 - search_frac), P0 * (1 + search_frac), n_trial)
    thetas = np.array([
        phase_dispersion_stat(time, flux, P, n_bins=n_bins) for P in trial_periods
    ])
    if not np.isfinite(thetas).any():
        return dict(P_refined=float(P0), theta_min=float("nan"))
    i_best = int(np.nanargmin(thetas))
    return dict(P_refined=float(trial_periods[i_best]), theta_min=float(thetas[i_best]))


def acf_peak_prominence_diagnostics(
    acf_lags: np.ndarray,
    acf: np.ndarray,
    peak_lag: float,
    search_frac: float = 0.5,
    P_for_search_window: Optional[float] = None,
) -> dict:
    """Composite-spectrum-style peak height/prominence diagnostics for a
    single ACF peak, following the G_ACF/H_ACF statistics used in the
    Santos/ROOSTER rotation pipeline (see Ceillier et al. 2017): the
    height of the peak itself, and its prominence relative to the two
    local minima flanking it on either side.

    This deliberately mirrors, but is independent of, the joint comb fit:
    _fit_single_candidate's fitted `height` for a window comes from a
    parabola fit local to a narrow window, while G here is read directly
    off the raw ACF at its actual local maximum near `peak_lag` (which may
    drift slightly from the comb's algebraic prediction). Computing both
    gives you two largely independent height estimates for the same
    feature -- if the joint-fit height and the raw ACF's G disagree a lot,
    that's a sign the joint fit's tied structure is dragging the fitted
    parabola away from the ACF's actual local peak, worth a look via
    plot_comb_fit.

    Parameters
    ----------
    acf_lags, acf : the full ACF.
    peak_lag : the lag near which to look for the actual local ACF
        maximum -- typically fit.t0 (for the fundamental) or
        fit.t0 + n*fit.P for harmonic n, taken from a CombFitResult.
    search_frac : how far (as a fraction of P_for_search_window) to look
        on either side of `peak_lag` for the true local maximum and its
        flanking local minima. Default 0.5 (i.e. +/- half a period).
    P_for_search_window : the period defining the search window width. If
        None, defaults to 10% of the ACF's full lag range (a reasonable
        width when you don't have a specific P in hand).

    Returns
    -------
    dict with:
        peak_lag_actual : lag of the true local ACF maximum nearest
            `peak_lag` (may differ slightly from the input).
        G : height of that local maximum (the ACF value there).
        left_min, right_min : ACF values at the local minima immediately
            to the left and right of the peak, within the search window.
        H : mean of (G - left_min) and (G - right_min) -- the peak's
            prominence relative to its immediate surroundings. A tall but
            *unprominent* peak (e.g. one just riding down the ACF's broad
            envelope near lag 0) will have a high G but a low H; H is
            usually the more trustworthy "is this a real, distinct bump"
            indicator of the two.
    """
    if P_for_search_window is None:
        P_for_search_window = 0.1 * (acf_lags[-1] - acf_lags[0])
    half_width = search_frac * P_for_search_window

    lo = peak_lag - half_width
    hi = peak_lag + half_width
    mask = (acf_lags >= lo) & (acf_lags <= hi)
    if mask.sum() < 3:
        return dict(peak_lag_actual=np.nan, G=np.nan, left_min=np.nan,
                     right_min=np.nan, H=np.nan)

    sub_lags = acf_lags[mask]
    sub_acf = acf[mask]
    i_peak = int(np.argmax(sub_acf))
    peak_lag_actual = float(sub_lags[i_peak])
    G = float(sub_acf[i_peak])

    left_vals = sub_acf[:i_peak + 1]
    right_vals = sub_acf[i_peak:]
    left_min = float(np.min(left_vals)) if len(left_vals) > 0 else np.nan
    right_min = float(np.min(right_vals)) if len(right_vals) > 0 else np.nan

    prominences = [G - v for v in (left_min, right_min) if np.isfinite(v)]
    H = float(np.mean(prominences)) if prominences else np.nan

    return dict(peak_lag_actual=peak_lag_actual, G=G, left_min=left_min,
                right_min=right_min, H=H)


def composite_spectrum_diagnostics(
    fit: CombFitResult,
    acf_lags: np.ndarray,
    acf: np.ndarray,
) -> dict:
    """Convenience wrapper: apply acf_peak_prominence_diagnostics to the
    fundamental (n=0 tooth, i.e. fit.t0) of a CombFitResult, giving a
    single G_ACF/H_ACF-style height/prominence summary for the winning (or
    any candidate) fit -- ready to drop straight into a feature vector
    alongside fit.redchi, fit.n_peaks_used, and phase_dispersion_stat for
    an eventual ML selection step (see ROOSTER, Breton et al. 2021, for
    the precedent this is modeled on).

    Returns
    -------
    dict, the output of acf_peak_prominence_diagnostics evaluated at
    fit.t0, with P_for_search_window=fit.P.
    """
    return acf_peak_prominence_diagnostics(
        acf_lags, acf, peak_lag=fit.t0, P_for_search_window=fit.P,
    )


# --------------------------------------------------------------------------
# Goodness-of-fit / acceptance helper
# --------------------------------------------------------------------------

def assess_rotation_candidate(
    fit: CombFitResult,
    acf: np.ndarray,
    min_peaks: int = 3,
    max_redchi: float = 5.0,
    min_height_over_local_std: float = 3.0,
    time: Optional[np.ndarray] = None,
    flux: Optional[np.ndarray] = None,
    acf_lags: Optional[np.ndarray] = None,
    n_pdm_bins: int = 10,
) -> dict:
    """Bundle a handful of acceptance diagnostics for a CombFitResult into a
    single dict. Does not make a hard accept/reject call (thresholds are
    target- and noise-regime-dependent) -- returns the ingredients so you
    can set your own cuts, or use fit_rotation_period's built-in gating.

    Two additional, OPTIONAL diagnostics are computed if you supply the
    extra data they need, on top of the original height/curvature-based
    ones (which only ever needed `fit` and `acf`, and still only need
    those):

    - `phase_dispersion_theta` (needs `time` and `flux`): the Stellingwerf
      (1978) PDM statistic, LOCALLY REFINED around fit.P -- see
      refine_period_by_pdm's docstring for why a single evaluation at
      fit.P is not good enough (the joint comb fit's own period precision
      is generally not tight enough for a many-cycle phase fold to stay
      coherent, even when fit.P is essentially correct). This checks phase
      coherence directly in the light curve, independent of the
      ACF/parabola model entirely, so it's a genuinely different failure
      mode than anything the height/redchi-based checks below can catch
      (e.g. it will often flag a harmonic alias that nonetheless produces
      a deceptively clean-looking comb fit). `phase_dispersion_P_refined`
      (the locally-refined period PDM actually settled on) is also
      included, so you can see how far it moved from fit.P.

    - `G_ACF`, `H_ACF` (needs `acf_lags`; reuses `acf`): the composite-
      spectrum-style peak height and flanking-minima prominence of the
      fundamental (fit.t0), from acf_peak_prominence_diagnostics /
      composite_spectrum_diagnostics -- see those docstrings. H_ACF in
      particular is a cheap, model-free prominence check that complements
      `height_snr` below (which uses the *fitted* parabola height and the
      ACF's global standard deviation, not the local flanking minima).

    Both are omitted (left out of the returned dict) if their required
    inputs aren't supplied, so this function's default, minimal call
    signature (just `fit` and `acf`) is unchanged from before -- e.g.
    fit_rotation_period's internal gating calls remain exactly as fast and
    exactly as they were before these two diagnostics existed.

    A third, always-computed diagnostic, `frac_vertex_in_window`: the
    fraction of surviving windows whose fitted parabola vertex (per_peak
    center) actually falls within that window's own frozen lag bounds. A
    window's bounds are fixed at candidate-generation time, but its center
    is tied to the jointly-fit (shared) P/t0, which allow_jitter and the
    fit's P/t0 bounds can move well away from where the window was built.
    A vertex outside its window means that window's low residual isn't
    evidence of a real local peak -- the parabola is being extrapolated
    onto data it was never centered on. See this project's near-lag-0
    regression case study (short-period candidates achieving a deceptively
    low redchi by fitting the ACF's smooth decay envelope) for a worked
    example where every surviving window failed this check.
    """
    heights = np.array([p["height"] for p in fit.per_peak.values()])
    curvatures = np.array([p["curvature"] for p in fit.per_peak.values()])
    vertex_in_window = np.array([p.get("vertex_in_window", True) for p in fit.per_peak.values()])
    ns = np.array(list(fit.per_peak.keys()))
    order = np.argsort(ns)
    heights, curvatures, ns = heights[order], curvatures[order], ns[order]
    vertex_in_window = vertex_in_window[order]

    acf_std = float(np.std(acf))
    height_snr = heights / acf_std if acf_std > 0 else heights * np.nan

    if len(heights) > 1:
        non_increasing = np.diff(heights) <= 1e-3 * np.abs(heights[:-1])
        frac_non_increasing = float(np.mean(non_increasing))
    else:
        frac_non_increasing = np.nan

    frac_positive = float(np.mean(heights > 0)) if len(heights) > 0 else 0.0
    frac_vertex_in_window = float(np.mean(vertex_in_window)) if len(vertex_in_window) > 0 else 0.0

    diagnostics = dict(
        n_peaks_used=fit.n_peaks_used,
        n_peaks_dropped=fit.n_peaks_dropped,
        redchi=fit.redchi,
        heights=heights,
        height_snr=height_snr,
        curvatures=curvatures,
        frac_non_increasing_height=frac_non_increasing,
        frac_positive_heights=frac_positive,
        frac_vertex_in_window=frac_vertex_in_window,
        passes_min_peaks=fit.n_peaks_used >= min_peaks,
        passes_redchi=fit.redchi <= max_redchi if np.isfinite(fit.redchi) else False,
        passes_height_snr=bool(np.all(height_snr >= min_height_over_local_std)),
    )

    if time is not None and flux is not None:
        pdm = refine_period_by_pdm(time, flux, fit.P, n_bins=n_pdm_bins)
        diagnostics["phase_dispersion_theta"] = pdm["theta_min"]
        diagnostics["phase_dispersion_P_refined"] = pdm["P_refined"]

    if acf_lags is not None:
        composite = composite_spectrum_diagnostics(fit, acf_lags, acf)
        diagnostics["G_ACF"] = composite["G"]
        diagnostics["H_ACF"] = composite["H"]

    return diagnostics


# --------------------------------------------------------------------------
# Multi-candidate fitting and arbitration
# --------------------------------------------------------------------------

@dataclass
class CandidateResult:
    """The outcome of testing one candidate period all the way through the
    joint comb fit."""
    period: float
    t0: float
    source_guess: InitialGuess
    fit: Optional[CombFitResult]
    diagnostics: Optional[dict]
    passed_gates: bool = False
    error: Optional[str] = None
    # How many raw candidate proposals (across all guess_* methods, before
    # the dedup step below merged near-identical periods into this one
    # representative) supported this same period, and which methods they
    # came from. n_duplicate_guesses=0 and contributing_methods=(source
    # method,) means this candidate was the only one proposing this period
    # -- no cross-method corroboration at the candidate-generation stage.
    # This is computed BEFORE fitting, so don't confuse it with post-fit
    # agreement between different (still-distinct) fitted candidates.
    n_duplicate_guesses: int = 0
    contributing_methods: tuple = ()
    # Peak budget (added 2026-10-13). n_teeth_available: comb teeth
    # (t0 + n*P0, n < n_peaks) that fit inside the ACF's lag range for this
    # candidate. n_peaks_required: the peak gate actually applied,
    # clamp(n_teeth_available, 2, min_peaks_required). few_peaks: True when
    # the gate was relaxed below min_peaks_required because a long period
    # simply has fewer teeth in range -- a weaker (but still useful)
    # measurement that downstream code / the ranker should know about.
    n_teeth_available: int = 0
    n_peaks_required: int = 0
    few_peaks: bool = False
    # Factor-of-2 guard bookkeeping (see _resolve_factor2_aliases): None if
    # this candidate was never compared against a ~2x / ~0.5x partner;
    # otherwise dict(partner_P, half_tooth_ratio, preferred) where preferred
    # is "short" or "long" for that pair.
    alias_guard: Optional[dict] = None
    # T18 (2026-10-14): True if the candidate passed the four original
    # comb-shape gates (peaks, positive heights, height SNR, vertex in
    # window). passed_gates additionally requires the half-lag consistency
    # gate and the few-peak ACF-height guard (see fit_rotation_period), so
    # passed_base_gates and not passed_gates = "rejected by a T18 gate".
    passed_base_gates: bool = False
    # T16b (2026-10-21): per-gate evaluation, {gate_name: dict(passed,
    # value, threshold, op, enabled, ...)} for every gate in GATE_NAMES (see
    # _gate_results). Inspection only: passed_gates is computed exactly as
    # before and does not read this dict. None for candidates that errored
    # during fitting.
    gate_results: Optional[dict] = None
    # T16c (2026-10-22, D4): True if the candidate's period is beyond the
    # searchable range (P0 > p_max = R/2, R = ACF reach). Such candidates
    # are recorded in EnsembleResult.beyond_reach_candidates with fit=None
    # but are never fit (the comb fit skips them at entry).
    beyond_reach: bool = False

    @property
    def failed_gates(self) -> list:
        """Names of the enabled gates this candidate failed (GATE_NAMES order);
        ['fit_error'] if it could not be fit at all."""
        if self.gate_results is None:
            return ["fit_error"]
        return failed_gate_names(self.gate_results)


@dataclass
class EnsembleResult:
    success: bool
    message: str
    best_fit: Optional[CombFitResult]
    best_guess: Optional[InitialGuess]
    candidates: list        # list[CandidateResult], successfully-fit ones, sorted best-first
    n_candidates_tried: int
    failed_candidates: list  # list[CandidateResult] that errored during fitting
    few_peaks: bool = False  # the selected candidate passed a relaxed (< min_peaks_required) peak gate
    # T16b (2026-10-21): None on success. On a decline, a dict saying why:
    # kind ('no_guesses' | 'none_sane' | 'all_beyond_reach' | 'none_fit' | 'all_below_range' | 'gates'); for 'gates',
    # also gates (union of the gates that rejected the DECLINE_TOP_N
    # best-fitting candidates, GATE_NAMES order), best_candidates (their P,
    # redchi and failed gates), gate_fail_counts / sole_gate_counts over all
    # fitted candidates (how many failed each gate / failed only that gate).
    decline_reason: Optional[dict] = None
    # T16c (2026-10-22, D4): the searchable period range used to skip
    # candidates, dict(p_min, reach, p_max, source) (see
    # _resolve_searchable_range), or None if no range was applied.
    searchable_range: Optional[dict] = None
    # Deduplicated candidates with P0 > searchable_range['p_max'], kept for
    # the record (CandidateResult with beyond_reach=True, fit=None) but
    # never fit. Not counted in n_candidates_tried.
    beyond_reach_candidates: list = field(default_factory=list)
    # P106 (2026-12-22): candidates below the shortest period searched (coverage.shortest_period), kept for the record only.
    # fit=None: P0 was already too short, never fit. fit set: the fit drifted below the limit from a longer P0. Neither is
    # ever selected, ranked or counted in `candidates`.
    below_range_candidates: list = field(default_factory=list)


def _resolve_searchable_range(max_period, acf_lags: np.ndarray,
                              acf_counts: Optional[np.ndarray]) -> Optional[dict]:
    """The searchable range fit_rotation_period applies (T16c, D4).

    Parameters
    ----------
    max_period : "auto" | None | float | dict.
        "auto": if acf_counts is given, R = coverage.reach_from_pair_counts(
        acf_lags, acf_counts) and p_max = R/2 (source "acf_counts"); without
        counts, no range (None). With compute_acf's default truncation
        (min_valid_frac 0.3) this R equals coverage.searchable_range's
        except when the max_lag_frac cap binds first (contiguous data: R
        then differs by < 1 cadence).
        None: no range; every candidate is fit (pre-T16c behavior).
        float: p_max directly (source "explicit").
        dict: a coverage.searchable_range(time, flux) result (source
        "searchable_range"); its p_max is used.
    acf_lags, acf_counts : as passed to fit_rotation_period.

    Returns
    -------
    dict(p_min, reach, p_max, source) or None.
    """
    if max_period is None:
        return None
    if isinstance(max_period, dict):
        return dict(p_min=float(max_period.get("p_min", np.nan)),
                    reach=float(max_period.get("reach", np.nan)),
                    p_max=float(max_period["p_max"]), source="searchable_range")
    dt = float(np.median(np.diff(acf_lags)))
    if isinstance(max_period, str):
        if max_period != "auto":
            raise ValueError(f"max_period must be 'auto', None, a float or a dict, not {max_period!r}")
        if acf_counts is None:
            return None
        reach = reach_from_pair_counts(acf_lags, acf_counts)
        return dict(p_min=shortest_period(dt), reach=reach, p_max=REACH_PERIOD_FRAC * reach,
                    source="acf_counts")
    return dict(p_min=shortest_period(dt), reach=float("nan"), p_max=float(max_period),
                source="explicit")


# Gate names, in the order fit_rotation_period documents them (steps 4, 4b).
GATE_NAMES = (
    "n_peaks", "frac_positive_heights", "mean_height_snr", "frac_vertex_in_window",
    "half_lag_consistency", "few_peaks_height",
)
# T32: vertex gates that only drift-robust comb variants enable (vertex_gate
# "tol" / "scatter" in COMB_VARIANTS). They appear in gate_results only for
# those variants, so default runs keep the GATE_NAMES schema exactly.
EXTRA_GATE_NAMES = ("frac_vertex_tol", "vertex_scatter")
# Minimum fraction of teeth with a usable free vertex for vertex_scatter to be finite.
MIN_FRAC_FREE_VERTICES = 0.8
# Number of best-fitting (lowest-redchi) candidates whose failed gates are
# named in a declined EnsembleResult's decline_reason / message.
DECLINE_TOP_N = 3


def _gate_results(
    fit: CombFitResult, diag: dict, n_required: int, few: bool,
    min_frac_positive_heights: float, min_mean_height_snr: float,
    min_frac_vertex_in_window: float, half_lag_gate: bool,
    half_lag_strong_contrast: float, few_peaks_min_acf_height: Optional[float],
) -> dict:
    """Per-gate record (T16b instrumentation) for one fitted candidate.

    Mirrors the pass/fail logic of fit_rotation_period steps 4 and 4b, but
    only for inspection: fit_rotation_period computes passed_gates itself
    and never reads this dict, so instrumentation cannot change results.

    Returns
    -------
    dict {gate_name: dict(passed, value, threshold, op, enabled)} for every
    gate in GATE_NAMES. `value` is the measured statistic and `op` how it is
    compared with `threshold`. Extra keys: half_lag_consistency has
    `contrast` (mean term, acf_half_lag_contrast) and `strong_contrast`
    (the alternative pass route: contrast >= strong_contrast), and its
    `value` is the minimum term (pass route 1: min term > 0);
    few_peaks_height is enabled only for few_peaks candidates with the
    guard switched on. `passed` is the measured outcome even for a disabled
    gate; failed_gate_names ignores disabled gates.
    """
    mean_snr = float(diag["mean_height_snr"]) if "mean_height_snr" in diag else float(np.nanmean(diag["height_snr"]))
    few_enabled = bool(few and few_peaks_min_acf_height is not None)
    # P59: lag-0-free statistics when fit_rotation_period recorded them (lag0_gates)
    n_used = int(diag.get("n_peaks_gate", fit.n_peaks_used))
    frac_pos = float(diag.get("frac_positive_gate", diag["frac_positive_heights"]))
    fviw = float(diag.get("frac_vertex_in_window_gate", diag["frac_vertex_in_window"]))
    return {
        "n_peaks": dict(passed=bool(n_used >= n_required), value=int(n_used),
                        threshold=int(n_required), op=">=", enabled=True),
        "frac_positive_heights": dict(passed=bool(frac_pos >= min_frac_positive_heights),
                                      value=float(frac_pos),
                                      threshold=float(min_frac_positive_heights), op=">=", enabled=True),
        "mean_height_snr": dict(passed=bool(mean_snr >= min_mean_height_snr), value=mean_snr,
                                threshold=float(min_mean_height_snr), op=">=", enabled=True),
        "frac_vertex_in_window": dict(passed=bool(fviw >= min_frac_vertex_in_window),
                                      value=float(fviw),
                                      threshold=float(min_frac_vertex_in_window), op=">=", enabled=True),
        "half_lag_consistency": dict(passed=bool(diag["passes_half_lag_gate"]),
                                     value=float(diag["half_lag_min_term"]), threshold=0.0, op=">",
                                     contrast=float(diag["acf_half_lag_contrast"]),
                                     strong_contrast=float(half_lag_strong_contrast),
                                     enabled=bool(half_lag_gate)),
        "few_peaks_height": dict(passed=bool(diag["passes_few_peaks_height"]),
                                 value=float(diag["acf_height_at_P"]),
                                 threshold=(float(few_peaks_min_acf_height)
                                            if few_peaks_min_acf_height is not None else float("nan")),
                                 op=">=", enabled=few_enabled),
    }


def _vertex_stats(fit: CombFitResult, spec: dict) -> dict:
    """T32 vertex statistics of a local-solver fit (NaN for fits without local_info, e.g. lsq).

    With m_n the comb centre the local solver placed tooth n on (linear, or
    quadratic with drift) and v_n the tooth's free local vertex (NaN if its
    window had none), over the surviving teeth EXCEPT the lag-0 tooth
    (m_n < P/2: the ACF's lag-0 peak sits against the domain edge, and its
    vertex is never inside its window):
      frac_free_vertices  fraction of teeth with a vertex;
      frac_vertex_tol  fraction of teeth with |v_n - m_n| <= tol_n, tol_n per
                       spec tol_growth: "sqrt" tol_base*P*sqrt(max(n,1)),
                       "linear" tol_base*P*max(n,1), "width" tol_k * HWHM_n
                       (HWHM_n = sqrt(h_n / (2 A_n)), the fitted parabola's
                       half width at half maximum; a tooth with h_n or A_n <= 0
                       fails);
      vertex_scatter   RMS of (v_n - m_n) / P over teeth with a vertex, with
                       len - p degrees of freedom (p = 2, or 3 with a drift
                       term); 0 when there are no spare degrees of freedom,
                       inf when frac_free_vertices < spec min_free (default
                       MIN_FRAC_FREE_VERTICES);
      frac_vertex_tol_first  P83: frac_vertex_tol over the first spec
                       evo_first_teeth teeth (in n order; all teeth if unset);
      P43: spec tol_teeth="positive" leaves teeth with fitted height <= 0 out
      of every statistic above (numerator and denominator), so a decayed tooth
      that kept a window counts neither for nor against P.
      drift_a, drift_a_frac  the quadratic drift coefficient a (lag units)
                       and a / P (0 when no drift term was fit).
    """
    nan = float("nan")
    li = fit.local_info
    if not li:
        return dict(frac_vertex_tol=nan, vertex_scatter=nan, drift_a=nan, drift_a_frac=nan,
                    frac_free_vertices=nan)
    P = float(fit.P)
    growth = spec.get("tol_growth", "sqrt")
    base, k = float(spec.get("tol_base", 0.05)), float(spec.get("tol_k", 0.5))
    teeth = spec.get("tol_teeth", "all")
    if teeth not in ("all", "positive"):
        raise ValueError(f"unknown tol_teeth {teeth!r}")
    pos_only = teeth == "positive"
    ok_tol, resid, n_teeth = [], [], 0
    for n, pk in sorted(fit.per_peak.items()):  # n order (P83: frac_vertex_tol_first counts the first teeth)
        v = li["free_vertex"].get(n, nan)
        m = li["model_t0"] + li["model_P"] * n + li["drift_a"] * n * n
        if m < 0.5 * P:
            continue  # lag-0 tooth
        if pos_only and not pk["height"] > 0:
            continue  # P43 tol_teeth="positive": a decayed tooth says nothing about P
        n_teeth += 1
        if growth == "sqrt":
            tol = base * P * np.sqrt(max(n, 1))
        elif growth == "linear":
            tol = base * P * max(n, 1)
        elif growth == "width":
            h, A = pk["height"], pk["curvature"]
            tol = k * np.sqrt(h / (2.0 * A)) if (h > 0 and A > 0) else nan
        else:
            raise ValueError(f"unknown tol_growth {growth!r}")
        ok_tol.append(bool(np.isfinite(v) and np.isfinite(tol) and abs(v - m) <= tol))
        if np.isfinite(v):
            resid.append((v - m) / P)
    p = 3 if li.get("drift_fit") else 2
    frac_free = len(resid) / n_teeth if n_teeth else 0.0
    if n_teeth == 0 or frac_free < float(spec.get("min_free", MIN_FRAC_FREE_VERTICES)):
        scatter = float("inf")
    elif len(resid) <= p:
        scatter = 0.0
    else:
        scatter = float(np.sqrt(np.sum(np.square(resid)) / (len(resid) - p)))
    k_first = spec.get("evo_first_teeth")  # P83: the same test over the first K teeth only
    first = ok_tol[:int(k_first)] if k_first else ok_tol
    return dict(frac_vertex_tol=float(np.mean(ok_tol)) if ok_tol else 0.0,
                frac_vertex_tol_first=float(np.mean(first)) if first else 0.0, vertex_scatter=scatter,
                drift_a=float(li["drift_a"]), drift_a_frac=float(li["drift_a"]) / P if P else nan,
                frac_free_vertices=frac_free)



def comb_drift_frac(fit: Optional[CombFitResult], jitter_frac: float = 0.05, n_irls: int = 4) -> float:
    """Quadratic drift coefficient of a local-family fit's free vertices, a / P (ranker feature drift_a_frac).

    If the solver itself fit a drift term (COMB_VARIANTS key drift=True), that
    `a` is returned. Otherwise the same quadratic, c_n = q0 + q1 n + a n^2, is
    fit to the surviving teeth's free local vertices (local_info free_vertex,
    lag-0 window excluded since it has none) by the solver's soft-L1 IRLS
    (residual scale jitter_frac * P / 2), needing >= 4 vertices on >= 4
    distinct n, as in _fit_comb_local. Diagnostic only: it never moves the comb.

    Returns NaN for fits without local_info (lsq / local_screen refits) or with
    too few vertices. T32 found |a/P| larger for differential rotators and
    larger still for wrong candidates, with heavy overlap (weak signal).
    """
    nan = float("nan")
    if fit is None or not fit.local_info or not (fit.P > 0):
        return nan
    li = fit.local_info
    P = float(fit.P)
    if li.get("drift_fit"):
        return float(li["drift_a"]) / P
    pairs = sorted((n, v) for n, v in li["free_vertex"].items() if n in fit.per_peak and np.isfinite(v))
    if len(pairs) < 4:
        return nan
    nn = np.array([p[0] for p in pairs], dtype=float)
    cc = np.array([p[1] for p in pairs], dtype=float)
    if np.unique(nn).size < 4:
        return nan
    Xq = np.column_stack([np.ones_like(nn), nn, nn * nn])
    f = max(0.5 * jitter_frac * P, 1e-12)
    q = np.ones(len(nn))
    for _ in range(n_irls):
        coef = np.linalg.lstsq(Xq * q[:, None], cc * q, rcond=None)[0]
        r = cc - Xq @ coef
        q = np.sqrt(1.0 / np.sqrt(1.0 + (r / f) ** 2))
    return float(coef[2]) / P


def failed_gate_names(gate_results: dict) -> list:
    """Enabled gates that failed in a _gate_results dict, in GATE_NAMES order
    (then any T32 EXTRA_GATE_NAMES present).

    A half_lag_consistency failure that the fallback tier overrode
    (gate_results["half_lag_consistency"]["fallback"] is True) is not
    counted as a failure.
    """
    out = []
    for name in GATE_NAMES + EXTRA_GATE_NAMES:
        g = gate_results.get(name)
        if g is None or not g.get("enabled", True) or g["passed"] or g.get("fallback", False):
            continue
        out.append(name)
    return out


def _decline_reason(fit_ok: list, top_n: int = DECLINE_TOP_N) -> dict:
    """Structured decline reason (T16b) for a 'gates' decline.

    fit_ok must already be sorted best-first (on a decline nothing passed,
    so that is lowest redchi first).
    """
    counts = {g: 0 for g in GATE_NAMES + EXTRA_GATE_NAMES}
    sole = {g: 0 for g in GATE_NAMES + EXTRA_GATE_NAMES}
    for r in fit_ok:
        fg = r.failed_gates
        for g in fg:
            counts[g] += 1
        if len(fg) == 1:
            sole[fg[0]] += 1
    best = [dict(P=float(r.fit.P), redchi=float(r.fit.redchi), failed_gates=r.failed_gates)
            for r in fit_ok[:top_n]]
    union = {g for b in best for g in b["failed_gates"]}
    return dict(kind="gates", gates=[g for g in GATE_NAMES + EXTRA_GATE_NAMES if g in union], best_candidates=best,
                gate_fail_counts={g: c for g, c in counts.items() if c},
                sole_gate_counts={g: c for g, c in sole.items() if c},
                n_fit=len(fit_ok))


def format_decline_reason(reason: Optional[dict]) -> str:
    """One-line human-readable summary of an EnsembleResult.decline_reason."""
    if not reason:
        return ""
    if reason.get("kind") != "gates":
        return f"Decline reason: {reason.get('kind')}."
    parts = [f"P={b['P']:.4g}: {', '.join(b['failed_gates']) or 'none'}" for b in reason["best_candidates"]]
    return ("Rejecting gates for the best-fitting candidates: " + "; ".join(parts)
            + f". Fail counts over all {reason['n_fit']} fitted: "
            + ", ".join(f"{g} {c}" for g, c in reason["gate_fail_counts"].items()) + ".")


def _half_tooth_height_ratio(
    acf_lags: np.ndarray,
    acf: np.ndarray,
    P_short: float,
    t0_short: float,
    P_long: float,
    t0_long: float,
    search_frac: float = 0.15,
) -> float:
    """For two candidates related by ~2x (P_long ~ 2 P_short), measure how
    tall the short comb's EXTRA teeth -- the ones interleaved between the
    long comb's teeth, at odd multiples of P_short -- are compared with the
    teeth both combs share.

    Each short-comb tooth t0_short + n*P_short (excluding lags < P_short/2,
    i.e. the trivial lag-0 peak) is labeled "shared" if it lies within
    P_short/4 of a long-comb tooth t0_long + k*P_long (any integer k) and
    "interleaved" otherwise. Its height is the raw ACF maximum within
    +/- search_frac * P_short of the predicted position. For every
    interleaved tooth with at least one shared neighbor (n +/- 1), the
    ratio height / mean(neighbor heights) is computed -- comparing against
    the immediate neighbors cancels the slow decay of ACF peak heights with
    lag. The median ratio is returned.

    Interpretation: ~1 means the ACF really repeats every P_short (the long
    candidate is a 2x alias); clearly < 1 means the interleaved bumps are
    secondary peaks of a double-dip light curve whose true period is
    P_long (the short candidate is a P/2 alias). This is the
    McQuillan et al. (2013) odd/even-peak idea, evaluated only on the lag
    range both combs share, so the long candidate is not penalized for
    having fewer (and noisier, longer-lag) windows in its own redchi.

    Returns
    -------
    float, or NaN if no interleaved tooth has a usable shared neighbor.
    """
    lag_lo, lag_hi = acf_lags[0], acf_lags[-1]
    half = search_frac * P_short
    n_max = int(np.floor((lag_hi - t0_short) / P_short)) if P_short > 0 else -1
    if n_max < 1:
        return float("nan")
    centers = t0_short + P_short * np.arange(0, n_max + 1)
    heights, shared = [], []
    for c in centers:
        m = (acf_lags >= c - half) & (acf_lags <= c + half)
        ok = c >= 0.5 * P_short and c >= lag_lo and m.sum() >= 2
        heights.append(float(np.max(acf[m])) if ok else np.nan)
        k = np.round((c - t0_long) / P_long)
        shared.append(abs(c - (t0_long + k * P_long)) < 0.25 * P_short)
    heights = np.array(heights)
    ratios = []
    for i, c in enumerate(centers):
        if shared[i] or not np.isfinite(heights[i]):
            continue
        nb = [heights[j] for j in (i - 1, i + 1)
              if 0 <= j < len(centers) and shared[j] and np.isfinite(heights[j])]
        if nb and np.mean(nb) > 0:
            ratios.append(heights[i] / np.mean(nb))
    return float(np.median(ratios)) if ratios else float("nan")


def _resolve_factor2_aliases(
    passing: list,
    acf_lags: np.ndarray,
    acf: np.ndarray,
    ratio_threshold: float,
    rel_tol: float,
    max_hops: int = 3,
) -> "CandidateResult":
    """Factor-of-2 guard for arbitration among gate-passing candidates.

    Raw redchi favours the shorter of two ~2x-related candidates whenever
    the light curve has a double-dip shape: P/2 gets twice as many teeth,
    each sitting on a real (primary or secondary) ACF bump, and its windows
    are narrower. Starting from the lowest-redchi candidate, look for a
    passing partner at ~2x or ~0.5x its fitted period (within `rel_tol`),
    and let _half_tooth_height_ratio decide: ratio < ratio_threshold ->
    the long period wins; otherwise the short one does. Repeat from the
    winner (to walk P/4 -> P/2 -> P chains) up to `max_hops` times.

    Records the comparison on each compared candidate's `alias_guard`.

    Returns
    -------
    The selected CandidateResult (passing[0] if no partner exists).
    """
    current = passing[0]
    visited = {id(current)}
    for _ in range(max_hops):
        partner, cur_is_short = None, None
        for r in passing:
            if id(r) in visited:
                continue
            ratio = r.fit.P / current.fit.P
            if abs(ratio - 2.0) <= 2.0 * rel_tol:
                partner, cur_is_short = r, True
                break
            if abs(ratio - 0.5) <= 0.5 * rel_tol:
                partner, cur_is_short = r, False
                break
        if partner is None:
            break
        S, L = (current, partner) if cur_is_short else (partner, current)
        hr = _half_tooth_height_ratio(acf_lags, acf, S.fit.P, S.fit.t0, L.fit.P, L.fit.t0)
        if not np.isfinite(hr):
            winner = current  # no evidence either way: keep the redchi choice
            preferred = "short" if cur_is_short else "long"
        else:
            winner = L if hr < ratio_threshold else S
            preferred = "long" if winner is L else "short"
        S.alias_guard = dict(partner_P=L.fit.P, half_tooth_ratio=hr, preferred=preferred)
        L.alias_guard = dict(partner_P=S.fit.P, half_tooth_ratio=hr, preferred=preferred)
        visited.add(id(partner))
        if winner is current:
            break
        current = winner
    return current


def fit_rotation_period(
    acf_lags: np.ndarray,
    acf: np.ndarray,
    initial_guesses: Union[InitialGuess, list],
    n_peaks: int = 8,
    window_frac: float = 0.25,
    allow_jitter: bool = True,
    jitter_frac: float = 0.05,
    loss: str = "soft_l1",
    max_reject_iters: int = 3,
    reject_threshold_sigma: float = 4.0,
    min_peaks_required: Optional[int] = None,
    min_frac_positive_heights: Optional[float] = None,
    min_mean_height_snr: Optional[float] = None,
    min_frac_vertex_in_window: float = 0.8,
    dedup_rel_tol: float = 0.03,
    short_period_cap_n: Optional[int] = 3,
    acf_counts: Optional[np.ndarray] = None,
    alias_guard: bool = True,
    alias_ratio_threshold: float = 0.7,
    alias_rel_tol: float = 0.1,
    trim_decayed_tail: bool = True,
    max_points_per_window: Optional[int] = 100,
    half_lag_gate: bool = True,
    half_lag_strong_contrast: float = 0.1,
    half_lag_fallback_min: Optional[float] = None,
    few_peaks_min_acf_height: Optional[float] = 0.4,
    max_period: Union[str, float, dict, None] = "auto",
    comb_variant: Optional[str] = None,
) -> EnsembleResult:
    """Fit the joint comb model to EVERY candidate in `initial_guesses`,
    and pick whichever one produces the most convincing result -- or
    report that none of them do.

    This is the arbitration stage described in the module docstring: each
    guess_* function only proposes candidates using its own cheap,
    method-specific evidence, and never checks them against the ACF's
    actual shape. This function is where that real check happens, on equal
    footing, for every candidate regardless of which method proposed it.

    Step by step
    ------------
    1. Normalize `initial_guesses` to a list (a single InitialGuess is
       also accepted, for convenience/backward compatibility).

    2. Sanity-filter (period not below coverage.shortest_period, i.e.
       max(6 cadences, 1 hour), and long enough baseline to fit at least
       2 cycles), then cap the short-period-focused
       candidate families (lombscargle_short, acf_fft_short,
       acf_fft_highpass) down to their top `short_period_cap_n` candidates
       each by comb_score (see cap_short_period_candidates) -- these
       families can otherwise flood the pool with many candidates
       clustered in a narrow period band. Then deduplicate: candidates
       within `dedup_rel_tol` relative difference of each other are
       merged into one group (grouped against a fixed anchor period, so a
       chain of nearby candidates can't drift past dedup_rel_tol in
       total), and the HIGHEST-STRENGTH candidate in each group is used
       as the representative (P0, t0) that actually gets fit -- there's
       no point fitting nearly-identical periods twice just because two
       different methods happened to propose them independently, and no
       reason to seed the fit from whichever one happened to have the
       lowest period rather than whichever method was most confident.
       Every group's full membership (which methods, how many) is still
       recorded on the resulting CandidateResult (contributing_methods,
       n_duplicate_guesses) even though only the representative gets
       fit -- that provenance is exactly what would otherwise be lost.

    2b. Searchable range (T16c, D4 2026-10-22): a deduplicated candidate
       whose representative P0 exceeds p_max = R/2 (R = ACF reach, see
       max_period) is tagged beyond_reach and recorded in
       EnsembleResult.beyond_reach_candidates without being fit. Stage 1
       is not capped; the skip happens after dedup, so every in-reach
       candidate is grouped and fit exactly as before.

    2c. Shortest period (P106): the limit in step 2 applies to the fitted
       period too. A candidate whose fit drifts below it is moved to
       EnsembleResult.below_range_candidates and can't be selected.

    3. For each surviving candidate:
         a. If it doesn't already have a t0 (candidate generation doesn't
            compute one -- see module docstring), find a reasonable
            starting phase via a coarse grid search against the ACF
            (_grid_search_t0). This is a cheap heuristic to seed the fit,
            not a fit in itself.
         b. Run the real joint least-squares comb fit at that (P, t0) via
            _fit_single_candidate. This is the expensive, authoritative
            step -- see that function's docstring for what it does.
         c. Compute acceptance diagnostics (assess_rotation_candidate) for
            the result.
       A candidate that can't even be fit (e.g. too few usable windows) is
       recorded with an error message rather than silently dropped, so you
       can see what was tried.

    4. Apply four reliability gates to every successfully-fit candidate.
       A candidate must satisfy ALL four to be considered "passed":
         - n_peaks_used >= n_peaks_required, where n_peaks_required =
           clamp(n_teeth_available, 2, min_peaks_required) and
           n_teeth_available is how many comb teeth (t0 + n*P0) fit inside
           the ACF's lag range (adaptive since 2026-10-13: a period near
           B/3 only has 2-3 teeth in range, and requiring 4 rejected every
           P > ~B/12). Candidates whose gate was relaxed are flagged
           few_peaks=True on the CandidateResult (and on the
           EnsembleResult if selected). Otherwise: enough of the expected
           peaks survived the fit (and the RANSAC-style rejection inside
           _fit_single_candidate) to be confident this is a real,
           sustained periodicity rather than a couple of coincidental
           matches.
         - frac_positive_heights >= min_frac_positive_heights: the fitted
           peak heights must mostly be genuine positive bumps. A comb that
           just rides the ACF's smooth decay down through zero near lag 0
           can otherwise achieve a deceptively good (tiny) reduced
           chi-squared without corresponding to any real periodicity at
           all -- this gate catches that.
         - mean(height_snr) >= min_mean_height_snr: the peaks must be tall
           enough relative to the ACF's overall noise level (its standard
           deviation) to be distinguishable from noise fluctuations, on
           average across the surviving peaks.
         - frac_vertex_in_window >= min_frac_vertex_in_window: each
           window's fitted parabola vertex must actually fall within that
           window's own (frozen) lag bounds. Window bounds are fixed at
           candidate-generation time, but a window's center is tied to the
           jointly-fit (shared) P/t0, which allow_jitter and the fit's own
           P/t0 bounds can move well away from where the window was
           originally built. A vertex outside its window means that
           window's low residual isn't evidence of a real local peak --
           the parabola was extrapolated onto data it was never centered
           on. Default 0.8 (matching min_frac_positive_heights) rather
           than a stricter 1.0: the n=0 window in particular sits against
           the acf_lags domain edge (lag >= 0), so a legitimately-good fit
           can still see its vertex drift a small amount past that
           boundary during normal t0 refinement -- this is a boundary
           artifact, not evidence the window failed to capture a real
           peak, and shouldn't be penalized the same as a candidate where
           EVERY window's vertex has drifted away by a large amount (the
           actual near-lag-0 pathology this gate exists to catch).

    4b. Two further gates (T18, 2026-10-14; see
       reports/2026-10-14_t18-arbitration-gates/):
         - half-lag consistency (half_lag_gate=True): with h(x) the raw
           ACF maximum within +/- 0.1 P of lag x, EVERY term
           h(kP) - h((k-1/2)P), k = 1..6 in range, must be > 0, OR their
           mean (the T9 ML feature acf_half_lag_contrast) must be >=
           half_lag_strong_contrast. A real period puts every half-lag in
           a trough (or on a lower secondary peak); the ~0.2-0.5 d "noise
           combs" that used to pass every comb-shape gate on red noise and
           low-SNR stars (open issues 10, 15) have terms scattered around
           zero, and a 2P alias has half-lags on true peaks. On synth200
           seed 0 every wrong/alias answer failed this test.
         - few-peak ACF height (few_peaks_min_acf_height): a few_peaks
           candidate (relaxed peak gate, 2-3 teeth) must also have a raw
           ACF maximum within +/- 0.1 P of lag P of at least this much.
           Long red-noise false positives (open issue 14b) had 0.12-0.29;
           true few-peak detections >= 0.7 on the P/B scan.
       If nothing passes and half_lag_fallback_min is not None, candidates
       that pass the original four gates and the few-peak guard, with
       mean contrast > half_lag_fallback_min, are used instead (a softer,
       higher-success / more-wrong-answers operating point; see the T18
       report). Default None = decline.

    5. Among candidates that pass all gates, pick the one with the
       lowest reduced chi-squared -- the tightest joint fit. Candidates
       are returned sorted this way (passed candidates first, each
       sub-sorted by reduced chi-squared) so you can inspect runner-ups.
       Then (alias_guard=True) the factor-of-2 guard: if another passing
       candidate sits at ~2x or ~0.5x the winner's period, the pair is
       decided by _half_tooth_height_ratio (are the short comb's
       interleaved teeth as tall as the shared ones?) instead of by
       redchi, which systematically favours P/2 -- see
       _resolve_factor2_aliases. The selected candidate is moved to the
       front of `candidates`.

    6. If NO candidate passes all three gates, this function does NOT fall
       back to just returning its single best (but not-good-enough)
       attempt as if it were reliable. Instead it returns
       success=False, with a plain-language `message` explaining why, and
       `best_fit`/`best_guess` still populated with the closest attempt
       (clearly documented as unreliable) purely so you can inspect what
       almost worked -- e.g. via the diagnostic plots -- rather than being
       left with nothing to look at. Every decline also carries a
       structured `decline_reason` (T16b), whose gate summary is appended
       to `message`: which gates rejected the DECLINE_TOP_N best-fitting
       candidates, and how often each gate failed across the pool. Every
       fitted CandidateResult carries `gate_results` (per-gate value,
       threshold, pass/fail) and `failed_gates`.

    Parameters
    ----------
    initial_guesses : an InitialGuess, or (typically) a list of them, e.g.
        the concatenated output of gather_initial_guesses() or of calling
        several guess_* functions yourself.
    n_peaks, window_frac, allow_jitter, jitter_frac, loss,
    max_reject_iters, reject_threshold_sigma : forwarded to
        _fit_single_candidate for every candidate.
    min_peaks_required, min_frac_positive_heights, min_mean_height_snr,
    min_frac_vertex_in_window : the four reliability gates described above.
        min_mean_height_snr=None (default) takes the comb variant's own
        "min_mean_height_snr" entry, else DEFAULT_MIN_MEAN_HEIGHT_SNR (1.0).
        With a variant's lag0_tooth="exclude" (P44) the mean leaves out the
        lag-0 tooth (gate_mean_height_snr). min_peaks_required and
        min_frac_positive_heights likewise default to None: the variant's own
        entry, else DEFAULT_MIN_PEAKS_REQUIRED (4) / DEFAULT_MIN_FRAC_POSITIVE_HEIGHTS
        (0.8). With lag0_gates=True (P59) n_peaks, frac_positive_heights and
        frac_vertex_in_window count only non-lag-0 teeth (lag0_gate_stats).
    dedup_rel_tol : relative-difference tolerance for treating two
        candidate periods as duplicates.
    acf_counts : optional per-lag valid-pair counts aligned with acf_lags
        (compute_acf(..., return_counts=True)). If given, comb residuals are
        weighted by sqrt(count / count[0]) -- the ACF's noise scales as
        1/sqrt(pairs), and long lags (now reachable, ~0.7 B) have far fewer
        pairs. None = unweighted (the pre-2026-10-13 behavior).
    comb_variant : T31 comb-fit solver variant, a key of COMB_VARIANTS
        (None = the SS_COMB_VARIANT environment variable, else DEFAULT_COMB_VARIANT, "local_evo_l0x"; "lsq" is the
        unchanged joint least-squares fit). A variant's "max_points" entry
        overrides max_points_per_window.
    max_points_per_window : forwarded to _build_windows (stride-decimate
        windows larger than this; None = keep every point, the
        pre-2026-10-13 behavior). Speed only -- see _build_windows.
    trim_decayed_tail : forwarded to _fit_single_candidate (drop a trailing
        run of non-positive teeth past the spot-coherence time; step 4b
        there).
    half_lag_gate : apply the half-lag consistency gate (step 4b). False
        restores the pre-T18 gating.
    half_lag_strong_contrast : a candidate whose mean half-lag contrast
        (acf_half_lag_contrast) is at least this passes the consistency
        gate even if one term is <= 0 (e.g. a decaying double-dip ACF).
        Results were flat for 0.05-0.3 on the T18 dev sets.
    half_lag_fallback_min : None (default) = decline when no candidate
        passes the T18 gates. A float enables the fallback tier of step 4b
        (candidates passing the original gates and the few-peak guard with
        mean contrast > this value); 0.0 is the T18 report's option D.
    few_peaks_min_acf_height : minimum raw ACF height near lag P for
        few_peaks candidates (step 4b); None disables the guard.
    max_period : searchable range for step 2b: "auto" (default; p_max = R/2
        from acf_counts, no range without counts), None (fit everything,
        the pre-T16c behavior), a float p_max, or a
        coverage.searchable_range() dict. See _resolve_searchable_range.
    alias_guard, alias_ratio_threshold, alias_rel_tol : factor-of-2 guard
        (step 5). Pairs are ~2x related if their fitted-period ratio is
        within alias_rel_tol (relative) of 2; the long period wins if the
        half-tooth height ratio is below alias_ratio_threshold.
    short_period_cap_n : if not None, cap the lombscargle_short,
        acf_fft_short, and acf_fft_highpass candidate families down to
        their top `short_period_cap_n` candidates each (by comb_score)
        before the expensive fitting step -- see
        cap_short_period_candidates for why. Set to None to disable and
        fit every candidate from these families (the old behavior).

    Returns
    -------
    EnsembleResult
    """
    if isinstance(initial_guesses, InitialGuess):
        initial_guesses = [initial_guesses]
    if len(initial_guesses) == 0:
        return EnsembleResult(
            success=False,
            message="No candidate periods were provided to fit_rotation_period.",
            best_fit=None, best_guess=None, candidates=[], n_candidates_tried=0,
            failed_candidates=[], decline_reason=dict(kind="no_guesses"),
        )

    dt_acf = np.median(np.diff(acf_lags))
    lag_min, lag_max = acf_lags[0], acf_lags[-1]
    min_lag = 3 * dt_acf

    weights = None
    if acf_counts is not None:
        acf_counts = np.asarray(acf_counts, dtype=float)
        if acf_counts.shape != np.shape(acf_lags):
            raise ValueError("acf_counts must align with acf_lags (use compute_acf(..., return_counts=True)).")
        weights = np.sqrt(np.clip(acf_counts, 0, None) / max(acf_counts[0], 1.0))

    # --- sanity filter + dedup (by period, ascending) ---
    srange = _resolve_searchable_range(max_period, acf_lags, acf_counts)
    # Shortest period (P106). Enforced whatever max_period is. A searchable_range() dict measures the cadence from the
    # finite points, which can be coarser than the lag grid (mixed cadences), so the larger limit applies.
    p_min = shortest_period(dt_acf)
    if srange is not None:
        p_min = float(np.fmax(p_min, srange["p_min"]))
        srange["p_min"] = p_min
    below = [CandidateResult(period=g.P0, t0=g.t0 if g.t0 is not None else float("nan"), source_guess=g, fit=None,
                             diagnostics=None, contributing_methods=(g.method,))
             for g in initial_guesses if is_too_short(g.P0, p_min)]
    sane = [
        g for g in initial_guesses
        if not is_too_short(g.P0, p_min) and _teeth_count(g.P0, g.t0 or lag_min, lag_max) >= 2
    ]

    # --- cap short-period-focused families before the expensive fitting
    # step (see cap_short_period_candidates docstring) ---
    if short_period_cap_n is not None:
        sane = cap_short_period_candidates(
            sane, acf_lags, acf, min_lag=min_lag, top_n=short_period_cap_n
        )

    sane.sort(key=lambda g: g.P0)
    deduped = []
    merged_groups = []  # parallel to `deduped`: every raw guess merged into it
    for g in sane:
        if not deduped or (g.P0 - deduped[-1].P0) / deduped[-1].P0 > dedup_rel_tol:
            deduped.append(g)
            merged_groups.append([g])
        else:
            # within dedup_rel_tol of the GROUP'S ANCHOR (deduped[-1] only
            # ever updates when a new group starts, so every member is
            # compared against that fixed anchor, not a "last seen" value
            # -- this is what keeps a chain of nearby candidates from
            # drifting past dedup_rel_tol in total): don't fit it
            # separately, but DO remember it supported this same period --
            # otherwise this information (e.g. "two different methods
            # independently proposed ~this period") is silently lost before
            # it ever reaches feature extraction / the ML ranker.
            merged_groups[-1].append(g)

    # Within each merged group, fit using the HIGHEST-STRENGTH candidate's
    # (P0, t0) as the representative, rather than always the group's
    # anchor (which is just whichever happened to have the lowest period).
    # strength is each method's own normalized confidence for that guess
    # (see InitialGuess), so this seeds the fit with whichever method was
    # most confident about this period, not an arbitrary tie-break by
    # sort order. NaN strengths (unset) always lose to any finite one.
    def _strength_key(gg: InitialGuess) -> float:
        return gg.strength if np.isfinite(gg.strength) else -np.inf

    deduped = [max(group, key=_strength_key) for group in merged_groups]

    # --- step 2b: searchable range (T16c). Skip after dedup so in-reach
    # groups (and their representatives) are unchanged. ---
    beyond = []
    if srange is not None and np.isfinite(srange["p_max"]):
        keep = [i for i, g in enumerate(deduped) if not g.P0 > srange["p_max"]]
        for i in sorted(set(range(len(deduped))) - set(keep)):
            g, group = deduped[i], merged_groups[i]
            beyond.append(CandidateResult(
                period=g.P0, t0=g.t0 if g.t0 is not None else float("nan"), source_guess=g,
                fit=None, diagnostics=None, passed_gates=False, beyond_reach=True,
                n_duplicate_guesses=len(group) - 1,
                contributing_methods=tuple(sorted(set(gg.method for gg in group))),
            ))
        deduped = [deduped[i] for i in keep]
        merged_groups = [merged_groups[i] for i in keep]

    if len(deduped) == 0 and beyond:
        return EnsembleResult(
            success=False,
            message=(
                f"All {len(beyond)} candidate period(s) are beyond the searchable "
                f"range (P > {srange['p_max']:.4g} d = R/2, ACF reach R = "
                f"{srange['reach']:.4g} d); none were fit."
            ),
            best_fit=None, best_guess=None, candidates=[],
            n_candidates_tried=0, failed_candidates=[],
            decline_reason=dict(kind="all_beyond_reach", n_beyond_reach=len(beyond)),
            searchable_range=srange, beyond_reach_candidates=beyond, below_range_candidates=below,
        )
    if len(deduped) == 0:
        return EnsembleResult(
            success=False,
            message=(
                "No candidate period survived basic sanity checks (period "
                "too short, or too long for at least 2 cycles to fit in "
                "the ACF's lag range)."
            ),
            best_fit=None, best_guess=None, candidates=[],
            n_candidates_tried=0, failed_candidates=[], decline_reason=dict(kind="none_sane"),
            searchable_range=srange, below_range_candidates=below,
        )

    # --- fit every surviving candidate ---
    _, comb_spec = resolve_comb_variant(comb_variant)
    if min_mean_height_snr is None:  # P44: a variant may carry its own cutoff
        min_mean_height_snr = float(comb_spec.get("min_mean_height_snr", DEFAULT_MIN_MEAN_HEIGHT_SNR))
    if min_peaks_required is None:  # P59: likewise for the peak count and positive-height fraction
        min_peaks_required = int(comb_spec.get("min_peaks_required", DEFAULT_MIN_PEAKS_REQUIRED))
    if min_frac_positive_heights is None:
        min_frac_positive_heights = float(comb_spec.get("min_frac_positive_heights",
                                                        DEFAULT_MIN_FRAC_POSITIVE_HEIGHTS))
    lag0_gates = bool(comb_spec.get("lag0_gates"))
    results = []
    for guess, group in zip(deduped, merged_groups):
        n_dup = len(group) - 1
        contributing_methods = tuple(sorted(set(gg.method for gg in group)))
        if guess.t0 is not None:
            t0 = guess.t0
        else:
            # Skip the trivial lag-0 tooth only where it matters: when the
            # comb is not saturated, i.e. fewer than n_peaks genuine teeth
            # (from ~P0) fit in the lag range. Then the lag-0 window is a
            # large fraction of the comb and biases P / fails the vertex
            # gate (see _grid_search_t0). Saturated (short-P) combs keep
            # the old seeding, where the lag-0 window filters noise combs.
            skip0 = _teeth_in_range(guess.P0, guess.P0, lag_max, n_peaks, window_frac) < n_peaks
            t0 = _grid_search_t0(acf_lags, acf, guess.P0, min_lag=min_lag, skip_lag0_tooth=skip0)
        # Adaptive peak gate: a period near B/3 only has 2-3 teeth inside
        # the ACF's lag range, so demanding min_peaks_required (4) of them
        # would reject it by construction. Require every available tooth,
        # but never fewer than 2.
        n_teeth = _teeth_in_range(guess.P0, t0, lag_max, n_peaks, window_frac)
        # P59 lag0_gates: count real teeth only. The n = 0 window of a comb seeded below P0/2 is the
        # lag-0 tooth; it leaves the available count, and the rejection / trim floors (which count
        # windows) carry it on top of the required real teeth.
        n_lag0 = int(lag0_gates and n_teeth > 0 and t0 < 0.5 * guess.P0)
        n_teeth -= n_lag0
        n_required = int(np.clip(n_teeth, 2, min_peaks_required))
        # NOTE (P59, 2026-11-20): the few-peaks height guard fires only when fewer than min_peaks_required teeth are
        # available. With min_peaks_required <= 2 (n_required is clipped to >= 2) it can never fire, so lowering
        # min_peaks silently disables the guard; give it its own trigger (e.g. n_teeth < 4) before doing that.
        few = n_required < min_peaks_required
        def _fit_and_gate(spec):
            """Fit this candidate with comb solver `spec` and evaluate every gate -> CandidateResult."""
            try:
                fit = _fit_single_candidate(
                    acf_lags, acf, guess.P0, t0,
                    n_peaks=n_peaks, window_frac=window_frac,
                    allow_jitter=allow_jitter, jitter_frac=jitter_frac, loss=loss,
                    max_reject_iters=max_reject_iters,
                    reject_threshold_sigma=reject_threshold_sigma,
                    # few-peak regime: never let the MAD-based outlier rejection
                    # drop below the required count -- a robust-sigma estimate
                    # from 3 windows is meaningless (two near-identical RMS
                    # values give MAD ~ 0 and the third, genuine peak gets
                    # rejected; seen on clean P ~ B/6 stars).
                    min_peaks_required=(n_required if few else min(min_peaks_required, 2)) + n_lag0,
                    weights=weights, min_keep_after_trim=n_required + n_lag0,
                    trim_decayed_tail=trim_decayed_tail,
                    max_points_per_window=spec.get("max_points", max_points_per_window),
                    comb_spec=spec,
                )
                diag = assess_rotation_candidate(fit, acf, min_peaks=n_required)
                # P44: the gate's statistic (lag-0 tooth out of the mean with lag0_tooth="exclude")
                diag["mean_height_snr"] = gate_mean_height_snr(fit, diag, spec)
                if lag0_gates:  # P59: the other comb gates over real teeth only
                    diag.update(lag0_gate_stats(fit))
                n_used_gate = diag.get("n_peaks_gate", fit.n_peaks_used)
                frac_pos_gate = diag.get("frac_positive_gate", diag["frac_positive_heights"])
                # T32: which vertex test applies (default: frozen-window test)
                vgate = spec.get("vertex_gate", "window")
                if vgate == "window":
                    vertex_ok = diag.get("frac_vertex_in_window_gate", diag["frac_vertex_in_window"]) >= min_frac_vertex_in_window
                else:
                    diag.update(_vertex_stats(fit, spec))
                    if vgate == "tol":
                        vertex_ok = diag["frac_vertex_tol"] >= spec.get("min_frac_tol", min_frac_vertex_in_window)
                    elif vgate == "scatter":
                        vertex_ok = diag["vertex_scatter"] <= spec["max_scatter"]
                    else:
                        raise ValueError(f"unknown vertex_gate {vgate!r}")
                if vgate == "window" and fit.local_info:
                    diag.update(_vertex_stats(fit, spec))  # recorded (drift_a etc.), not gated
                base_passed = bool(
                    n_used_gate >= n_required
                    and frac_pos_gate >= min_frac_positive_heights
                    and diag["mean_height_snr"] >= min_mean_height_snr
                    and vertex_ok
                )
                # T18 gates (step 4b), evaluated at the fitted period
                terms = half_lag_contrast_terms(acf_lags, acf, fit.P)
                hlc = float(np.mean(terms)) if terms.size else float("nan")
                diag["acf_half_lag_contrast"] = hlc
                diag["half_lag_min_term"] = float(np.min(terms)) if terms.size else float("nan")
                diag["acf_height_at_P"] = acf_window_max(acf_lags, acf, fit.P, 0.1 * fit.P)
                consistent = bool(terms.size and (np.min(terms) > 0 or hlc >= half_lag_strong_contrast))
                few_ok = bool(
                    not few or few_peaks_min_acf_height is None
                    or diag["acf_height_at_P"] >= few_peaks_min_acf_height  # NaN -> False
                )
                diag["passes_half_lag_gate"] = consistent
                diag["passes_few_peaks_height"] = few_ok
                passed = base_passed and few_ok and (consistent or not half_lag_gate)
                # P83 early-peaks route (spec evo_*): judge the half-lag and vertex tests on the first peaks only
                evo = False
                if spec.get("evo_half_lag_k") is not None and not passed:
                    k_hl = int(spec["evo_half_lag_k"])
                    early = terms[:k_hl]
                    diag["half_lag_min_early"] = float(np.min(early)) if early.size == k_hl else float("nan")
                    if "frac_vertex_tol_first" not in diag:
                        diag.update(_vertex_stats(fit, spec))
                    other_ok = bool(n_used_gate >= n_required and frac_pos_gate >= min_frac_positive_heights
                                    and diag["mean_height_snr"] >= min_mean_height_snr)
                    evo = bool(other_ok and few_ok and early.size == k_hl
                               and np.min(early) > float(spec["evo_half_lag_min"])
                               and diag["frac_vertex_tol_first"] >= spec.get("min_frac_tol", min_frac_vertex_in_window))
                    passed = evo
                diag["passes_early_peaks_route"] = evo
                gates = _gate_results(
                    fit, diag, n_required, few, min_frac_positive_heights, min_mean_height_snr,
                    min_frac_vertex_in_window, half_lag_gate, half_lag_strong_contrast,
                    few_peaks_min_acf_height,
                )
                if vgate != "window":
                    gates["frac_vertex_in_window"]["enabled"] = False
                    if vgate == "tol":
                        gates["frac_vertex_tol"] = dict(
                            passed=bool(vertex_ok), value=float(diag["frac_vertex_tol"]),
                            threshold=float(spec.get("min_frac_tol", min_frac_vertex_in_window)), op=">=",
                            enabled=True,
                            tol_growth=spec.get("tol_growth", "sqrt"))
                    else:
                        gates["vertex_scatter"] = dict(
                            passed=bool(vertex_ok), value=float(diag["vertex_scatter"]),
                            threshold=float(spec["max_scatter"]), op="<=", enabled=True)
                if evo:  # P83: both tests passed on the early peaks; values stay the all-peak statistics
                    for g in ("half_lag_consistency", "frac_vertex_tol", "frac_vertex_in_window"):
                        if g in gates and gates[g]["enabled"]:
                            gates[g]["passed"] = True
                            gates[g]["early_peaks_route"] = True
                return (CandidateResult(
                    period=guess.P0, t0=t0, source_guess=guess, fit=fit,
                    diagnostics=diag, passed_gates=bool(passed),
                    n_duplicate_guesses=n_dup, contributing_methods=contributing_methods,
                    n_teeth_available=int(n_teeth), n_peaks_required=n_required, few_peaks=bool(few),
                    passed_base_gates=base_passed, gate_results=gates,
                ))
            except Exception as exc:  # noqa: BLE001 -- keep trying other candidates
                return (CandidateResult(
                    period=guess.P0, t0=t0, source_guess=guess, fit=None,
                    diagnostics=None, passed_gates=False,
                    error=f"{type(exc).__name__}: {exc}",
                    n_duplicate_guesses=n_dup, contributing_methods=contributing_methods,
                    n_teeth_available=int(n_teeth), n_peaks_required=n_required, few_peaks=bool(few),
                ))

        if comb_spec.get("solver") == "local_screen":
            # T31 screen: cheap closed-form fit + gates for every candidate; a
            # candidate failing at most screen_max_failed gates (or erroring)
            # is refit with the unchanged joint least-squares fit, so every
            # candidate that can be selected carries the pre-T31 fit.
            cand = _fit_and_gate(COMB_VARIANTS["local"])
            if cand.fit is None or len(cand.failed_gates) <= comb_spec.get("screen_max_failed", 1):
                cand = _fit_and_gate(COMB_VARIANTS["lsq"])
        else:
            cand = _fit_and_gate(comb_spec)
        results.append(cand)

    fit_ok = [r for r in results if r.fit is not None]
    failed = [r for r in results if r.fit is None]

    if len(fit_ok) == 0:
        return EnsembleResult(
            success=False,
            message=(
                f"None of the {len(deduped)} candidate period(s) could even "
                "be fit (too few usable windows in every case). Try "
                "widening window_frac or lowering min_peaks_required."
            ),
            best_fit=None, best_guess=None, candidates=[],
            n_candidates_tried=len(deduped), failed_candidates=failed,
            decline_reason=dict(kind="none_fit", n_failed=len(failed)),
            searchable_range=srange, beyond_reach_candidates=beyond, below_range_candidates=below,
        )

    # Shortest period (step 2c): the fit may move P by several percent, so check the fitted period as well.
    drifted = [r for r in fit_ok if is_too_short(r.fit.P, p_min)]
    if drifted:
        below = below + drifted
        fit_ok = [r for r in fit_ok if not is_too_short(r.fit.P, p_min)]
        if not fit_ok:
            return EnsembleResult(
                success=False,
                message=(f"Every fitted period is below the shortest period searched ({p_min:.4g} d); nothing to report."),
                best_fit=None, best_guess=None, candidates=[],
                n_candidates_tried=len(deduped), failed_candidates=failed,
                decline_reason=dict(kind="all_below_range", n_below_range=len(drifted)),
                searchable_range=srange, beyond_reach_candidates=beyond, below_range_candidates=below,
            )

    # Optional fallback tier (step 4b): nothing passed the T18 gates, so
    # accept candidates that pass the original gates + few-peak guard with
    # a positive-enough mean half-lag contrast.
    fallback = False
    if half_lag_gate and half_lag_fallback_min is not None and not any(r.passed_gates for r in fit_ok):
        for r in fit_ok:
            d = r.diagnostics
            if (r.passed_base_gates and d["passes_few_peaks_height"]
                    and np.nan_to_num(d["acf_half_lag_contrast"], nan=-np.inf) > half_lag_fallback_min):
                r.passed_gates = True
                r.gate_results["half_lag_consistency"]["fallback"] = True
                fallback = True

    def _sort_key(r):
        redchi = r.fit.redchi if np.isfinite(r.fit.redchi) else np.inf
        return (r.passed_gates, -redchi)

    fit_ok.sort(key=_sort_key, reverse=True)
    passing = [r for r in fit_ok if r.passed_gates]

    if len(passing) == 0:
        best = fit_ok[0]
        reason = _decline_reason(fit_ok)
        return EnsembleResult(
            success=False,
            message=(
                f"Tested {len(deduped)} candidate period(s); none met the "
                f"reliability thresholds (min_peaks_required="
                f"{min_peaks_required} (relaxed to >=2 for long periods with fewer teeth in range), min_frac_positive_heights="
                f"{min_frac_positive_heights}, min_mean_height_snr="
                f"{min_mean_height_snr}, min_frac_vertex_in_window="
                f"{min_frac_vertex_in_window}, plus the half-lag consistency gate "
                f"(half_lag_gate={half_lag_gate}) and few-peak ACF height >= "
                f"{few_peaks_min_acf_height}). The closest attempt was P="
                f"{best.fit.P:.4g} (n_peaks_used={best.fit.n_peaks_used}, "
                f"frac_positive_heights={best.diagnostics['frac_positive_heights']:.2f}, "
                f"mean_height_snr={best.diagnostics['mean_height_snr']:.2f}, "
                f"frac_vertex_in_window={best.diagnostics['frac_vertex_in_window']:.2f}) "
                "-- attached for inspection, but should NOT be treated as a "
                "reliable rotation period measurement. "
                + format_decline_reason(reason)
            ),
            best_fit=best.fit,
            best_guess=InitialGuess(P0=best.period, t0=best.t0, method="ensemble_best_unreliable"),
            candidates=fit_ok, n_candidates_tried=len(deduped),
            failed_candidates=failed, decline_reason=reason,
            searchable_range=srange, beyond_reach_candidates=beyond, below_range_candidates=below,
        )

    best = passing[0]
    if alias_guard and len(passing) > 1:
        best = _resolve_factor2_aliases(passing, acf_lags, acf, alias_ratio_threshold, alias_rel_tol)
        if best is not passing[0]:
            # keep `candidates` sorted best-first: selected one leads
            fit_ok.remove(best)
            fit_ok.insert(0, best)
    return EnsembleResult(
        success=True,
        message=(
            f"Selected P={best.fit.P:.4g} from {len(passing)} candidate(s) "
            f"that passed reliability gates (of {len(deduped)} tested)"
            + (" -- via the half-lag fallback tier (no candidate passed the "
               "half-lag consistency gate)." if fallback else ".")
        ),
        best_fit=best.fit,
        best_guess=InitialGuess(P0=best.period, t0=best.t0, method="ensemble_best"),
        candidates=fit_ok, n_candidates_tried=len(deduped),
        failed_candidates=failed, few_peaks=bool(best.few_peaks),
        searchable_range=srange, beyond_reach_candidates=beyond, below_range_candidates=below,
    )
