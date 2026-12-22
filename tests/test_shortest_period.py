"""The shortest period searched and reported, max(6 x cadence, 1 hour) (P106; Rae, 2026-12-22)."""

import inspect

import numpy as np
import pytest

import comb_fit as C
import guesses as G
from acf_utils import STAGE1_MAX_LAG_FRAC, compute_acf
from coverage import PMIN_CADENCES, PMIN_DAYS, is_too_short, searchable_range, shortest_period

HOUR = 1.0 / 24.0
MIN = HOUR / 60.0
# name: (cadence in days, expected limit in days)
CADENCES = {"30min": (30 * MIN, 0.125), "10min": (10 * MIN, HOUR), "200s": (200 * MIN / 60, HOUR), "2min": (2 * MIN, HOUR),
            "roman": (12.1 * MIN, 72.6 * MIN)}
METHODS = {n[6:]: f for n, f in inspect.getmembers(G, inspect.isfunction)
           if n.startswith("guess_") and {"time", "flux", "acf_lags", "acf"} <= set(inspect.signature(f).parameters)}


def _lc(cadence, period, days=12.0, t0=0.0, noise=0.05, seed=0):
    """Two-harmonic periodic light curve on an even grid."""
    t = t0 + np.arange(int(days / cadence)) * cadence
    ph = 2 * np.pi * (t - t0) / period
    f = 0.01 * (np.cos(ph) + 0.3 * np.cos(2 * ph + 1.0) + noise * np.random.default_rng(seed).normal(size=t.size))
    return t, f


def _guesses(t, f, names=tuple(METHODS)):
    lags, acf, counts = compute_acf(t, f, return_counts=True)
    short = compute_acf(t, f, max_lag_frac=STAGE1_MAX_LAG_FRAC)
    out = {n: G.two_view_guesses(METHODS[n], t, f, short, (lags, acf), n_guesses=10) for n in names}
    return lags, acf, counts, out


def test_numbers():
    assert PMIN_CADENCES == 6.0 and PMIN_DAYS == HOUR
    assert np.isnan(shortest_period(np.nan))


@pytest.mark.parametrize("name", list(CADENCES))
@pytest.mark.parametrize("t0", [0.0, 2459000.5])
def test_limit_per_cadence_measured_from_time_stamps(name, t0):
    """Each cadence gives its limit from the light curve's own time stamps, including full Julian dates (rounding)."""
    cadence, limit = CADENCES[name]
    t, f = _lc(cadence, 1.0, t0=t0)
    p_min = searchable_range(t, f)["p_min"]
    assert p_min == pytest.approx(limit, rel=1e-6)
    assert not is_too_short(limit, p_min) and is_too_short(limit * 0.999, p_min)


@pytest.mark.parametrize("name", list(CADENCES))
@pytest.mark.parametrize("ratio", [0.6, 0.9, 1.02])
def test_nothing_below_the_limit_is_proposed_or_reported(name, ratio):
    """Signals below and just above the limit: every method's candidates and the final answer respect it."""
    cadence, limit = CADENCES[name]
    t, f = _lc(cadence, ratio * limit)
    lags, acf, counts, out = _guesses(t, f)
    for m, gs in out.items():
        assert not [g.P0 for g in gs if is_too_short(g.P0, limit)], m
    pooled = [g for gs in out.values() for g in gs]
    for kw in (dict(acf_counts=counts), dict(), dict(acf_counts=counts, max_period=None), dict(max_period=5.0)):
        res = C.fit_rotation_period(lags, acf, pooled, **kw)
        assert not [c.fit.P for c in res.candidates if is_too_short(c.fit.P, limit)]


@pytest.mark.parametrize("name", list(CADENCES))
def test_allowed_short_period_is_still_found(name):
    """1.3 x the limit is proposed by the ACF peak spacings alone and recovered by the fit."""
    cadence, limit = CADENCES[name]
    P = 1.3 * limit
    t, f = _lc(cadence, P)
    lags, acf, counts, out = _guesses(t, f, ("pairwise_histogram", "lombscargle", "acf_fft"))
    assert min(abs(g.P0 / P - 1) for g in out["lombscargle"]) < 0.02
    res = C.fit_rotation_period(lags, acf, [g for gs in out.values() for g in gs], acf_counts=counts)
    assert min(abs(c.fit.P / P - 1) for c in res.candidates) < 0.02


def test_acf_peaks_below_the_limit_still_count():
    """The limit is on periods, not lags: peak finding starts at 3 cadences, so a peak at lag 4 cadences is still used."""
    lags = np.arange(2000) * 30 * MIN
    acf = np.zeros(2000)
    first, spacing = 4, 48  # peaks at lag 4, 52, 100, ...: the first lies below the 6-cadence limit
    acf[first::spacing] = 1.0
    out = G.guess_pairwise_histogram(None, None, lags, acf, n_guesses=10, prominence=0.1)
    assert out[0].info["peak_lags"][0] == pytest.approx(first * 30 * MIN)
    assert not [g for g in out if is_too_short(g.P0, 0.125)]


def test_fit_that_drifts_below_the_limit_is_never_reported():
    """2-min data, 0.97 h signal: a 1.02 h guess whose fit lands on it is recorded as below range and not selected."""
    t, f = _lc(2 * MIN, 0.97 * HOUR, noise=0.0)
    lags, acf, counts = compute_acf(t, f, return_counts=True)
    res = C.fit_rotation_period(lags, acf, [G.InitialGuess(P0=1.02 * HOUR, method="x"), G.InitialGuess(P0=0.97 * HOUR, method="x")],
                                acf_counts=counts)
    assert not res.success and res.candidates == [] and res.best_fit is None
    unfit = [c for c in res.below_range_candidates if c.fit is None]
    drifted = [c for c in res.below_range_candidates if c.fit is not None]
    assert [c.period for c in unfit] == [0.97 * HOUR]
    assert res.decline_reason["kind"] == "all_below_range" and drifted[0].fit.P < HOUR


def test_mixed_cadences():
    """The limit follows the grid the light curve is on, or the typical spacing of its points if that is coarser.

    A 10-min grid holding mostly 30-min points: the lag grid alone says 1 h, the points say 0.125 d, and passing the
    searchable range applies the larger one. Half or more 10-min points give 1 h either way.
    """
    t, f = _lc(10 * MIN, 0.11, days=24.0, noise=0.0)
    coarse = np.arange(t.size) % 3 == 0
    mostly_30 = np.where(coarse | (t > 20), f, np.nan)
    mostly_10 = np.where(coarse | (t > 8), f, np.nan)
    assert searchable_range(t, mostly_30)["p_min"] == pytest.approx(0.125)
    assert searchable_range(t, mostly_10)["p_min"] == pytest.approx(HOUR)
    lags, acf, counts = compute_acf(t, mostly_30, return_counts=True)
    g = [G.InitialGuess(P0=0.11, method="x")]
    grid = C.fit_rotation_period(lags, acf, g, acf_counts=counts)
    points = C.fit_rotation_period(lags, acf, g, acf_counts=counts, max_period=searchable_range(t, mostly_30))
    assert grid.searchable_range["p_min"] == pytest.approx(HOUR) and len(grid.candidates) == 1
    assert points.searchable_range["p_min"] == pytest.approx(0.125) and points.candidates == []


def test_wavelet_limit_keeps_every_longer_candidate():
    """The limit must only remove short candidates: the noise level, and so every allowed peak, stays as with the 4-cadence grid."""
    rng = np.random.default_rng(3)
    dt = 30 / 1440
    t = np.arange(0, 80, dt)
    dt = np.median(np.diff(t))  # the spacing the method itself measures, so the two grids are bit-identical
    for P in (0.1, 2.5, 12.0):
        y = np.sin(2 * np.pi * t / P) + 0.5 * np.sin(2 * np.pi * t / 9.0) + rng.normal(0, 0.5, len(t))
        full = G.guess_wavelet(t, y, None, None, min_period=4 * dt)
        kept = [(g.P0, g.info["peak_height"]) for g in full if g.P0 >= 6 * dt]
        got = [(g.P0, g.info["peak_height"]) for g in G.guess_wavelet(t, y, None, None)]
        assert len(got) == len(kept) > 0 or P == 0.1
        assert got == kept
