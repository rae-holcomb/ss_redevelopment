"""P83: final comb checks that tolerate evolving spots (reports/2026-12-15_p83-evolving-spots/).

When spots live a few rotations, ACF peak n drifts away from n P and decays. Variant local_evo_l0x = the default
local_tol_trim_l0x plus an "early-peaks route": a candidate failing half_lag_consistency / frac_vertex_tol passes both
if its first evo_half_lag_k half-lag terms exceed evo_half_lag_min and frac_vertex_tol over its first evo_first_teeth
teeth reaches min_frac_tol. Recorded gate values stay the all-peak statistics.
"""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

import comb_fit as C
from guesses import InitialGuess


# ---------------------------------------------------------------- registration
def test_p83_variants_registered_and_other_variants_unchanged():
    base = C.COMB_VARIANTS["local_tol_trim_l0x"]
    assert C.COMB_VARIANTS["local_evo_l0x"] == dict(base, evo_half_lag_k=C.P83_EVO_HALF_LAG_K,
                                                    evo_half_lag_min=C.P83_EVO_HALF_LAG_MIN,
                                                    evo_first_teeth=C.P83_EVO_FIRST_TEETH)
    for name, sp in C.COMB_VARIANTS.items():
        if name != "local_evo_l0x":
            assert not any(k.startswith("evo_") for k in sp), name


# ---------------------------------------------------------------- half-lag gate
def _drifting_acf(P=3.0, n=9, drift=0.4, from_k=3, dt=0.01, tau=4.0):
    """ACF of decaying Gaussian peaks at k P for k < from_k, and at (k - drift) P from k = from_k on
    (an evolving-spot ACF whose late peaks have wandered off n P)."""
    lags = np.arange(0.0, (n + 0.5) * P, dt)
    acf = np.zeros_like(lags)
    for k in range(n + 1):
        c = k * P - (drift * P if k >= from_k else 0.0)
        acf += np.exp(-k / tau) * np.exp(-0.5 * ((lags - c) / (0.12 * P)) ** 2)
    return lags, acf


def _gate(lags, acf, P, variant):
    res = C.fit_rotation_period(lags, acf, [InitialGuess(P0=P, method="test")], comb_variant=variant,
                                min_peaks_required=2, max_period=lags[-1] / 2)
    assert res.candidates, res.message
    return res.candidates[0]


def test_late_drift_fails_old_half_lag_gate_but_passes_with_kmax():
    """Peaks 1-2 on the comb, later peaks drifted by 0.4 P: the late terms go negative (mean contrast < 0.1)."""
    lags, acf = _drifting_acf()
    old = _gate(lags, acf, 3.0, "local_tol_trim_l0x")
    new = _gate(lags, acf, 3.0, "local_evo_l0x")
    g_old, g_new = old.gate_results["half_lag_consistency"], new.gate_results["half_lag_consistency"]
    assert not g_old["passed"] and not old.passed_gates
    assert g_new["passed"] and g_new["early_peaks_route"] and new.passed_gates
    assert g_new["value"] == g_old["value"] < 0  # the recorded statistic is unchanged
    assert new.diagnostics["half_lag_min_early"] > C.P83_EVO_HALF_LAG_MIN
    assert C.failed_gate_names(new.gate_results) == []


def test_kmax_still_rejects_a_double_period():
    """At 2P the first half-lag is the true peak at P, so the first term is negative whatever K."""
    lags, acf = _drifting_acf(drift=0.0)
    c = _gate(lags, acf, 6.0, "local_evo_l0x")
    g = c.gate_results["half_lag_consistency"]
    assert not g["passed"] and g["value"] < 0 and not c.passed_gates
    assert not c.diagnostics["passes_early_peaks_route"]


def test_early_route_needs_the_margin():
    """Weak early contrasts (first terms below evo_half_lag_min) do not open the route."""
    lags, acf = _drifting_acf(tau=0.3)  # peaks almost gone after k = 1
    c = _gate(lags, acf, 3.0, "local_evo_l0x")
    if c.diagnostics.get("half_lag_min_early", np.inf) <= C.P83_EVO_HALF_LAG_MIN:
        assert not c.diagnostics["passes_early_peaks_route"]


def test_kmax_route_with_aligned_peaks_matches_old():
    """Without drift both gates pass the true period."""
    lags, acf = _drifting_acf(drift=0.0)
    a, b = _gate(lags, acf, 3.0, "local_tol_trim_l0x"), _gate(lags, acf, 3.0, "local_evo_l0x")
    assert a.passed_gates and b.passed_gates and not b.diagnostics["passes_early_peaks_route"]
    assert a.fit.P == b.fit.P


# ---------------------------------------------------------------- frac_vertex_tol_first
def _fake_fit(P, offsets):
    """A minimal local-solver fit: teeth n = 0..len(offsets), the comb at n P, free vertex at n P + offset_n * P
    (the lag-0 tooth at 0 is skipped by _vertex_stats)."""
    per_peak = {n: dict(height=1.0, curvature=1.0) for n in range(len(offsets) + 1)}
    fv = {0: float("nan")}
    fv.update({n: n * P + o * P for n, o in enumerate(offsets, start=1)})
    li = dict(free_vertex=fv, model_t0=0.0, model_P=P, drift_a=0.0, drift_fit=False)
    return SimpleNamespace(P=P, per_peak=per_peak, local_info=li)


def test_first_teeth_ignores_drifted_late_teeth():
    """Teeth 1-4 on the comb, 5-8 off by 0.3 P: 4/8 within tolerance (fails 0.6) over all teeth, 4/4 over
    the first four. frac_vertex_tol itself is unchanged."""
    fit = _fake_fit(3.0, [0.0] * 4 + [0.3] * 4)
    v = C._vertex_stats(fit, C.COMB_VARIANTS["local_evo_l0x"])
    assert v["frac_vertex_tol"] == pytest.approx(0.5) and v["frac_vertex_tol_first"] == pytest.approx(1.0)


def test_first_teeth_catches_early_teeth_off_the_comb():
    """Teeth 1-2 off the comb and 3-8 on it: 6/8 over all teeth, only 2/4 over the first four."""
    fit = _fake_fit(3.0, [0.3, 0.3] + [0.0] * 6)
    v = C._vertex_stats(fit, C.COMB_VARIANTS["local_evo_l0x"])
    assert v["frac_vertex_tol"] == pytest.approx(0.75) and v["frac_vertex_tol_first"] == pytest.approx(0.5)


def test_vertex_stats_unchanged_by_the_variant():
    fit = _fake_fit(3.0, [0.0] * 4 + [0.3] * 4)
    a = C._vertex_stats(fit, C.COMB_VARIANTS["local_tol_trim_l0x"])
    b = C._vertex_stats(fit, C.COMB_VARIANTS["local_evo_l0x"])
    for k in ("frac_vertex_tol", "vertex_scatter", "frac_free_vertices", "drift_a"):
        assert a[k] == b[k]
