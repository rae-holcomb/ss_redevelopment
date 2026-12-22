"""The small mission record (P92): loaders supply it, plain arrays have none, TESS feature values are unchanged."""

import numpy as np
import pytest

import ml_features as mf
from mission import MISSIONS, NO_MISSION, ROMAN, TESS, get_mission
from preprocessing import PreprocessedLightCurve
from synthetic import make_lightcurve


def test_records_and_lookup():
    """TESS carries its orbit; Roman and plain arrays have no known systematic period; lookups by name work."""
    assert TESS.systematic_periods == (13.7,) and TESS.sector_days == 27.4
    assert ROMAN.systematic_periods == () and NO_MISSION.systematic_periods == ()
    for name, m in MISSIONS.items():
        assert get_mission(name) is m
    for empty in (None, float("nan"), ""):
        assert get_mission(empty) is NO_MISSION
    with pytest.raises(KeyError):
        get_mission("Keppler")


def test_light_curve_without_a_loader_has_no_mission():
    pre = PreprocessedLightCurve(np.arange(3.0), np.zeros(3), None, [], [], {})
    assert pre.mission is NO_MISSION


def test_tess_values_equal_the_old_hard_coded_ones():
    """The pre-P92 formula, written out: 13.7 d times seven factors, bit for bit."""
    ladder = 13.7 * np.asarray((1.0 / 4.0, 1.0 / 3.0, 1.0 / 2.0, 1.0, 2.0, 3.0, 4.0))
    for P in np.geomspace(0.1, 200, 300):
        assert mf._systematic_period_rel_dist(P, TESS.systematic_periods) == float(np.min(np.abs(P / ladder - 1.0)))


def test_no_known_systematics_gives_nan():
    assert np.isnan(mf._systematic_period_rel_dist(13.7, NO_MISSION.systematic_periods))
    assert np.isnan(mf._systematic_period_rel_dist(13.7, ROMAN.systematic_periods))


def test_sector_length_comes_from_the_mission():
    """71 d of continuous data: one Roman season, three 27.4-d TESS sector equivalents."""
    lc = make_lightcurve(3.0, n_sectors=13, seed=0)
    keep = lc.time <= 70.9
    t, f = lc.time[keep], lc.flux[keep]
    assert mf._star_coverage_features(t, f, mission=ROMAN)[0]["n_sectors_observed"] == 1
    assert mf._star_coverage_features(t, f, mission=TESS)[0]["n_sectors_observed"] == 3
    assert mf._star_coverage_features(t, f, mission=NO_MISSION)[0]["n_sectors_observed"] == 3
