"""P124, second half: the star draw, the check of reported periods, and the decision rule."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools" / "lc_pilot"))
import false_periods as FP  # noqa: E402
import false_rates as FR  # noqa: E402


def test_runs_are_consecutive_and_inside_the_era():
    assert FP.runs({1, 2, 3, 4, 5, 25, 26, 27, 28}, 1, 26) == [[1, 2, 3, 4], [2, 3, 4, 5]]


def test_a_reported_period_is_judged_by_the_written_rule():
    j = lambda P, amps, pub, plain=np.nan: FP.judge(P, 0.002, plain, amps, pub)  # noqa: E731
    assert j(20.0, {"qlp SAP": 0.002}, {"qlp other": 21.0}) == "likely real"
    assert j(13.6, {"qlp SAP": 0.002}, {"qlp other": 13.7}) == "uncertain"          # the TESS orbit: agreement proves nothing
    assert j(20.0, {"qlp SAP": 0.0005, "plain": 0.01}, {"qlp same": np.nan}) == "false"
    assert j(20.0, {"qlp SAP": 0.0015}, {"qlp same": np.nan}) == "uncertain"        # the uncorrected light varies too
    assert j(20.0, {"qlp SAP": 0.0005}, {}, plain=20.5) == "uncertain"


def test_semi_amplitude_with_levels_and_gaps():
    t = np.r_[np.arange(0, 25, 0.02), np.arange(28, 53, 0.02)]
    s = (t > 26).astype(int)
    assert FP.semi_amplitude(t, 0.003 * np.sin(2 * np.pi * t / 9 + 1) + 0.1 * s, 9.0, s) == pytest.approx(0.003, rel=1e-6)


def test_reliability_and_decision():
    rec = {"current": (0.44, 0.10), "triple": (0.57, 0.12)}
    assert FR.reliability(0.5, 0.0, 0.5, 0.5) == pytest.approx(0.5)
    assert FR.reliability(0.6, 0.2, 0.9, 0.0) == pytest.approx(0.75)
    assert FR.decide(rec, 0.02, 0.0, 0.01) == "worth it"
    assert FR.decide(rec, 0.02, 0.2, 0.3) == "not worth it"
    assert FR.decide(rec, 0.02, 0.0, 0.3).startswith("unclear")
    assert FR.binom_range(0, 100) == (0.0, pytest.approx(0.0362, abs=1e-3))
