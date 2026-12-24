"""The period step of the fast-rotator test of the neighbour check (P181), on small made-up arrays."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools" / "neighbour_check"))


def _sectors(amp):
    rng, t = np.random.default_rng(3), np.arange(0, 26, 1 / 48)
    return [dict(time=t + 27 * k, flux=1e4 * (1 + amp * np.sin(2 * np.pi * (t + 27 * k) / 0.6234) + 1e-3 * rng.standard_normal(len(t)))) for k in range(2)]


def test_refine_finds_the_period_near_a_rounded_one():
    import fast_refine as fm
    r = fm.refine(_sectors(1e-3), 0.62)
    assert r["seen"] and abs(r["period"] / 0.6234 - 1) < 0.003


def test_refine_does_not_see_a_signal_far_from_the_given_period():
    import fast_refine as fm
    assert not fm.refine(_sectors(1e-3), 0.80)["seen"]
