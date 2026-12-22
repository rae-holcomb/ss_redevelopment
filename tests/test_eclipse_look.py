"""P136 prototype: the second look finds clear eclipses, ignores everything else, and never touches an existing answer."""
from types import SimpleNamespace

import numpy as np
import pytest

from eclipse_look import second_look


def lc(P=None, depth=0.05, depth2=0.02, seed=0, spots=0.0, noise=0.002):
    rng = np.random.default_rng(seed)
    t = np.arange(0, 54, 1 / 48)
    t = t[(t % 13.7) > 1.2]
    f = rng.normal(0, noise, t.size) + spots * np.sin(2 * np.pi * t / 6.1)
    if P:
        for ph, d in ((0.3, depth), (0.8, depth2)):
            f -= d * (np.abs((t / P - ph + 0.5) % 1 - 0.5) < 0.02)
    return t, f


def res(*periods, success=False):
    return SimpleNamespace(success=success, searchable_range=dict(p_min=0.125, p_max=18.0), candidates=[SimpleNamespace(period=p) for p in periods])


@pytest.mark.parametrize("cand", [4.02, 2.01, 8.04])
def test_unequal_eclipses_give_the_orbital_period(cand):
    t, f = lc(P=4.0)
    assert second_look(t, f, res(cand))["period"] == pytest.approx(4.0, rel=0.01)


def test_equal_eclipses_give_half_the_orbital_period():
    t, f = lc(P=6.0, depth2=0.05)
    assert second_look(t, f, res(6.0))["period"] == pytest.approx(3.0, rel=0.01)


def test_never_replaces_an_answer():
    t, f = lc(P=4.0)
    assert second_look(t, f, res(4.0, success=True))["period"] is None


@pytest.mark.parametrize("seed", range(5))
def test_noise_spots_and_flares_give_nothing(seed):
    t, f = lc(seed=seed, spots=0.01)
    f[np.random.default_rng(seed).integers(0, t.size, 15)] += 0.05
    assert second_look(t, f, res(2.0, 4.0, 6.1, 13.7))["period"] is None


@pytest.mark.parametrize("k", [3, 5])
def test_a_multiple_of_the_period_is_brought_back(k):
    t, f = lc(P=3.0, depth2=0.0)
    assert second_look(t, f, res(3.0 * k))["period"] == pytest.approx(3.0, rel=0.01)


def test_multi_year_data():
    t, f = lc(P=4.0)
    rng = np.random.default_rng(3)
    t = np.concatenate([t, t + 740, t + 1470])
    f = rng.normal(0, 0.002, t.size)
    for ph, d in ((0.3, 0.05), (0.8, 0.02)):
        f -= d * (np.abs((t / 4.0 - ph + 0.5) % 1 - 0.5) < 0.02)
    assert second_look(t, f, res(4.03))["period"] == pytest.approx(4.0, rel=1e-3)
