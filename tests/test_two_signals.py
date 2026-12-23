"""Rules and algebra of tools/two_signals (P174 stage 2). No fake light curves here, by Rae's rule: periods and random matrices only."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools" / "two_signals"))
import search as s  # noqa: E402
from k2_fetch import eligible, forbidden  # noqa: E402
from k2_test import same  # noqa: E402
from kepler_check import chance_period, verdict  # noqa: E402
from neighbour_test import coherence  # noqa: E402


@pytest.mark.parametrize("p2, p1, cls", [(5.0, 5.5, "close"), (6.4, 5.0, "close"), (4.0, 2.0, "harmonic"), (1.02, 5.0, "harmonic"), (4.3, 2.0, "separate"),
                                         (6.9, 1.6, "instrument"), (13.0, 1.7, "instrument"), (0.3, 7.0, "separate"), (3.0, 2.0, "separate")])
def test_period_class(p2, p1, cls):
    assert s.period_class(p2, p1) == cls


def test_split_changes_only_the_close_class():
    assert [s.period_class(4.0, 3.2, x) for x in (1.2, 1.3, 1.45)] == ["separate", "close", "close"]


def test_removed_terms_are_removed_and_basis_is_orthonormal():
    t = np.arange(0, 26, 1 / 48)
    A = np.column_stack([s.slow_terms(t, 12.5), s.main_terms(t, 6.0), s.main_terms(t, 6.0)])  # twice: rank-deficient on purpose
    q = s.basis(A)
    assert q.shape[1] < A.shape[1] and np.allclose(q.T @ q, np.eye(q.shape[1]))
    assert np.allclose(A - q @ (q.T @ A), 0, atol=1e-8)


def test_judging_half_is_never_loaded():
    import pandas as pd
    f = pd.read_csv(s.HERE.parent / "own_ranker" / "fresh_stars.csv")
    assert not set(f.tic[f.set == "judge"]) & set(s.rotators().tic)


def test_unresolved_from_the_main_signal_comes_first():
    assert s.period_class(4.8, 7.4, span=26) == "unresolved"  # first run: leftovers here passed as second signals
    assert s.period_class(0.2, 7.4, span=26) == "separate"
    assert s.period_class(1.2, 1.0, span=26) == "close"
    assert s.period_class(4.8, 7.4, span=26, width=1.0) == "separate"


def test_star_without_neighbours_matches_nothing():
    """Regression: an empty neighbour table once turned into the whole catalogue."""
    import causes
    import pandas as pd
    t = pd.DataFrame(dict(adopted_period=[2.0, 1.0, 5.0]))
    assert causes.matches(1.0, t.iloc[:0]) == []
    assert list(causes.matches(1.0, t)) == [0, 1]
    none = np.zeros(3, bool)
    assert len(t[none].assign(sep=np.ones(3)[none])) == 0


def test_isolation_of_a_flat_spectrum_is_one():
    import grade
    assert grade.isolation(np.ones_like(s.PER), s.PER, 1.0, 26.5) == 1


@pytest.mark.parametrize("iso, ratio, want", [(9, 0.9, "stays"), (3, 0.5, "stays"), (9, 0.1, "gone"), (1, 0.1, "gone"), (9, 0.3, "unclear"), (2, 0.9, "unclear")])
def test_kepler_verdicts(iso, ratio, want):
    assert verdict(iso, ratio) == want


def test_chance_periods_avoid_the_stars_own_signals():
    assert chance_period(0.3, 10.0, 0.7)
    assert not chance_period(0.3, 10.0, 0.3) and not chance_period(0.6, 10.0, 0.3)  # its own second period, and twice it
    assert not chance_period(9.0, 10.0, 0.3)  # too close to the main one


def test_k2_stars_hold_no_validation_or_judging_star():
    import pandas as pd
    k = pd.read_csv(s.HERE / "k2_stars.csv")
    assert len(k) == 67 and k.tic.is_unique and not set(k.tic) & forbidden()
    assert all(eligible(a, b) for a, b in zip(k.p1, k.p2))


def test_same_period_rule():
    assert same(1.04, 1.0) and not same(1.10, 1.0)
    assert same(8.5, 7.6) and not same(0.5, 1.0)  # half a resolution element at long periods; half the period is another period


def test_coherence_is_one_for_one_sector_and_never_above():
    rng = np.random.default_rng(0)
    r = [(np.arange(50) / 48 + 27 * k, rng.normal(size=50)) for k in range(4)]  # random numbers, no signal
    q = np.array([1.0, 3.3, 7.1])
    assert np.allclose(coherence(r[:1], q), 1) and (coherence(r, q) <= 1 + 1e-12).all()
