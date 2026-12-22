"""P122: the fast many-signal solver against a direct ridge fit written like the package's, and the rules that combine versions."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools" / "lc_pilot"))
import fast_unpopular as F  # noqa: E402
import measure as M  # noqa: E402
import pick_unpopular as K  # noqa: E402


def _direct(t, flux, row, col, c):
    """One pixel at a time, one fold at a time, as unpopular does it."""
    med = np.median(flux, axis=0)
    norm, total = flux / med - 1, np.zeros(t.size)
    x = 2 * (t - (t.max() + t.min()) / 2) / (t.max() - t.min())
    for r in range(row - 1, row + 2):
        for q in range(col - 1, col + 2):
            rr, cc = np.mgrid[: flux.shape[1], : flux.shape[2]]
            valid = np.flatnonzero(((abs(rr - r) > 5) | (abs(cc - q) > 5)).ravel())
            idx = valid[np.argsort(abs(med.ravel()[valid] - med[r, q]))[: c["n"]]]
            m = norm.reshape(t.size, -1)[:, idx]
            pen = [c["reg"]] * c["n"]
            if c["terms"]:
                m, pen = np.hstack([m, np.vander(x, c["terms"])]), pen + [c["preg"]] * (c["terms"] - 1) + [0.0]
            y, sub = norm[:, r, q], np.zeros(t.size)
            for f in F.folds(t.size, c["k"]):
                keep = np.ones(t.size, bool)
                keep[f] = False
                w = np.linalg.solve(m[keep].T @ m[keep] + np.diag(pen), m[keep].T @ y[keep])
                sub[f] = m[f][:, : c["n"]] @ w[: c["n"]] + (w[-1] if c["terms"] else 0)
            total += med[r, q] * (y - sub + 1)
    return total


@pytest.mark.parametrize("c", [dict(n=20, reg=0.1, k=7, terms=0, preg=0), dict(n=12, reg=0.01, k=10, terms=4, preg=0.1), dict(n=20, reg=1.0, k=10, terms=2, preg=1.0)])
def test_fast_solver_equals_direct_fit(c):
    rng = np.random.default_rng(3)
    t = np.linspace(100, 125, 300)
    level = rng.uniform(50, 500, (20, 20))
    flux = level * (1 + 0.02 * np.outer(np.sin(t / 3), rng.normal(1, 0.5, 400)).reshape(300, 20, 20)) + rng.normal(0, 1, (300, 20, 20))
    s = M.slow_signal(t, 10.0, 1.0)
    other = dict(n=8, reg=0.5, k=c["k"], terms=6, preg=0.2)               # solved together, must not leak into c
    sol = F.solve(t, flux, 9.0, 10.0, 12.0, np.array([s]), [other, c])
    assert np.allclose(F.version(sol, F.name(c)), _direct(t, flux, 9, 10, c), rtol=1e-8)
    inj = M.inject_cube(flux, t, 1e-4 * s, 12.0, 9.0, 10.0)               # small enough not to change the choice of predictors
    assert np.allclose(F.version(sol, F.name(c), 0, 1e-4), _direct(t, inj, 9, 10, c), rtol=1e-7)


def test_combination_rules():
    nan = np.nan
    c = lambda a, rule: K.combine(a, rule)  # noqa: E731
    assert all(np.isnan(c([(nan, nan), (nan, nan)], r)) for r in K.RULES)
    assert all(c([(nan, nan), (12.0, 0.3)], r) == 12.0 for r in K.RULES)
    fast, slow = [(15.0, 0.2), (29.0, 0.5)], [(9.6, 0.6), (30.0, 0.4)]
    assert c(fast, "strongest") == 29.0 and c(fast, "alias") == 15.0 and np.isnan(c(fast, "strict"))
    assert c(slow, "strongest") == 9.6 and c(slow, "alias") == 30.0
    three = [(9.6, 0.9), (29.0, 0.3), (31.0, 0.4)]
    assert c(three, "vote") == 31.0 and c(three[::-1], "vote") == 31.0
    assert K.outcome(nan, 0) == "none" and K.outcome(5.0, 0) == "false" and K.outcome(30.0, 15.0) == "double"


def test_spot_choice_needs_a_clear_gain():
    """P124's rule: stay with A + B unless another option is clearly better; fall back to the current version if A + B is not."""
    import pandas as pd
    import spots_compare as C
    rng = np.random.default_rng(0)

    def frame(rates):
        return pd.DataFrame([dict(option=o, tic=t, result="success" if rng.random() < p else "none") for o, p in rates.items() for t in range(15) for _ in range(200)])
    fast = frame({"current": 0.9, "A + B": 0.9, "triple": 0.9, "A + D": 0.9})
    assert C.choose(frame({"current": 0.4, "A + B": 0.6, "triple": 0.6, "A + D": 0.6}), fast)[0] == "A + B"
    assert C.choose(frame({"current": 0.4, "A + B": 0.6, "triple": 0.6, "A + D": 0.8}), fast)[0] == "A + D"
    assert C.choose(frame({"current": 0.6, "A + B": 0.6, "triple": 0.6, "A + D": 0.6}), fast)[0] == "current"
