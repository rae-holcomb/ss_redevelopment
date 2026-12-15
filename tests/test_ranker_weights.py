"""P81/P91 training-weight helpers in ranking_model: log-flat and decorrelation weights."""
import numpy as np
import pandas as pd

import ranking_model as rm


def test_log_flat_weights_flatten_log_period():
    rng = np.random.default_rng(0)
    p = rng.uniform(0.1, 180, 20000)  # uniform in linear P: heavily skewed toward long periods per dex
    w = rm.log_flat_weights(p, clip=1e9)
    assert np.isclose(w.mean(), 1.0)
    edges = np.linspace(np.log10(0.5), np.log10(100), 6)  # interior bins
    h, _ = np.histogram(np.log10(p), edges, weights=w)
    h0, _ = np.histogram(np.log10(p), edges)
    assert h.max() / h.min() < 1.3 < h0.max() / h0.min()


def test_log_flat_weights_range_clip_and_tilt():
    p = np.r_[0.05, np.geomspace(0.1, 180, 500), 400.0, np.nan]
    w = rm.log_flat_weights(p, clip=3.0)
    assert w[0] == 0 and w[-2] == 0 and w[-1] == 0
    inside = w[1:-2]
    assert inside.max() <= 3.0 * np.median(inside) * (1 + 1e-9)
    wt = rm.log_flat_weights(np.geomspace(0.1, 180, 500), tilt=-1.0, clip=1e9)
    assert wt[0] > wt[-1]  # tilt -1 favours short periods


def test_decorrelation_weights_remove_dependence():
    rng = np.random.default_rng(1)
    b = rng.integers(0, 4, 8000)
    v = b + rng.normal(0, 1, b.size)  # value tracks the bin
    w = rm.decorrelation_weights(b, v, n_q=5, clip=1e9)
    assert np.isclose(w.mean(), 1.0)
    q = pd.qcut(v, 5, labels=False)
    tab = pd.crosstab(b, q, values=w, aggfunc="sum", normalize="index")
    assert np.allclose(tab.values, 0.2, atol=0.02)
