"""tools/own_ranker: stage order, decline limits, visibility measure and matching. No data needed."""
import importlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]


SHARED = ("pilot", "train", "judge")  # module names that scripts in other tools/ folders use too


def load(name):
    """Import one of our scripts, then forget the paths and the shared names, so neither we nor other tests get the wrong folder's module (P163)."""
    path, before = list(sys.path), {m: sys.modules.pop(m) for m in SHARED if m in sys.modules}
    sys.path[:0] = [str(ROOT / "tools" / "own_ranker"), str(ROOT / "tools" / "spoc_training"), str(ROOT / "claude_files")]
    try:
        return importlib.import_module(name)
    finally:
        sys.path[:] = path
        for m in SHARED:
            sys.modules.pop(m, None)
        sys.modules.update(before)


mt, vi = load("match"), load("visible")


@pytest.fixture(scope="module")
def tl():
    if not Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs/ranker_p62/base/config.json").exists():
        pytest.skip("judge.py reads the SMARTS-trained ranker's column list from runs/")
    return load("trace_loss")


def test_first_failing_stage_wins(tl):
    ok = dict(right=False, too_short=False, visible=True, proposed=True, in_table=True, first_right=True, hand_right=False, passes=True)
    cases = [({}, "declined"), (dict(first_right=False), "ranked too low"), (dict(first_right=False, in_table=False), "lost in the comb fit"), (dict(proposed=False, in_table=False, first_right=False), "never proposed"),
             (dict(visible=False), "not visible"), (dict(visible=False, too_short=True), "too short"), (dict(right=True, visible=False, too_short=True), "right")]
    d = pd.DataFrame([dict(ok, **c) for c, _ in cases])
    assert tl.stage(d).tolist() == [s for _, s in cases]
    assert tl.hand_stage(pd.DataFrame([ok, dict(ok, passes=False)])).tolist() == ["ranked too low", "rejected by the comb checks"]


def test_limits_let_no_more_quiet_stars_through(tl):
    conf = pd.Series(np.random.default_rng(0).uniform(size=1000))
    lim = tl.tr.limits(conf, 37)
    assert (conf > lim["hand_rate"]).sum() == 37 and (conf > lim["strict_1pct"]).sum() == 10


def test_visibility_sees_a_sine_and_ignores_drift():
    t = np.arange(0, 25, 1 / 48)
    noise = 1e-4 * np.random.default_rng(1).normal(size=len(t))
    drift = 0.02 * (t / 25) ** 2
    share = [vi.combine(vi.measured([(t, f)], [3.0])[:, 0])[2] for f in (noise + drift, noise + drift + 1e-3 * np.sin(2 * np.pi * t / 3))]
    assert share[0] < 0.2 and share[1] > 0.9
    a = vi.combine(vi.measured([(t, noise + drift + 1e-3 * np.sin(2 * np.pi * t / 3))], [3.0])[:, 0])
    assert a[1] == pytest.approx(1.975e-3, rel=0.05) and a[0] > a[1]  # 5-95% range of a sine; the plain fit is inflated by the drift


def test_match_weights_and_limits():
    r = pd.DataFrame(dict(true_period=[5.0, 50.0], B=[1e-2, 1e-2], n_sectors=[4, 4]))
    f = pd.DataFrame(dict(true_period=[5.0] * 7 + [5 * 1.5], B=[1e-2] * 8, n_sectors=[4] * 8))
    m = mt.match(r, f)
    assert m.r.eq(0).all() and len(m) == mt.N_MAX and m.w.sum() == pytest.approx(1) and 7 not in set(m.f)
