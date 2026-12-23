"""Outlier clip and finer long periods (P161, P157): off by default with unchanged results, and doing what they say when switched on. No drive."""
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("butterpy")
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "tools" / "roman_ranker"), str(ROOT / "tools"), str(ROOT / "benchmarks"), str(ROOT / "claude_files")]
import build as bd  # noqa: E402
import fixes as fx  # noqa: E402
import noise as nz  # noqa: E402
import shapes as sh  # noqa: E402
from guesses import guess_lombscargle  # noqa: E402
from preprocessing import clip_outliers  # noqa: E402

T = np.arange(0, 71, 12.1 / 1440)


def wave(P, amp=30.0, seed=0):
    return amp * np.cos(2 * np.pi * T / P) + np.random.default_rng(seed).normal(size=T.size)


# --- defaults are unchanged ---
# guess_lombscargle(T, wave(27) + 0.3 wave(1.3)) at commit 4e83856, before the options existed
BEFORE = [(23.665023148148155, 0.6077853054059005),
          (1.2908194444444445, 0.05178363357231692),
          (2.8398027777777783, 0.0004092548189000712),
          (1.0756828703703705, 0.0002587447131149373),
          (2.448105842911878, 0.00025689180268741505),
          (1.014215277777778, 0.00018445499656012158),
          (0.9341456505847956, 0.00013575480700169545),
          (0.9593928303303305, 0.00013644174508635942),
          (0.8986717651195502, 0.0001158797343276999),
          (0.8553622824631862, 0.00010554093740123575)]


def test_default_lombscargle_is_unchanged():
    x = wave(27.0) + 0.3 * wave(1.3, seed=1)
    for kw in ({}, dict(long_mode=None)):
        g = guess_lombscargle(T, x, None, None, n_guesses=10, **kw)
        assert [(a.P0, a.strength) for a in g] == [pytest.approx(b, rel=1e-9, abs=0) for b in BEFORE]


def test_no_fixes_is_the_pipeline_as_it_was(tmp_path):
    row = nz.v2a.load().iloc[2500].to_dict()
    task = dict(kind="synthetic", lc=nz.light_curve(row, 19), star_id=str(row["star_id"]), context=dict(noise_tic=int(row["seed"]), label_source="romrot_ranker"))
    task["lc"].params["mission"] = bd.bft.sc.ROMAN.name
    out = []
    for name, run in (("a", lambda d: bd.one_star((row, 19), d, "white_v0", "none")),
                      ("b", lambda d: bd.bft.build_one_star(task, d, bd.bft.sc.DEFAULT_PIPELINE_METHODS, bd.bft.ev.REL_TOL))):
        (tmp_path / name).mkdir()
        assert run(str(tmp_path / name))["error"] is None
        out.append(pickle.loads(next((tmp_path / name).glob("*.pkl")).read_bytes()))
    pd.testing.assert_frame_equal(out[0]["candidates"], out[1]["candidates"])
    assert bd.parse_fixes("none") == (None, None) and "n_clipped" not in out[0]["star"]


def test_nothing_in_the_pipeline_switches_the_fixes_on():
    for f in [*(ROOT / "claude_files").glob("*.py"), *(ROOT / "benchmarks").glob("*.py")]:
        text = f.read_text()
        assert "clip_outliers(" not in text.replace("def clip_outliers(", ""), f
        assert "long_mode=" not in text, f


# --- the clip ---
@pytest.mark.parametrize("kw", [bd.CLIPS["near4"], bd.CLIPS["near5"]])
def test_neighbour_clip_finds_outliers_and_keeps_signals(kw):
    for P in (0.1, 0.2, 5.0):
        x = wave(P, amp=150)
        assert clip_outliers(x, **kw)[1].mean() < 1e-3
    x = wave(5.0)
    at = np.arange(100, T.size - 100, 97)
    y = x.copy()
    y[at] += np.where(np.arange(at.size) % 2, 15.0, -15.0)
    y[at[5] + 1] += 40.0     # an outlier next to another one: found on the second pass
    f, gone = clip_outliers(y, **kw)
    assert gone[at].mean() > 0.97 and gone[at[5] + 1] and np.isnan(f[gone]).all()
    keep = ~gone
    assert np.array_equal(f[keep], y[keep]) and y[at[0]] != x[at[0]]     # the input is not changed


def test_neighbour_clip_keeps_a_one_hour_eclipse_and_copes_with_gaps():
    x = np.random.default_rng(1).normal(size=T.size)
    x[1000:1005] -= 50
    x[2000:2500] = np.nan
    x[2600] = np.nan
    f, gone = clip_outliers(x, **bd.CLIPS["near5"])
    assert not gone[1000:1005].any() and not gone[2000:2500].any() and gone.sum() <= 1
    assert clip_outliers(np.full(50, np.nan), **bd.CLIPS["near5"])[1].sum() == 0 and clip_outliers(np.ones(50), **bd.CLIPS["near5"])[1].sum() == 0


def test_median_clip_and_its_known_harm():
    x = wave(5.0)
    x[500] += 20
    assert clip_outliers(x)[1][500]
    fast = 10 * sh.rotator((T / 0.2) % 1) + np.random.default_rng(0).normal(size=T.size)     # two spot groups, sharper than a sine
    assert clip_outliers(fast)[1].mean() > 0.03 and clip_outliers(fast, **bd.CLIPS["near4"])[1].mean() < 1e-3      # why it was rejected
    with pytest.raises(ValueError):
        clip_outliers(x, window=4)
    with pytest.raises(ValueError):
        clip_outliers(x, method="other")


# --- long periods ---
def longest_error(P, mode):
    g = guess_lombscargle(T, wave(P), None, None, n_guesses=10, long_mode=mode)
    return min(abs(a.P0 / P - 1) for a in g)


def test_long_periods_are_no_longer_on_the_coarse_grid():
    for P in (16.0, 21.0, 27.0):
        assert longest_error(P, None) > 0.05 and longest_error(P, "refine") < 0.04 and longest_error(P, "fine") < 0.04 and longest_error(P, "fine+refine") < 0.04


def test_refine_keeps_the_choice_of_peaks_the_short_periods_and_the_periodogram():
    x = wave(27.0) + 0.3 * wave(1.3, seed=1)
    a, b = (guess_lombscargle(T, x, None, None, n_guesses=10, long_mode=m) for m in (None, "refine"))
    assert len(a) == len(b) and all(np.array_equal(u, v) for u, v in zip(a[0].info["periodogram"], b[0].info["periodogram"]))
    for u, v in zip(a, b):
        if u.P0 > 7.1:
            assert v.strength >= u.strength and abs(1 / v.P0 - 1 / u.P0) <= 1.0001 / (T[-1] - T[0])
        else:
            assert (u.P0, u.strength) == (v.P0, v.strength)
    assert 27.0 * 0.9 < max(v.P0 for v in b) <= (T[-1] - T[0]) / 2


def test_fine_and_refine_together_leaves_the_grid():
    x = wave(27.0)
    fine, both = (max(g.P0 for g in guess_lombscargle(T, x, None, None, n_guesses=3, long_mode=m)) for m in ("fine", "fine+refine"))
    step = 1 / (T[-1] - T[0]) / 5
    assert abs((1 / fine - 1 / 35.5) / step - round((1 / fine - 1 / 35.5) / step)) < 0.05 and 0 < abs(1 / both - 1 / fine) <= step


def test_unknown_options_are_refused():
    with pytest.raises(ValueError):
        guess_lombscargle(T, wave(5.0), None, None, long_mode="finer")
    for name in ("near6", "near4+near5", "refine+fine"):
        with pytest.raises(ValueError):
            bd.parse_fixes(name)
    assert bd.parse_fixes("near4+refine") == (bd.CLIPS["near4"], dict(lombscargle=dict(long_mode="refine")))


# --- new test stars ---
@pytest.mark.skipif(not fx.TEST_STARS.exists(), reason="test stars not built yet")
def test_new_test_stars_overlap_nothing():
    s = fx.stars("ranker_test")
    o = fx.overlap()     # raises on any shared id, seed or drawn value
    assert len(s) == fx.N_TEST and s.star_id.is_unique and o["new stars"]["seeds"] == [26_000_000, 26_000_000 + fx.N_TEST - 1]


def test_new_roman_light_curves_are_cleaned_by_default(tmp_path):
    """Rae, 2026-12-22: outlier removal is on in the Roman scripts; to be re-evaluated on real Roman data."""
    row = nz.v2a.load().iloc[2500].to_dict()
    assert bd.WORKING_FIXES == "near5" and bd.one_star((row, 19), str(tmp_path), "outliers_mid")["error"] is None
    assert pickle.loads(next(tmp_path.glob("*.pkl")).read_bytes())["star"]["n_clipped"] > 0
