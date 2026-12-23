"""Roman ranker (P145/P156): replaceable noise reproduces romrot_v2a, training stars never overlap it, label rules, decline limit. No drive."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("butterpy")
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "tools" / "roman_ranker"), str(ROOT / "tools"), str(ROOT / "benchmarks"), str(ROOT / "claude_files")]
import build as bd  # noqa: E402
import noise as nz  # noqa: E402
import make_romrot_v2a as v2a  # noqa: E402

needs_stars = pytest.mark.skipif(not bd.MANIFEST.exists(), reason="training stars not built yet")


@pytest.mark.parametrize("j,m", [(150, 17), (1500, 21), (2500, 19)])
def test_white_noise_source_reproduces_romrot_v2a(j, m):
    row = v2a.load().set_index("star_id", drop=False).loc[f"romrot2-{v2a.SEED['dev'] + j}"].to_dict()
    a, b = nz.light_curve(row, m), v2a.make_romrot(row, m)
    assert np.array_equal(a.flux, b.flux) and np.array_equal(a.time, b.time) and a.params["period_range"] == b.params["period_range"]


def test_training_path_gives_the_scorecard_candidates(tmp_path):
    import pickle
    task = bd.bft.sc.build_romrot_tasks("romrot_v2a_m19")[900]
    for d, fn, job in (("a", lambda j, o: bd.one_star(j, o, "white_v0", "none"), (task["row"], 19)), ("b", bd.dev_star, task)):
        (tmp_path / d).mkdir()
        assert fn(job, str(tmp_path / d))["error"] is None
    x, y = (pickle.loads(next((tmp_path / d).glob("*.pkl")).read_bytes()) for d in "ab")
    pd.testing.assert_frame_equal(x["candidates"].drop(columns="label_source"), y["candidates"].drop(columns="label_source"))
    assert x["star"]["final_outcome"] == y["star"]["final_outcome"] and len(x["candidates"]) > 3


def test_another_noise_source_plugs_in(monkeypatch):
    row = v2a.load().iloc[1500].to_dict()
    t = np.arange(0, 60, 0.02)
    monkeypatch.setitem(nz.SOURCES, "none", (lambda r, m: (t, np.zeros(t.size)), lambda r, m: 1.0))
    lc = nz.light_curve(row, 19, "none")
    assert np.array_equal(lc.time, t) and np.ptp(lc.flux) > 0


def test_overlap_check_sees_a_shared_star():
    old = v2a.load().head(20)
    new = pd.DataFrame([v2a.draw_row(s, j, 50) for s in ("train", "validation") for j in range(3)])
    assert not any(v for d in bd.overlap(new, old).values() for v in d.values())
    new.loc[0, bd.DRAWN[0]] = old[bd.DRAWN[0]].iloc[4]
    assert bd.overlap(new, old)["new vs romrot_v2a"][bd.DRAWN[0]] == 1


@needs_stars
def test_committed_training_stars():
    s = bd.load_stars()
    assert s.eval_set.value_counts().to_dict() == bd.N_STARS and s.star_id.is_unique
    assert not any(v for d in bd.overlap(s, v2a.load()).values() for v in d.values())
    r = v2a.full_row(("train", 700, bd.N_STARS["train"]))
    old = s.set_index("star_id").loc[r["star_id"]]
    for k in ("P_eq", "area_scale", "rvar_season_mmag"):
        assert float(old[k]) == pytest.approx(float(r[k]), rel=1e-12, abs=0), k


# --- label rules and limits ---
import train as tr  # noqa: E402


def _toy():
    s = pd.DataFrame(dict(star_id=["a", "b", "c"], snr=[0.05, 0.15, 2.0]))
    c = pd.DataFrame(dict(star_id=list("aabbcc"), relevance=[2, 0, 1, 0, 2, 0]))
    return c, s


@pytest.mark.parametrize("rule,rel,stars", [("as_now", [2, 0, 1, 0, 2, 0], "abc"), ("none_right_0.1", [0, 0, 1, 0, 2, 0], "abc"),
                                            ("none_right_0.2", [0, 0, 0, 0, 2, 0], "abc"), ("left_out_0.1", [1, 0, 2, 0], "bc"),
                                            ("left_out_0.2", [2, 0], "c")])
def test_label_rules(rule, rel, stars):
    c, s = tr.apply_rule(*_toy(), rule)
    assert c.relevance.tolist() == rel and s.star_id.tolist() == list(stars)
    assert s.no_right.tolist() == [rule.startswith("none") and x < tr.RULES[rule][1] for x in s.snr]


def test_bad_answers_include_any_period_without_a_visible_signal():
    assert tr.bad(["correct", "correct", "half", "wrong", "none", "diffrot"], [1, 0.05, 1, 1, 0.05, 1]).tolist() == [False, True, True, True, False, False]


def test_limits():
    conf, b = np.array([0.9, 0.8, 0.7, 0.6, 0.5, np.nan]), np.array([0, 1, 0, 1, 0, 1], bool)
    for n, told in ((0, 1), (1, 3), (2, 5), (9, 5)):
        assert (conf > tr.limit_for_bad(conf, b, n)).sum() == told
    assert (conf > tr.limit_for_purity(conf, b, 0.6)).sum() == 5 and (conf > tr.limit_for_purity(conf, b, 0.65)).sum() == 3
    assert (conf > tr.limit_for_purity(conf, b, 1.0)).sum() == 1


# --- judging ---
import judge as jd  # noqa: E402


def test_false_short_periods():
    got = jd.false_short([0.1, 0.1, 0.1, 0.5, 0.1], ["wrong", "wrong", "correct", "wrong", "none"], [5, 0.9, 5, 5, 5])
    assert got.tolist() == [True, False, False, False, False]


def test_summary_and_verdict():
    t = pd.DataFrame(dict(mag=[17] * 5, true_period=[0.5, 5.0, 5.0, 30.0, 100.0], snr=[1, 1, 0.05, 1, 1]))
    h = jd.summary(t, ["none", "correct", "none", "none", "none"], [np.nan, 5, np.nan, np.nan, np.nan])
    r = jd.summary(t, ["correct", "correct", "correct", "wrong", "none"], [0.5, 5, 5, 0.2, np.nan])
    assert (r["right"], r["bad_all"], r["wrong_all"], r["beyond_wrong"], r["short"], r["n_slow"]) == ({17: 3}, 2, 1, 1, 1, 4)
    v = jd.verdict(r, h)
    assert v["mean_gain"] == pytest.approx(200 / 3) and v["useful_right"] and v["short_exceeded"] and not v["useful"]
