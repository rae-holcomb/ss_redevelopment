"""tools/own_ranker/two_flux*.py: quiet ranks, limits of the simple rules, pooling and flags. No data needed."""
import importlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
SHARED = ("pilot", "train", "judge")


@pytest.fixture(scope="module")
def tc():
    if not Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs/ranker_p62/base/config.json").exists():
        pytest.skip("judge.py reads the SMARTS-trained ranker's column list from runs/")
    path, before = list(sys.path), {m: sys.modules.pop(m) for m in SHARED if m in sys.modules}
    sys.path[:0] = [str(ROOT / "tools" / "own_ranker"), str(ROOT / "tools" / "spoc_training"), str(ROOT / "claude_files")]
    try:
        yield importlib.import_module("two_flux_compare")
    finally:
        sys.path[:] = path
        for m in SHARED:
            sys.modules.pop(m, None)
        sys.modules.update(before)


def wide(tf, conf_s, conf_p, P_s, P_p, out_s="wrong", out_p="wrong", ref=None):
    n = len(conf_s)
    one = {fl: pd.DataFrame(dict(first_period=P, first=o, conf=c), index=range(n)) for fl, P, o, c in (("sap", P_s, out_s, conf_s), ("pdcsap", P_p, out_p, conf_p))}
    return tf.wide(range(n), one, ref or dict(sap=conf_s, pdcsap=conf_p), dict(sap=0.5, pdcsap=0.5))


def test_every_rule_lets_through_at_most_n_quiet_stars(tc):
    tf, rng = tc.tf, np.random.default_rng(0)
    cs, cp, P = rng.uniform(size=1000), rng.uniform(size=1000), rng.uniform(1, 20, 1000)
    w = wide(tf, cs, cp, P, np.where(rng.uniform(size=1000) < 0.4, P * 1.02, P * 2))
    for n in (0, 1, 14, 21, 59):
        got = {k: int(a.period.notna().sum()) for k, a in tf.rule_answers(w, tf.rule_limits(w, n)).items()}
        assert all(v <= n for v in got.values()), got
        assert got["SAP"] == got["PDCSAP"] == n
        # quiet ranks are whole numbers, so the lower or higher of two can tie once per flux: at most one pair is left out at the limit
        assert got["either one"] >= n - 1 and got["both agree"] >= n - 1 and got["agree or strong"] >= n - 2


def test_quiet_rank(tc):
    q = tc.tf.quiet_rank([0.95, 0.5, 0.0, np.nan], [0.1, 0.5, 0.9, np.nan])
    assert q.tolist() == [0, 2, 3, np.inf]


def test_agreement_and_lower_quiet_rank_decide_the_answer(tc):
    tf = tc.tf
    ref = dict(sap=np.linspace(0, 0.99, 100), pdcsap=np.linspace(0, 0.99, 100))
    w = wide(tf, [.95, .95, .2, .9], [.9, .9, .97, np.nan], [5, 5, 5, 5], [5.2, 10, 10, np.nan], ["correct"] * 4, ["correct", "double", "double", "none"], ref)
    a = tf.rule_answers(w, {"SAP": 20, "PDCSAP": 20, "both agree": 20, "either one": 20, "agree or strong": (20, 4)})
    assert a["both agree"].period.notna().tolist() == [True, False, False, False]
    assert a["either one"].period.tolist() == [5, 5, 10, 5] and a["either one"].outcome.tolist() == ["correct", "correct", "double", "correct"]
    assert a["agree or strong"].period.notna().tolist() == [True, False, True, False]
    assert tf.group(w).tolist() == ["both agree", "disagree", "PDCSAP only", "SAP only"]
    assert tf.group_of([5.1, 10, 3, np.nan], w).tolist() == ["both agree", "PDCSAP only", "new", "none"]


def test_wrong_in_both_needs_both_first_choices(tc):
    tf = tc.tf
    w = wide(tf, [.9, .9], [.1, .1], [5, 5], [5.1, 9])
    f = tc.facts(pd.DataFrame(dict(period=[5.0, 5.0], outcome=["wrong", "wrong"])), w)
    assert f.wrong_both.tolist() == [True, False] and tc.count(f)["wrong_not_both"] == 1


def test_pool_measures_each_period_in_both_fluxes(tc):
    tf = tc.tf
    def table(P):
        return pd.DataFrame({**{c: 1.0 for c in tf.j.COLS if not c.startswith("method_is")}, "method": "acf_fft", "star_id": "a", "cand_index": range(len(P)), "P_eval": P, "outcome": "wrong", "relevance": 0, "is_rotator": True})
    t = dict(sap=(table([4.0, 8.0]), None), pdcsap=(table([4.1, 2.0]), None))
    per = np.array([2.0, 4.0, 4.1, 8.0])
    val = {fl: np.arange(4)[:, None] * 10.0 + k + np.arange(len(tf.tm.NAMES)) / 100 + 1 for k, fl in enumerate(tf.FL)}
    d, A, B = tf.pool(t, {"a": (per, val)}, dict(sap=np.array([1.0, 3.0]), pdcsap=np.array([2.0, 5.0])))
    assert d.P_eval.tolist() == [4.0, 8.0, 4.1, 2.0] and B.both_propose.tolist() == [1, 0, 1, 0] and B.from_sap.tolist() == [1, 1, 0, 0]
    assert np.allclose(B.sap_acf, [11, 31, 21, 1]) and np.allclose(B.pdcsap_acf, [12, 32, 22, 2])
    assert np.allclose(B.sap_score, [1, 3, 1, np.nan], equal_nan=True) and np.allclose(B.pdcsap_score_gap, [-3, np.nan, -3, 0], equal_nan=True)
    top, H = tf.first_choice(d, B, np.array([9.0, 5.0, 8.0, 1.0]))
    assert top.P_eval.a == 4.0 and H.h_margin[0] == 4.0  # 4.1 d is the same period, so the runner-up is 8 d


def test_judging_stars_need_a_committed_freeze(tc, monkeypatch, tmp_path):
    monkeypatch.setattr(tc.tf.tm, "FROZEN", tmp_path / "none.json")
    with pytest.raises(SystemExit):
        tc.tf.tm.fresh("judge")


def test_half_start_prefers_the_start_that_separates(tc):
    t = tc.half_starts([3, 4, 6, 7, 9, 9.5, 11, 12.5], ["correct"] * 4 + ["half"] * 4)
    assert t.start[t["diff"].idxmax()] == 7.5 and t["diff"].max() == 1
    assert tc.half_starts([3, 9, np.nan], ["correct", "half", "half"]).n_half.tolist()[0] == 1  # declined stars don't count


def test_rank_limit_equals_confidence_limit(tc):
    """A star between the last allowed quiet star and the next one is reported, as with the saved limits."""
    tf, qc = tc.tf, np.array([0.9, 0.8, 0.7, 0.6])
    quiet, real = wide(tf, qc, qc, [1] * 4, [3] * 4), wide(tf, [0.75, 0.7, 0.65], [0.75, 0.7, 0.65], [1] * 3, [3] * 3, ref=dict(sap=qc, pdcsap=qc))
    got = tf.rule_answers(real, tf.rule_limits(quiet, 2))
    assert got["SAP"].period.notna().tolist() == (real.sap_conf > tf.j2.limit(qc, 2)).tolist() == [True, False, False]


def test_report_flags(tc):
    tf = tc.tf
    #            both agree, SAP only, PDCSAP long, short, nothing
    w = wide(tf, [.9, .9, .1, .9, .1], [.9, .1, .9, .9, .1], [5, 9, 3, .5, 4], [5.1, 3, 9, .5, 8])
    w["sap_q"], w["pdcsap_q"] = [2, 1, 900, 2, 900], [1, 900, 1, 1, 900]
    r = tf.report(w, {k: (275, 7) if k == "agree or strong" else 0 for k in tf.RULES})
    assert list(r.agreement) == ["both agree", "SAP only", "PDCSAP only", "both agree", ""] and list(r.flux) == ["PDCSAP", "SAP", "PDCSAP", "PDCSAP", ""]
    assert list(r.maybe_factor_2) == [False, False, True, False, False] and list(r.below_1d) == [False, False, False, True, False]
