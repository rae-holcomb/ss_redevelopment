"""Wrong answers split by cause (P98): the two kinds always add up to `wrong`, which keeps its definition."""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import evaluation as ev
from mission import TESS

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks"))
import check_goals  # noqa: E402
import scorecard  # noqa: E402

BASE = ROOT / "benchmarks" / "baselines"


def _table(rows):
    """per_star columns the split and compute_metrics need, from (true, final, noise period, mission) rows."""
    df = pd.DataFrame(rows, columns=["true_period", "final_period", "noise_P_ref", "meta_mission"])
    df["star_id"] = [f"s{i}" for i in range(len(df))]
    df["final_outcome"] = [ev.classify_period(p, t) for t, p in zip(df.true_period, df.final_period)]
    df["period_bin"] = [ev.period_bin(t) for t in df.true_period]
    return df.assign(seconds=1.0, error=None)


def test_which_wrong_answers_are_systematic():
    """The noise source's period or the 13.7 d orbit, each within REL_TOL; fractions and multiples don't count."""
    kind = lambda P, **k: ev.split_wrong(ev.WRONG, P, **k)  # noqa: E731
    assert kind(5.4, noise_period=5.0) == ev.WRONG_SYSTEMATIC
    assert kind(5.6, noise_period=5.0) == ev.WRONG_OTHER
    assert kind(13.0, systematic_periods=TESS.systematic_periods) == ev.WRONG_SYSTEMATIC
    assert kind(13.0) == ev.WRONG_OTHER
    for P in (6.85, 27.4):
        assert kind(P, noise_period=float("nan"), systematic_periods=TESS.systematic_periods) == ev.WRONG_OTHER


@pytest.mark.parametrize("outcome", [ev.CORRECT, ev.DIFFROT, ev.HALF, ev.DOUBLE, ev.NONE])
def test_only_wrong_answers_are_split(outcome):
    """A correct answer exactly at a systematic period stays correct; aliases and declines keep their outcome too."""
    assert ev.split_wrong(outcome, 13.7, 13.7, TESS.systematic_periods) == outcome


def test_correct_answer_at_the_orbit_period_stays_correct_in_the_tables():
    t = scorecard.add_wrong_split(_table([(13.5, 13.7, 13.7, "TESS"), (2.0, 13.7, np.nan, "TESS"), (2.0, 13.7, np.nan, None)]))
    assert list(t.final_outcome) == [ev.CORRECT, ev.WRONG, ev.WRONG]
    assert list(t.final_outcome_split) == [ev.CORRECT, ev.WRONG_SYSTEMATIC, ev.WRONG_OTHER]


def test_kinds_add_up_in_every_block_and_leave_the_old_keys_alone():
    """Random answers: in every `final` block wrong = systematic + other, and every pre-v7 key is what it was."""
    rng = np.random.default_rng(0)
    n = 400
    df = _table(list(zip(np.exp(rng.uniform(-2, 4, n)), np.where(rng.random(n) < 0.3, np.nan, np.exp(rng.uniform(-2, 4, n))),
                         np.where(rng.random(n) < 0.3, np.nan, np.exp(rng.uniform(-2, 4, n))), rng.choice(["TESS", None], n))))
    df["coverage_class"] = rng.choice(["single", "full"], n)
    df["searchable"] = rng.random(n) < 0.5
    old = scorecard.compute_metrics(df, pd.DataFrame())
    new = scorecard.compute_metrics(scorecard.add_wrong_split(df), pd.DataFrame())
    seen = []

    def walk(a, b):
        for k, v in b.items():
            if isinstance(v, dict):
                walk(a[k], v)
            elif k in ev.WRONG_KINDS:
                assert k not in a
            else:
                assert a[k] == v or (v != v and a[k] != a[k])
        if ev.WRONG_SYSTEMATIC in b:
            seen.append(b["wrong_systematic"])
            assert b["wrong"] == pytest.approx(b["wrong_systematic"] + b["wrong_other"], abs=1e-12)

    walk(old["final"], new["final"])
    assert len(seen) > 10 and max(seen) > 0


def _run_goals(tmp_path, capsys, metrics, baseline=None):
    p = tmp_path / "m.json"
    p.write_text(json.dumps(metrics))
    code = check_goals.main([str(p)] + (["--baseline", str(baseline)] if baseline else []))
    return code, capsys.readouterr().out


def test_check_goals_reads_v9_and_prints_three_numbers(tmp_path, capsys):
    v9 = BASE / "dev_medium_clean_v2_fullyear_v9.json"
    m = json.loads(v9.read_text())
    code0, out0 = _run_goals(tmp_path, capsys, m, v9)
    assert "OVERALL: PASS" in out0 and code0 == 0  # a pre-v7 file still grades, with the parts shown as n/a
    for block in [m["final"]["overall"], *m["final"]["by_bin"].values()]:
        block["wrong_systematic"], block["wrong_other"] = 0.25 * block["wrong"], 0.75 * block["wrong"]
    code, out = _run_goals(tmp_path, capsys, m, v9)
    assert code == 0 and "judge on the total only" in out
    m["final"]["overall"]["wrong_other"] += 0.01
    code, out = _run_goals(tmp_path, capsys, m, v9)
    assert code == 1 and "DON'T ADD UP" in out


def test_no_goal_or_guard_reads_a_part_of_wrong():
    """Moving errors into the new category must not be able to pass a goal."""
    assert "wrong_systematic" not in (ROOT / "benchmarks" / "goals.json").read_text()
    assert "wrong_other" not in (ROOT / "benchmarks" / "goals.json").read_text()
