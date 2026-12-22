"""Tests for benchmarks/check_goals.py (goal grading and wildcard expansion)."""

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks"))

import check_goals  # noqa: E402

METRICS = {
    "config": {"dataset": "d", "git_commit": "x"},
    "final": {"by_bin": {"<1d": {"success": 0.7}, "1-3d": {"success": 0.9}}},
    "methods": {"a": {"overall": {"error_rate": 0.0}}, "b": {"overall": {"error_rate": 0.1}}},
}


def test_get_path_handles_dotted_bin_labels():
    """Greedy key matching resolves paths whose keys contain no dots, and misses return None."""
    assert check_goals.get_path(METRICS, "final.by_bin.<1d.success") == 0.7
    assert check_goals.get_path(METRICS, "final.by_bin.nope.success") is None


def test_expand_wildcard():
    """'*' expands to every numeric leaf at that level."""
    assert sorted(check_goals.expand(METRICS, "methods.*.overall.error_rate")) == [
        "methods.a.overall.error_rate", "methods.b.overall.error_rate"]


def _run(tmp_path, goals):
    """Write metrics/goals to tmp files and return check_goals' exit code."""
    (tmp_path / "m.json").write_text(json.dumps(METRICS))
    (tmp_path / "g.json").write_text(json.dumps({"goals": goals}))
    return check_goals.main([str(tmp_path / "m.json"), "--goals", str(tmp_path / "g.json")])


def test_wildcard_goal_fails_if_any_member_fails(tmp_path, capsys):
    """An active wildcard goal fails when one expanded metric misses, and names it."""
    goal = {"id": "G", "status": "active", "dataset": "d",
            "metric": "methods.*.overall.error_rate", "op": "<=", "target": 0.0}
    assert _run(tmp_path, [goal]) == 1
    assert "methods.b.overall.error_rate" in capsys.readouterr().out
    METRICS["methods"]["b"]["overall"]["error_rate"] = 0.0
    try:
        assert _run(tmp_path, [goal]) == 0
    finally:
        METRICS["methods"]["b"]["overall"]["error_rate"] = 0.1


def test_draft_goal_never_fails_run(tmp_path):
    """Draft goals are reported but don't set a failing exit code."""
    goal = {"id": "G", "status": "draft", "dataset": "d",
            "metric": "final.by_bin.<1d.success", "op": ">=", "target": 0.99}
    assert _run(tmp_path, [goal]) == 0


# ---- headline-card, relative and runtime goals (2026-11-13) ----
HEADLINE = {
    "meta": {"mode": "fullyear", "dataset": "headline:dev_medium:fullyear,population=dev_medium"},
    "cards": {
        "hand (T5)": {"kind": "hand", "values": {"R2_success_pop": 0.25, "R4_precision": {"0.1": 0.71}}},
        "ranker v0": {"kind": "ranker", "values": {"R2_success_pop": 0.27, "R4_precision": {"0.1": 0.53}}},
    },
}
HDS = HEADLINE["meta"]["dataset"]


def _run_files(tmp_path, run, goals, base=None, extra=()):
    """Write run/goals (and an optional baseline) to tmp files and return check_goals' exit code."""
    (tmp_path / "r.json").write_text(json.dumps(run))
    (tmp_path / "g.json").write_text(json.dumps({"goals": goals}))
    argv = [str(tmp_path / "r.json"), "--goals", str(tmp_path / "g.json"), *extra]
    if base is not None:
        (tmp_path / "b.json").write_text(json.dumps(base))
        argv += ["--baseline", str(tmp_path / "b.json")]
    return check_goals.main(argv)


def test_headline_goal_reads_the_named_systems_card(tmp_path):
    """A headline goal looks its metric up in the card its system names (kind or label)."""
    ok = {"id": "H", "status": "active", "dataset": HDS, "system": "ranker",
          "metric": "R2_success_pop", "op": ">=", "target": 0.26}
    assert _run_files(tmp_path, HEADLINE, [ok]) == 0
    assert _run_files(tmp_path, HEADLINE, [dict(ok, system="hand (T5)")]) == 1


def test_target_system_compares_two_cards(tmp_path, capsys):
    """target_system makes the target the same metric on another card (dotted prevalence key)."""
    g = {"id": "H3", "status": "active", "dataset": HDS, "system": "ranker", "target_system": "hand",
         "metric": "R4_precision.0.1", "op": ">="}
    assert _run_files(tmp_path, HEADLINE, [g]) == 1
    assert "0.710" in capsys.readouterr().out


def test_ambiguous_system_needs_override(tmp_path):
    """Two cards of one kind fail an active goal unless --system picks one."""
    run = json.loads(json.dumps(HEADLINE))
    run["cards"]["ranker v1"] = {"kind": "ranker", "values": {"R2_success_pop": 0.30}}
    g = {"id": "H", "status": "active", "dataset": HDS, "system": "ranker",
         "metric": "R2_success_pop", "op": ">=", "target": 0.28}
    assert _run_files(tmp_path, run, [g]) == 1
    assert _run_files(tmp_path, run, [g], extra=["--system", "ranker=ranker v1"]) == 0


def test_relative_goals_need_a_baseline_and_respect_direction(tmp_path):
    """max_drop (higher is better) and max_rise_frac (lower is better) compare with --baseline; no baseline = n/a."""
    drop = {"id": "H5", "status": "active", "dataset": HDS, "system": "ranker",
            "metric": "R2_success_pop", "relative": {"max_drop": 0.02}}
    assert _run_files(tmp_path, HEADLINE, [drop]) == 0                      # n/a never fails
    worse = json.loads(json.dumps(HEADLINE))
    worse["cards"]["ranker v0"]["values"]["R2_success_pop"] = 0.24
    assert _run_files(tmp_path, worse, [drop], base=HEADLINE) == 1
    assert _run_files(tmp_path, HEADLINE, [drop], base=worse) == 0

    prof = {"config": {"dataset": "profile:x:fullyear,features=1"}, "runtime": {"mean_total_s": 1.0}}
    slow = {"config": prof["config"], "runtime": {"mean_total_s": 1.2}}
    rise = {"id": "RT", "status": "active", "dataset": "profile:x:fullyear,features=1",
            "metric": "runtime.mean_total_s", "relative": {"max_rise_frac": 0.10}}
    assert _run_files(tmp_path, slow, [rise], base=prof) == 1
    assert _run_files(tmp_path, prof, [rise], base=slow) == 0


def test_headline_card_dataset_string():
    """headline_card tags its JSON with the dataset string the H goals match."""
    sys.path.insert(0, str(ROOT / "tools"))
    import headline_card
    assert headline_card.headline_dataset("datasets/dev_medium.csv", "fullyear", "dev_medium") == HDS


def test_profile_summary_is_check_goals_readable(tmp_path):
    """profile_pipeline.write_summary averages per-star medians and writes the runtime dataset string."""
    import types
    import pandas as pd
    import profile_pipeline
    df = pd.DataFrame({"star_id": ["a", "a", "b", "b"], "fit": [1.0, 3.0, 2.0, 2.0],
                       "total": [2.0, 4.0, 3.0, 3.0]})
    ids = ROOT / "benchmarks" / "profile_stars.txt"
    args = types.SimpleNamespace(star_ids_file=ids, synthetic=None, features=True, repeats=2,
                                 summary_json=tmp_path / "s.json")
    s = profile_pipeline.write_summary(df, ["fit", "total"], args, "fullyear")
    assert s["config"]["dataset"] == "profile:benchmarks/profile_stars.txt:fullyear,features=1"
    assert s["runtime"]["mean_total_s"] == 3.0 and s["runtime"]["mean_stage_s"]["fit"] == 2.0
    assert json.loads((tmp_path / "s.json").read_text()) == s


def _guard_run(tmp_path, base_bin, new_bin, max_drop=0.06):
    goals = {"goals": [], "regression_guard": {"max_drop": 0.02, "metrics": [
        {"pattern": "final.by_bin.*.success", "max_drop": max_drop}]}}
    for name, b in (("base", base_bin), ("new", new_bin)):
        (tmp_path / f"{name}.json").write_text(json.dumps({"final": {"by_bin": {">30d": b}}}))
    (tmp_path / "g.json").write_text(json.dumps(goals))
    return check_goals.main([str(tmp_path / "new.json"), "--baseline", str(tmp_path / "base.json"),
                             "--goals", str(tmp_path / "g.json")])


def test_guard_ignores_a_one_star_drop(tmp_path, capsys):
    """Rae, 2026-11-19: one star can't fail a whole bin (synth200 >30 d: n = 8, 1.000 -> 0.875)."""
    assert _guard_run(tmp_path, {"n": 8, "success": 1.0}, {"n": 8, "success": 0.875}) == 0
    assert "not a regression" in capsys.readouterr().out


def test_guard_trips_on_two_stars_or_without_n(tmp_path):
    assert _guard_run(tmp_path, {"n": 8, "success": 1.0}, {"n": 8, "success": 0.75}) == 1
    assert _guard_run(tmp_path, {"success": 1.0}, {"success": 0.875}) == 1  # no n: old rule


@pytest.mark.parametrize("base_wrong,new_wrong,code,word", [(0.020, 0.020, 0, None), (0.020, 0.019, 0, None), (0.020, 0.021, 0, "WARNING"),
                                                            (0.020, 0.023, 0, "WARNING"), (0.020, 0.024, 1, "REGRESSION")])
def test_guard_warns_then_trips_when_wrong_answers_rise(tmp_path, capsys, base_wrong, new_wrong, code, word):
    """Two levels (Rae, 2026-12-22): 1 to 3 more wrong stars warn, 4 fail; equal or fewer passes silently."""
    goals = {"goals": [], "regression_guard": {"metrics": [{"pattern": "final.overall.wrong", "max_rise_stars": 3}]}}
    (tmp_path / "g.json").write_text(json.dumps(goals))
    for name, w in (("b", base_wrong), ("n", new_wrong)):
        (tmp_path / f"{name}.json").write_text(json.dumps({"config": {}, "final": {"overall": {"n": 1000, "wrong": w, "success": 0.3}}}))
    got = check_goals.main([str(tmp_path / "n.json"), "--baseline", str(tmp_path / "b.json"), "--goals", str(tmp_path / "g.json")])
    out = capsys.readouterr().out
    assert got == code and all((w in out) == (w == word) for w in ("WARNING", "REGRESSION"))


def test_wrong_guard_without_star_counts_fails_on_any_rise(tmp_path):
    goals = {"goals": [], "regression_guard": {"metrics": [{"pattern": "final.overall.wrong", "max_rise_stars": 3}]}}
    (tmp_path / "g.json").write_text(json.dumps(goals))
    for name, w in (("b", 0.020), ("n", 0.021)):
        (tmp_path / f"{name}.json").write_text(json.dumps({"config": {}, "final": {"overall": {"wrong": w}}}))
    assert check_goals.main([str(tmp_path / "n.json"), "--baseline", str(tmp_path / "b.json"), "--goals", str(tmp_path / "g.json")]) == 1


def test_committed_guard_covers_total_wrong():
    """The committed limit is 3 stars, and its reference counts are the committed _v10 baselines."""
    folder = Path(check_goals.__file__).parent
    goals = json.loads((folder / "goals.json").read_text())
    g = [e for e in goals["regression_guard"]["metrics"] if isinstance(e, dict) and e["pattern"] == "final.overall.wrong"]
    assert len(g) == 1 and g[0]["max_rise_stars"] == 3
    seen = {}
    for f in ("dev_medium_clean_v3_fullyear", "dev_medium_clean_v3_assigned", "dev_medium_b_clean_v2_fullyear", "dev_medium_b_clean_v2_assigned"):
        b = json.loads((folder / "baselines" / f"{f}_v10.json").read_text())
        seen[b["config"]["dataset"]] = round(b["final"]["overall"]["wrong"] * b["final"]["overall"]["n"])
    assert g[0]["since"]["stars"] == seen
