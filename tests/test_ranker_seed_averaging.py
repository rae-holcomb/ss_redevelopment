"""P94: seed averaging and the two-set rule on the mean (tools/compare_ranker_variants.py). Synthetic, no data."""
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "tools"))
import compare_ranker_variants as cv  # noqa: E402


def summ(success=0.30, wrong=0.02, at=None):
    """Synthetic summary.csv: the same outcome at every target / set / mode, with `at` = {(target, set, mode): {...}}."""
    rows = []
    for p in cv.GRID:
        for s, m in cv.SETS:
            v = {"success": success, "wrong": wrong, **(at or {}).get((p, s, m), {})}
            v["declined"] = 1 - v["success"] - v["wrong"]
            rows.append(dict(rule=cv.rule(p), set=s, mode=m, bin="all", **v))
    return pd.DataFrame(rows)


def test_seed_stats():
    st = cv.seed_stats([summ(0.30), summ(0.32), summ(0.37)], cv.rule(0.85), "dev_medium", "fullyear")
    assert st["success"] == pytest.approx(0.33)
    assert (st["success_min"], st["success_max"]) == (0.30, 0.37)
    assert st["success_std"] == pytest.approx(np.std([0.30, 0.32, 0.37], ddof=1))
    assert np.isnan(cv.seed_stats([summ()], cv.rule(0.85), "dev_medium", "fullyear")["success_std"])


@pytest.mark.parametrize("diff,spreads,expected", [
    (0.02, (0.01, 0.015), True), (-0.02, (0.01, 0.015), True), (0.012, (0.01, 0.015), False),
    (0.015, (0.015, 0.0), False), (np.nan, (0.01, 0.01), False), (0.02, (np.nan, 0.01), False)])
def test_resolved(diff, spreads, expected):
    assert cv.resolved(diff, *spreads) is expected


def test_rule_uses_the_mean_not_a_seed():
    ref = [summ(0.30, 0.020)] * 3
    # seed 0 alone regresses and seed 2 alone exceeds the wrong cap; their mean does neither
    var = [summ(0.28, 0.010), summ(0.32, 0.018), summ(0.36, 0.026)]
    t = cv.two_set_seeds(var, ref)
    assert t.passes_wrong.all() and t.no_regression.all()
    assert t.success.to_numpy() == pytest.approx(0.32) and t.wrong.to_numpy() == pytest.approx(0.018)
    assert not cv.two_set_seeds(var[:1], ref).no_regression.any()
    assert np.isnan(cv.two_set_seeds(var[2:], ref).pick).all()


def test_difference_below_spread_is_not_resolved():
    ref = [summ(0.29), summ(0.30), summ(0.31)]
    small = cv.two_set_seeds([summ(0.30), summ(0.31), summ(0.32)], ref)
    big = cv.two_set_seeds([summ(0.36), summ(0.37), summ(0.38)], ref)
    assert not small.success_resolved.any() and big.success_resolved.all()
    assert small.d_success.to_numpy() == pytest.approx(0.01)


def test_one_seed_is_never_resolved():
    t = cv.two_set_seeds([summ(0.60)], [summ(0.30)])
    assert not t.success_resolved.any()


def test_pick_is_shared_and_judged_on_the_other_set():
    # target 0.80 gains on dev_medium within the cap, and costs success on dev_medium_b
    at = {(0.80, "dev_medium", m): dict(success=0.40) for m in cv.MODES}
    at.update({(0.80, "dev_medium_b", m): dict(success=0.20) for m in cv.MODES})
    t = cv.two_set_seeds([summ(at=at)] * 2, [summ()] * 2).set_index(["tuned_on", "mode"])
    row = t.loc[("dev_medium", "fullyear")]
    assert row.pick == 0.80 and row.success == pytest.approx(0.20) and not row.no_regression


def test_judged_wrong_above_reference_fails():
    at = {(p, "dev_medium_b", "assigned"): dict(wrong=0.03) for p in cv.GRID}
    t = cv.two_set_seeds([summ(at=at)] * 3, [summ()] * 3)
    fwd = t[t.judged_on == "dev_medium_b"]
    assert not fwd.passes_wrong.any() and not fwd.no_regression.any()


@pytest.mark.parametrize("seed", range(20))
def test_one_seed_matches_single_seed_rule(seed):
    rng = np.random.default_rng(seed)
    a, b = summ(), summ()
    for df in (a, b):
        df["success"] = rng.integers(20, 40, len(df)) / 100
        df["wrong"] = rng.integers(0, 4, len(df)) / 100
    old, new = cv.two_set(a, b), cv.two_set_seeds([a], [b])
    cols = ["tuned_on", "judged_on", "mode", "pick", "success", "wrong", "passes_wrong", "no_regression"]
    pd.testing.assert_frame_equal(old[cols], new[cols], check_dtype=False)


def test_train_seeds_reuses_finished_runs(tmp_path, monkeypatch):
    calls = []

    def fake_run(cmd, **kw):
        calls.append(cmd)
        open(os.path.join(cmd[cmd.index("--outdir") + 1], "config.json"), "w").write("{}")

    monkeypatch.setattr(cv.subprocess, "run", fake_run)
    dirs = cv.train_seeds("B", "--query-weights logflat", str(tmp_path), 3)
    assert [os.path.basename(d) for d in dirs] == ["B_s0", "B_s1", "B_s2"]
    assert [c[c.index("--seed") + 1] for c in calls] == ["0", "1", "2"]
    cv.train_seeds("B", "--query-weights logflat", str(tmp_path), 3)
    assert len(calls) == 3
    with pytest.raises(SystemExit):
        cv.train_seeds("B", "--query-weights none", str(tmp_path), 3)


# ---- null table and tolerance (Rae, 2026-12-16)

def null_table(success=0.02, wrong=0.005, declined=0.02, cap=0.02):
    return pd.DataFrame([dict(n_var=a, n_ref=b, judged_on=s, mode=m, ref_target=0.85, cap_wrong=cap, success_p95=success,
                              wrong_p95=wrong, declined_p95=declined)
                         for a in (1, 2, 3) for b in (1, 2, 3) for s, m in cv.SETS])


def test_pick_target_respects_cap_in_both_modes():
    at = {(p, "dev_medium", "fullyear"): dict(success=0.50 - (p - 0.80), wrong=0.02 + 0.5 * (0.90 - p)) for p in cv.GRID}
    assert cv.pick_target([summ(at=at)], "dev_medium", {"fullyear": 0.0201, "assigned": 0.02}) == 0.90
    assert np.isnan(cv.pick_target([summ(at=at)], "dev_medium", {"fullyear": 0.5, "assigned": 0.001}))


@pytest.mark.parametrize("success,expected", [(0.29, True), (0.281, True), (0.27, False), (0.40, True)])
def test_success_drop_fails_only_beyond_null_range(success, expected):
    t = cv.two_set_null([summ(success)] * 3, [summ(0.30)] * 3, null_table(success=0.02))
    assert t.passes_wrong.all() and (t.no_regression == expected).all()


@pytest.mark.parametrize("wrong,expected", [(0.012, True), (0.0149, True), (0.017, False), (0.001, True)])
def test_wrong_rise_fails_only_beyond_null_range(wrong, expected):
    t = cv.two_set_null([summ(wrong=wrong)] * 3, [summ(wrong=0.010)] * 3, null_table(wrong=0.005))
    assert (t.passes_wrong == expected).all() and (t.no_regression == expected).all()


def test_one_bad_mode_fails_the_direction_only():
    at = {(p, "dev_medium_b", "assigned"): dict(success=0.20) for p in cv.GRID}
    t = cv.two_set_null([summ(at=at)] * 3, [summ()] * 3, null_table())
    assert not t[t.judged_on == "dev_medium_b"].no_regression.any()
    assert t[t.judged_on == "dev_medium"].no_regression.all()


def test_resolved_comes_from_null_range_not_seed_spread():
    tight = cv.two_set_null([summ(0.315)] * 3, [summ(0.30)] * 3, null_table(success=0.02))
    wide = cv.two_set_null([summ(x) for x in (0.30, 0.33, 0.36)], [summ(0.30)] * 3, null_table(success=0.02))
    assert not tight.success_resolved.any()  # zero seed spread, but inside the null range
    assert wide.success_resolved.all()       # seed spread 0.06, but the mean is outside it


def test_reference_goes_through_the_same_pick():
    at = {(0.80, s, m): dict(success=0.35) for s, m in cv.SETS}
    t = cv.two_set_null([summ(at=at)] * 3, [summ(at=at)] * 3, null_table())
    assert (t.pick == 0.80).all() and (t.ref_pick == 0.80).all() and (t.d_success == 0).all()


def test_no_feasible_pick_fails():
    t = cv.two_set_null([summ(wrong=0.10)] * 3, [summ()] * 3, null_table(cap=0.02))
    assert np.isnan(t.pick).all() and not t.passes_wrong.any() and not t.no_regression.any()


def test_seed_counts_above_the_table_use_the_largest_row():
    nt = null_table()
    nt.loc[(nt.n_var == 3) & (nt.n_ref == 3), "success_p95"] = 0.011
    t = cv.two_set_null([summ()] * 6, [summ()] * 5, nt)
    assert (t.null95_success == 0.011).all()


def test_build_null_table_identical_seeds_has_zero_range():
    tab = cv.build_null_table([summ()] * 4, max_seeds=2)
    assert set(zip(tab.n_var, tab.n_ref)) == {(1, 1), (1, 2), (2, 1), (2, 2)}
    assert (tab[["success_p95", "wrong_p95", "declined_p95"]].to_numpy() == 0).all()
    assert tab.cap_wrong.to_numpy() == pytest.approx(0.02)


def test_build_null_table_is_symmetric_in_the_two_sides():
    rng = np.random.default_rng(0)
    seeds = []
    for _ in range(5):
        df = summ()
        df["success"], df["wrong"] = rng.uniform(0.2, 0.4, len(df)), rng.uniform(0, 0.04, len(df))
        seeds.append(df)
    tab = cv.build_null_table(seeds, max_seeds=2).set_index(["n_var", "n_ref", "judged_on", "mode"])
    cols = ["success_p95", "wrong_p95", "declined_p95"]
    for s, m in cv.SETS:
        assert tab.loc[(1, 2, s, m), cols].to_numpy(float) == pytest.approx(tab.loc[(2, 1, s, m), cols].to_numpy(float),
                                                                           nan_ok=True)
