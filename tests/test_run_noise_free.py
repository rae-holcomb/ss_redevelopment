"""tools/run_noise_free.py: the design is what the plan says, scoring matches the scorecard, and runs resume."""
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("butterpy")
sys.path[:0] = [str(Path(__file__).resolve().parents[1] / d) for d in ("tools", "benchmarks")]
import run_noise_free as rnf  # noqa: E402
import scorecard as sc  # noqa: E402
from synthetic import SyntheticLightCurve  # noqa: E402


def test_design_matches_the_plan():
    design = rnf.build_design()
    runs = [r for s in design for r in s["runs"]]
    assert len(design) == 3150
    assert Counter(r["stage"] for r in runs) == {"0": 20, "A": 1900, "B": 250, "C": 2800, "D": 1000, "E": 675, "F": 760}
    assert len({r["run_id"] for r in runs}) == len(runs)
    assert all(len(rnf.knob_settings(P)) == 19 for P in rnf.PERIODS)
    json.dumps(design)  # everything survives the results file


def test_seeds_are_paired_across_settings_but_not_across_periods():
    seeds = {}
    for s in rnf.build_design():
        if s["sim_id"].startswith("A_"):
            seeds.setdefault(s["period"], {}).setdefault(s["setting"], []).append(s["seed"])
    per_period = [set(map(tuple, v.values())) for v in seeds.values()]
    assert all(len(x) == 1 for x in per_period)
    flat = [seed for x in per_period for tup in x for seed in tup]
    assert len(flat) == len(set(flat))


def test_rehearsal_touches_every_stage_setting_and_pattern():
    stars = rnf.rehearsal(rnf.build_design())
    assert 25 <= len(stars) <= 35
    assert {r["stage"] for s in stars for r in s["runs"]} == set("0ABCDEF")
    knobs = [s["setting"] for s in stars if s["sim_id"].startswith("A_")]
    assert len(set(knobs)) == 19 and any(k.startswith("decay_days") for k in knobs)
    assert set(rnf.PATTERNS) <= {s["setting"] for s in stars}


@pytest.mark.parametrize("pattern", rnf.PATTERNS)
def test_every_hand_placed_pattern_gives_a_finite_signal(pattern):
    spots, incl = rnf.hand_placed(pattern, 5.0, 356.0, np.random.default_rng(3))
    t = np.arange(0, 356, 0.05)
    f = rnf.ss.spot_flux(spots, t, 5.0, 0.0, incl)
    assert np.isfinite(f).all() and np.ptp(f) > 0 and 40 <= incl <= 90


def _small_star():
    star = next(s for s in rnf.build_design() if s["sim_id"] == "B_P5_one_spot_r0")
    return {**star, "runs": [r for r in star["runs"]]}


@pytest.mark.slow
def test_final_answer_equals_the_scorecards():
    star = _small_star()
    time, valid, orbits, spots, incl = rnf.simulate(star)
    t, f = rnf.observe(star, star["runs"][0], time, valid, orbits, spots, incl)
    row = rnf.run_star(star)[0]
    ref = sc.score_one_star(dict(kind="synthetic", lc=SyntheticLightCurve(time=t, flux=f, true_period=5.0, star_id="x")),
                            sc.DEFAULT_PIPELINE_METHODS, 0.1)
    assert row["error"] is None and ref["error"] is None
    assert row["final_period"] == ref["final_period"] and row["outcome_eq"] == ref["final_outcome"]
    assert row["outcome_visible"] == "correct"


def test_sector_view_keeps_only_those_sectors():
    star = _small_star()
    time, valid, orbits, spots, incl = rnf.simulate(star)
    run = dict(stage="C", view="sectors:1-13", noise=0.0, limb_darkening=False)
    t, f = rnf.observe(star, run, time, valid, orbits, spots, incl)
    seen = t[np.isfinite(f)]
    assert seen.min() < 27.4 and seen.max() > 12 * 27.4 and not np.any((seen > 27.4) & (seen < 12 * 27.4))


def test_noise_level_is_relative_to_the_signal():
    star = _small_star()
    sim = rnf.simulate(star)
    clean = rnf.observe(star, dict(view="full", noise=0.0, limb_darkening=False), *sim)[1]
    noisy = rnf.observe(star, dict(view="full", noise=0.1, limb_darkening=False), *sim)[1]
    assert np.nanstd(noisy - clean) == pytest.approx(0.1 * np.ptp(clean[np.isfinite(clean)]), rel=0.05)


def test_acf_drift_is_zero_for_an_exact_comb_and_none_out_of_range():
    lags = np.arange(0, 50, 0.1)
    out = rnf.acf_drift(lags, np.cos(2 * np.pi * lags / 10), 10.0)
    assert all(abs(d) < 0.1 for d, _ in out[:4]) and out[5] == (None, None)


def test_interrupted_results_file_is_readable(tmp_path):
    p = tmp_path / "rows.jsonl"
    p.write_text('{"run_id": "a"}\n{"run_id": "b"}\n{"run_id": "c", "x')
    assert [r["run_id"] for r in rnf.read_rows(p)] == ["a", "b"]


def test_harmonic_number():
    assert rnf.harmonic_number(5.0, 15.0) == 3 and rnf.harmonic_number(6.67, 40.0) == 6
    assert rnf.harmonic_number(15.2, 15.0) is None and rnf.harmonic_number(None, 15.0) is None
    assert rnf.harmonic_number(6.2, 15.0) is None


def test_detrended_run_removes_a_cubic_and_nothing_else():
    t = np.linspace(0, 360, 5000)
    x, wave = t / 360, np.sin(2 * np.pi * t / 5)
    f = wave + 4 * x ** 3 - 3 * x
    f[1000:1500] = np.nan
    out = rnf.remove_trend(t, f, 3)
    ok = np.isfinite(f)
    assert np.array_equal(np.isfinite(out), ok) and np.std((out - wave)[ok]) < 0.02


def test_every_star_has_a_spot_count_that_ignores_its_period():
    standard = [s for s in rnf.build_design() if s["sim_id"].startswith("A_") and s["setting"] == "standard"]
    assert {s["spots_at_once"] for s in standard} == {20.0} and len({s["period"] for s in standard}) == 5


def test_spots_never_decay_faster_than_they_can_grow():
    """Growth takes at least 2 d, so every butterpy or synthetic star decays over at least 2 d (Rae, 2026-12-14)."""
    stars = [s for s in rnf.build_design() if s["model"] != "hand"]
    assert min(s["period"] * s["decay_rot"] for s in stars) >= 2.0 - 1e-9
    short = {s["setting"]: s["period"] * s["decay_rot"] for s in stars if s["sim_id"].startswith("A_P0.3_")}
    assert short["standard"] == pytest.approx(5.0) and short["decay_days=50"] == pytest.approx(50.0)
