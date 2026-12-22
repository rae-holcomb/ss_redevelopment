"""romrot_v1c (P96: v1b + coverage cap + two lifetime modes for slow rotators): table, pairing, cap, dataset strings. No drive."""
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("butterpy")
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "benchmarks")]
import make_romrot_v1b as v1b  # noqa: E402
import make_romrot_v1c as v1c  # noqa: E402
import scorecard as sc  # noqa: E402

MAN = v1c.load()
B = v1b.load().set_index("seed")
ROT = MAN[MAN.lifetime_mode == "rotations"]
DAYS = MAN[MAN.lifetime_mode == "days"]


def test_layout_and_pairing():
    """Every v1b star once in rotations mode; a days row on the same seed for exactly the stars with P > 10 d."""
    assert len(ROT) == len(B) == 3375 and MAN["star_id"].is_unique
    assert (ROT["seed"].to_numpy() == B.index.to_numpy()).all()
    assert set(DAYS["seed"]) == set(ROT.loc[ROT.P_eq > v1c.P_SLOW_DAYS, "seed"]) and len(DAYS) == (ROT.P_eq > 10).sum()
    assert (DAYS["star_id"] == "romrot1c-" + DAYS["seed"].astype(str) + "d").all()
    m = DAYS.merge(ROT, on="seed", suffixes=("_d", ""))
    for c in ("P_eq", "shear", "minlat", "maxlat", "incl_deg", "spots_at_once", "f_blend_m19", "sigma_mmag_m19", "eval_set", "quick"):
        np.testing.assert_array_equal(m[c + "_d"].to_numpy(), m[c].to_numpy(), err_msg=c)


def test_rotations_mode_is_v1b_where_not_capped():
    r = ROT.set_index("seed")
    b = B.loc[r.index]
    free = ~r["coverage_capped"].astype(bool)
    for c in ("decay_days", "grow_days", "p_best_achievable", "area_scale", "rvar_season_mmag", "spots_mean_season"):
        np.testing.assert_allclose(r.loc[free, c], b.loc[free, c], rtol=1e-9, err_msg=c)
    assert r.loc[free, "decay_days"].notna().all()


def test_cap():
    assert (MAN.covering_peak <= v1c.COVERAGE_CAP * (1 + 1e-8)).all()
    cap = MAN[MAN.coverage_capped.astype(bool)]
    assert len(cap) > 0 and set(cap.stype) == {"giant"} and (cap.cap_factor < 1).all()
    # over-cap stars are redrawn below their maximum, not clipped to it: no pile-up at the cap
    assert (cap.covering_peak < v1c.COVERAGE_CAP).all() and (cap.covering_peak > 0.99 * v1c.COVERAGE_CAP).mean() < 0.05
    np.testing.assert_allclose(cap.rvar_f146_mmag, cap.rvar_f146_drawn_mmag * cap.cap_factor, rtol=1e-8)
    np.testing.assert_allclose(cap.rvar_season_mmag, cap.rvar_f146_mmag, rtol=1e-6)
    assert (MAN.loc[~MAN.coverage_capped.astype(bool), "cap_factor"] == 1).all()
    # spot counts are untouched: still log-uniform 3-100
    assert ROT.spots_at_once.between(3, 100).all()


def test_days_lifetimes_are_shorter_and_constant_in_days():
    m = DAYS.merge(ROT, on="seed", suffixes=("_d", ""))
    assert (m["tau_acf_target_days_d"] <= m["tau_acf_target_days"] * (1 + 1e-9)).all()
    np.testing.assert_allclose(m["tau_acf_target_days_d"], m["tau_rot_drawn"] * v1c.P_SLOW_DAYS, rtol=1e-9)
    # exception: a star whose rotations target is unreachable (decay set at 95% of the shear-saturated maximum) can have a
    # reachable days target that solves slightly above it
    longer = m["decay_days_d"] > m["decay_days"] * (1 + 1e-6)
    assert not (longer & m["acf_target_reachable"].astype(bool)).any() and longer.sum() <= 3
    assert np.median(m["decay_days_d"] / m["decay_days"]) < 0.8


def test_check_rebuilds_rows():
    """A fast star's rotations row, and a slow star's rotations and days rows, rebuild up to last-digit rounding."""
    args = v1c.row_args(1, 1)
    slow = next(a for a in args if a[-1] == "days")
    for a in (args[0], slow, slow[:-1] + ("rotations",)):
        r = v1c._full_row(a)
        old = MAN.set_index("star_id").loc[r["star_id"]]
        for k, v in r.items():
            if k == "star_id":
                continue
            if isinstance(v, (float, np.floating)) and np.isnan(v):
                assert np.isnan(old[k]), k
            elif isinstance(v, str):
                assert old[k] == v, k
            else:
                assert float(old[k]) == pytest.approx(float(v), rel=1e-12, abs=0), k


def test_days_mode_refused_for_fast_stars():
    with pytest.raises(ValueError):
        v1c.draw_row("dev", 0, 0, v1c.v1.mr.romrot_cells()[0], "days")


@pytest.mark.parametrize("name,mode,beyond", [("romrot_v1c_m19", "rotations", None), ("romrot_quick_v1c_m21", "rotations", False),
                                               ("romrot_beyond_v1c_m17", "rotations", True), ("romrot_v1c_days_m19", "days", False),
                                               ("romrot_beyond_v1c_days_m17", "days", True)])
def test_dataset_strings(name, mode, beyond):
    args = SimpleNamespace(synthetic=None, manifest=name, seed=0, data_root=None, ignore_manifest_sectors=False, coverage=sc.cov.FULL)
    tasks = sc.build_tasks(args)
    assert sc.dataset_string(args) == name and tasks
    hold = set(MAN.loc[MAN.eval_set == "holdout", "star_id"])
    assert not {t["star_id"] for t in tasks} & hold
    assert all(t["version"] == "v1c" and t["meta"]["lifetime_mode"] == mode for t in tasks)
    assert all(t["star_id"].endswith("d") == (mode == "days") for t in tasks)
    if beyond is not None:
        assert all((t["true_period"] > 35.5) == beyond for t in tasks)
    if mode == "days":
        assert all(t["true_period"] > 10 for t in tasks)
    assert sc.parse_romrot_dataset(name)[1] == int(name[-2:])


@pytest.mark.slow
def test_scorecard_scores_a_romrot_v1c_star():
    t = {x["star_id"]: x for x in sc.build_romrot_tasks("romrot_quick_v1c_m17")}["romrot1c-1012000"]
    r = sc.score_one_star(t, sc.DEFAULT_PIPELINE_METHODS, 0.1)
    assert r["error"] is None and r["final_outcome"] in ("correct", "diffrot")
