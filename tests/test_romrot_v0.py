"""romrot_v0 (P34): the committed star table, its light curves and its scorecard dataset strings. No drive needed."""
import hashlib
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("celerite2")
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "benchmarks")]
import make_roman_rotators as mr  # noqa: E402
import scorecard as sc  # noqa: E402

MAN = mr.load_romrot()


def test_committed_table_layout_and_split():
    """27 cells of 100 dev + 25 holdout stars, disjoint seeds, beyond_reach exactly P > R/2."""
    n = MAN.groupby(["stype", "p_bin", "eval_set"]).size().unstack()
    assert len(n) == 27 and (n["dev"] == 100).all() and (n["holdout"] == 25).all()
    assert MAN["seed"].is_unique and MAN["star_id"].is_unique
    assert (MAN.loc[MAN.eval_set == "holdout", "seed"] >= mr.ROMROT_SEED["holdout"]).all()
    assert (MAN.loc[MAN.eval_set == "dev", "seed"] < mr.ROMROT_SEED["holdout"]).all()
    assert (MAN["beyond_reach"] == (MAN["P_eq"] > 35.5)).all()


def test_committed_table_matches_the_generator():
    """Rebuilding the first stars of every cell gives the committed rows (full check: --build-v0 --check)."""
    new = mr.build_romrot(2, 1, achievable=False).set_index("star_id")
    old = MAN.set_index("star_id").loc[new.index, new.columns]
    pd.testing.assert_frame_equal(new, old, check_exact=False, rtol=1e-12)


def test_light_curves_are_reproducible_and_share_spots_across_magnitudes():
    """Same row, same bytes; between magnitudes only dilution and noise change."""
    r = MAN[(MAN.stype == "active") & (MAN.p_bin == "1-3")].iloc[0].to_dict()
    a, b = mr.make_romrot(r, 17), mr.make_romrot(r, 17)
    assert hashlib.md5(a.flux.tobytes()).digest() == hashlib.md5(b.flux.tobytes()).digest()
    sig = mr.romrot_signal(r, a.time)
    for m in mr.ROMROT_MAGS:
        res = mr.make_romrot(r, m).flux - r[f"f_blend_m{m}"] * sig
        assert np.std(res) * 1000 == pytest.approx(r[f"sigma_mmag_m{m}"] * np.log(10) / 2.5, rel=0.05)
    with pytest.raises(ValueError):
        mr.make_romrot(r, 18)


def test_noise_floor_and_blending():
    """Bright floor is Wilson's 1.3 ppt; dilution is in (0, 1] and grows toward faint stars."""
    assert np.hypot(1.0, mr.FLOOR_EXTRA_MMAG) / 1.0857 == pytest.approx(1.3, abs=0.1)
    f = MAN[[f"f_blend_m{m}" for m in mr.ROMROT_MAGS]].to_numpy()
    assert (f > 0).all() and (f <= 1).all() and (np.diff(f, axis=1) <= 0).all()


def test_signal_amplitude_follows_rvar():
    """Realized 5-95% ranges scatter around the requested Rvar for fast, well-sampled stars."""
    t = np.arange(mr.SEASON_POINTS) * mr.CADENCE_DAYS
    g = MAN[(MAN.p_bin == "0.1-1") & (MAN.eval_set == "dev")].head(40)
    q = [1000 * np.subtract(*np.percentile(mr.romrot_signal(r, t), [95, 5])) / r["rvar_f146_mmag"] for r in g.to_dict("records")]
    assert np.median(q) == pytest.approx(1.0, abs=0.1)


def test_best_achievable_period_follows_the_spots():
    """No shear and long-lived spots: equal to P_eq. One slower band: that band's period."""
    r = dict(seed=5, rvar_f146_mmag=5.0, band1_period=2.0, band2_period=2.0, band1_weight=0.5, band2_weight=0.5,
             Q0=20.0, dQ=20.0, f_harm=0.2, tau_spot_days=26.0)
    best, season = mr.achievable_periods(r)
    assert best == pytest.approx(2.0, rel=0.005) and season == pytest.approx(2.0, rel=0.02)
    best, _ = mr.achievable_periods(dict(r, band1_period=2.3, band2_period=2.3))
    assert best == pytest.approx(2.3, rel=0.005)


@pytest.mark.parametrize("name,n", [("romrot_v0_m19", 2300), ("romrot_quick_v0_m21", 460), ("romrot_beyond_v0_m17", 400)])
def test_dataset_strings_select_dev_only(name, n):
    """Counts per set; the holdout is never selected; the string is the dataset label."""
    args = SimpleNamespace(synthetic=None, manifest=name, seed=0, data_root=None, ignore_manifest_sectors=False, coverage=sc.cov.FULL)
    tasks = sc.build_tasks(args)
    assert len(tasks) == n and sc.dataset_string(args) == name
    hold = set(MAN.loc[MAN.eval_set == "holdout", "star_id"])
    assert not {t["star_id"] for t in tasks} & hold
    assert all((t["true_period"] > 35.5) == ("beyond" in name) for t in tasks)


def test_scorecard_scores_a_romrot_star():
    """One easy bright star goes through the real scoring path with its spot-band success window."""
    t = {x["star_id"]: x for x in sc.build_romrot_tasks("romrot_quick_v0_m17")}["romrot-1012000"]  # M, 0.45 d, long-lived spots
    r = sc.score_one_star(t, sc.DEFAULT_PIPELINE_METHODS, 0.1)
    assert r["error"] is None and r["final_outcome"] in ("correct", "diffrot")
    assert sc.parse_romrot_dataset("romrot_holdout_v0_m17") is None
