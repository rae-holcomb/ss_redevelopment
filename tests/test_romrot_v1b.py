"""romrot_v1b (P85: v1 with lifetimes calibrated to Giles' ACF e-folding time): table, light curves, dataset strings. No drive."""
import hashlib
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("butterpy")
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "benchmarks")]
import make_romrot_v1 as v1  # noqa: E402
import make_romrot_v1b as v1b  # noqa: E402
import scorecard as sc  # noqa: E402
from table_match import same_csv  # noqa: E402

MAN = v1b.load()
V1 = v1.load()
FAST = "romrot1b-1012000"  # M, 0.1-1 d: the cheapest star to rebuild in full


def test_layout_and_pairing_with_v1():
    """Same seeds, cells and splits as v1, and every v1 draw unchanged star by star; only the decay (and growth) differ."""
    n = MAN.groupby(["stype", "p_bin", "eval_set"]).size().unstack()
    assert len(n) == 27 and (n["dev"] == 100).all() and (n["holdout"] == 25).all()
    assert MAN["star_id"].is_unique and (MAN["seed"].to_numpy() == V1["seed"].to_numpy()).all()
    same = ("P_eq", "shear", "minlat", "maxlat", "incl_deg", "tau_rot_drawn", "decay_floor_days", "rvar_f146_mmag",
            "sigma_scatter", "f_blend_m21", "sigma_mmag_m19", "eval_set", "quick", "beyond_reach")
    for c in same:
        np.testing.assert_array_equal(MAN[c].to_numpy(), V1[c].to_numpy(), err_msg=c)
    assert (MAN["star_id"].str.replace("romrot1b-", "") == V1["star_id"].str.replace("romrot1-", "")).all()


def test_check_rebuilds_the_committed_rows():
    """Drawn parameters of the first star of every cell, and every column of one star, rebuild up to last-digit rounding
    (the full check is `make_romrot_v1b.py --build --check`)."""
    new = pd.DataFrame([v1b.draw_row(*a) for a in v1b.row_args(1, 1)]).set_index("star_id")
    old = MAN.set_index("star_id").loc[new.index, new.columns]
    pd.testing.assert_frame_equal(new, old, check_exact=False, rtol=1e-12, atol=0)
    i = MAN.index[MAN.star_id == FAST][0]
    full = v1b._full_row(("dev", i // v1b.N_DEV, i % v1b.N_DEV, v1.mr.romrot_cells()[i // v1b.N_DEV]))
    assert same_csv(v1b.MANIFEST.read_text().splitlines()[i + 1], pd.DataFrame([full]).to_csv(index=False, header=False).strip())


def test_main_check_flag_compares_without_writing(tmp_path, monkeypatch):
    small = MAN.head(3)
    monkeypatch.setattr(v1b, "build", lambda **kw: small)
    out = tmp_path / "t.csv"
    out.write_text("not the table")
    assert v1b.main(["--build", "--check", "--out", str(out)]) == 1 and out.read_text() == "not the table"
    assert v1b.main(["--build", "--out", str(out)]) == 0
    assert v1b.main(["--build", "--check", "--out", str(out)]) == 0


def test_light_curves_reproducible_and_share_spots_across_magnitudes():
    r = MAN.set_index("star_id").loc[FAST].to_dict() | {"star_id": FAST}
    a, b = v1b.make_romrot(r, 21), v1b.make_romrot(dict(r), 21)
    assert hashlib.md5(a.flux.tobytes()).digest() == hashlib.md5(b.flux.tobytes()).digest()
    sig = v1b.romrot_signal(r, a.time)
    assert v1b.rvar_mmag(sig) == pytest.approx(r["rvar_season_mmag"], rel=1e-8)
    for m in v1b.MAGS:
        res = v1b.make_romrot(r, m).flux - r[f"f_blend_m{m}"] * sig
        assert np.std(res) * 1000 == pytest.approx(r[f"sigma_mmag_m{m}"] * np.log(10) / 2.5, rel=0.05)


def test_lifetime_rule_and_calibration():
    """decay = max(decay solved for the tau_ACF target, v1's floor); growth >= 2 d; where the solved decay wins, the
    predicted tau_ACF equals the target; the realised tau_ACF of the long run follows the target."""
    d, g = MAN["decay_days"], MAN["grow_days"]
    assert (g >= 2.0).all() and np.allclose(g, np.maximum(2.0, d / 5)) and (d >= g).all()
    np.testing.assert_allclose(d, np.maximum(MAN["decay_acf_days"], MAN["decay_floor_days"]))
    assert ((MAN["lifetime_set_in"] == "days") == (MAN["decay_floor_days"] > MAN["decay_acf_days"])).all()
    np.testing.assert_array_equal(MAN["tau_acf_target_rot"], MAN["tau_rot_drawn"])
    acf = (MAN["lifetime_set_in"] == "acf") & MAN["acf_target_reachable"]
    assert acf.mean() > 0.6
    np.testing.assert_allclose(MAN.loc[acf, "tau_acf_predicted_days"], MAN.loc[acf, "tau_acf_target_days"], rtol=1e-3)  # decay to 5 digits, tau to 4
    ratio = (MAN.loc[acf, "tau_acf_long_days"] / MAN.loc[acf, "tau_acf_target_days"]).dropna()
    assert 0.7 < np.median(ratio) < 1.3, np.median(ratio)


def test_no_amplitude_trend_and_spot_count_independent_of_period():
    """Season Rvar is the target; the spot count is drawn per star, log-uniform in 3-100 (Rae, 2026-12-15), with no
    correlation with period overall or within any type, and the realised count follows the drawn one."""
    np.testing.assert_allclose(MAN.rvar_season_mmag, MAN.rvar_f146_mmag, rtol=1e-8)
    n = MAN["spots_at_once"]
    assert n.min() >= 3.0 and n.max() <= 100.0
    u = (np.log(n) - np.log(3.0)) / (np.log(100.0) - np.log(3.0))
    assert abs(u.mean() - 0.5) < 0.02 and abs(u.std() - np.sqrt(1 / 12)) < 0.02  # log-uniform
    r = np.corrcoef(np.log(MAN.P_eq), np.log(n))[0, 1]
    assert abs(r) < 3 / np.sqrt(len(MAN)), r
    for st, g in MAN.groupby("stype"):
        assert abs(np.corrcoef(np.log(g.P_eq), np.log(g.spots_at_once))[0, 1]) < 4 / np.sqrt(len(g)), st
    ratio = MAN["spots_mean_season"] / n
    assert 0.8 < np.median(ratio) < 1.2 and np.corrcoef(np.log(MAN.P_eq), np.log(ratio))[0, 1] ** 2 < 0.05


@pytest.mark.parametrize("name,n", [("romrot_v1b_m19", 2300), ("romrot_quick_v1b_m21", 460), ("romrot_beyond_v1b_m17", 400)])
def test_dataset_strings_select_dev_only(name, n):
    args = SimpleNamespace(synthetic=None, manifest=name, seed=0, data_root=None, ignore_manifest_sectors=False, coverage=sc.cov.FULL)
    tasks = sc.build_tasks(args)
    assert len(tasks) == n and sc.dataset_string(args) == name
    hold = set(MAN.loc[MAN.eval_set == "holdout", "star_id"])
    assert not {t["star_id"] for t in tasks} & hold
    assert all(t["star_id"].startswith("romrot1b-") and t["version"] == "v1b" for t in tasks)
    assert all((t["true_period"] > 35.5) == ("beyond" in name) for t in tasks)
    assert sc.romrot_version("romrot_v1_m17") == "v1" and sc.parse_romrot_dataset("romrot_v1d_m17") is None


@pytest.mark.slow
def test_scorecard_scores_a_romrot_v1b_star():
    t = {x["star_id"]: x for x in sc.build_romrot_tasks("romrot_quick_v1b_m17")}[FAST]
    r = sc.score_one_star(t, sc.DEFAULT_PIPELINE_METHODS, 0.1)
    assert r["error"] is None and r["final_outcome"] in ("correct", "diffrot")
