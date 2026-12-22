"""romrot_v1 (P34 rebuild on physical spots): the committed star table, its light curves and its dataset strings. No drive."""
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
import make_roman_rotators as mr  # noqa: E402
import make_romrot_v1 as v1  # noqa: E402
import scorecard as sc  # noqa: E402
from table_match import same_csv  # noqa: E402

MAN = v1.load()
FAST = "romrot1-1012000"  # M, 0.1-1 d: the cheapest star to rebuild in full


def test_layout_split_and_pairing_with_v0():
    """27 cells of 100 dev + 25 holdout, v0's seeds, and v0's period, shear and latitudes star by star."""
    n = MAN.groupby(["stype", "p_bin", "eval_set"]).size().unstack()
    assert len(n) == 27 and (n["dev"] == 100).all() and (n["holdout"] == 25).all()
    assert MAN["seed"].is_unique and MAN["star_id"].is_unique
    assert (MAN.loc[MAN.eval_set == "holdout", "seed"] >= v1.SEED["holdout"]).all()
    assert (MAN.loc[MAN.eval_set == "dev", "seed"] < v1.SEED["holdout"]).all()
    assert (MAN["beyond_reach"] == (MAN["P_eq"] > 35.5)).all()
    v0 = mr.load_romrot().set_index("seed").loc[MAN["seed"]]
    for c in ("P_eq", "shear", "minlat", "maxlat", "rvar_f146_mmag", "f_blend_m21", "sigma_mmag_m19"):
        np.testing.assert_array_equal(MAN[c].to_numpy(), v0[c].to_numpy())


def test_check_rebuilds_the_committed_rows():
    """Drawn parameters of the first star of every cell, and every column of one star, rebuild up to last-digit rounding
    (the full check is `make_romrot_v1.py --build --check`)."""
    new = pd.DataFrame([v1.draw_row(*a) for a in v1.row_args(1, 1)]).set_index("star_id")
    old = MAN.set_index("star_id").loc[new.index, new.columns]
    pd.testing.assert_frame_equal(new, old, check_exact=False, rtol=1e-12, atol=0)
    i = MAN.index[MAN.star_id == FAST][0]
    split, ic, j = "dev", i // v1.N_DEV, i % v1.N_DEV
    full = v1._full_row((split, ic, j, mr.romrot_cells()[ic]))
    assert same_csv(v1.MANIFEST.read_text().splitlines()[i + 1], pd.DataFrame([full]).to_csv(index=False, header=False).strip())


def test_main_check_flag_compares_without_writing(tmp_path, monkeypatch):
    """--check reports a mismatch and writes nothing; a matching file passes."""
    small = MAN.head(3)  # the comparison logic only; the rebuild itself is checked above
    monkeypatch.setattr(v1, "build", lambda **kw: small)
    out = tmp_path / "t.csv"
    out.write_text("not the table")
    assert v1.main(["--build", "--check", "--out", str(out)]) == 1 and out.read_text() == "not the table"
    assert v1.main(["--build", "--out", str(out)]) == 0
    assert v1.main(["--build", "--check", "--out", str(out)]) == 0


def test_light_curves_are_reproducible_and_share_spots_across_magnitudes():
    """Same row, same bytes; between magnitudes only dilution and noise change."""
    r = MAN.set_index("star_id").loc[FAST].to_dict() | {"star_id": FAST}
    a, b = v1.make_romrot(r, 21), v1.make_romrot(dict(r), 21)
    assert hashlib.md5(a.flux.tobytes()).digest() == hashlib.md5(b.flux.tobytes()).digest()
    sig = v1.romrot_signal(r, a.time)
    assert v1.rvar_mmag(sig) == pytest.approx(r["rvar_season_mmag"], rel=1e-8)  # stored to 10 digits
    for m in v1.MAGS:
        res = v1.make_romrot(r, m).flux - r[f"f_blend_m{m}"] * sig
        assert np.std(res) * 1000 == pytest.approx(r[f"sigma_mmag_m{m}"] * np.log(10) / 2.5, rel=0.05)
    with pytest.raises(ValueError):
        v1.make_romrot(r, 18)


def test_growth_at_least_two_days_and_lifetime_rule():
    """Growth >= 2 d and = max(2, decay/5); decay >= growth; lifetime is the longer of rotations x P and the days floor."""
    g, d = MAN["grow_days"], MAN["decay_days"]
    assert (g >= 2.0).all() and np.allclose(g, np.maximum(2.0, d / 5)) and (d >= g).all()
    by_rot = MAN["tau_rot_drawn"] * MAN["P_eq"]
    np.testing.assert_allclose(d, np.maximum(by_rot, MAN["decay_floor_days"]))
    assert ((MAN["lifetime_set_in"] == "days") == (MAN["decay_floor_days"] > by_rot)).all()
    short = by_rot < MAN["grow_days"]  # where rotations alone would decay faster than spots grow
    assert short.sum() > 100 and (MAN.loc[short, "lifetime_set_in"] == "days").all()
    assert (MAN["spots_at_once"] == v1.ss.SPOTS_AT_ONCE).all()


def test_no_amplitude_period_trend_within_a_type():
    """The season's noise-free Rvar is the type's target (drawn independently of P), and within each type neither
    the target nor the number of spots present at once trends with log P (the P81 artefact) over reachable dev stars."""
    np.testing.assert_allclose(MAN.rvar_season_mmag, MAN.rvar_f146_mmag, rtol=1e-8)
    d = MAN[(MAN.eval_set == "dev") & ~MAN.beyond_reach]
    for st, g in d.groupby("stype"):
        x = np.log10(g.P_eq)
        slope, cov = np.polyfit(x, np.log10(g.rvar_season_mmag), 1, cov=True)
        assert abs(slope[0]) < 4 * np.sqrt(cov[0, 0]), (st, slope[0])  # targets never see P: only sampling scatter
        assert abs(np.polyfit(x, np.log10(g.spots_present), 1)[0]) < 0.05, st


@pytest.mark.parametrize("name,n", [("romrot_v1_m19", 2300), ("romrot_quick_v1_m21", 460), ("romrot_beyond_v1_m17", 400)])
def test_dataset_strings_select_dev_only(name, n):
    """Counts per set; the holdout is never selected; the string is the dataset label; v1 rows come from v1's table."""
    args = SimpleNamespace(synthetic=None, manifest=name, seed=0, data_root=None, ignore_manifest_sectors=False, coverage=sc.cov.FULL)
    tasks = sc.build_tasks(args)
    assert len(tasks) == n and sc.dataset_string(args) == name
    hold = set(MAN.loc[MAN.eval_set == "holdout", "star_id"])
    assert not {t["star_id"] for t in tasks} & hold
    assert all(t["star_id"].startswith("romrot1-") and t["version"] == "v1" for t in tasks)
    assert all((t["true_period"] > 35.5) == ("beyond" in name) for t in tasks)
    assert sc.parse_romrot_dataset("romrot_holdout_v1_m17") is None and sc.parse_romrot_dataset("romrot_v2_m17") is None


@pytest.mark.slow
def test_scorecard_scores_a_romrot_v1_star():
    """One easy bright star goes through the real scoring path."""
    t = {x["star_id"]: x for x in sc.build_romrot_tasks("romrot_quick_v1_m17")}[FAST]
    r = sc.score_one_star(t, sc.DEFAULT_PIPELINE_METHODS, 0.1)
    assert r["error"] is None and r["final_outcome"] in ("correct", "diffrot")
