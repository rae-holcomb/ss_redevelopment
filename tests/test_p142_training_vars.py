"""P142: the committed list of real EBs and pulsators keeps its promises (reads only files in the repo; never names a validation star)."""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

R = Path(__file__).resolve().parents[1]
P = R / "datasets" / "proposed"


@pytest.fixture(scope="module")
def stars():
    return pd.read_csv(P / "p142_training_vars.csv")


@pytest.fixture(scope="module")
def files():
    return pd.read_csv(P / "p142_files_plan.csv.gz")


def test_no_star_used_elsewhere(stars):
    others = [P / "p135_periodic_vars.csv", R / "datasets/tess_validation_v0.csv", R / "datasets/tess_validation_v1.csv", P / "p113_spoc_quiet_stars.csv.gz",
              P / "p102_noise_pool_v3_1.csv.gz", R / "tools/spoc_training/kepler_stars.csv", R / "tools/spoc_training/step2_stars.csv", R / "tools/own_ranker/fresh_stars.csv"]
    for o in others:
        n = int(stars.tic.isin(pd.read_csv(o, usecols=["tic"]).tic).sum())
        assert n == 0, f"{n} stars are also in {o.name}"
    for k in (1, 2):
        ids = pd.read_csv(R / f"reports/2026-12-16_p103-periodic-vars-scope/data/probe_round{k}.csv").star_id
        assert not stars.star_id.isin(ids).any()


def test_labels_follow_the_rule(stars):
    assert stars.tic.is_unique
    half = stars.cls.isin(["EB_contact", "EB_near_equal"])
    assert np.allclose(stars.label_period, np.where(half, stars.P_cat / 2, stars.P_cat))
    eb = stars.cls.str.startswith("EB_")
    assert np.allclose(stars.p_orb[eb], stars.P_cat[eb]) and stars.p_orb[~eb].isna().all()
    near = stars[stars.cls == "EB_near_equal"]
    assert (near.depth_ratio > 0.8).all() and ((near.phase_sep - 0.5).abs() <= 0.02 + 1e-9).all()
    assert (stars.depth_ratio[stars.cls == "EB_unequal"] < 0.8).all()


def test_second_period_agrees(stars):
    tol = stars.cls.map({"SR": 0.15}).fillna(0.01).where(stars.source2 != "TESS", 0.03)
    assert ((stars.P2 / stars.P_cat - 1).abs() <= tol).all() and (stars.n_sources >= 1).all()


def test_plan_covers_every_star(stars, files):
    assert set(files.tic) == set(stars.tic) and not files.duplicated(["tic", "sector"]).any()
    n = files.groupby("tic").size()
    cap = stars.set_index("tic").label_period.gt(10).map({True: 13, False: 8})
    assert n.min() >= 2 and (n <= cap.reindex(n.index)).all()
    assert (files["product"] == "spoc").all() and (files.size_bytes > 0).all()


def test_label_check_swaps(stars):
    c = pd.read_csv(P / "p142_label_check.csv").merge(stars[["tic", "cls", "role"]], on="tic", suffixes=("", "_list"))
    assert len(c) == len(stars) and (c.cls == c.cls_list).all() and (c.role == c.role_list).all()
    main = c[c.role_checked == "main"]
    assert (main.final == "ok").all() and (c.final[c.role_checked.isin(["dropped", "hold"])] != "ok").all()
    want, got = stars[stars.role == "main"].cls.value_counts(), main.cls.value_counts()
    assert (got.drop("SR") == want.drop("SR").reindex(got.drop("SR").index)).all()


def test_final_list_applies_the_swaps_and_leaves_failed_labels_out(stars):
    f, c = pd.read_csv(P / "p142_training_vars_final.csv"), pd.read_csv(P / "p142_label_check.csv").set_index("tic")
    assert f.tic.is_unique and set(f.tic) <= set(stars.tic) and (c.final.reindex(f.tic) == "ok").all()
    main = f[f.role == "main"]
    eb = main.cls.str.startswith("EB_")
    assert (eb.sum(), (~eb).sum()) == (300, 184) and (main.role_downloaded == "spare").sum() == 19
    assert f.set_index("tic").label_period.equals(stars.set_index("tic").label_period.reindex(f.tic))
