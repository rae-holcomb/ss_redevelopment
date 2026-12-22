"""romrot_v2a (P104: type-free ranges): draws, amplitude truncation, resumable build, committed table, dataset strings. No drive."""
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("butterpy")
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "benchmarks")]
import make_romrot_v2a as v2  # noqa: E402
import scorecard as sc  # noqa: E402


@pytest.fixture(scope="module")
def draws():
    return pd.DataFrame([v2.draw_row("dev", j) for j in range(0, v2.N_DEV, 10)])


def test_draws_are_inside_the_ranges(draws):
    d = draws
    assert d.P_eq.between(*v2.P_RANGE).all() and d.P_eq.is_monotonic_increasing  # stratified in period
    assert d.shear.between(*v2.SHEAR_RANGE).all() and (d.shear < 0).any()
    assert d.minlat.ge(0).all() and d.maxlat.le(80).all() and (d.maxlat - d.minlat).min() >= 5
    assert d.spots_at_once.between(3, 100).all()
    scale = d.P_eq.clip(lower=10)
    assert (d.decay_days / scale).between(0.3 - 1e-6, 30 + 1e-4).all()
    assert "stype" not in d


def test_amplitude_is_truncated_not_clipped():
    cols = dict(area_scale=1.0, rvar_long_mmag=1.0, rvar_season_mmag=1.0, covering_peak=0.05)  # limit: F146 Rvar 10 mmag
    out = pd.DataFrame([v2.set_amplitude(dict(rvar_u=u), cols, 1.0) for u in np.linspace(0.0005, 0.9995, 1000)])
    assert (out.covering_peak < v2.COVERAGE_CAP).all() and (out.covering_peak > 0.99 * v2.COVERAGE_CAP).mean() < 0.01
    np.testing.assert_allclose(out.rvar_f146_max_mmag, 10.0)
    np.testing.assert_allclose(out.covering_peak, 0.05 * out.rvar_f146_mmag, rtol=1e-8)


def test_amplitude_ceiling_without_a_coverage_limit():
    cols = dict(area_scale=1.0, rvar_long_mmag=1.0, rvar_season_mmag=1.0, covering_peak=1e-9)
    out = v2.set_amplitude(dict(rvar_u=1.0), cols, 1.0)
    assert out["rvar_kep_mmag"] == pytest.approx(500.0)


def test_interrupted_build_resumes(tmp_path, monkeypatch):
    calls = []

    def fake(a):
        calls.append(a)
        return dict(star_id=f"romrot2-{v2.SEED[a[0]] + a[1]}", x=a[1] / 3)

    monkeypatch.setattr(v2, "full_row", fake)
    part = tmp_path / "part.jsonl"
    args = v2.row_args(6, 2)
    v2.build(args[:5], partial=part)
    part.write_text(part.read_text() + '{"star_id": "romr')  # killed mid-write
    calls.clear()
    df = v2.build(args, partial=part)
    assert sorted(calls) == sorted(args[5:])
    pd.testing.assert_frame_equal(df, v2.build(args))


def test_dataset_strings_parse():
    assert sc.parse_romrot_dataset("romrot_v2a_m19") == ("all", 19)
    assert sc.parse_romrot_dataset("romrot_quick_v2a_m21") == ("quick", 21)
    assert sc.parse_romrot_dataset("romrot_beyond_v2a_m17") == ("beyond", 17)


needs_table = pytest.mark.skipif(not v2.MANIFEST.exists(), reason="romrot_v2a not built yet")


@needs_table
def test_committed_table():
    m = v2.load()
    assert m.eval_set.value_counts().to_dict() == {"dev": v2.N_DEV, "holdout": v2.N_HOLDOUT} and m.star_id.is_unique
    assert (m.covering_peak < v2.COVERAGE_CAP).all()
    np.testing.assert_allclose(m.rvar_season_mmag, m.rvar_f146_mmag, rtol=1e-6)
    r = v2.full_row(("dev", 2100))
    old = m.set_index("star_id").loc[r["star_id"]]
    for k in ("P_eq", "decay_days", "shear", "area_scale", "rvar_f146_mmag", "covering_peak"):
        assert float(old[k]) == pytest.approx(float(r[k]), rel=1e-12, abs=0), k


@needs_table
@pytest.mark.parametrize("name", ["romrot_v2a_m19", "romrot_quick_v2a_m21", "romrot_beyond_v2a_m17"])
def test_scorecard_tasks(name):
    args = SimpleNamespace(synthetic=None, manifest=name, seed=0, data_root=None, ignore_manifest_sectors=False, coverage=sc.cov.FULL)
    tasks = sc.build_tasks(args)
    m = v2.load()
    assert sc.dataset_string(args) == name and tasks
    assert not {t["star_id"] for t in tasks} & set(m.loc[m.eval_set == "holdout", "star_id"])
    assert all(t["version"] == "v2a" and (t["true_period"] > 35.5) == ("beyond" in name) for t in tasks)
