"""Less ideal Roman noise (P158): each type has the stated size, levels rescale one draw, white noise is untouched. No drive, no pipeline."""
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("butterpy")
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "tools" / "roman_ranker"), str(ROOT / "tools"), str(ROOT / "claude_files")]
import noise as nz  # noqa: E402

ROWS = [dict(seed=23_000_000 + j, sigma_mmag_m19=2.0) for j in range(40)]


def x(row, **sizes):
    return nz.extra(row, 19, sizes)


def test_sizes_and_shares():
    for r in ROWS[:10]:
        assert np.subtract(*np.percentile(x(r, trend=2.0), [95, 5])) == pytest.approx(2.0)
        assert np.isnan(x(r, gaps=0.3)).mean() == pytest.approx(0.3, abs=1e-3)
        o = x(r, outliers=0.02)
        assert (np.abs(o[o != 0]) >= 5).all() and (np.abs(o) <= 50).all() and (o != 0).mean() == pytest.approx(0.02, abs=0.007)
        n = np.count_nonzero(np.diff(x(r, jumps=1.0)))
        assert 1 <= n <= 12
    assert np.mean([x(r, red=nz.RANGE_PER_SD).var() for r in ROWS]) == pytest.approx(1.0, abs=0.12)


def test_levels_rescale_the_same_draw_and_types_do_not_interact():
    r = ROWS[3]
    for k in ("trend", "jumps", "red"):
        assert np.allclose(3 * x(r, **{k: 1.0}), x(r, **{k: 3.0}))
    lost = [np.isnan(x(r, gaps=v)) for v in nz.LEVELS["gaps"]]
    assert (lost[0] <= lost[1]).all() and (lost[1] <= lost[2]).all()
    assert np.allclose(x(r, trend=1.0) + x(r, red=1.0), x(r, trend=1.0, red=1.0))


def test_sources_add_to_the_unchanged_white_noise():
    r = ROWS[5]
    t, w = nz.SOURCES["white_v0"][0](r, 19)
    t2, d = nz.SOURCES["trend_high"][0](r, 19)
    assert np.array_equal(t, t2) and np.allclose((d - w) * 1000 / 2.0, x(r, trend=3.0))
    assert len(nz.SOURCES) == 2 + 3 * 6
    kinds = [nz.mixed_sizes(dict(seed=s), 19) for s in range(3000)]
    # a third by design, plus 2/3 x 1/32 where no type was drawn
    assert np.mean([not k for k in kinds]) == pytest.approx(1 / 3 + 2 / 96, abs=0.03)
    assert all(nz.LEVELS[k][0] <= v <= nz.LEVELS[k][2] for d in kinds for k, v in d.items())
