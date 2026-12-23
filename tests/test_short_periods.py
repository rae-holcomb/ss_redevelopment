"""Rules of the short-period study (tools/short_periods); no light curves."""
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools" / "short_periods"))
import labels  # noqa: E402
import neighbours  # noqa: E402
import sp_measure  # noqa: E402


def row(**k):
    d = dict(right=False, neighbour=np.nan, match_by=np.nan, sep=np.nan, late=np.nan, sectors_agree=np.nan, off_sigma=1.0, dist=1.0, in_kepler=np.nan, bkg_share=0.0, bkg_share_err=1.0, published_as=np.nan, R_tic=np.nan)
    return SimpleNamespace(**{**d, **k})


def test_labels():
    near = dict(neighbour="x", match_by="period", sep=40.0)
    assert labels.label(row(right=True))[0] == "rotation"
    assert labels.label(row())[0] == "unknown"
    assert labels.label(row(**near))[:2] == ("neighbour", "likely")
    assert labels.label(row(**near, in_kepler="gone"))[:2] == ("neighbour", "shown")
    # on time only counts near the star, upside down only far from it
    for sep, late, grade in ((40.0, 0.02, "shown"), (40.0, 0.48, "likely"), (120.0, -0.47, "shown"), (120.0, 0.02, "likely")):
        assert labels.label(row(**{**near, "sep": sep}, late=late, sectors_agree=0.95))[1] == grade
    assert labels.label(row(bkg_share=44.0, bkg_share_err=6.0))[0] == "systematic"
    assert labels.label(row(**near, bkg_share=-7.5, bkg_share_err=1.8))[:2] == ("unknown", "tests disagree")
    assert labels.label(row(R_tic=12.0))[:2] == ("pulsation", "hint only")


def test_limit_is_the_middle_of_the_gap():
    m, caught, lost = labels.middle(np.array([0.01, 0.02, 0.1]), np.array([0.4, 0.8]))
    assert m == pytest.approx(0.2) and (caught, lost) == (3, 0)


def test_match_leaves_out_the_star_itself_and_far_faint_ones():
    v = pd.DataFrame(dict(period=[1.0, 0.5, 2.0, 1.0, 1.0, 1.3], sep=[2.0, 50, 90, 400, 400, 20], mag=[12.0, 15, 15, 15, 9, 15], itself=[True, False, False, False, False, False]))
    m = neighbours.match(1.0, v)
    assert sorted(zip(m.period, m.sep, m.factor)) == [(0.5, 50, 0.5), (1.0, 400, 1.0), (2.0, 90, 2.0)] and m.mag.min() == 9


def test_sky_offset_of_the_reference_pixel():
    h = dict(CRPIX1=6.0, CRPIX2=5.0, CDELT1=-21 / 3600, CDELT2=21 / 3600, PC1_1=1.0, PC1_2=0.0, PC2_1=0.0, PC2_2=1.0, CRVAL1=50.0, CRVAL2=20.0, RA_OBJ=50.0, DEC_OBJ=20.0)
    assert np.allclose(sp_measure.sky(h, 5.0, 4.0), (0, 0))
    assert np.allclose(sp_measure.sky(h, 4.0, 5.0), (21, 21))  # one column left is east, one row up is north
