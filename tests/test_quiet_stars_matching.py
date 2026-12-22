"""P102/P110: a TIC star's own Gaia source is picked by brightness as well as identity (no network)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "claude_files"), str(REPO / "tools" / "quiet_stars")]
import build_parent as bp  # noqa: E402

AS = 1 / 3600


def gaia(rows):
    """rows of (source_id, offset north in arcsec, G)"""
    return pd.DataFrame(dict(source_id=pd.array([r[0] for r in rows], dtype="Int64"), ra=10.0,
                             dec=[r[1] * AS for r in rows], phot_g_mean_mag=[r[2] for r in rows], bp_rp=1.0, ruwe=1.0,
                             phot_variable_flag="NOT_AVAILABLE"))


def star(tmag, gmag, dr2):
    return pd.DataFrame([dict(ra=10.0, dec=0.0, Tmag=tmag, Gmag=gmag, gaia_dr2=dr2)])


def test_id_match_with_wrong_brightness_is_rejected():
    # TIC 459548412: the DR2 id now belongs to a G = 19 source 3.7" away; the star itself is the G = 10.1 source
    g = gaia([(7, 3.7, 18.97), (8, 0.2, 10.12)])
    s = star(9.50, 10.12, 7)
    assert bp.target_gaia(s, g).tolist() == [1]
    f = bp.cone_flags(s, g, pd.DataFrame(), 42.0).iloc[0]
    assert f.nb_n == 1 and f.nb_brightest_dG > 8 and f.nb_flux_ratio < 1e-3


def test_high_proper_motion_star_is_not_its_own_neighbour():
    # TIC 224608313 moved 7" between the TIC and Gaia DR3 epochs and its id changed
    g = gaia([(5, 7.1, 9.70), (6, 30.0, 15.0)])
    s = star(9.15, 9.69, 99)
    assert bp.target_gaia(s, g).tolist() == [0]
    assert bp.cone_flags(s, g, pd.DataFrame(), 42.0).iloc[0].nb_n == 1


def test_good_id_match_wins_over_a_closer_source_and_no_match_stays_unmatched():
    g = gaia([(5, 3.0, 12.0), (6, 0.5, 12.3)])
    assert bp.target_gaia(star(11.5, 12.0, 5), g).tolist() == [0]
    assert bp.target_gaia(star(8.0, np.nan, pd.NA), g).tolist() == [-1]


def test_wrong_tic_tmag_is_matched_by_g_and_flagged():
    # TIC 276204127: Tmag 8.96 but G = 13.26 in both the TIC and Gaia
    g = gaia([(5, 0.0, 13.24)])
    s = star(8.963, 13.2573, 5)
    f = bp.cone_flags(s, g, pd.DataFrame(), 42.0).iloc[0]
    assert bp.target_gaia(s, g).tolist() == [0] and bool(f.tmag_mismatch)
    assert not bool(bp.cone_flags(star(12.7, 13.25, 5), g, pd.DataFrame(), 42.0).iloc[0].tmag_mismatch)
