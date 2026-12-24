"""The neighbour check on small made-up arrays (no light curves, no catalogues)."""
import dataclasses

import numpy as np
import pandas as pd
import pytest

import neighbour_check as nc
import neighbour_settings as ns
from pixel_injection import GaussianPSF

SPOC = ns.SOURCES["TESS-SPOC"]
HEAD = dict(CRPIX1=6.0, CRPIX2=6.0, CDELT1=-21 / 3600, CDELT2=21 / 3600, PC1_1=1.0, PC1_2=0.0, PC2_1=0.0, PC2_2=1.0, CRVAL1=50.0, CRVAL2=0.0, RA_OBJ=50.0, DEC_OBJ=0.0,
            CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CUNIT1="deg", CUNIT2="deg")
AP = np.zeros((11, 11), bool)
AP[4:7, 4:7] = True
BG = np.zeros((11, 11), bool)
BG[[0, 0, 10, 10], [0, 1, 9, 10]] = True


def stars(*rows):
    """(col, row, mag) in aperture pixels -> table with sky positions."""
    return pd.DataFrame([dict(ra=50 - 21 / 3600 * (c - 5), dec=21 / 3600 * (r - 5), mag=m, col=c, row=r) for c, r, m in rows])


def sector(st, source, amp, period=0.4, n=1, noise=2.0, seed=0):
    """A sector in which only star `source` varies: pixels are summed as SPOC does it."""
    rng, t = np.random.default_rng(seed), n * 100 + np.arange(0, 26, 1 / 48)
    F, psf = 1e4 * 10 ** (-0.4 * (st.mag.to_numpy() - st.mag.iloc[0])), GaussianPSF(0.8)
    R = [psf(AP.shape, r, c) for c, r in zip(st.col, st.row)]
    f = np.array([np.outer(F[k] * (1 + (amp * np.sin(2 * np.pi * t / period) if k == source else 0 * t)), R[k].ravel()) for k in range(len(st))]).sum(0).reshape(len(t), 11, 11)
    f = f + rng.normal(0, noise, f.shape)
    b = f[:, BG].mean(1)
    a = f[:, AP] - b[:, None]
    r, c = np.nonzero(AP)
    return dict(sector=n, time=t, flux=a.sum(1), background=9 * b, centre_col=a @ c / a.sum(1), centre_row=a @ r / a.sum(1), header=HEAD, aperture=AP, background_pixels=BG, corner=(1, 1), spread=psf)


FIELD = stars((5, 5, 10), (7.6, 5, 11), (0.4, 0.3, 11), (5, 9, 17))
LIMITS = dict(shift_pixels=0.4, bkg_share=0.5, sigma=3)


@pytest.mark.parametrize("source, flag, outcome", [(0, "no sign", nc.UNDECIDED), (1, "off the star", nc.NEIGHBOUR), (2, "background light", nc.NEIGHBOUR)])
def test_finds_the_star_that_varies(source, flag, outcome):
    S = [sector(FIELD, source, 0.1, n=n, seed=n) for n in (1, 2)]
    f = nc.cheap_flags(S, 0.4, SPOC, LIMITS)
    t = nc.could_produce(S, 0.4, FIELD, SPOC)
    v = nc.verdict(f, t, 20.0)
    assert f["flag"] == flag and v["outcome"] == outcome
    assert t.misfit[t.able].idxmin() == source
    assert t.need[source] == pytest.approx(0.2, rel=0.1)  # 5-95% range of a sine of amplitude 0.1 is 0.198
    if source:
        assert v["sources"][0] == source
    if source == 2:
        assert t.net[2] < 0 and f["bkg_share"] > 0.9  # its light is subtracted: upside down


def test_a_faint_star_is_not_able_and_that_is_not_called_clean():
    st = stars((5, 5, 10), (6.5, 5, 17))
    t = nc.could_produce([sector(st, 0, 0.05)], 0.4, st, SPOC)
    assert not t.able[1]
    f = nc.cheap_flags([sector(st, 0, 0.05)], 0.4, SPOC, LIMITS)
    assert nc.verdict(f, t, 20.0)["outcome"] == nc.NONE_ABLE
    assert nc.verdict(f, t, 20.0, complete=False)["outcome"] == nc.NOT_CHECKED
    assert not any("clean" in o for o in nc.OUTCOMES)


def test_without_a_list_of_stars():
    S = [sector(FIELD, 1, 0.1)]
    assert nc.verdict(nc.cheap_flags(S, 0.4, SPOC, LIMITS))["outcome"] == nc.NO_SOURCE
    assert nc.verdict(nc.cheap_flags([sector(FIELD, 0, 0.1)], 0.4, SPOC, LIMITS))["outcome"] == nc.NOT_CHECKED


def test_missing_settings_and_short_data_give_not_checked():
    S = [sector(FIELD, 1, 0.1)]
    for name in ("QLP", "Roman"):
        f = nc.cheap_flags(S, 0.4, ns.SOURCES[name], LIMITS)
        assert f["flag"] == nc.NOT_CHECKED and "missing" in f["why"]
        assert not len(nc.could_produce(S, 0.4, FIELD, ns.SOURCES[name]))
    assert nc.cheap_flags(S, 0.4, dataclasses.replace(SPOC, background_bit=None), LIMITS)["flag"] == nc.NOT_CHECKED
    assert nc.cheap_flags(S, 14.0, SPOC, LIMITS)["flag"] == nc.NOT_CHECKED
    assert ns.missing(SPOC) == [] and "mission setting spread_reach_pixels" in ns.missing(ns.SOURCES["Roman"])


def _lc(amp, P, phase=0.0, level=1e4, seed=0):
    out = []
    for n in (1, 2, 3):
        t = 100 * n + np.arange(0, 26, 1 / 48)
        out.append(dict(sector=n, time=t, flux=level + amp * np.cos(2 * np.pi * (t / P - phase)) + np.random.default_rng(seed + n).normal(0, 5, len(t))))
    return out


def test_comparison_of_stars_uses_flux_not_relative_size():
    # the neighbour is 10 times brighter: its relative wave is smaller, its change in flux larger
    target = _lc(30, 0.4)
    r = nc.compare_stars(target, dict(near=_lc(300, 0.4, level=1e6, seed=9), quiet=_lc(0, 0.4, seed=5)), 0.4)
    assert r["outcome"] == "source is a neighbour" and r["source"] == "near"
    r = nc.compare_stars(target, dict(far=_lc(300, 0.4, phase=0.5, seed=9)), 0.4)
    assert r["source"] == "far" and abs(r["table"].phase[0]) > 0.45  # upside down
    assert nc.compare_stars(_lc(300, 0.4), dict(near=_lc(30, 0.4, seed=9)), 0.4)["outcome"] == nc.NONE_STRONGER
    assert nc.compare_stars(target, {}, 0.4)["outcome"] == nc.NOT_CHECKED
    assert nc.compare_stars(target, dict(other=_lc(300, 0.4 * 1.003, seed=9)), 0.4)["source"] is None  # a slightly different period drifts out of phase


def test_magnitude_reach():
    assert nc.faintest_needed(0.015, 10.0) == pytest.approx(15.0)


def test_stars_fainter_than_the_tested_range_are_not_checked():
    S = [sector(FIELD, 1, 0.1, n=n, seed=n) for n in (1, 2)]
    f, t = nc.cheap_flags(S, 0.4, SPOC, LIMITS), nc.could_produce(S, 0.4, FIELD, SPOC)
    assert nc.verdict(f, t, 20.0, source=SPOC)["outcome"] == nc.NEIGHBOUR  # magnitude 10
    faint = nc.verdict(f, t, 20.0, source=SPOC, mag=13.6)
    assert faint["outcome"] == nc.NOT_CHECKED and "13.5" in faint["why"] and faint["sources"] == []
    assert nc.verdict(f, t, 20.0, source=SPOC, mag=13.5)["outcome"] == nc.NEIGHBOUR
    assert nc.verdict(f, source=SPOC)["outcome"] == nc.NOT_CHECKED  # brightness not known
    assert nc.verdict(f, t, 20.0, source=ns.SOURCES["Roman"])["outcome"] == nc.NOT_CHECKED
