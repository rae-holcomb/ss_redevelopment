"""P112 pilot measurements on synthetic light curves and synthetic pixels (no network, no data)."""
import sys
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools" / "lc_pilot"))
import measure as M  # noqa: E402
import readers as R  # noqa: E402

CAD = 1800 / 86400


def make_sectors(signal, offsets=(0, 0, 0, 0, 0), noise=0.0, seed=0, cadence=CAD, length=25.0, spacing=27.4):
    """Five sectors of two orbits each (1 d downlink gap in the middle), absolute flux 1000 (1 + signal), per-sector offsets."""
    rng = np.random.default_rng(seed)
    out = []
    for k, off in enumerate(offsets):
        t = 2000 + k * spacing + np.arange(0, length, cadence)
        t = t[(t - t[0] < 12) | (t - t[0] > 13)]
        out.append(dict(sector=10 + k, time=t, flux=1000 * (1 + signal(t) + off + noise * rng.standard_normal(t.size))))
    return out


def test_joins_find_level_steps_and_follow_real_slopes():
    slow = lambda t: M.slow_signal(t, 120.0, 0.05)  # noqa: E731
    off = (0, 0.02, 0, -0.01, 0)
    s = M.normalise(make_sectors(slow, off, noise=2e-4), keep_levels=True)
    j = [x for x in M.joins(s) if x["kind"] == "sector"]
    assert [(x["sector_a"], x["sector_b"]) for x in j] == [(10, 11), (11, 12), (12, 13), (13, 14)]
    np.testing.assert_allclose([x["jump_slope"] for x in j], [0.02, -0.02, -0.01, 0.01], atol=1.5e-3)
    clean = M.joins(M.normalise(make_sectors(slow, noise=2e-4), keep_levels=True))
    assert len(clean) == 9 and max(abs(x["jump_slope"]) for x in clean) < 1.5e-3
    assert max(abs(x["jump"]) for x in clean) > 4e-3  # the plain difference mistakes the star's own change for a jump
    # per-sector medians: a perfectly good star shows false steps
    flat = [x for x in M.joins(M.normalise(make_sectors(slow), keep_levels=False)) if x["kind"] == "sector"]
    assert max(abs(x["jump_slope"]) for x in flat) > 0.02


def test_joins_skip_long_gaps():
    s = make_sectors(lambda t: 0 * t)
    assert not [x for x in M.joins([s[0], s[2]]) if x["kind"] == "sector"]


def test_p2p_noise_native_and_common_grid():
    s = M.normalise(make_sectors(lambda t: M.slow_signal(t, 20, 0.02), noise=3e-3, cadence=200 / 86400), keep_levels=True)
    for r in M.p2p_noise(s):
        assert r["p2p_native"] == pytest.approx(3e-3, rel=0.06)
        assert r["p2p_30min"] == pytest.approx(1e-3, rel=0.2)  # 9 points per bin
        assert r["cadence_s"] == pytest.approx(200, rel=1e-3)


def test_ground_agreement_sees_removed_signal_and_level_errors():
    slow = lambda t: M.slow_signal(t, 100.0, 0.10)  # noqa: E731
    rng = np.random.default_rng(1)
    gt = np.sort(rng.uniform(1995, 2145, 400))
    gf = 3 * slow(gt) + 0.02 * rng.standard_normal(gt.size)  # the ground band varies three times as much
    good = M.ground_agreement(M.normalise(make_sectors(slow, noise=1e-3), True), gt, gf)
    # the star is divided by its median over the window (1.05 here), not by its mean: the slope is only good to that
    assert good["slope"] == pytest.approx(1 / 3, rel=0.08) and good["corr"] > 0.98 and good["level_error"] < 0.004
    steps = M.ground_agreement(M.normalise(make_sectors(slow, (0, .05, 0, -.05, 0), noise=1e-3), True), gt, gf)
    assert steps["level_error"] > 0.025
    gone = M.ground_agreement(M.normalise(make_sectors(lambda t: 0 * t, noise=1e-3), True), gt, gf)
    assert abs(gone["slope"]) < 0.01
    assert np.isnan(M.ground_agreement(M.normalise(make_sectors(slow), True), gt[:2], gf[:2])["slope"])


@pytest.mark.slow
def test_recovery_of_a_known_period():
    s = M.normalise(make_sectors(lambda t: 0.01 * np.sin(2 * np.pi * t / 5.3) + 0.003 * np.sin(4 * np.pi * t / 5.3), noise=5e-4), False)
    r = M.recovery(s, 5.3)
    assert r["ls_outcome"] == "correct" and r["pipeline_outcome"] == "correct"


# --- injection -------------------------------------------------------------------------------------------------------------

def test_star_image_and_injected_flux():
    im = M.star_image((21, 21), 10.2, 9.7)
    assert im.sum() == pytest.approx(1, abs=1e-9) and np.unravel_index(im.argmax(), im.shape) == (10, 10)
    cube = np.full((4, 21, 21), 50.0, np.float32)
    out = M.inject_cube(cube, np.array([1.0, 2.0, np.nan, 4.0]), np.array([0.01, -0.01, 0.5, 0.0]), tmag=10.0, row=10, col=10)
    assert out.dtype == np.float32
    np.testing.assert_allclose((out - cube).sum(axis=(1, 2)), [150, -150, 0, 0], atol=0.05)


def _pixels(sector, seed=3, n=21, days=25.0):
    """A small cutout: the target (Tmag 11), eight field stars, background, and pointing/scattered-light trends shared by all pixels."""
    rng = np.random.default_rng(seed)
    t = 2000 + 27.4 * sector + np.arange(0, days, CAD)
    x = (t - t[0]) / days
    shared = 0.01 * np.exp(-x / 0.1) + 0.004 * np.sin(2 * np.pi * x * (1.3 + 0.2 * sector))
    img = np.zeros((n, n))
    for r, c in rng.uniform(1, n - 2, (8, 2)):
        img += M.TMAG10_E_PER_S * 10 ** (-0.4 * rng.uniform(1, 3)) * M.star_image((n, n), r, c)
    img += M.TMAG10_E_PER_S * 10 ** (-0.4 * 1.0) * M.star_image((n, n), 10, 10)
    cube = img[None] * (1 + shared[:, None, None]) + 100 + rng.normal(0, 1.0, (t.size, n, n))
    return t, cube


def _aperture(t, cube):
    return cube[:, 9:12, 9:12].sum(axis=(1, 2)) - 9 * np.median(cube, axis=(1, 2))


def _highpass(t, cube, days=2.0):
    """A correction that divides out everything slower than ``days``: what a false pass looks like."""
    from scipy.ndimage import median_filter
    f = _aperture(t, cube)
    return f / median_filter(f, int(days / CAD), mode="nearest") * np.median(f)


def _run(correct, signal=None, keep_levels=True, n_sec=5):
    secs = []
    for k in range(n_sec):
        t, c = _pixels(k)
        if signal is not None:
            c = M.inject_cube(c, t, signal(t), 11.0, 10, 10)
        secs.append(dict(sector=k, time=t, flux=correct(t, c)))
    return M.normalise(secs, keep_levels)


def test_transfer_separates_a_real_correction_from_one_that_erases():
    sig = lambda t: M.slow_signal(t, 60.0, 0.02)  # noqa: E731
    raw = M.transfer(_run(_aperture, sig), _run(_aperture), sig)
    # uncorrected photometry already loses some of it: neighbours' light in the aperture dilutes the signal, equally inside and between sectors
    assert 0.7 < raw["within"] < 1 and raw["between"] == pytest.approx(raw["within"], abs=0.03)

    def kept(correct, keep_levels):
        return M.kept_fraction(M.transfer(_run(correct, sig, keep_levels), _run(correct, None, keep_levels), sig), raw)
    # one normalisation per sector: the shape inside a sector survives, the level does not
    lost = kept(_aperture, False)
    assert lost["within"] == pytest.approx(1.0, abs=0.05) and abs(lost["between"]) < 0.25
    gone = kept(_highpass, False)
    assert abs(gone["within"]) < 0.15 and abs(gone["between"]) < 0.1

    def worst(s):
        return np.median([abs(j["jump"]) for j in M.joins(s)])
    ref = worst(_run(_aperture))
    assert worst(_run(_highpass, sig, keep_levels=False)) < ref  # its joins look better than the reference's ...
    assert M.verdict(worst(_run(_highpass, sig, keep_levels=False)), ref, gone["within"]) == "false_pass"  # ... and are not a success


def test_transfer_needs_matching_cadences():
    a = [dict(sector=1, time=np.arange(5.0), flux=np.zeros(5))]
    b = [dict(sector=1, time=np.arange(5.0) + 0.1, flux=np.zeros(5))]
    with pytest.raises(ValueError, match="different cadences"):
        M.transfer(a, b, lambda t: t)


def test_verdict_never_passes_without_a_transfer():
    assert M.verdict(0.5, 1.0, float("nan")) == "false_pass"
    assert M.verdict(0.5, 1.0, 0.9) == "pass" and M.verdict(2.0, 1.0, 0.9) == "rough" and M.verdict(2.0, 1.0, 0.1) == "both_bad"


# --- readers ---------------------------------------------------------------------------------------------------------------

def _tglc_file(path, sector, raw_level, bar=3000.0, new=True):
    t = 2000 + 27.4 * sector + np.arange(200) * CAD
    raw = np.full(t.size, raw_level)
    off = raw_level - bar
    cols = [fits.Column(name="time", format="D", array=t), fits.Column(name="psf_flux", format="D", array=raw - off),
            fits.Column(name="aperture_flux", format="D", array=(raw * 0.8 - (raw_level * 0.8 - bar * 0.8)) / 0.8),
            fits.Column(name="TESS_flags", format="J", array=np.zeros(t.size, int)), fits.Column(name="TGLC_flags", format="J", array=np.zeros(t.size, int))]
    if new:
        cols += [fits.Column(name="psf_flux_raw", format="D", array=raw), fits.Column(name="aperture_flux_raw", format="D", array=raw * 0.8)]
    p = fits.PrimaryHDU()
    p.header["SECTOR"], p.header["CAMERA"], p.header["CCD"] = sector, 1, 2
    h = fits.BinTableHDU.from_columns(cols)
    h.header["LOC_BG"] = off
    if new:
        h.header["PORTION"] = 0.8
    fits.HDUList([p, h]).writeto(path)


@pytest.mark.parametrize("pipeline", ["tglc_psf", "tglc_aper"])
def test_tglc_catalogue_shift_is_undone(tmp_path, pipeline):
    a, b = tmp_path / "a.fits", tmp_path / "b.fits"
    _tglc_file(a, 1, 3000.0)
    _tglc_file(b, 2, 3300.0)
    kept = R.read_star([a, b], pipeline, keep_levels=True)
    assert np.median(kept[1]["flux"]) - np.median(kept[0]["flux"]) == pytest.approx(300 / 3150, rel=1e-6)
    asis = R.read_star([a, b], pipeline)
    assert all(abs(np.median(s["flux"])) < 1e-12 for s in asis)


def test_levels_refused_where_the_files_have_none(tmp_path):
    for p in R.NO_LEVELS:
        with pytest.raises(R.LevelsNotAvailable):
            R.read_sector("nothing.fits", p, keep_levels=True)
    _tglc_file(tmp_path / "v1.fits", 1, 3000.0, new=False)
    for pipeline in ("tglc_aper", "tglc_psf"):
        with pytest.raises(R.LevelsNotAvailable):
            R.read_sector(tmp_path / "v1.fits", pipeline, keep_levels=True)
    with pytest.raises(ValueError, match="pipeline must be"):
        R.read_sector("x", "eleanor")


# --- star selection (rules only; no network) ---------------------------------------------------------------------------------

import select_stars as S  # noqa: E402


def test_windows_stay_in_one_era_and_prefer_spoc():
    foot = set(range(20, 32)) | {60, 61, 62, 63, 64}
    w = S.windows(foot, foot - {20}, {22, 23, 24, 25}, set())
    assert w["30min"] == [22, 23, 24, 25]  # four sectors, all SPOC, beat five with one missing
    assert w["10min"] == [27, 28, 29, 30, 31] and w["200s"] == [60, 61, 62, 63]  # never across S26/S27; four at 200 s
    assert S.windows({1, 2, 3, 5, 6}, {1, 2, 3, 5, 6}, set(), set()) == {}


def test_ground_window_separates_slow_from_fast_variables():
    import pandas as pd
    rng = np.random.default_rng(0)
    t = np.sort(rng.uniform(3000, 3130, 260))
    lc = lambda P: pd.DataFrame(dict(time=t, mag=13 + 0.3 * np.sin(2 * np.pi * t / P) + 0.01 * rng.standard_normal(t.size)))  # noqa: E731
    slow, fast = S.ground_window(lc(150), 3000, 3130), S.ground_window(lc(18), 3000, 3130)
    assert slow["g_n"] == 260 and slow["g_range"] > 0.4 and slow["g_slow_frac"] > 0.95 and fast["g_slow_frac"] < 0.6
    assert S.ground_window(None, 0, 1)["g_n"] == 0


def test_manifest_and_price():
    import pandas as pd
    import price
    d = pd.DataFrame(dict(era=["30min", "200s"], n_sectors=[5, 4]))
    p = price.price(d).set_index(["cutout", "era"])
    assert p.gb["50x50", "all"] == pytest.approx((5 * 61 + 4 * 541) / 1e3)
    assert p.gb["90x90", "all"] == pytest.approx(3.24 * p.gb["50x50", "all"])
    c, s = price.cpu_price(d).set_index("tool"), price.cpu_seconds()
    k = "unpopular, 3x3 pixels"
    assert c.cpu_hours[k] == pytest.approx((5 * s.loc[k, "30min"] + 4 * s.loc[k, "200s"]) / 3600)
    assert s.loc["TGLC 50x50, 6 workers", "200s"] == pytest.approx(1946.05, abs=0.1)  # the measured S57 total
    if S.OUTFILE.exists():
        m = pd.read_csv(S.OUTFILE)
        pl = price.plan(m)
        assert pl.stars.tolist() == [37, 3, 40] and pl.star_sectors.iloc[-1] == m.n_sectors.sum()
        assert m.tic.is_unique and not set(m.tic) & S.K.forbidden_tics()
        assert m.groupby("group").size().to_dict() == {"lpv": 15, "quiet": 15, "rotator": 10}
        for s in m.sectors.str.split():
            s = list(map(int, s))
            assert 4 <= len(s) <= 6 and s == list(range(s[0], s[0] + len(s))) and len({S.era_of(x) for x in s}) == 1


# --- the overnight run (P112 results) ----------------------------------------------------------------------------------

def test_shared_cadences_drops_only_a_few():
    import evaluate as E
    t = np.arange(100) * 0.02
    a = [dict(sector=1, time=t, flux=t * 1.0)]
    b = [dict(sector=1, time=np.delete(t, 7), flux=np.delete(t, 7) + 1)]
    x, y = E.shared_cadences(a, b)
    assert x[0]["time"].size == 99 and np.allclose(y[0]["flux"] - x[0]["flux"], 1)
    with pytest.raises(ValueError):
        E.shared_cadences(a, [dict(sector=1, time=t[:50], flux=t[:50])])


def test_two_detector_cutout_prefers_real_pixels(tmp_path):
    import fetch_cutouts as F
    good, edge = np.ones((5, 50, 50), np.float32), np.zeros((5, 50, 50), np.float32)
    good[:, :, :1], edge[:, :, :5] = 0, 1
    cov = {}
    for name, cube in (("good", good), ("edge", edge)):
        fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns([fits.Column("FLUX", "2500E", dim="(50,50)", array=cube)])]).writeto(tmp_path / name)
        cov[name] = F.coverage(tmp_path / name)
    assert max(cov, key=cov.get) == "good" and cov["edge"][0] == 0
