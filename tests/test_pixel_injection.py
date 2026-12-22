"""P126: signals injected into made-up cutouts. No data needed; the unpopular adapter is checked with a stand-in package."""
import importlib.util
import json
import sys
import types
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

import pixel_injection as P

G08 = P.GaussianPSF()
TOOLS = Path(__file__).resolve().parents[1] / "tools"


def _load(path):
    spec = importlib.util.spec_from_file_location(path.stem + "_p126", path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = m
    spec.loader.exec_module(m)
    return m


def _cube(n_t=50, n=21, seed=0, dtype=np.float32):
    return np.random.default_rng(seed).normal(100, 5, (n_t, n, n)).astype(dtype)


@pytest.fixture(scope="module")
def spots():
    return P.EvolvingSpots(period=12.0, amplitude=0.02, seed=4, t_start=2000.0, duration=120.0, shear=0.2)


# --- the injected flux ---

def test_injected_flux_is_right_and_input_unchanged():
    cube, t = _cube(), 2000 + np.arange(50) / 48
    before = cube.copy()
    sig = P.Sinusoid(5.0, 0.03, 0.1)
    out, rec = P.inject(t, cube, [P.Star(sig, 10.2, 9.7, tmag=11.0)], G08, zero_point=P.PILOT_TMAG10_E_PER_S)
    np.testing.assert_array_equal(cube, before)
    assert out.dtype == np.float32
    added = (out.astype(float) - cube).sum(axis=(1, 2))
    np.testing.assert_allclose(added, 15000 * 10 ** -0.4 * sig(t), atol=0.01)
    assert rec["stars"][0]["light_on_cutout"] == pytest.approx(1, abs=1e-9)


def test_neighbours_unchanged():
    cube, t = _cube(), np.arange(50.0)
    out, _ = P.inject(t, cube, [P.Star(P.Sinusoid(5.0, 0.03), 10, 10, 11.0)], G08)
    r, c = np.indices(cube.shape[1:])
    far = np.hypot(r - 10, c - 10) > 7  # beyond 8 sigma nothing survives float32 rounding
    np.testing.assert_array_equal(out[:, far], cube[:, far])
    assert (out[1, 9:12, 9:12] != cube[1, 9:12, 9:12]).all()


def test_several_stars_add_up_and_edge_light_is_lost():
    cube, t = np.full((5, 15, 15), 50.0), np.arange(5.0)
    a, b = P.Star(lambda x: 0.01 + 0 * x, 7, 7, 10.0, "a"), P.Star(P.Sinusoid(3.0, 0.02), 0, 5, 11.0, "b")
    both, rec = P.inject(t, cube, [a, b], G08)
    one, two = (P.inject(t, cube, [s], G08)[0] for s in (a, b))
    np.testing.assert_allclose(both - cube, (one - cube) + (two - cube), atol=1e-9)
    assert rec["stars"][1]["light_on_cutout"] == pytest.approx(0.734, abs=0.001)  # Phi(0.5 / 0.8): the rest falls off the edge
    assert [s["label"] for s in rec["stars"]] == ["a", "b"]
    P.inject(t, cube, [P.Star(P.Sinusoid(3.0, 0.02), -1.0, 5, 11.0)], G08)  # just outside: its wing still counts
    with pytest.raises(ValueError, match="no light"):
        P.inject(t, cube, [P.Star(P.Sinusoid(3.0, 0.02), 40, 5, 11.0)], G08)


def test_nan_times_and_pixels():
    cube, t = _cube(6), np.array([1, 2, np.nan, 4, 5, np.nan])
    cube[1, 10, 10] = np.nan
    for sig in (P.Sinusoid(5.0, 0.03), P.Tabulated([0, 10], [0, 0.1], "ramp")):
        out, rec = P.inject(t, cube, [P.Star(sig, 10, 10, 10.0)], G08)
        np.testing.assert_array_equal(out[[2, 5]], cube[[2, 5]])
        assert np.isnan(out[1, 10, 10]) and np.isfinite(out).sum() == cube.size - 1
        assert (rec["n_cadences"], rec["n_injected"]) == (6, 4)


def test_long_cutouts_are_not_split_visibly(monkeypatch):
    cube, t = _cube(25), np.arange(25.0)
    s = [P.Star(P.Sinusoid(5.0, 0.03), 10, 10, 10.0)]
    whole = P.inject(t, cube, s, G08)[0]
    monkeypatch.setattr(P, "_CHUNK", 7)
    np.testing.assert_array_equal(P.inject(t, cube, s, G08)[0], whole)


def test_bad_input_is_refused():
    t, s = np.arange(5.0), [P.Star(P.Sinusoid(5.0, 0.03), 10, 10, 10.0)]
    with pytest.raises(ValueError, match="floating"):
        P.inject(t, np.ones((5, 21, 21), int), s, G08)
    with pytest.raises(ValueError, match="need time"):
        P.inject(t, np.ones((4, 21, 21)), s, G08)
    with pytest.raises(ValueError, match="finite value per time"):
        P.inject(t, np.ones((5, 21, 21)), [P.Star(lambda x: x * np.nan, 10, 10, 10.0)], G08)


# --- signals ---

def test_same_signal_in_every_sector_and_cadence(spots):
    """Injecting two sectors of different cadence separately gives the values of one continuous signal."""
    for sig in (P.Sinusoid(60.0, 0.02), spots, P.Tabulated(np.linspace(1990, 2130, 5000), np.sin(np.linspace(0, 9, 5000)), "x")):
        t1, t2 = np.arange(2001, 2026, 1 / 48), np.arange(2028, 2053, 200 / 86400)
        both = sig(np.concatenate([t1, t2]))
        got = []
        for t in (t1, t2):
            out, _ = P.inject(t, np.zeros((t.size, 11, 11)), [P.Star(sig, 5, 5, 10.0)], G08, zero_point=P.PILOT_TMAG10_E_PER_S)
            got.append(out.sum(axis=(1, 2)) / 15000)
        np.testing.assert_allclose(np.concatenate(got), both, atol=1e-6)
        gap = sig(np.linspace(t1[-1], t2[0], 400))
        assert np.abs(np.diff(gap)).max() < 0.05 * np.ptp(both)  # no step at the break


def test_spots_scale_window_and_unsorted_times(spots):
    f = spots(np.linspace(2000, 2120, 20001))
    assert np.ptp(f) / 2 == pytest.approx(0.02, rel=0.01) and abs(f.mean()) < 2e-4
    t = np.array([2050.0, np.nan, 2003.0, 2090.0])
    np.testing.assert_allclose(spots(t)[[0, 2, 3]], [spots([x])[0] for x in (2050.0, 2003.0, 2090.0)])
    with pytest.raises(ValueError, match="outside"):
        spots([2121.0])
    other = P.EvolvingSpots(period=12.0, amplitude=0.02, seed=5, t_start=2000.0, duration=120.0)
    assert np.abs(other([2050.0, 2060.0]) - spots([2050.0, 2060.0])).max() > 1e-4


def test_exposure_smears_fast_signals_only():
    t, dt = np.arange(0, 2, 1 / 48), 1 / 48
    for period, loss in ((0.1, np.sinc(dt / 0.1)), (20.0, 1.0)):
        s = P.Sinusoid(period, 1.0)
        np.testing.assert_allclose(P._sample(s, t, dt), loss * s(t), atol=2e-3)


# --- star images ---

def test_grid_psf_reproduces_the_gaussian_it_was_made_from():
    over, half = 10, 5
    off = np.arange(-half * over, half * over + 1) / over
    g = P.GaussianPSF(0.8)
    one = np.array([g((1, 1), -x, 0.0)[0, 0] for x in off])
    grid = P.GridPSF(np.outer(one, one), over, "test")
    for rc in ((10.0, 10.0), (10.37, 9.61), (0.2, 19.8)):
        np.testing.assert_allclose(grid((21, 21), *rc), g((21, 21), *rc), atol=1e-3)
    skew = np.zeros((11, 11))
    skew[5, 7] = 1.0  # all light one pixel to the right of the star
    im = P.GridPSF(skew, 2)((9, 9), 4, 4)
    assert im[4, 5] == 1 and im.sum() == 1


def test_tglc_epsf_reader(tmp_path):
    n = 5 * 2 + 1
    e = np.zeros((3, n * n + 3))
    e[:, 5 * n + 7] = [1.0, 2.0, np.nan]
    e[:, -3:] = 99
    np.savez(tmp_path / "epsf.npz", e_psf=e, metadata=json.dumps(dict(psf_size=5, factor=2)))
    im = P.GridPSF.from_tglc(tmp_path / "epsf.npz")((9, 9), 4, 4)
    assert im[4, 5] == 1 and im.sum() == 1


def _prf_files(root, place):
    """MAST's layout, 25 places; ``place(row, col)`` gives the (row, col) shift in pixels of a sharp PRF."""
    d = root / "start_s0004" / "cam4_ccd2"
    d.mkdir(parents=True)
    x = (np.arange(117) - 58) / 9
    for r in (1, 513, 1025, 1536, 2048):
        for c in (45, 557, 1069, 1580, 2092):
            dr, dc = place(r, c)
            h = fits.PrimaryHDU(np.exp(-((x[:, None] - dr) ** 2 + (x[None] - dc) ** 2) / 2 / 0.6 ** 2))
            h.header.update(CCD_RREF=float(r), CCD_CREF=float(c), NSAMP=9.0)
            h.writeto(d / f"tess2019-prf-4-2-row{r:04d}-col{c:04d}.fits")
    fits.PrimaryHDU(np.zeros((3, 3))).writeto(d / "tess2019-prf-phot-4-2-row0001-col0045.fits")  # MAST has strays like this one


def _centroid(im):
    return tuple((im * i).sum() / im.sum() for i in np.indices(im.shape))


def test_tess_prf_orientation_and_place_on_the_ccd(tmp_path, monkeypatch):
    _prf_files(tmp_path, lambda r, c: (r / 2048, -c / 2092))  # light leans up with CCD row and left with CCD column
    psf = P.TessPRF(27, 4, 2, (1000.0, 1500.0), tmp_path)
    for row, col in ((20.0, 20.0), (21.3, 18.6)):
        im = psf((41, 41), row, col)
        assert im.sum() == pytest.approx(1)
        assert _centroid(im) == pytest.approx((row + (1000 + row) / 2048, col - (1500 + col) / 2092), abs=0.01)
    edge = P.TessPRF(27, 4, 2, (-500.0, 2200.0), tmp_path)((41, 41), 20, 20)  # off the grid: nearest place, no extrapolation
    assert _centroid(edge) == pytest.approx((20 + 1 / 2048, 19), abs=0.01)
    _, rec = P.inject([1.0], np.zeros((1, 41, 41)), [P.Star(P.Sinusoid(3.0, 0.1), 20, 20, 10.0)], psf)
    assert rec["psf"]["kind"] == "tess_prf" and rec["psf"]["corner_row"] == 1000
    with pytest.raises(FileNotFoundError):  # sectors 1-3 have their own set
        P.TessPRF(3, 4, 2, (1000.0, 1500.0), tmp_path)
    src = _tesscut(tmp_path / "tess-s0027-4-2_100.0_-30.0_9x9_astrocut.fits")
    with pytest.raises(ValueError, match="which CCD"):
        P.TessPRF.for_cutout(P.read_cutout(src))
    with fits.open(src, mode="update") as h:
        h[0].header.update(CAMERA=4, CCD=2)
        h[1].header.update({"1CRV4P": 600, "2CRV4P": 300})
    monkeypatch.setenv("TESS_PRF_ROOT", str(tmp_path))
    got = P.TessPRF.for_cutout(P.read_cutout(src, crop=5))
    assert (got.camera, got.ccd, got.corner) == (4, 2, (302.0, 602.0))
    star = [P.Star(P.Sinusoid(5.0, 0.02), 4, 4, 11.0)]
    cut = P.read_cutout(src)
    default, named = P.with_injection(cut, star), P.with_injection(cut, star, P.TessPRF.for_cutout(cut))
    np.testing.assert_array_equal(default.flux, named.flux)  # the default is the real PRF
    assert default.record["psf"]["kind"] == "tess_prf" and default.record == named.record
    monkeypatch.setenv("TESS_PRF_ROOT", str(tmp_path / "nowhere"))
    with pytest.raises(FileNotFoundError, match="GaussianPSF"):  # never a silent fallback
        P.with_injection(cut, star)
    with pytest.raises(ValueError, match="give a PRF"):
        P.inject(cut.time, cut.flux, star)


# --- records and files ---

def _tesscut(path, n_t=12, n=9):
    """A file laid out like TESScut's."""
    cube, dim = _cube(n_t, n), f"({n},{n})"
    t = 2000 + np.arange(n_t) / 48
    t[3] = np.nan
    c = fits.Column
    tab = fits.BinTableHDU.from_columns([
        c("TIME", "D", array=t), c("CADENCENO", "J", array=np.arange(n_t)), c("RAW_CNTS", f"{n * n}J", dim=dim, null=-1, array=np.full((n_t, n, n), -1, np.int32)),
        c("FLUX", f"{n * n}E", dim=dim, unit="e-/s", array=cube), c("FLUX_ERR", f"{n * n}E", dim=dim, array=np.ones_like(cube)),
        c("QUALITY", "J", array=np.arange(n_t) % 5 // 4), c("FFI_FILE", "8A", array=["ffi"] * n_t)], name="PIXELS")
    ap = fits.ImageHDU(np.ones((n, n), np.int32), name="APERTURE")
    ap.header.update(CTYPE1="RA---TAN", CTYPE2="DEC--TAN", CRPIX1=5.0, CRPIX2=5.0, CRVAL1=100.0, CRVAL2=-30.0, CDELT1=-0.00583, CDELT2=0.00583)
    pri = fits.PrimaryHDU()
    pri.header["SECTOR"] = 27
    fits.HDUList([pri, tab, ap]).writeto(path, checksum=True)
    return path


def test_fits_round_trip(tmp_path):
    src = _tesscut(tmp_path / "tess-s0027-4-1_100.0_-30.0_9x9_astrocut.fits")
    raw = src.read_bytes()
    cut = P.read_cutout(src)
    assert cut.sector == 27 and cut.pixel_of(100.0, -30.0) == pytest.approx((4, 4), abs=1e-6)
    inj = P.with_injection(cut, [P.Star(P.Sinusoid(5.0, 0.02), 4, 4, 11.0, "target")], G08)
    assert cut.record is None
    dst = P.write_injected_fits(src, tmp_path / "out", inj)
    assert dst.name == src.name and src.read_bytes() == raw and [p.name for p in dst.parent.iterdir()] == [src.name]
    with fits.open(src) as a, fits.open(dst, checksum=True) as b:
        assert [h.name for h in b] == [h.name for h in a] + ["INJECTION"] and b[0].header["INJECTED"] is True
        assert a[1].columns.formats == b[1].columns.formats and a[1].columns.dims == b[1].columns.dims
        for name in a[1].columns.names:
            if name != "FLUX":
                np.testing.assert_array_equal(a[1].data[name], b[1].data[name])
        np.testing.assert_array_equal(a[2].data, b[2].data)
        for k in (0, 1, 2):
            skip = {"CHECKSUM", "DATASUM", "INJECTED"}
            assert {x: v for x, v in a[k].header.items() if x not in skip} == {x: v for x, v in b[k].header.items() if x not in skip}
    back = P.read_cutout(dst)
    np.testing.assert_array_equal(back.flux, inj.flux)
    assert P.read_fits_record(dst) == inj.record and P.read_fits_record(src) is None
    with pytest.raises(ValueError, match="overwrite"):
        P.write_injected_fits(src, tmp_path, inj)
    small = P.with_injection(P.read_cutout(src, crop=5), [P.Star(P.Sinusoid(5.0, 0.02), 2, 2, 11.0)], G08)
    with pytest.raises(ValueError, match="cropped"):
        P.write_injected_fits(src, tmp_path / "out", small)
    with pytest.raises(ValueError, match="already holds"):
        P.with_injection(inj, [P.Star(P.Sinusoid(5.0, 0.02), 4, 4, 11.0)], G08)


def test_signal_can_be_rebuilt_from_the_record(tmp_path, spots):
    from spot_sim import SpotSet
    hand = P.EvolvingSpots(8.0, 0.01, None, 2000.0, 60.0, spots=SpotSet([0.2], [1.0], [30.0], [0.01], [20.0], [30.0]))
    t = np.linspace(2001, 2059, 300)
    for sig in (P.Sinusoid(30.0, 0.02, 0.25), spots, hand):
        _, rec = P.inject(t, np.zeros((300, 9, 9)), [P.Star(sig, 4, 4, 12.0)], G08)
        lc = P.LightCurves(27, t, dict(x=np.arange(300)), dict(pipeline="none"), rec)
        lc.save(tmp_path / "lc.npz")
        back = P.LightCurves.load(tmp_path / "lc.npz")
        assert back.record == rec and back.sector == 27
        np.testing.assert_allclose(P.signal_from_record(back.record["stars"][0]["signal"])(t), sig(t), atol=1e-12)
    P.LightCurves(27, t, {}, {}).save(tmp_path / "none.npz")
    assert P.LightCurves.load(tmp_path / "none.npz").record is None
    _, rec = P.inject(t, np.zeros((300, 9, 9)), [P.Star(np.sin, 4, 4, 12.0)], G08)
    with pytest.raises(ValueError, match="can't be rebuilt"):
        P.signal_from_record(rec["stars"][0]["signal"])
    changed = spots.describe() | dict(spots_sha="0")
    with pytest.raises(ValueError, match="generator has changed"):
        P.signal_from_record(changed)


# --- what survived ---

def _reduce(signal, correct, n_sec=5):
    rng = np.random.default_rng(1)
    out = []
    for k in range(n_sec):
        t = 2000 + 27.4 * k + np.arange(0, 25, 1 / 48)
        cube = 100 + 6000 * P.GaussianPSF()((15, 15), 7, 7)[None] + rng.normal(0, 1, (t.size, 15, 15))
        if signal is not None:
            cube, _ = P.inject(t, cube, [P.Star(signal, 7, 7, 11.0)], G08)
        f = cube[:, 6:9, 6:9].sum(axis=(1, 2)) - 900
        out.append(dict(sector=k, time=t, flux=correct(f)))
    return out


def test_survival_separates_within_from_between(spots):
    sig = P.Sinusoid(60.0, 0.02)
    keep, level = (lambda f: f), (lambda f: f / np.median(f) * 5000)
    plain = (_reduce(sig, keep), _reduce(None, keep))
    whole = P.survival(*plain, sig, plain)
    assert whole["kept_within"] == whole["kept_between"] == 1 and 0.8 < whole["within"] < 1.1
    lost = P.survival(_reduce(sig, level), _reduce(None, level), sig, plain)
    assert lost["kept_within"] == pytest.approx(1, abs=0.05) and abs(lost["kept_between"]) < 0.25
    assert len(lost["within_by_sector"]) == 5
    a, b = _reduce(spots, keep, 4), _reduce(None, keep, 4)
    assert P.survival(a, b, spots)["within"] == pytest.approx(whole["within"], abs=0.02)
    a[2] = {k: v[3:] if k != "sector" else v for k, v in a[2].items()}
    assert P.survival(a, b, spots, max_lost=3)["within"] == pytest.approx(whole["within"], abs=0.02)
    for lost_ok in (0, 2):
        with pytest.raises(ValueError, match="different cadences"):
            P.survival(a, b, spots, max_lost=lost_ok)


def test_paired_between_ignores_steps_inside_a_sector():
    """Nothing is removed here, so ``between`` must equal ``within``; an orbit-long step of 5 per cent, which real apertures show, upsets the medians only."""
    sig, a, b = P.Sinusoid(60.0, 0.02), [], []
    for k in range(5):
        t = 2000 + 27.4 * k + np.arange(0, 25, 1 / 48)
        f = 1 + 0.05 * (t - t[0] > 12.5 + (-1) ** k * 0.5) * (-1) ** k
        b.append(dict(sector=k, time=t, flux=f))
        a.append(dict(sector=k, time=t, flux=f + 0.9 * sig(t)))
    s = P.survival(a, b, sig)
    assert s["between_paired"] == pytest.approx(s["within"], rel=0.01)
    assert abs(s["between"] / s["within"] - 1) > 0.1


def test_between_is_nan_when_sector_levels_do_not_differ():
    sig = P.Sinusoid(5.0, 0.02)
    s = P.survival(_reduce(sig, lambda f: f), _reduce(None, lambda f: f), sig)
    assert np.isnan(s["between"]) and np.isnan(s["between_paired"]) and s["within"] > 0.8


# --- same as the pilot, until the pilot moves onto this module ---

@pytest.mark.skipif(not (TOOLS / "lc_pilot" / "measure.py").exists(), reason="pilot code not here")
def test_same_numbers_as_the_pilot():
    M = _load(TOOLS / "lc_pilot" / "measure.py")
    cube, t = _cube(), 2000 + np.arange(50) / 48
    t[7] = np.nan
    new, _ = P.inject(t, cube, [P.Star(P.Sinusoid(30.0, 0.02, 0.25), 10.21, 9.68, 12.4)], G08, zero_point=P.PILOT_TMAG10_E_PER_S)
    np.testing.assert_array_equal(new, M.inject_cube(cube, t, M.slow_signal(t, 30.0, 0.02, 0.25), 12.4, 10.21, 9.68))
    sig = P.Sinusoid(60.0, 0.02)
    a, b = _reduce(sig, lambda f: f / 5000), _reduce(None, lambda f: f / 5000)
    x, y = P.transfer(a, b, sig), M.transfer(a, b, sig)
    assert {k: x[k] for k in y} == y


def test_default_brightness_is_the_measured_one():
    t = np.arange(4.0)
    _, rec = P.inject(t, np.zeros((4, 9, 9)), [P.Star(P.Sinusoid(5.0, 0.02), 4, 4, 10.0)], G08)
    assert rec["zero_point_tmag10"] == rec["stars"][0]["flux_e_per_s"] == P.star_flux(10.0) == 16300


# --- the unpopular adapter, with a stand-in package ---

def test_unpopular_adapter_serves_injected_pixels(tmp_path, monkeypatch):
    before = list(sys.path)
    A = _load(TOOLS / "injection" / "unpopular_adapter.py")
    assert sys.path == before
    real = types.SimpleNamespace(open=None)
    cd = types.ModuleType("unpopular.cutout_data")
    cd.fits = real
    pkg = types.ModuleType("unpopular")
    pkg.cutout_data = cd

    class Source:
        def __init__(self, name, **k):
            with cd.fits.open(name) as h:
                d = h[1].data
                ok = d["QUALITY"] == 0
                self.time, self.f = d["TIME"][ok], d["FLUX"][ok]
                d["FLUX"] -= 1e6  # the package changes what it is given

        def set_aperture(self, rowlims, collims):
            self.sl = slice(rowlims[0], rowlims[1] + 1), slice(collims[0], collims[1] + 1)

        def get_aperture_lc(self, data_type, verbose):
            return self.f[:, self.sl[0], self.sl[1]].sum(axis=(1, 2))
        add_cpm_model = add_poly_model = set_regs = holdout_fit_predict = lambda self, *a, **k: None
    pkg.Source = Source
    monkeypatch.setitem(sys.modules, "unpopular", pkg)
    monkeypatch.setitem(sys.modules, "unpopular.cutout_data", cd)
    cut = P.read_cutout(_tesscut(tmp_path / "tess-s0027-4-1_100.0_-30.0_9x9_astrocut.fits"))
    keep = cut.flux.copy()
    inj = P.with_injection(cut, [P.Star(P.Sinusoid(5.0, 0.02), 4, 4, 11.0)], G08)
    got = A.Unpopular().extract(inj, 4.2, 3.9)
    ok = cut.quality == 0
    np.testing.assert_allclose(got.flux["raw3"], inj.flux[ok, 3:6, 3:6].sum(axis=(1, 2)), rtol=1e-6)
    assert set(got.flux) == {"cpm1", "cpm3", "poly3", "raw1", "raw3"} and got.record == inj.record and got.sector == 27
    np.testing.assert_array_equal(cut.flux, keep)
    assert cd.fits is real  # put back
    with pytest.raises(ValueError, match="leaves the cutout"):
        A.Unpopular().extract(inj, 0, 4)
