"""spot_sim: the light curve formula matches butterpy and fleck, and the truths are what they claim."""
import numpy as np
import pytest

import spot_sim as ss
from synthetic import spot_signal

P, SHEAR, INCL = 10.0, 0.3, 70.0


def _spots(n=12, seed=0):
    rng = np.random.default_rng(seed)
    return ss.SpotSet(np.radians(rng.uniform(-50, 50, n)), rng.uniform(0, 2 * np.pi, n), rng.uniform(-10, 80, n),
                      rng.uniform(1e-4, 1e-3, n), 4.0, 30.0)


def _one(lat_deg=0.0, lon=0.0, **kw):
    a = dict(t_peak=0.0, area=1e-3, tau_grow=np.inf, tau_decay=np.inf)
    a.update(kw)
    return ss.SpotSet(np.radians(np.atleast_1d(lat_deg)), np.atleast_1d(lon), **a)


def test_flux_matches_butterpy_formula():
    Surface = pytest.importorskip("butterpy").Surface
    t, sp, s = np.arange(0, 100, 1 / 48), _spots(), Surface()
    s.lat, s.lon, s.tmax, s.amax = sp.lat, sp.lon0, sp.t_peak, sp.area
    s.inclination, s.omega, s.shear = np.radians(INCL), 2 * np.pi / (P * 86400), SHEAR
    s.tau_emerge, s.tau_decay = 4.0, 30.0
    from butterpy.utils.diffrot import sin2
    from butterpy.utils.spotevol import gaussian_spots
    s.diffrot_func, s.spot_func = sin2, gaussian_spots
    ref = sum(s.calc_i(t, i) for i in range(len(sp)))
    assert np.max(np.abs(ss.spot_flux(sp, t, P, SHEAR, INCL) - ref)) < 1e-9 * np.ptp(ref)


@pytest.mark.parametrize("ld", [(0.0, 0.0), (0.4, 0.2)])
def test_flux_matches_fleck(ld):
    fleck = pytest.importorskip("fleck")
    import astropy.units as u
    t, sp = np.arange(0, 60, 1 / 12), _spots()
    lon = 2 * np.pi * ss.spot_frequency(sp.lat, P, SHEAR) * t[:, None] + sp.lon0
    radius = np.sqrt(np.array([sp.area_at(k, t) for k in range(len(sp))]).T)
    star = fleck.Star(spot_contrast=0.0, u_ld=list(ld), phases=np.zeros(len(t)) * u.rad)
    ref = star.light_curve(lon[:, :, None] * u.rad, np.broadcast_to(sp.lat[None, :, None], lon.shape + (1,)) * u.rad,
                           radius[:, :, None], INCL * u.deg)[:, 0] - 1
    assert np.max(np.abs(ss.spot_flux(sp, t, P, SHEAR, INCL, ld) - ref)) < 1e-9 * np.ptp(ref)


def test_synthetic_spots_reproduce_spot_signal():
    """The converted spots give spot_signal's own light curve, up to its rescaling and a one-spot-area unit."""
    duration, decay_rot, seed = 200.0, 3.0, 4
    sp = ss.synthetic_spots(P, duration, seed, SHEAR, decay_rot)
    pad = 3 * P * decay_rot
    grid = np.arange(0, duration + 2 * pad + 0.01, 0.25)
    ref, _ = spot_signal(grid, P, np.random.default_rng(seed), n_spots=len(sp), shear=SHEAR, inclination_deg=INCL,
                         spot_lifetime_days=P * decay_rot / np.sqrt(2), minlat_deg=10, maxlat_deg=40)
    mine = ss.spot_flux(sp, grid - pad, P, SHEAR, INCL)
    assert np.corrcoef(mine, ref)[0, 1] > 1 - 1e-9


def test_visible_period_of_a_single_spot_is_its_own_period():
    t = np.arange(0, 100, 0.02)
    v = ss.visible_spot_period(_one(45.0), t, P, 0.5, 80.0)
    expect = P / (1 - 0.5 * 0.5)
    assert v["p_visible"] == pytest.approx(expect)
    assert (v["p_visible_lo"], v["p_visible_hi"]) == pytest.approx((expect, expect))
    assert v["p_visible_spread"] == pytest.approx(0, abs=1e-9)
    assert v["n_spots_eff"] == pytest.approx(1)


def test_visible_period_ignores_spots_in_gaps_and_spots_that_never_set():
    t = np.r_[np.arange(0, 30, 0.02), np.arange(80, 110, 0.02)]
    sp = ss.SpotSet(np.radians([0.0, 40.0]), [0.0, 1.0], [10.0, 55.0], 1e-3, 1.0, 1.0)  # second spot lives in the gap
    assert ss.visible_spot_period(sp, t, P, 0.5, 90.0)["p_visible"] == pytest.approx(P)
    assert np.isnan(ss.visible_spot_period(_one(90.0), t, P, 0.0, 60.0)["p_visible"])  # on the pole: no modulation


def test_visible_period_weights_by_area_squared():
    t = np.arange(0, 400, 0.05)
    sp = _one([0.0, 0.0], [0.0, 1.0], area=np.array([2e-3, 1e-3]))
    assert ss.visible_spot_period(sp, t, P, 0.0, 90.0)["n_spots_eff"] == pytest.approx(1 / (0.8 ** 2 + 0.2 ** 2))


def test_two_opposite_equatorial_spots_repeat_twice_per_rotation():
    t = np.arange(0, 20, 0.01)
    f = ss.spot_flux(_one([0.0, 0.0], [0.0, np.pi]), t, P)
    half = int(round(P / 2 / 0.01))
    assert np.max(np.abs(f[half:] - f[:-half])) < 1e-12


@pytest.mark.parametrize("butterfly", [False, True])
def test_butterpy_spots_reproducible_and_leaves_global_rng_alone(butterfly):
    pytest.importorskip("butterpy")
    np.random.seed(123)
    before = np.random.get_state()[1].copy()
    a = ss.butterpy_spots(5.0, 100.0, seed=7, decay_rot=2, butterfly=butterfly)
    b = ss.butterpy_spots(5.0, 100.0, seed=7, decay_rot=2, butterfly=butterfly)
    c = ss.butterpy_spots(5.0, 100.0, seed=8, decay_rot=2, butterfly=butterfly)
    assert np.array_equal(np.random.get_state()[1], before)
    assert np.array_equal(a.lon0, b.lon0) and np.array_equal(a.t_peak, b.t_peak)
    assert len(a) != len(c) or not np.array_equal(a.lon0, c.lon0)


def test_steady_emergence_is_steady_and_fills_the_latitude_band():
    pytest.importorskip("butterpy")
    sp = ss.butterpy_spots(10.0, 1500.0, seed=1, decay_rot=1, minlat_deg=10, maxlat_deg=40)
    inside = (sp.t_peak > 0) & (sp.t_peak < 1500)
    counts = np.histogram(sp.t_peak[inside], bins=6, range=(0, 1500))[0]
    assert counts.min() > 0.85 * counts.mean()
    lat = np.abs(np.degrees(sp.lat))
    assert lat.min() >= 9.99 and lat.max() <= 40.01
    thirds = np.histogram(lat, bins=3, range=(10, 40))[0]
    assert thirds.min() > 0.5 * thirds.max()


def test_population_does_not_thin_out_at_either_edge():
    pytest.importorskip("butterpy")
    t = np.linspace(0, 360, 13)
    total = np.zeros_like(t)
    for seed in range(12):
        sp = ss.butterpy_spots(10.0, 360.0, seed=seed, decay_rot=5)
        total += sum(sp.area_at(k, t) for k in range(len(sp)))
    assert total.min() > 0.75 * total.mean()


def test_spots_present_counts_equal_and_faded_spots():
    t = np.arange(0, 100, 0.1)
    assert ss.spots_present(_one([0.0, 0.0, 0.0], [0.0, 1.0, 2.0]), t) == pytest.approx(3)
    assert ss.spots_present(ss.SpotSet(np.zeros(1), 0.0, -500.0, 1e-3, 1.0, 1.0), t) == 0.0  # long gone


@pytest.mark.parametrize("make", [ss.butterpy_spots, ss.synthetic_spots])
@pytest.mark.parametrize("butterfly", [False, True])
def test_spot_count_does_not_depend_on_period_or_lifetime(make, butterfly):
    """The physics Rae asked for: a slow rotator has no more spots at once than a fast one."""
    pytest.importorskip("butterpy")
    if butterfly and make is ss.synthetic_spots:
        pytest.skip("synthetic has no butterfly pattern")
    kw = dict(butterfly=True) if butterfly else {}
    for P, decay_rot in ((0.3, 5), (5, 0.5), (40, 5), (40, 10)):
        counts, span = [], 3 * P * decay_rot + 10  # a few spot lifetimes
        t = np.linspace(0, span, 60)
        for seed in range(5):
            sp = make(P, span, seed, decay_rot=decay_rot, spots_at_once=20, **kw)
            counts.append(sum(sp.area_at(k, t).sum() / sp.area[k] for k in range(len(sp))) / len(t))
        assert np.mean(counts) == pytest.approx(20, rel=0.2), (P, decay_rot)


def test_covering_fraction_of_a_known_spot():
    """A half-dark spot of radius 0.1 stellar radii covers pi 0.1^2 / (4 pi) of the sphere."""
    sp = _one(area=0.5 * 0.1 ** 2)
    assert ss.covering_fraction(sp, np.arange(3.0), contrast=0.5) == pytest.approx(0.1 ** 2 / 4)


def test_covering_fraction_does_not_depend_on_period():
    pytest.importorskip("butterpy")
    cover = [np.mean([ss.covering_fraction(ss.butterpy_spots(P, 15 * P, s), np.linspace(0, 15 * P, 40)).mean()
                      for s in range(8)]) for P in (0.3, 5.0, 40.0)]
    assert max(cover) < 1.35 * min(cover) and max(cover) < 0.01


def test_cap_fraction():
    assert ss.cap_fraction(90.0) == pytest.approx(0.5)
    assert ss.cap_fraction(2.0) == pytest.approx(3.0e-4, rel=0.02)


def test_random_spots_cover_what_they_should_where_they_should():
    """spots_at_once x spot_fraction of the surface, in both hemispheres, inside the latitude band, at any period."""
    for P in (0.3, 40.0):
        sp = ss.random_spots(P, 100.0, 1, decay_days=30.0, spots_at_once=400, spot_fraction=5e-4,
                             minlat_deg=50.0, maxlat_deg=80.0)
        assert ss.covering_fraction(sp, np.linspace(0, 100, 30)).mean() == pytest.approx(0.2, rel=0.1)
        lat = np.degrees(sp.lat)
        assert np.all((np.abs(lat) >= 50) & (np.abs(lat) <= 80)) and 0.4 < np.mean(lat > 0) < 0.6
        assert np.all(sp.tau_grow == 6.0)  # max(2 d, decay / 5)



def _ou_rotator(tau, period=10.0, dt=0.25, n=80000, seed=1):
    """A rotation signal whose ACF is exactly exp(-lag / tau) cos(2 pi lag / P): a sinusoid with an OU complex amplitude."""
    rng = np.random.default_rng(seed)
    a = np.exp(-dt / tau)
    e = (rng.normal(size=n) + 1j * rng.normal(size=n)) * np.sqrt(1 - a * a)
    z = np.empty(n, complex)
    z[0] = e[0]
    for i in range(1, n):
        z[i] = a * z[i - 1] + e[i]
    t = np.arange(n) * dt
    return np.real(z * np.exp(2j * np.pi * t / period)), dt


def test_acf_efold_time_recovers_a_known_envelope():
    """Giles' Eq. 2 fit returns the e-folding time of a signal built to have it (within sampling scatter)."""
    for tau in (5.0, 30.0):
        x, dt = _ou_rotator(tau)
        r = ss.acf_efold_time(x, dt, 10.0)
        assert r["ok"] and not r["at_bound"]
        assert r["tau_acf"] == pytest.approx(tau, rel=0.15) and r["p_acf"] == pytest.approx(10.0, rel=0.05)
    assert ss.acf_even(x, 5)[0] == 1.0 and not ss.acf_efold_time(x[:5], dt, 10.0)["ok"]


def test_predicted_tau_acf_scales_with_period_and_grows_with_lifetime():
    """In rotation units the prediction depends only on decay/P and growth/P; it rises with the decay time, and shear
    (spots at different latitudes drifting apart in phase) can only shorten it."""
    a = ss.predicted_tau_acf(10.0, 30.0, 6.0)
    assert ss.predicted_tau_acf(2.0, 6.0, 1.2) == pytest.approx(a / 5, rel=1e-3)
    taus = [ss.predicted_tau_acf(10.0, 10.0 * x, max(2.0, 2.0 * x)) for x in (0.5, 1, 2, 3, 5, 10)]
    assert np.all(np.diff(taus) > 0)
    assert ss.predicted_tau_acf(10.0, 100.0, 20.0, shear=0.3, minlat_deg=0, maxlat_deg=50) < taus[-1]
    assert ss.envelope_acf(2.0, 5.0, np.array([0.0]))[0] == pytest.approx(1.0)


def test_predicted_tau_acf_matches_a_simulated_star():
    """The semi-analytic prediction agrees with Giles' fit on a long butterpy star (no shear, 3 rotations, P = 10 d)."""
    pytest.importorskip("butterpy")
    P, decay = 10.0, 30.0
    s = ss.butterpy_spots(P, 1500.0, 7, decay_rot=3.0, grow_days=6.0)
    t = np.arange(0, 1500.0, P / 60)
    r = ss.acf_efold_time(ss.spot_flux(s, t, P, 0.0, 60.0), P / 60, P)
    assert r["tau_acf"] == pytest.approx(ss.predicted_tau_acf(P, decay, 6.0), rel=0.25)
