"""
spot_sim.py -- noise-free spotted-star light curves with known physics (P77).

Two uses:

- The noise-free experiment's own stars (tools/run_noise_free.py) are for
  *diagnosis only*: they show which failures come from the star or the coverage
  rather than from noise. Never tune thresholds or train on them.
  Design and reasoning: reports/2026-12-14_noise-free-experiment-plan/.
- The module is also the spot generator of the Roman rotator development sets
  romrot_v1 (tools/make_romrot_v1.py, P34) and romrot_v1b (tools/make_romrot_v1b.py,
  P85), development sets like any other: tune on their dev rows, never on their
  holdout. Changing anything here changes their light curves, so both builders'
  `--build --check` must still pass (and tests/test_romrot_v1*.py) after any edit.

A star is a `SpotSet` (a table of spots) plus `spot_flux`, which turns it into
a light curve. Three ways to make a SpotSet:

- `butterpy_spots`  : spots emerged by butterpy (the generator behind SMARTS);
- `synthetic_spots` : spots drawn by our own `synthetic.spot_signal`, a second,
  independent emergence model;
- `SpotSet(...)`    : hand-placed spots.

One flux function serves all three. It is butterpy's formula (small, foreshortened,
non-overlapping spots) in float64, plus optional limb darkening as in fleck.
tests/test_spot_sim.py checks it against both packages.

Times are days with t = 0 at the first observation; angles are radians unless
a name ends in _deg. Shear follows evaluation.latitude_period: positive means
the poles rotate slower.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

ENVELOPE_CUT = 5.0  # a spot is ignored beyond this many growth/decay times: exp(-25) ~ 1e-11 of its peak
STEADY_CYCLE_YEARS = 1.0e5  # see butterpy_spots
SPOT_CONTRAST = 0.5  # assumed darkness of a spot (1 = black); only converts areas to covering fractions
MEDIAN_AREA = 1e-4  # area x contrast of the median spot, as a fraction of the disk (butterpy's default)
SPOTS_AT_ONCE = 20.0  # standard star: mean number of spots present at any moment, at every rotation period


@dataclass
class SpotSet:
    """Spots on one star. All arrays have one entry per spot.

    lat : latitude. lon0 : longitude at t = 0 (0 = facing us).
    t_peak : time of maximum area (may be negative or past the last observation).
    area : peak area x contrast, as a fraction of the disk.
    tau_grow, tau_decay : e-folding times of the Gaussian growth and decay,
        exp(-((t - t_peak) / tau)^2); np.inf gives a spot that never changes.
    """
    lat: np.ndarray
    lon0: np.ndarray
    t_peak: np.ndarray
    area: np.ndarray
    tau_grow: np.ndarray
    tau_decay: np.ndarray

    def __post_init__(self):
        n = np.size(self.lat)
        for name in ("lat", "lon0", "t_peak", "area", "tau_grow", "tau_decay"):
            setattr(self, name, np.broadcast_to(np.asarray(getattr(self, name), dtype=float), (n,)).copy())

    def __len__(self):
        return len(self.lat)

    def area_at(self, k: int, t: np.ndarray) -> np.ndarray:
        """Area of spot k at times t."""
        dt = np.asarray(t, dtype=float) - self.t_peak[k]
        return self.area[k] * np.exp(-(dt / np.where(dt < 0, self.tau_grow[k], self.tau_decay[k])) ** 2)

    def alive(self, k: int, t: np.ndarray) -> slice:
        """Index range of the sorted times t where spot k is not negligible."""
        lo = self.t_peak[k] - ENVELOPE_CUT * self.tau_grow[k]
        hi = self.t_peak[k] + ENVELOPE_CUT * self.tau_decay[k]
        return slice(*np.searchsorted(t, [lo, hi], side="left"))


def smarts_growth_days(period: float, decay_rot: float) -> float:
    """Spot growth time used for SMARTS: max(2 d, decay time / 5) (docs/SMARTS_REFERENCE.md).

    butterpy 1.1.0's own rule is min(2 d, decay time / 10).
    """
    return max(2.0, period * decay_rot / 5.0)


def spot_frequency(lat, p_eq: float, shear: float) -> np.ndarray:
    """Rotation frequency (cycles/day) at latitude lat: (1 - shear sin^2 lat) / p_eq."""
    return (1.0 - shear * np.sin(np.asarray(lat, dtype=float)) ** 2) / p_eq


def _cos_angle(lat, phase, incl):
    """Cosine of the angle between the spot's normal and the line of sight (negative = far side)."""
    return np.cos(incl) * np.sin(lat) + np.sin(incl) * np.cos(lat) * np.cos(phase)


def spot_flux(spots: SpotSet, t: np.ndarray, p_eq: float, shear: float = 0.0, incl_deg: float = 90.0,
              limb_darkening: tuple = (0.0, 0.0)) -> np.ndarray:
    """Relative flux change (<= 0) caused by the spots at sorted times t (float64).

    Parameters
    ----------
    spots : the star's spots. t : sorted times, days.
    p_eq : equatorial period, days. shear : see module docstring.
    incl_deg : inclination (90 = equator-on).
    limb_darkening : quadratic (u1, u2). (0, 0) reproduces butterpy; other
        values reproduce fleck, including its normalization.

    Returns
    -------
    np.ndarray, same shape as t.
    """
    t = np.asarray(t, dtype=float)
    out = np.zeros_like(t)
    incl = np.radians(incl_deg)
    u1, u2 = limb_darkening
    norm = 1.0 - u1 / 3.0 - u2 / 6.0
    freq = spot_frequency(spots.lat, p_eq, shear)
    for k in range(len(spots)):
        sl = spots.alive(k, t)
        if sl.start >= sl.stop:
            continue
        tk = t[sl]
        mu = np.clip(_cos_angle(spots.lat[k], 2 * np.pi * freq[k] * tk + spots.lon0[k], incl), 0.0, None)
        dim = mu * (1.0 - u1 * (1.0 - mu) - u2 * (1.0 - mu) ** 2) / norm
        out[sl] -= spots.area_at(k, tk) * dim
    return out


def visible_spot_period(spots: SpotSet, t_obs: np.ndarray, p_eq: float, shear: float, incl_deg: float,
                        range_frac: float = 0.90) -> dict:
    """The period carried by the visible spots, from the simulation inputs (no period search).

    Spot k rotates at a known frequency f_k. Its weight is the power it adds to
    the rotational signal at the observed times: sum over t_obs of area_k(t)^2,
    times the variance of its foreshortening over one full rotation. A spot that
    lives in a gap, or never sets nor rises, counts for little or nothing, and
    growth or decay alone adds no weight.

    This says where the modulating spots are. It does not model how their signals
    interfere, so a real light curve's apparent period can differ even without shear.

    Parameters
    ----------
    t_obs : observed (non-gap) times, sorted, days.
    range_frac : central fraction of the weight bracketed by (p_lo, p_hi).

    Returns
    -------
    dict with p_visible (1 / weighted mean frequency), p_visible_lo, p_visible_hi,
    p_visible_spread (weighted std of frequency / mean), n_spots_eff (effective
    number of contributing spots, 1 / sum w^2). All NaN if no spot modulates the flux.
    """
    nan = dict(p_visible=np.nan, p_visible_lo=np.nan, p_visible_hi=np.nan, p_visible_spread=np.nan, n_spots_eff=np.nan)
    t_obs = np.asarray(t_obs, dtype=float)
    phase = np.linspace(0, 2 * np.pi, 720, endpoint=False)
    modulation = np.concatenate([np.empty(0)] + [  # in blocks: some stars have over 100,000 short-lived spots
        np.clip(_cos_angle(spots.lat[i:i + 5000, None], phase, np.radians(incl_deg)), 0.0, None).var(axis=1)
        for i in range(0, len(spots), 5000)])
    w = np.array([np.sum(spots.area_at(k, t_obs[spots.alive(k, t_obs)]) ** 2) for k in range(len(spots))]) * modulation
    if not (len(w) and w.sum() > 1e-25 * len(t_obs)):  # nothing left but round-off
        return nan
    w = w / w.sum()
    f = spot_frequency(spots.lat, p_eq, shear)
    fbar = float(np.sum(w * f))
    if fbar <= 0:
        return nan
    order = np.argsort(-f)  # fastest spots (shortest periods) first
    cum = np.cumsum(w[order])
    tail = (1.0 - range_frac) / 2.0
    i = np.minimum(np.searchsorted(cum, [tail, 1.0 - tail]), len(w) - 1)
    with np.errstate(divide="ignore"):
        lo, hi = 1.0 / np.clip(f[order][i], 0.0, None)
    return dict(p_visible=1.0 / fbar, p_visible_lo=float(lo), p_visible_hi=float(hi),
                p_visible_spread=float(np.sqrt(np.sum(w * (f - fbar) ** 2)) / fbar),
                n_spots_eff=float(1.0 / np.sum(w ** 2)))


def spots_present(spots: SpotSet, t_obs: np.ndarray, n_times: int = 60) -> float:
    """Typical effective number of spots on the star at one moment: mean over time of (sum a)^2 / sum a^2.

    Equal spots count fully; spots that are small or mostly faded count for less, so this
    is lower than the nominal `spots_at_once`.
    """
    t_obs = np.asarray(t_obs, dtype=float)
    if len(spots) == 0 or len(t_obs) == 0:
        return 0.0
    t = t_obs[np.linspace(0, len(t_obs) - 1, min(n_times, len(t_obs))).astype(int)]
    a = np.array([spots.area_at(k, t) for k in range(len(spots))])
    a[a < 1e-6 * spots.area[:, None]] = 0.0
    total, square = a.sum(axis=0), (a ** 2).sum(axis=0)
    return float(np.mean(np.divide(total ** 2, square, out=np.zeros_like(total), where=square > 0)))


def covering_fraction(spots: SpotSet, t: np.ndarray, contrast: float = SPOT_CONTRAST) -> np.ndarray:
    """Fraction of the whole stellar surface covered by spots at sorted times t.

    `SpotSet.area` is contrast x spot area / disk area, and the sphere has 4 times the area of the disk, so each
    spot covers area / (4 contrast) of the surface. Overlaps are counted twice. The contrast is an assumption:
    halving it doubles the covering fraction and leaves the light curve unchanged.
    """
    t = np.asarray(t, dtype=float)
    out = np.zeros_like(t)
    for k in range(len(spots)):
        sl = spots.alive(k, t)
        out[sl] += spots.area_at(k, t[sl])
    return out / (4.0 * contrast)


def emergence_rate(spots_at_once: float, tau_grow: float, tau_decay: float) -> float:
    """Spots per day that keep `spots_at_once` present on average.

    A spot counts as present for the area under its Gaussian envelope, sqrt(pi)/2 x (tau_grow + tau_decay) days.
    A fixed daily rate (SMARTS, butterpy's default) instead lets the count grow with the spot lifetime, and
    so with the rotation period when lifetimes are set in rotations: 0.3 d to 40 d was a factor of 40.
    """
    return spots_at_once / (0.5 * np.sqrt(np.pi) * (tau_grow + tau_decay))


def butterpy_spots(p_eq: float, duration: float, seed: int, shear: float = 0.0, decay_rot: float = 5.0,
                   spots_at_once: float = SPOTS_AT_ONCE, minlat_deg: float = 10.0, maxlat_deg: float = 40.0,
                   butterfly: bool = False, grow_days: float | None = None) -> SpotSet:
    """Emerge spots with butterpy so that a steady population covers 0 <= t <= duration.

    Handles butterpy 1.1.0's quirks (listed in the plan): the star is run for 3
    decay times before t = 0 and 3 growth times after `duration`, so neither
    edge is short of spots; each spot's peak gets a random fraction of a step
    (butterpy uses whole steps); numpy's global generator, which butterpy draws
    from, is seeded and then restored.

    Steady emergence with random latitudes crashes in butterpy (vary_emergence=False,
    butterfly=False), so it is obtained with an extremely long cycle that overlaps the
    previous one by a full cycle: the current cycle sits at its minimum (no spots) and
    the previous one exactly at its maximum, for the whole simulation.

    butterpy emerges at most one spot per latitude strip per step, so raising its activity
    level cannot supply a fast rotator's short-lived spots. We fix the level at a low value and
    instead set how much real time one butterpy step (its "day") stands for. Spot sizes,
    latitudes and longitudes are butterpy's; only the emergence clock is stretched.

    Parameters
    ----------
    p_eq, shear : as in spot_flux. duration : length of the observations, days.
    decay_rot : spot decay time in equatorial rotations.
    spots_at_once : mean number of spots present at any moment (see emergence_rate), whatever
        the period or the spot lifetime. It does not change their sizes.
    minlat_deg, maxlat_deg : emergence latitudes, filled roughly evenly.
    butterfly : True uses butterpy's default 11-yr butterfly pattern at constant
        rate, with consecutive cycles overlapping throughout. Early on that gives two separate
        latitude bands (the new cycle near maxlat, the old one near minlat), not one band.
    grow_days : spot growth time; default is the SMARTS rule.
    """
    from butterpy import Surface

    decay = p_eq * decay_rot
    grow = smarts_growth_days(p_eq, decay_rot) if grow_days is None else float(grow_days)
    burn = 3.0 * decay
    span = burn + duration + 3.0 * grow
    surface = Surface()
    level = 1.0 if butterfly else 3.0  # low enough that no strip saturates; higher is only faster
    strip = surface.delta_lnA
    step_rate = (10.0 * level / surface.max_area * 2.0 * np.sinh(strip / 2.0)
                  * np.exp(strip * np.arange(surface.nbins)).sum())  # spots per step from one cycle
    if butterfly:  # two overlapping cycles, each at the full rate
        step = 2.0 * step_rate / emergence_rate(spots_at_once, grow, decay)
        kw = dict(butterfly=True, vary_emergence=False, cycle_period=11.0 / step,
                  cycle_overlap=max(2.0, 1.01 * span / 365.0) / step)
    else:
        step = step_rate / emergence_rate(spots_at_once, grow, decay)
        kw = dict(butterfly=False, vary_emergence=True, cycle_period=STEADY_CYCLE_YEARS, cycle_overlap=STEADY_CYCLE_YEARS)
    state = np.random.get_state()
    try:
        np.random.seed(seed)
        surface.emerge_regions(ndays=int(np.ceil(span / step)), activity_level=level,
                               min_lat=minlat_deg, max_lat=maxlat_deg, **kw)
    finally:
        np.random.set_state(state)
    r = surface.regions
    if len(r) == 0:
        return SpotSet(*(np.empty(0) for _ in range(6)))
    lat = np.pi / 2 - 0.5 * np.asarray(r["thpos"] + r["thneg"])
    lon = 0.5 * np.asarray(r["phpos"] + r["phneg"])
    b = np.asarray(r["bmax"])
    day = (np.asarray(r["nday"], dtype=float) + np.random.default_rng(seed).uniform(0, 1, len(r))) * step
    lon0 = lon + 2 * np.pi * spot_frequency(lat, p_eq, shear) * burn  # butterpy's clock starts at -burn
    return SpotSet(lat, lon0 % (2 * np.pi), day - burn, MEDIAN_AREA * b / np.median(b), grow, decay)


def synthetic_spots(p_eq: float, duration: float, seed: int, shear: float = 0.0, decay_rot: float = 5.0,
                    spots_at_once: float = SPOTS_AT_ONCE, minlat_deg: float = 10.0, maxlat_deg: float = 40.0) -> SpotSet:
    """Spots from our own model, synthetic.spot_signal: random times, longitudes and latitudes, equal growth and decay.

    spots_at_once : mean number of spots present at any moment, counted as in emergence_rate.
    Other parameters as in butterpy_spots.
    """
    from synthetic import spot_signal

    decay = p_eq * decay_rot
    pad = 3.0 * decay
    span = duration + 2 * pad  # spot_signal draws spot centres over 1.4 x the span it is given
    n = max(1, int(round(emergence_rate(spots_at_once, decay, decay) * 1.4 * span)))
    _, spots = spot_signal(np.array([0.0, span]), p_eq, np.random.default_rng(seed), n_spots=n, shear=shear,
                           spot_lifetime_days=decay / np.sqrt(2.0), minlat_deg=minlat_deg, maxlat_deg=maxlat_deg)
    lat = np.radians([s["lat_deg"] for s in spots])
    lon0 = np.array([s["phi"] for s in spots]) + 2 * np.pi * spot_frequency(lat, p_eq, shear) * pad
    return SpotSet(lat, lon0 % (2 * np.pi), np.array([s["t_center"] for s in spots]) - pad,
                   MEDIAN_AREA / 0.75 * np.array([s["depth"] for s in spots]), decay, decay)  # depths are 0.5 to 1


def cap_fraction(radius_deg: float) -> float:
    """Fraction of the sphere's surface inside a circular spot of this angular radius: (1 - cos r) / 2."""
    return float(0.5 * (1.0 - np.cos(np.radians(radius_deg))))


def random_spots(p_eq: float, duration: float, seed: int, shear: float = 0.0, decay_days: float = 50.0,
                 spots_at_once: float = SPOTS_AT_ONCE, spot_fraction: float = 3e-4, minlat_deg: float = 0.0,
                 maxlat_deg: float = 90.0, contrast: float = SPOT_CONTRAST) -> SpotSet:
    """Equal spots at random places and times: the M-dwarf-like stars of P77 stage G.

    Spots are spread evenly over the sphere between the two latitudes, in both hemispheres. They emerge at a steady
    rate that keeps `spots_at_once` present on average (emergence_rate), grow over max(2 d, decay / 5) as in SMARTS,
    and the star is run for 3 decay times before t = 0. Each covers `spot_fraction` of the surface; 3e-4 is a
    spot of radius 2 deg, the scale Jackson & Jeffries (2013) fit to active M dwarfs. The covering fraction is then
    about spots_at_once x spot_fraction (overlapping spots are counted, and darken, twice).
    """
    rng = np.random.default_rng(seed)
    grow = max(2.0, decay_days / 5.0)
    burn = 3.0 * decay_days
    t_lo, t_hi = -burn, duration + 3.0 * grow
    n = rng.poisson(emergence_rate(spots_at_once, grow, decay_days) * (t_hi - t_lo))
    s_lo, s_hi = np.sin(np.radians([minlat_deg, maxlat_deg]))
    lat = np.arcsin(rng.uniform(s_lo, s_hi, n)) * rng.choice([-1.0, 1.0], n)
    return SpotSet(lat, rng.uniform(0, 2 * np.pi, n), rng.uniform(t_lo, t_hi, n),
                   4.0 * contrast * spot_fraction, grow, decay_days)


# --- ACF envelope e-folding time (Giles, Collier Cameron & Haywood 2017, P85) ------------------------------------------

GILES_FIT_PERIODS = 2.5  # Giles et al. fit the ACF only up to a lag of 2.5 P (their Sec. 3.2)


def acf_even(x: np.ndarray, max_lag: int) -> np.ndarray:
    """Autocorrelation of an evenly sampled, gap-free series at lags 0..max_lag, normalised to 1 at lag 0.

    Each lag is divided by its number of overlapping pairs (unbiased), as in make_roman_rotators._acf_peak.
    """
    x = np.asarray(x, dtype=float) - np.mean(x)
    n = len(x)
    f = np.fft.rfft(x, 2 * n)
    a = np.fft.irfft(f * np.conj(f))[:max_lag + 1] / np.arange(n, n - max_lag - 1, -1)
    return a / a[0] if a[0] > 0 else np.full(max_lag + 1, np.nan)


def giles_acf_model(lag, tau, period, a, b, y0):
    """Giles+2017 Eq. 2: exp(-lag / tau) (A cos(2 pi lag / P) + B cos(4 pi lag / P) + y0)."""
    w = 2 * np.pi * np.asarray(lag, dtype=float) / period
    return np.exp(-lag / tau) * (a * np.cos(w) + b * np.cos(2 * w) + y0)


def acf_efold_time(flux: np.ndarray, dt: float, period: float, fit_periods: float = GILES_FIT_PERIODS,
                   max_lag_days: float | None = None) -> dict:
    """ACF envelope e-folding time tau_ACF of a light curve: Giles+2017's tau_AR (their Eq. 2, fit to lag 2.5 P).

    Least squares (scipy curve_fit, equal weights) instead of their MCMC; noise-free light curves need no error model.
    The period starts at `period` and may move within 0.7-1.4 of it; tau starts at Giles' Eq. 6,
    -P / ln ACF(P), and is bounded to 0.02-1e4 P (Giles had a hard 1-d floor, which would cut our fastest stars).

    Parameters
    ----------
    flux : evenly sampled, gap-free light curve. dt : its spacing, days. period : rotation period, days.
    fit_periods : fit lags up to this many periods. max_lag_days : a shorter cap (e.g. for a 71-d season).

    Returns
    -------
    dict: tau_acf (days), p_acf, a, b, y0, rms (fit residual), n_lags, at_bound (tau hit a bound), ok.
    """
    max_lag_d = fit_periods * period if max_lag_days is None else min(fit_periods * period, max_lag_days)
    m = min(int(max_lag_d / dt), len(flux) - 2)
    return fit_giles_acf(acf_even(flux, m) if m >= 8 else np.empty(0), dt, period)


def fit_giles_acf(acf: np.ndarray, dt: float, period: float) -> dict:
    """Fit Giles' Eq. 2 to an ACF already computed at lags 0, dt, 2 dt, ... (see acf_efold_time for the method)."""
    from scipy.optimize import curve_fit

    out = dict(tau_acf=np.nan, p_acf=np.nan, a=np.nan, b=np.nan, y0=np.nan, rms=np.nan, n_lags=0, at_bound=False, ok=False)
    acf = np.asarray(acf, dtype=float)
    m = len(acf) - 1
    if m < 8 or not np.all(np.isfinite(acf)):
        return out
    lag = np.arange(m + 1) * dt
    k = int(round(period / dt))
    r = acf[k] if k <= m else np.nan
    tau0 = -period / np.log(r) if np.isfinite(r) and 0 < r < 1 else 3.0 * period
    lo, hi = 0.02 * period, 1e4 * period
    tau0 = float(np.clip(tau0, 1.01 * lo, 0.99 * hi))
    try:
        p, _ = curve_fit(giles_acf_model, lag, acf, p0=[tau0, period, 1.0, 0.0, 0.0],
                         bounds=([lo, 0.7 * period, -2, -2, -2], [hi, 1.4 * period, 2, 2, 2]), max_nfev=4000)
    except (RuntimeError, ValueError):
        return out
    res = acf - giles_acf_model(lag, *p)
    out.update(tau_acf=float(p[0]), p_acf=float(p[1]), a=float(p[2]), b=float(p[3]), y0=float(p[4]),
               rms=float(np.sqrt(np.mean(res ** 2))), n_lags=m + 1,
               at_bound=bool(p[0] < 1.05 * lo or p[0] > 0.95 * hi), ok=True)
    return out


def envelope_acf(grow: float, decay: float, lags: np.ndarray) -> np.ndarray:
    """Normalised autocorrelation of one spot's area envelope (Gaussian growth `grow`, Gaussian decay `decay`) at `lags`."""
    h = min(grow, decay) / 50.0
    t = np.arange(-ENVELOPE_CUT * grow, ENVELOPE_CUT * decay + h, h)
    a = np.where(t < 0, np.exp(-(t / grow) ** 2), np.exp(-(t / decay) ** 2))
    n = len(a)
    f = np.fft.rfft(a, 2 * n)
    r = np.fft.irfft(f * np.conj(f))[:n]
    return np.interp(np.asarray(lags, dtype=float), np.arange(n) * h, r / r[0], right=0.0)


def predicted_tau_acf(p_eq: float, decay: float, grow: float, shear: float = 0.0, minlat_deg: float = 0.0,
                      maxlat_deg: float = 0.0, n_lags: int = 400) -> float:
    """tau_ACF (days) that Giles' Eq. 2 fit (to lag 2.5 P) gives for spots of this growth and decay, without simulating.

    Spots that emerge independently at random longitudes make a light-curve ACF of (envelope ACF) x (mean over the
    spots' latitudes of cos(2 pi f(lat) lag)); the fit of Giles' model to that curve is returned. Latitudes are taken
    uniform between the two limits (degrees). Ignores foreshortening harmonics and the slow term from the total spot
    area, which Giles' y0 and B absorb. Checked against simulated stars in reports/2026-12-15_p85-romrot-lifetimes/.
    """
    from scipy.optimize import curve_fit

    lag = np.linspace(0.0, GILES_FIT_PERIODS * p_eq, n_lags)
    lat = np.radians(np.linspace(minlat_deg, maxlat_deg, 41))
    phase = np.cos(2 * np.pi * spot_frequency(lat, p_eq, shear)[:, None] * lag).mean(axis=0)
    y = envelope_acf(grow, decay, lag) * phase
    lo, hi = 0.02 * p_eq, 1e4 * p_eq
    p, _ = curve_fit(giles_acf_model, lag, y, p0=[float(np.clip(decay, 1.01 * lo, 0.99 * hi)), p_eq, 1.0, 0.0, 0.0],
                     bounds=([lo, 0.7 * p_eq, -2, -2, -2], [hi, 1.4 * p_eq, 2, 2, 2]), max_nfev=4000)
    return float(p[0])
