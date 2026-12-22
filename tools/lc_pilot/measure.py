"""P112 light-curve pilot: what we measure on every star and pipeline. Pure functions on arrays (no files, no network).

A light curve here is a list of **sectors**, each ``dict(sector=int, time=BTJD days, flux=relative flux - 1)``. All sectors of one
light curve share one normalisation when levels are kept, or are each divided by their own median when they are not; say which.
``readers.py`` builds these lists from SPOC, QLP, TARS, TGLC, CDIPS and our own extractions.

The measurements
----------------
1. ``joins``: the jump at every sector and orbit break, both as the difference of the medians on either side and after following the
   local slope into the gap (a star that really varies has a non-zero plain difference).
2. ``p2p_noise``: point-to-point scatter, native cadence and on a common 30-min grid (so eras can be compared).
3. ``ground_agreement``: TESS brightness against simultaneous ground-based brightness: slope (0 = the slow signal was removed) and the
   scatter of the sector levels around the fit (the level error).
4. ``recovery``: the known period from a Lomb-Scargle peak and from our own pipeline, scored by ``evaluation.classify_period``.
5. ``slow_signal``, ``inject_cube``, ``transfer``: a known slow signal put in the pixels before the correction, and how much of it comes out,
   inside sectors and between sectors separately.

``verdict`` combines 1 and 5: smooth joins count only if the injected signal survived.
"""
from __future__ import annotations

from typing import Optional, Sequence

import numpy as np

TMAG10_E_PER_S = 15000.0  # e-/s of a Tmag = 10 star; the zero point TGLC uses (effective_psf.bg_mod)


# --- helpers -----------------------------------------------------------------------------------------------------------

def mad_std(x) -> float:
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return float(1.4826 * np.median(np.abs(x - np.median(x)))) if x.size else float("nan")


def bin_mean(t, f, width: float) -> tuple:
    """Means of ``f`` in bins of ``width`` days counted from t = 0; returns (bin mean times, means, counts), finite points only."""
    t, f = np.asarray(t, float), np.asarray(f, float)
    ok = np.isfinite(t) & np.isfinite(f)
    t, f = t[ok], f[ok]
    if not t.size:
        return np.array([]), np.array([]), np.array([], int)
    _, inv, n = np.unique(np.floor(t / width).astype(np.int64), return_inverse=True, return_counts=True)
    return np.bincount(inv, t) / n, np.bincount(inv, f) / n, n


def normalise(sectors: Sequence[dict], keep_levels: bool) -> list:
    """Absolute fluxes (``flux`` > 0, any unit) -> relative flux - 1, with one constant (levels kept) or one per sector."""
    meds = [float(np.nanmedian(s["flux"])) for s in sectors]
    one = float(np.median(meds))
    return [dict(s, flux=np.asarray(s["flux"], float) / (one if keep_levels else m) - 1.0) for s, m in zip(sectors, meds)]


def stretches(sectors: Sequence[dict], min_gap: float = 0.5, min_days: float = 2.0) -> list:
    """Split every sector at data gaps longer than ``min_gap`` days (the mid-sector downlink, i.e. the orbits). Pieces shorter than
    ``min_days`` are dropped: they have no usable edge."""
    out = []
    for s in sectors:
        t, f = np.asarray(s["time"], float), np.asarray(s["flux"], float)
        ok = np.isfinite(t) & np.isfinite(f)
        t, f = t[ok], f[ok]
        if not t.size:
            continue
        o = np.argsort(t, kind="stable")
        t, f = t[o], f[o]
        for idx in np.split(np.arange(t.size), np.flatnonzero(np.diff(t) > min_gap) + 1):
            if t[idx[-1]] - t[idx[0]] >= min_days:
                out.append(dict(sector=s["sector"], time=t[idx], flux=f[idx]))
    return sorted(out, key=lambda s: s["time"][0])


# --- 1. joins ----------------------------------------------------------------------------------------------------------

def joins(sectors: Sequence[dict], edge: float = 1.0, fit_days: float = 3.0, max_gap: float = 4.0) -> list:
    """One dict per break between neighbouring stretches at most ``max_gap`` days apart.

    ``jump`` : median of the first ``edge`` days after the break minus the median of the last ``edge`` days before it (as in P107).
    ``jump_slope`` : a straight line fitted to ``fit_days`` days on each side, both followed to the middle of the gap, and subtracted.
        This is the one to use on variable stars. It is only valid if the star varies on timescales much longer than ``fit_days``.
    ``kind`` : ``sector`` or ``orbit``. ``gap`` in days.
    """
    def line_at(t, f, tm):
        tb, fb, _ = bin_mean(t, f, 1 / 12)
        if tb.size < 4:
            return np.nan
        c = np.polyfit(tb - tm, fb, 1)
        r = fb - np.polyval(c, tb - tm)
        keep = np.abs(r) <= 4 * max(mad_std(r), 1e-12)
        return float(np.polyfit(tb[keep] - tm, fb[keep], 1)[1]) if keep.sum() >= 4 else float(c[1])

    st, out = stretches(sectors), []
    for a, b in zip(st[:-1], st[1:]):
        ta, tb = a["time"], b["time"]
        gap = float(tb[0] - ta[-1])
        if gap > max_gap or gap < 0:
            continue
        mid = 0.5 * (ta[-1] + tb[0])
        la, lb = ta >= ta[-1] - fit_days, tb <= tb[0] + fit_days
        out.append(dict(kind="orbit" if a["sector"] == b["sector"] else "sector", sector_a=a["sector"], sector_b=b["sector"], gap=gap,
                        jump=float(np.median(b["flux"][tb <= tb[0] + edge]) - np.median(a["flux"][ta >= ta[-1] - edge])),
                        jump_slope=line_at(tb[lb], b["flux"][lb], mid) - line_at(ta[la], a["flux"][la], mid)))
    return out


# --- 2. noise ----------------------------------------------------------------------------------------------------------

def p2p_noise(sectors: Sequence[dict], grid_days: float = 1800 / 86400) -> list:
    """Per sector: robust point-to-point noise (MAD of differences / sqrt 2) at native cadence and after averaging to ``grid_days``."""
    out = []
    for s in sectors:
        t, f = np.asarray(s["time"], float), np.asarray(s["flux"], float)
        ok = np.isfinite(t) & np.isfinite(f)
        t, f = t[ok], f[ok]
        if t.size < 10:
            continue
        cad = float(np.median(np.diff(t)))
        near = np.diff(t) < 1.5 * cad
        tb, fb, _ = bin_mean(t, f, grid_days) if cad < 0.75 * grid_days else (t, f, None)
        nb = np.diff(tb) < 1.6 * grid_days
        out.append(dict(sector=s["sector"], cadence_s=cad * 86400, p2p_native=mad_std(np.diff(f)[near]) / np.sqrt(2),
                        p2p_30min=mad_std(np.diff(fb)[nb]) / np.sqrt(2)))
    return out


# --- 3. against simultaneous ground-based photometry ----------------------------------------------------------------------

def ground_agreement(sectors: Sequence[dict], g_time, g_flux, bin_days: float = 3.0, min_ground: int = 3) -> dict:
    """Fit TESS = a + slope * ground in ``bin_days`` bins where both exist (``g_flux`` relative, ``g_time`` in BTJD).

    ``slope`` ~ 0 means the slow signal is gone; its size also depends on the bands (a red giant varies less in the TESS band than in
    g), so compare pipelines with each other and not with 1. ``level_error`` : standard deviation over sectors of the mean residual,
    i.e. how far whole sectors sit off the common relation. ``scatter`` : robust scatter of single bins. ``corr`` : Pearson r.
    """
    gt, gf = np.asarray(g_time, float), np.asarray(g_flux, float)
    x, y, sec = [], [], []
    for s in sectors:
        t = np.asarray(s["time"], float)
        f = np.asarray(s["flux"], float)
        ok = np.isfinite(t) & np.isfinite(f)
        for b in np.unique(np.floor(t[ok] / bin_days)):
            g = np.floor(gt / bin_days) == b
            if g.sum() >= min_ground:
                x.append(np.median(gf[g]))
                y.append(np.median(f[ok][np.floor(t[ok] / bin_days) == b]))
                sec.append(s["sector"])
    x, y, sec = np.array(x), np.array(y), np.array(sec)
    nan = float("nan")
    if x.size < 5 or np.ptp(x) == 0:
        return dict(n_bins=int(x.size), slope=nan, slope_err=nan, level_error=nan, scatter=nan, corr=nan)
    A = np.column_stack([np.ones(x.size), x])
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    r = y - A @ c
    cov = np.linalg.inv(A.T @ A) * (r @ r) / max(x.size - 2, 1)
    lev = [r[sec == s].mean() for s in np.unique(sec)]
    return dict(n_bins=int(x.size), slope=float(c[1]), slope_err=float(np.sqrt(cov[1, 1])),
                level_error=float(np.std(lev, ddof=1)) if len(lev) > 1 else nan, scatter=mad_std(r),
                corr=float(np.corrcoef(x, y)[0, 1]) if np.ptp(y) > 0 else 0.0)


# --- 4. period recovery ------------------------------------------------------------------------------------------------

def stitch(sectors: Sequence[dict], timestep: float = 1800.0) -> tuple:
    """Even grid (days from the first point, NaN in empty slots), as ``tess_lc`` makes it."""
    from tess_lc import _regrid_mean
    t = np.concatenate([np.asarray(s["time"], float) for s in sectors])
    f = np.concatenate([np.asarray(s["flux"], float) for s in sectors])
    ok = np.isfinite(t) & np.isfinite(f)
    o = np.argsort(t[ok], kind="stable")
    t, f = t[ok][o], f[ok][o]
    te, fe = _regrid_mean(t, f, timestep)
    return te - te[0], fe


def recovery(sectors: Sequence[dict], true_period: float, pmin: float = 0.5, pmax: Optional[float] = None, pipeline: bool = True) -> dict:
    """Lomb-Scargle peak and (optionally) our pipeline's answer for a star with a known period, both scored by ``evaluation``."""
    import evaluation as ev
    from astropy.timeseries import LombScargle
    t, f = stitch(sectors)
    ok = np.isfinite(f)
    span = float(t[ok][-1] - t[ok][0])
    pmax = pmax or span / 2
    fr = np.arange(1 / pmax, 1 / pmin, 0.1 / span)
    pw = LombScargle(t[ok], f[ok] - f[ok].mean()).power(fr)
    P = float(1 / fr[int(np.argmax(pw))])
    out = dict(true_period=float(true_period), ls_period=P, ls_power=float(pw.max()), ls_outcome=ev.classify_period(P, true_period))
    if pipeline:
        from acf_utils import STAGE1_MAX_LAG_FRAC, compute_acf
        from comb_fit import fit_rotation_period
        from guesses import gather_initial_guesses
        lags, acf, n = compute_acf(t, f, return_counts=True)
        l1, a1 = compute_acf(t, f, max_lag_frac=STAGE1_MAX_LAG_FRAC)
        g, _ = gather_initial_guesses(t, f, l1, a1, n_guesses=5, long_view=(lags, acf))
        r = fit_rotation_period(lags, acf, g, acf_counts=n)
        p = float(r.best_fit.P) if r.success else None
        out.update(pipeline_period=p, pipeline_outcome=ev.classify_period(p, true_period))
    return out


# --- 5. injection before the correction --------------------------------------------------------------------------------

def slow_signal(time_btjd, period: float, amplitude: float, phase: float = 0.0, t_ref: float = 0.0) -> np.ndarray:
    """Relative-flux sinusoid of semi-amplitude ``amplitude``. It depends on absolute time only, so the same call in every
    sector gives one signal that runs on across the breaks."""
    return amplitude * np.sin(2 * np.pi * ((np.asarray(time_btjd, float) - t_ref) / period + phase))


def star_image(shape: tuple, row: float, col: float, sigma: float = 0.8) -> np.ndarray:
    """Pixel-integrated round Gaussian star of unit total flux (``row``, ``col`` in 0-based pixel centres).

    ``sigma`` = 0.8 pixel is a stand-in for the TESS PSF: it decides only how the injected light is shared between pixels.
    """
    from math import erf
    def frac(n, c):
        e = np.array([erf((k - 0.5 - c) / (np.sqrt(2) * sigma)) for k in range(n + 1)])
        return 0.5 * np.diff(e)
    return np.outer(frac(shape[0], row), frac(shape[1], col))


def inject_cube(cube, time_btjd, signal, tmag: float, row: float, col: float, sigma: float = 0.8) -> np.ndarray:
    """Cutout (time, row, col; e-/s) with the star's own light multiplied by ``1 + signal``: adds flux(Tmag) x signal x star image.

    Only the target changes: neighbours, background and systematics stay as observed. Cadences with a NaN time get no signal.
    """
    cube = np.asarray(cube)
    s = np.where(np.isfinite(time_btjd), signal, 0.0)
    flux = TMAG10_E_PER_S * 10 ** (-0.4 * (tmag - 10.0))
    return (cube + (flux * s)[:, None, None] * star_image(cube.shape[1:], row, col, sigma)[None]).astype(cube.dtype)


def _slope(x, y) -> float:
    x = x - x.mean()
    d = float(x @ x)
    return float(x @ (y - y.mean()) / d) if d > 0 else float("nan")


def transfer(injected: Sequence[dict], original: Sequence[dict], signal_of_time, min_level_range: float = 0.0) -> dict:
    """How much of the injected signal survives, from the same star reduced with and without it.

    ``within`` : slope of (injected - original) on the signal after removing each sector's mean from both: 1 = kept, 0 = removed.
    ``between`` : the same slope for the sector medians, 1 only if the levels between sectors survive too. NaN with fewer than 3 sectors
        or if the signal's sector medians span less than ``min_level_range``.
    ``total`` : the slope using everything. ``shape_residual`` : rms of what the slope does not explain, in units of the signal's rms.
    """
    orig = {s["sector"]: s for s in original}
    xs, ds, x_mean, d_mean, x_lev, d_lev = [], [], [], [], [], []
    for s in injected:
        o = orig[s["sector"]]
        t = np.asarray(s["time"], float)
        if t.shape != np.shape(o["time"]) or not np.allclose(t, o["time"], equal_nan=True, atol=1e-6):
            raise ValueError(f"sector {s['sector']}: the two reductions kept different cadences")
        d = np.asarray(s["flux"], float) - np.asarray(o["flux"], float)
        x = signal_of_time(t)
        ok = np.isfinite(t) & np.isfinite(d)
        xs.append(x[ok] - x[ok].mean())
        ds.append(d[ok] - d[ok].mean())
        x_mean.append(x[ok].mean())
        d_mean.append(d[ok].mean())
        x_lev.append(np.median(x[ok]))
        d_lev.append(np.median(np.asarray(s["flux"], float)[ok]) - np.median(np.asarray(o["flux"], float)[ok]))
    x_lev, d_lev = np.array(x_lev), np.array(d_lev)
    xw, dw = np.concatenate(xs), np.concatenate(ds)
    xa = np.concatenate([x + m for x, m in zip(xs, x_mean)])
    da = np.concatenate([d + m for d, m in zip(ds, d_mean)])
    b = _slope(xa, da)
    r = (da - da.mean()) - b * (xa - xa.mean())
    return dict(within=_slope(xw, dw), between=_slope(x_lev, d_lev) if x_lev.size >= 3 and np.ptp(x_lev) > min_level_range else float("nan"),
                total=b, shape_residual=float(np.std(r) / np.std(xa)) if np.std(xa) > 0 else float("nan"), n_sectors=int(x_lev.size))


def kept_fraction(corrected: dict, uncorrected: dict) -> dict:
    """``transfer`` of a correction divided by that of plain aperture photometry on the same pixels: what the *correction* removed.

    Neighbours' light in the aperture dilutes any signal before a correction sees it (``transfer`` of the raw aperture is then < 1), so
    this ratio, not ``transfer`` itself, is what ``verdict`` should be given. 1 = nothing removed. Both runs keep levels where they can.
    """
    return {k: corrected[k] / uncorrected[k] for k in ("within", "between", "total")}


def verdict(jump: float, jump_reference: float, kept: float, min_kept: float = 0.8, max_jump_ratio: float = 1.0) -> str:
    """``pass`` / ``false_pass`` / ``rough`` / ``both_bad``: joins no rougher than the reference pipeline's *and* the injected signal kept.

    ``false_pass`` is the case P112 guards against: smooth joins because the slow signal was removed. The default thresholds
    are proposals (open question for Rae in the P112 report). A NaN ``kept`` never passes.
    """
    smooth, alive = jump <= max_jump_ratio * jump_reference, bool(np.isfinite(kept) and kept >= min_kept)
    return ("pass" if alive else "false_pass") if smooth else ("rough" if alive else "both_bad")
