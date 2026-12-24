"""neighbour_check.py: is a periodic signal the star's own, or light of a neighbour? (P180, first version; design in tools/neighbour_check/PROTOCOL.md)

Optional and separate: nothing in the pipeline calls this. It reads no list of variable stars. Three parts, each usable alone:

    A  cheap_flags(sectors, period, source)              from the star's own light-curve files
    B  could_produce(sectors, period, stars, source)     which nearby stars are able to cause it, and does their place fit? then verdict(...)
    C  compare_stars(target, neighbours, period)         the same signal in the neighbours' own light curves, after a full run

`sectors` is a list of dicts from `read_sector`. `stars` is any table with ra, dec, mag (in the telescope's band), the target first.
Outcomes are remarks, never a reason to drop a period, and none of them means "clean".
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd

import neighbour_settings as ns

NOT_CHECKED, NEIGHBOUR, NO_SOURCE = "not checked", "another star's light", "another star's light, no source found"
UNDECIDED, NONE_ABLE = "undecided", "no listed star is bright enough"
NONE_STRONGER = "no compared star is stronger"  # part C only; the true source may have no light curve, so this is not "clean"
OUTCOMES = (NOT_CHECKED, NEIGHBOUR, NO_SOURCE, UNDECIDED, NONE_ABLE)

MAX_CHANGE = 1.5  # a star can't lose more than all its light; the rest is room for errors in the light spread and the brightness
PLACE_ERR, BKG_ERR = 0.1, (0.05, 0.10)  # errors of the light-spread model: pixels; absolute and relative
MAX_SHARE = 2.0  # above this the background drifts more than the star varies, which says nothing about the source
SAME = 9.0  # sources within this misfit of the best one are all named
CYCLES = 2.0  # a sector needs this many


# ---------------------------------------------------------------- reading
def read_sector(path, source: ns.Source, bin_days: float = 1 / 48) -> dict:
    """One light-curve file on 30-min bins, in the file's own flux unit, with its aperture, background pixels and place on the detector."""
    from astropy.io import fits
    with fits.open(path) as h:
        d, c = h[1].data, source.columns
        x = {k: np.asarray(d[c[k]], float) for k in c if k != "quality"}
        ok = (d[c["quality"]] == 0) & np.all([np.isfinite(v) for v in x.values()], axis=0)
        s = dict(path=str(path), sector=h[0].header.get("SECTOR"), camera=h[0].header.get("CAMERA"), ccd=h[0].header.get("CCD"))
        if source.aperture == "mask":
            ap, ah = h["APERTURE"].data, h["APERTURE"].header.copy()
            s.update(header=ah, aperture=(ap & source.aperture_bit) > 0, background_pixels=(ap & source.background_bit) > 0, corner=(ah["CRVAL2P"], ah["CRVAL1P"]))
    if ok.sum() < 50:
        return dict(s, time=np.array([]))
    x = {k: v[ok] for k, v in x.items()}
    b = np.floor((x["time"] - x["time"][0]) / bin_days).astype(int)
    n = np.bincount(b)
    x = {k: np.bincount(b, v)[n > 0] / n[n > 0] for k, v in x.items()}
    keep = np.ones(len(x["time"]), bool)
    for k in ("flux", "centre_col", "centre_row"):  # single bad points against a running median
        if k in x:
            r = x[k] - pd.Series(x[k]).rolling(9, center=True, min_periods=1).median().to_numpy()
            keep &= np.abs(r) < 6 * 1.4826 * np.median(np.abs(r)) + 1e-12
    x = {k: v[keep] for k, v in x.items()}
    if source.aperture == "mask":  # detector numbers -> pixels of the aperture image, counted from 0
        x["centre_col"], x["centre_row"] = x["centre_col"] - s["corner"][1], x["centre_row"] - s["corner"][0]
    return dict(s, **x)


# ---------------------------------------------------------------- the signal in one light curve
def _slow(t, longer_than):
    T = t[-1] - t[0]
    return np.cos(np.pi * np.outer((t - t[0]) / T, np.arange(int(2 * T / longer_than) + 1)))


def _basis(A):
    u, s, _ = np.linalg.svd(A, full_matrices=False)
    return u[:, s > 1e-8 * s[0]]


def _waves(t, period, n_harm=2):
    w = 2 * np.pi * np.outer(t, np.arange(1, n_harm + 1) / period)
    return np.c_[np.sin(w), np.cos(w)]


def usable(s: dict, period: float) -> bool:
    t = s["time"]
    return len(t) > 200 and (t[-1] - t[0]) / period >= CYCLES


def _other_periods(period, T):
    """Nearby frequencies that are not the signal itself: 1.2 to 4.2 resolution elements away, faster than what counts as slow."""
    k = np.linspace(1.2, 4.2, 30)
    f = np.r_[1 / period - k / T, 1 / period + k / T]
    return 1 / f[f > 1 / max(2.0, 2 * period)]


def measure_sector(s: dict, period: float) -> dict:
    """What moves in step with the signal in one sector, with errors.

    size : 5-95% range of the wave over the median flux.   bkg : change of the subtracted background per unit change of flux.
    col, row : pixels the source lies from the aperture's centre of light (movement of the centre over the relative change of flux).
    """
    t = s["time"]
    slow = _slow(t, max(2.0, 2 * period))
    point = [s[k] for k in ("pointing_col", "pointing_row") if k in s]
    q, qc = _basis(slow), _basis(np.column_stack([slow, *point]))
    level = np.median(s["flux"])
    free = lambda y, b: y - b @ (b.T @ y)  # noqa: E731
    out = dict(sector=s["sector"], level=level)

    def slopes(Y, b):
        X = free(_waves(t, period), b)
        f = free(s["flux"], b)
        co = np.linalg.lstsq(X, f, rcond=1e-8)[0]
        m, rng = X @ co, np.random.default_rng(1)
        Y = [free(y, b) for y in Y]
        val, bad = [m @ y / (m @ m) for y in Y], []
        for p in _other_periods(period, t[-1] - t[0]):
            g = free(_waves(t + rng.random() * p, p), b) @ co
            bad.append([g @ y / (g @ g) for y in Y])
        return co, val, np.sqrt(np.mean(np.square(bad), axis=0))
    co, (v,), (e,) = slopes([s["background"]], q)
    out.update(size=float(np.subtract(*np.percentile(_waves(t, period) @ co, [95, 5])) / level), bkg=v, bkg_err=e)
    _, v, e = slopes([s["centre_col"], s["centre_row"]], qc)
    out.update(col=v[0] * level, col_err=e[0] * level, row=v[1] * level, row_err=e[1] * level, centre=(float(np.median(s["centre_col"])), float(np.median(s["centre_row"]))))
    return out


def _to_sky(header):
    """2x2 matrix: pixels (column, row) -> arcsec (east, north)."""
    h = header
    return 3600 * np.array([[h["CDELT1"] * h["PC1_1"], h["CDELT1"] * h["PC1_2"]], [h["CDELT2"] * h["PC2_1"], h["CDELT2"] * h["PC2_2"]]])


def _pixel_of(header, ra, dec):
    from astropy.wcs import WCS
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return WCS(header).all_world2pix(np.atleast_1d(ra).astype(float), np.atleast_1d(dec).astype(float), 0)


# ---------------------------------------------------------------- A. cheap flags
def cheap_flags(sectors: list, period: float, source: ns.Source, limits: dict = None, measured: list = None) -> dict:
    """Two numbers from the light-curve files alone, and what they say.

    shift : distance (pixels) between the star and the place the changing light comes from, median over sectors.
    bkg_share : part of the wave that the background correction made; 1 = all of it.
    limits : dict(shift_pixels, bkg_share, sigma); without it only the numbers are given.
    """
    gap = ns.missing(source)
    if gap:
        return dict(flag=NOT_CHECKED, why="missing: " + ", ".join(gap))
    use = [s for s in sectors if usable(s, period)]
    if not use:
        return dict(flag=NOT_CHECKED, why=f"no sector holds {CYCLES:g} cycles")
    M = measured or [measure_sector(s, period) for s in use]
    pix, place, cov = ns.MISSIONS[source.mission].pixel_arcsec, [], []
    for s, m in zip(use, M):
        J, h = _to_sky(s["header"]) / pix, s["header"]
        x, y = _pixel_of(h, h["RA_OBJ"], h["DEC_OBJ"])
        place.append(J @ [m["centre"][0] + m["col"] - x[0], m["centre"][1] + m["row"] - y[0]])
        cov.append(J @ np.diag([m["col_err"] ** 2, m["row_err"] ** 2]) @ J.T)
    place = np.array(place)
    mid = np.median(place, axis=0)
    w = 1 / np.array([m["bkg_err"] ** 2 + BKG_ERR[0] ** 2 for m in M])
    share = -np.sum(w * [m["bkg"] for m in M]) / w.sum()
    out = dict(n_sectors=len(use), east=mid[0], north=mid[1], shift=float(np.hypot(*mid)), shift_err=float(np.sqrt(np.trace(np.linalg.inv(np.sum([np.linalg.inv(c) for c in cov], axis=0))) / 2)),
               bkg_share=float(share), bkg_share_err=float(np.sqrt(1 / w.sum())))
    if limits:
        off = out["shift"] > limits["shift_pixels"] and out["shift"] > limits["sigma"] * out["shift_err"]
        bg = limits["bkg_share"] < out["bkg_share"] < MAX_SHARE and out["bkg_share"] > limits["sigma"] * out["bkg_share_err"]
        out["flag"] = "off the star" if off else "background light" if bg else "no sign"
    return out


# ---------------------------------------------------------------- B. which neighbours could do it
def spread_model(s: dict, mission: ns.Mission):
    """Callable (shape, row, col) -> share of a star's light in each pixel, for this sector's place on the detector."""
    import pixel_injection as pi
    if mission.light_spread == "tess_prf":
        return pi.TessPRF(s["sector"], s["camera"], s["ccd"], s["corner"], s.get("prf_root"))
    return pi.GaussianPSF(sigma=mission.light_spread / 2.3548 / mission.pixel_arcsec)


def geometry(s: dict, stars: pd.DataFrame, mission: ns.Mission) -> pd.DataFrame:
    """Per listed star: light caught by the aperture, light taken off through the background, the net, and what each would do to the background and the centre of light."""
    A, B, psf = s["aperture"], s["background_pixels"], s.get("spread") or spread_model(s, mission)
    n, (r, c) = int(A.sum()), np.nonzero(A)
    x, y = (stars.col, stars.row) if "col" in stars else _pixel_of(s["header"], stars.ra, stars.dec)
    F, out = 10 ** (-0.4 * (stars.mag.to_numpy(float) - stars.mag.iloc[0])), []
    for xi, yi in zip(np.asarray(x, float), np.asarray(y, float)):
        R = psf(A.shape, yi, xi)
        b = n * float(R[B].mean()) if B.any() else 0.0
        out.append((float(R[A].sum()), b, R[A] - b / n))
    a, b = np.array([o[0] for o in out]), np.array([o[1] for o in out])
    g = a - b
    total = float(np.sum(F * g))  # light in the aperture, in units of the target's
    light = np.sum([f * o[2] for f, o in zip(F, out)], axis=0)
    cx, cy = (light @ c) / total, (light @ r) / total
    with np.errstate(divide="ignore", invalid="ignore"):
        d = pd.DataFrame(dict(aperture=a, background=b, net=g, share=F * g / total, bkg=b / g, col=[((c - cx) @ o[2]) for o in out] / g, row=[((r - cy) @ o[2]) for o in out] / g))
    return d.assign(model_centre_col=cx, model_centre_row=cy)


def could_produce(sectors: list, period: float, stars: pd.DataFrame, source: ns.Source, measured: list = None) -> pd.DataFrame:
    """`stars` (target first) with, per star: `need`, the change of its own light it would take; `able`; `misfit` of its predicted background and centre-of-light changes.

    Empty when a setting is missing or no sector is long enough.
    """
    use = [s for s in sectors if usable(s, period)]
    if ns.missing(source) or not use:
        return pd.DataFrame()
    M, mission = measured or [measure_sector(s, period) for s in use], ns.MISSIONS[source.mission]
    size2, share2, chi, n = 0.0, np.zeros(len(stars)), np.zeros(len(stars)), 0
    seen_net = []
    for s, m in zip(use, M):
        g = geometry(s, stars, mission)
        size2, share2 = size2 + m["size"] ** 2, share2 + g.share.to_numpy() ** 2
        for k in ("bkg", "col", "row"):
            p = g[k].to_numpy()
            err2 = m[k + "_err"] ** 2 + ((BKG_ERR[0] + BKG_ERR[1] * np.abs(p)) ** 2 if k == "bkg" else PLACE_ERR**2)
            chi += np.nan_to_num((m[k] - p) ** 2 / err2, nan=1e6, posinf=1e6)
            n += 1
        seen_net.append(g.net.to_numpy())
    with np.errstate(divide="ignore"):
        need = np.sqrt(size2 / share2)
    d = stars.reset_index(drop=True).assign(need=need, able=need <= MAX_CHANGE, misfit=chi, net=np.median(seen_net, axis=0), n_numbers=n)
    d.loc[0, "able"] = True
    d["misfit"] /= max(1.0, d.misfit[d.able].min() / n)
    return d


def off_star_score(table: pd.DataFrame) -> float:
    """How much better the best able neighbour explains the data than the star itself; 0 when no neighbour is able."""
    o = table.iloc[1:]
    o = o[o.able]
    return float(table.misfit.iloc[0] - o.misfit.min()) if len(o) else 0.0


def verdict(flags: dict, table: pd.DataFrame = None, score_limit: float = None, complete: bool = True, source: ns.Source = None, mag: float = None) -> dict:
    """One outcome for the star. `complete`: the list of stars reaches faint enough for this signal (``faintest_needed``).

    source : give it to keep to the brightness range the check was tested in; the star's `mag` is taken from `table` unless given. Without `source` there is no such limit
        (the P180 and P181 counts were made that way).
    sources : row numbers of the possible sources in `table`, best first.
    """
    if source is not None:
        mag = table.mag.iloc[0] if mag is None and table is not None and len(table) else mag
        if source.faintest_tested is None or mag is None or not np.isfinite(mag):
            return dict(outcome=NOT_CHECKED, why="brightness of the star, or the range the check was tested in, is not known", sources=[])
        if mag > source.faintest_tested:
            return dict(outcome=NOT_CHECKED, why=f"fainter than magnitude {source.faintest_tested:g}, where the check is not reliable yet", sources=[])
    if flags.get("flag") == NOT_CHECKED:
        return dict(outcome=NOT_CHECKED, why=flags["why"], sources=[])
    flagged = flags.get("flag") in ("off the star", "background light")
    if table is None or not len(table):
        return dict(outcome=NO_SOURCE, why=flags["flag"] + ", no list of stars", sources=[]) if flagged else dict(outcome=NOT_CHECKED, why="no sign in the light curve, no list of stars", sources=[])
    o = table.iloc[1:]
    o = o[o.able]
    if len(o) and off_star_score(table) > score_limit:
        near = o[o.misfit <= o.misfit.min() + SAME].sort_values(["misfit", "need"])
        return dict(outcome=NEIGHBOUR, why="a neighbour's place fits better", sources=near.index.to_list())
    if flagged:
        return dict(outcome=NO_SOURCE, why=flags["flag"] + ", no listed star fits better than the star itself", sources=[])
    if len(o):
        return dict(outcome=UNDECIDED, why=f"{len(o)} neighbours could produce it", sources=o.sort_values("need").index.to_list())
    if not complete:
        return dict(outcome=NOT_CHECKED, why="the list of stars does not reach faint enough", sources=[])
    return dict(outcome=NONE_ABLE, why="", sources=[])


def faintest_needed(size: float, mag: float) -> float:
    """Magnitude down to which a neighbour could make a wave of this relative size in a star of this magnitude, with all its light in the aperture."""
    return mag + 2.5 * np.log10(MAX_CHANGE / size)


# ---------------------------------------------------------------- C. comparison of stars after a full run
def strength(sectors: list, period: float) -> pd.DataFrame:
    """Complex strength (flux units, phase from time zero) at P, P/2 and 2P in every usable sector, with its error."""
    rows = []
    for s in sectors:
        if not usable(s, period):
            continue
        t = s["time"]
        q = _basis(_slow(t, max(2.0, 4 * period)))
        r = s["flux"] - q @ (q.T @ s["flux"])
        z = lambda p: 2 * np.exp(-2j * np.pi * t / p) @ r / len(t)  # noqa: E731
        err = np.sqrt(np.mean([abs(z(p)) ** 2 for p in _other_periods(period, t[-1] - t[0])]))
        rows.append(dict(sector=s["sector"], P=z(period), half=z(period / 2), double=z(2 * period), err=err))
    return pd.DataFrame(rows, columns=["sector", "P", "half", "double", "err"])


def compare_stars(target: list, neighbours: dict, period: float, ratio: float = 1.5, phase_tol: float = 0.1) -> dict:
    """Whose change is the largest, in flux and not relative to the star's own light? `neighbours`: name -> its sectors. Only sectors both stars have are compared.

    Returns outcome ("source is a neighbour", "no compared star is stronger", "undecided", "not checked"), the likely source and a table with one row per neighbour.
    """
    T = strength(target, period).set_index("sector")
    rows = []
    for name, S in neighbours.items():
        N = strength(S, period).set_index("sector")
        both = T.index.intersection(N.index)
        if not len(both):
            continue
        t, n = T.loc[both], N.loc[both]
        amp = {k: (float(np.sqrt(np.mean(np.abs(t[k]) ** 2))), float(np.sqrt(np.mean(np.abs(n[k]) ** 2)))) for k in ("P", "half", "double")}
        k = max(amp, key=lambda j: amp[j][1])  # the line that is strongest in the neighbour; ties of an eclipsing binary show at P or P/2
        k = "P" if amp["P"][1] >= 0.5 * amp[k][1] else k
        d = np.sum(n[k] * np.conj(t[k]))
        late = float(np.angle(d) / 2 / np.pi)
        rows.append(dict(name=name, sectors=len(both), line=k, target_flux=amp[k][0], neighbour_flux=amp[k][1], ratio=amp[k][1] / amp[k][0], phase=late,
                         steady=float(abs(d) / np.sum(np.abs(n[k] * np.conj(t[k])))), sigma=float(np.sqrt(np.mean(np.abs(n[k]) ** 2 / n.err**2)))))
    if not rows:
        return dict(outcome=NOT_CHECKED, source=None, table=pd.DataFrame())
    d = pd.DataFrame(rows).sort_values("neighbour_flux", ascending=False).reset_index(drop=True)
    lined = (d.phase.abs() < phase_tol) | (d.phase.abs() > 0.5 - phase_tol)
    yes = d[(d.ratio > ratio) & lined & (d.steady > 0.8) & (d.sigma > 4)]
    if len(yes):
        return dict(outcome="source is a neighbour", source=yes["name"].iloc[0], table=d)
    return dict(outcome=NONE_STRONGER if (d.ratio < 1 / ratio).all() else UNDECIDED, source=None, table=d)
