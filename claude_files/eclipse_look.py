"""Second look for eclipses on stars the pipeline declined (P136). TESTED AND NOT ADOPTED (2026-12-22): off, called by nothing.

It recovers EBs but adds wrong periods on the dev sets and quiet stars: ``reports/2026-12-22_p135-eb-sample/``.

Design and the physical reason for each test: ``tools/eb_second_look/DESIGN.md``. It never changes a gate, a candidate or an existing answer:
``second_look`` returns ``period=None`` at once when the pipeline already has one. All measurements are returned whatever the verdict, so an
"EB-like" flag (T29) can reuse them.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np
from scipy.ndimage import median_filter


SEASON_DAYS = 400.0
SUBMULTIPLES = (2, 3, 4, 5, 6)


@dataclass(frozen=True)
class Limits:
    """Starting values from the design note. Only ``min_snr`` and ``max_depth_scatter`` may be tuned (tuning half only)."""
    min_snr: float = 12.0            # significance of the folded dip
    max_depth_scatter: float = 0.35  # robust scatter of single-eclipse depths / median depth, beyond noise
    min_single_snr: float = 3.0      # median single-eclipse depth / its own error
    min_eclipses: int = 3            # separate eclipses with data
    min_orbits: int = 2              # in at least this many 13.7-d stretches
    min_present: float = 0.8         # share of cycles with data that show a dip (> half the median depth)
    max_width: float = 0.15          # eclipse width / period: detached systems only
    min_dip_over_bump: float = 2.0   # dip significance / best upward box at the same period
    max_edge_frac: float = 0.34      # share of eclipses within edge_days of a gap
    edge_days: float = 0.75
    near_equal: float = 0.8          # odd/even depth ratio above which P/2 is reported (P103 rule)


def flatten(t, f, width_days):
    """Subtract a running median, separately on each stretch of data without a gap longer than 0.5 d."""
    dt = np.median(np.diff(t))
    out = np.empty_like(f)
    for ix in np.split(np.arange(t.size), np.flatnonzero(np.diff(t) > 0.5) + 1):
        out[ix] = f[ix] - median_filter(f[ix], size=min(max(3, int(width_days / dt) | 1), 2 * ix.size + 1), mode="nearest")
    return out


def _fullest(t, days):
    """Slice of the ``days``-long stretch holding the most points."""
    hi = np.searchsorted(t, t + days)
    k = int(np.argmax(hi - np.arange(t.size)))
    return slice(k, int(hi[k]))


def _best_box(t, y, P, nb, widths):
    """Deepest and highest box of the folded curve: (dip S/N numerator, phase bin, width), (bump numerator). y has zero median."""
    b = np.minimum(((t / P) % 1.0 * nb).astype(int), nb - 1)
    n = np.bincount(b, minlength=nb).astype(float)
    s = np.bincount(b, y, minlength=nb)
    cn, cs = np.cumsum(np.r_[0, n, n]), np.cumsum(np.r_[0, s, s])
    lo, hi = (0.0, 0, 1), 0.0
    for w in widths:
        nw, sw = cn[w:w + nb] - cn[:nb], cs[w:w + nb] - cs[:nb]
        z = np.divide(sw, np.sqrt(nw), out=np.zeros(nb), where=nw > 0)
        k = int(np.argmin(z))
        if -z[k] > lo[0]:
            lo = (-z[k], k, w)
        hi = max(hi, float(z.max()))
    return lo, hi


def measure(t, f, P0, lim=Limits(), half_range=0.02):
    """Refine P near P0 and measure the eclipses there. ``t`` in days, ``f`` relative flux - 1, finite values only."""
    dt = float(np.median(np.diff(t)))
    y = flatten(t, f, max(3 * lim.max_width * P0, 0.5))
    y = y - np.median(y)
    sig = 1.4826 * np.median(np.abs(y)) or np.std(y)
    nb = int(np.clip(P0 / dt, 20, 200))
    widths = sorted({int(w) for w in np.unique(np.round(np.geomspace(1, max(1, lim.max_width * nb), 7)))})
    span = t[-1] - t[0]
    # Multi-year data need a very fine period grid. So search the whole range on the fullest SEASON_DAYS, then a narrow one on everything (10x faster).
    P, half = P0, half_range * P0
    first = _fullest(t, SEASON_DAYS) if span > SEASON_DAYS else slice(None)
    for part in ((first, slice(None)) if span > SEASON_DAYS else (first,)):
        tt, yy = t[part], y[part]
        step = P0 * max(2 * dt, P0 / nb) / (tt[-1] - tt[0]) / 2  # half an eclipse-scale drift over this stretch
        n = int(min(4000, np.ceil(half / step)))
        grid = P + np.arange(-n, n + 1) * half / n
        z = [_best_box(tt, yy, q, nb, widths) for q in grid]
        k = int(np.argmax([a[0][0] for a in z]))
        P, half, ((dip, b, w), bump) = float(grid[k]), 2 * half / n, z[k]
    width, phase = w / nb, (b + w / 2) / nb
    x = (t / P - phase + 0.5) % 1.0 - 0.5
    cyc = np.round(t / P - phase).astype(int)
    inn, near = np.abs(x) <= width / 2, (np.abs(x) > width) & (np.abs(x) <= 3 * width)
    d, e, tc = [], [], []
    for c in np.unique(cyc[inn]):
        i, o = inn & (cyc == c), near & (cyc == c)
        if i.sum() >= max(1, 0.5 * width * P / dt) and o.sum() >= 2:
            d.append(np.median(y[o]) - np.mean(y[i])); e.append(sig * np.sqrt(1 / i.sum() + 1.57 / o.sum())); tc.append((c + phase) * P)
    d, e, tc = np.array(d), np.array(e), np.array(tc)
    r = dict(period=P, trial=float(P0), snr=dip / sig, bump_ratio=dip / max(bump, 1e-12), width=width, n_eclipses=int(d.size), sigma=float(sig))
    if d.size < 2:
        return r | dict(depth=np.nan)
    med = float(np.median(d))
    rob = 1.4826 * np.median(np.abs(d - med))
    cy = np.round(tc / P - phase).astype(int)
    odd, even = d[cy % 2 == 1], d[cy % 2 == 0]
    ed = np.r_[t[0], t[np.flatnonzero(np.diff(t) > 0.5)], t[np.flatnonzero(np.diff(t) > 0.5) + 1], t[-1]]
    r.update(depth=med, single_snr=float(np.median(d / e)), present=float(np.mean(d > 0.5 * med)), depth_scatter=float(np.sqrt(max(rob**2 - np.median(e)**2, 0)) / abs(med)),
             n_orbits=int(np.unique(np.floor((tc - t[0]) / 13.7)).size), edge_frac=float(np.mean(np.min(np.abs(tc[:, None] - ed), axis=1) < lim.edge_days)),
             odd_even_ratio=float(min(np.median(odd), np.median(even)) / max(np.median(odd), np.median(even))) if odd.size and even.size else np.nan)
    return r


def failed_tests(m, lim=Limits()):
    """Names of the tests a measurement fails (empty list: accepted)."""
    if not np.isfinite(m.get("depth", np.nan)) or m["depth"] <= 0:
        return ["no_eclipses"]
    ok = dict(snr=m["snr"] >= lim.min_snr, single_snr=m["single_snr"] >= lim.min_single_snr, n_eclipses=m["n_eclipses"] >= lim.min_eclipses,
              n_orbits=m["n_orbits"] >= lim.min_orbits, present=m["present"] >= lim.min_present, depth_scatter=m["depth_scatter"] <= lim.max_depth_scatter,
              width=m["width"] < lim.max_width, bump=m["bump_ratio"] >= lim.min_dip_over_bump, edges=m["edge_frac"] <= lim.max_edge_frac)
    return [k for k, v in ok.items() if not v]


def measure_all(t, f, periods, p_min, p_max, lim=Limits()):
    """Measurements at every trial period: the given ones, their doubles and halves, inside [p_min, p_max], near-duplicates merged,
    then the submultiples of every trial that passes."""
    ok = np.isfinite(f)
    t, f = np.asarray(t)[ok], np.asarray(f)[ok]
    trials = []
    for p in sorted(x for c in periods for x in (c / 2, c, 2 * c)):
        if p_min <= p <= p_max and not (trials and abs(p / trials[-1] - 1) < 0.02):
            trials.append(p)
    ms = [measure(t, f, p, lim) for p in trials]
    # Folding at 3 or 5 times the true period still shows clean eclipses (every third, every fifth). Try the shorter repeats of each accepted trial:
    # the true one holds more eclipses, so it wins on significance in ``decide``.
    for m in [m for m in ms if not failed_tests(m, lim)]:
        ms += [measure(t, f, m["period"] / k, lim, half_range=0.005) for k in SUBMULTIPLES if m["period"] / k >= p_min]
    return ms


def decide(ms, p_max, lim=Limits()):
    """(period or None, winning measurement or None). The most significant passing trial wins; its double is reported when odd and even eclipses
    differ (depth ratio < near_equal)."""
    good = [m for m in ms if not failed_tests(m, lim)]
    if not good:
        return None, None
    best = max(good, key=lambda m: m["snr"])
    P = best["period"]
    if np.isfinite(best["odd_even_ratio"]) and best["odd_even_ratio"] < lim.near_equal and 2 * P <= p_max:
        P = 2 * P
    return P, best


def second_look(t, f, result, lim=Limits()):
    """``dict(period, measurements, limits)`` for one star; ``period`` is None unless the pipeline declined and every test passes.

    ``result`` is ``comb_fit.fit_rotation_period``'s EnsembleResult; the trials start from its fitted candidates only.
    """
    if result.success:
        return dict(period=None, measurements=[], limits=asdict(lim))
    tt = np.asarray(t)[np.isfinite(f)]
    sr = result.searchable_range or dict(p_min=0.125, p_max=(tt[-1] - tt[0]) / 2)
    ms = measure_all(t, f, [c.period for c in result.candidates], sr["p_min"], sr["p_max"], lim)
    return dict(period=decide(ms, sr["p_max"], lim)[0], measurements=ms, limits=asdict(lim))
