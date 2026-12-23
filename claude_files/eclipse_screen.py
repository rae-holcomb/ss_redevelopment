"""Eclipse check for the quiet-star pool (P138). Separate from the P102/P113 screen: nothing in the pipeline or ``lc_class`` calls it.

The older screen folds one sector at a time and keeps one sector per star, so eclipses with one event per sector can never pass and a star can
fail on the sector that happens to be kept. This check looks at all sectors together, in SAP and PDCSAP, in two ways:

* **Single dips** (``find_events``): box averages of 1-8 h on flattened flux, in units of the robust scatter of the same box averages, so slow and
  correlated noise raises the bar. Needs no period: two eclipses years apart count.
* **Folded dips** (``fold``): box search on up to three neighbouring sectors, flux clipped at 5 sigma so one deep event cannot win alone.

Every measurement is made for dips and, identically, for bumps (flux upside down). Eclipses go only down; noise and most artefacts go both ways, so
the bumps say how often noise alone would be flagged. ``measure_star`` returns numbers only; ``decide`` applies ``Limits``.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.ndimage import median_filter

BIN_DAYS = 10 / 1440
FLAT_DAYS = 1.5                       # running-median width: keeps eclipses up to about 0.6 d
GAP_DAYS = 0.5                        # a longer gap starts a new stretch
DURATIONS_H = (1.0, 2.0, 4.0, 8.0)
EDGE_DAYS = 0.35                      # dips this close to a stretch's end are recorded but never counted
EVENT_MIN = 5.0                       # record events from here; the limits are higher
FOLD_BIN = 30 / 1440
FOLD_DUR = (0.06, 0.12, 0.24)
FOLD_CLIP = 5.0
MAX_EVENTS = 60                       # per sector, flux and sign


@dataclass(frozen=True)
class Limits:
    """Set on the tuning half only; see ``tools/quiet_stars/ECLIPSE_CHECK.md``. A star is flagged when any route passes in either flux."""
    pair_snr: float = 10.0            # second-strongest dip of similar depth
    pair_ratio: float = 1.5           # ... over the same number for bumps
    single_snr: float = 25.0          # strongest dip, seen in both fluxes at the same time
    single_ratio: float = 2.0
    fold_snr: float = 10.0
    fold_ratio: float = 1.25
    fold_present: float = 0.7         # share of folded events deeper than half the median event
    sap_factor: float = 3.0           # the three S/N limits are this much higher in SAP, which keeps the spacecraft's own dips


def robust_std(y) -> float:
    y = y[np.isfinite(y)]
    return float(1.4826 * np.median(np.abs(y - np.median(y)))) if y.size else np.nan


def regular(t, f, step):
    """Mean flux on an even grid (NaN where empty): (time of bin centres, flux)."""
    k = np.floor((t - t[0]) / step).astype(int)
    n = np.bincount(k)
    with np.errstate(invalid="ignore"):
        return t[0] + (np.arange(n.size) + 0.5) * step, np.where(n > 0, np.bincount(k, f) / n, np.nan)


def flatten(t, f):
    """List of (t, y) stretches: 10-min bins (or the native cadence if longer) minus a running median. Stretches under 1 d are dropped."""
    ok = np.isfinite(t) & np.isfinite(f)
    t, f = np.asarray(t, float)[ok], np.asarray(f, float)[ok]
    out = []
    if t.size < 50:
        return out
    step = max(BIN_DAYS, float(np.median(np.diff(t))))
    for ix in np.split(np.arange(t.size), np.flatnonzero(np.diff(t) > GAP_DAYS) + 1):
        if ix.size < 20 or np.ptp(t[ix]) < 1.0:
            continue
        g, y = regular(t[ix], f[ix], step)
        ok = np.isfinite(y)
        base = median_filter(np.interp(g, g[ok], y[ok]), size=int(FLAT_DAYS / step) | 1, mode="nearest")
        out.append((g, y - base))
    return out


def _box_mean(y, w):
    """Mean over ``w`` neighbouring bins, centred; NaN where fewer than 60% of them hold data."""
    ok = np.isfinite(y)
    c, s = np.cumsum(np.r_[0, ok]), np.cumsum(np.r_[0, np.where(ok, y, 0.0)])
    i = np.arange(y.size)
    lo, hi = np.maximum(i - w // 2, 0), np.minimum(i - w // 2 + w, y.size)
    n = c[hi] - c[lo]
    return np.where(n >= max(1, 0.6 * w), (s[hi] - s[lo]) / np.maximum(n, 1), np.nan)


def find_events(stretches, sign=-1):
    """Dips (``sign=-1``) or bumps (+1) of one sector, strongest first, not overlapping:
    dict(t, snr, depth, dur_h, edge) with ``depth`` > 0 and ``edge`` in days to the nearest end of the stretch."""
    if not stretches:
        return []
    step = stretches[0][0][1] - stretches[0][0][0]
    cand = []
    for dur in DURATIONS_H:
        w = max(1, int(round(dur / 24 / step)))
        m = [_box_mean(y, w) for _, y in stretches]
        s = robust_std(np.concatenate(m))
        if not s > 0:
            continue
        for (g, _), a in zip(stretches, m):
            z = np.nan_to_num(sign * a / s)
            for k in np.flatnonzero((z >= EVENT_MIN) & (z >= np.r_[-np.inf, z[:-1]]) & (z >= np.r_[z[1:], -np.inf])):
                cand.append(dict(t=float(g[k]), snr=float(z[k]), depth=float(sign * a[k]), dur_h=dur, edge=float(min(g[k] - g[0], g[-1] - g[k]))))
    out = []
    for c in sorted(cand, key=lambda c: -c["snr"]):
        if all(abs(c["t"] - o["t"]) > 0.6 * max(c["dur_h"], o["dur_h"], 4.0) / 24 for o in out):
            out.append(c)
            if len(out) >= MAX_EVENTS:
                break
    return out


def pair_snr(events) -> float:
    """S/N of the weaker of the best pair of counted events whose depths agree within a factor 2 (0 if no pair)."""
    e = sorted((e for e in events if e["edge"] >= EDGE_DAYS), key=lambda e: -e["snr"])
    for j in range(1, len(e)):
        if any(0.5 <= e[j]["depth"] / e[i]["depth"] <= 2 for i in range(j)):
            return e[j]["snr"]
    return 0.0


def _red_factor(stretches, step, dur) -> float:
    """How much larger the scatter of ``dur``-long averages is than for white noise (at least 1)."""
    w = max(1, int(round(dur / step)))
    m = robust_std(np.concatenate([_box_mean(y, w) for _, y in stretches]))
    s = robust_std(np.concatenate([y for _, y in stretches]))
    return max(1.0, m / (s / np.sqrt(w))) if s > 0 else 1.0


def chunks(sectors):
    """Runs of up to three neighbouring sectors, from sorted sector numbers: lists of indices."""
    out = []
    for i, s in enumerate(sectors):
        if out and s - sectors[out[-1][-1]] == 1 and len(out[-1]) < 3:
            out[-1].append(i)
        else:
            out.append([i])
    return out


def fold(stretches, pmin=0.3, pmax=None) -> dict:
    """Best folded dip of one run of sectors: ``snr`` (lowered for correlated noise), ``ratio`` to the best folded bump, period, depth, events."""
    from astropy.timeseries import BoxLeastSquares
    none = dict(snr=0.0, ratio=0.0, period=np.nan, t0=np.nan, dur=np.nan, depth=np.nan, n_events=0, present=0.0, bump_snr=0.0)
    if not stretches:
        return none
    b = [regular(g[np.isfinite(y)], y[np.isfinite(y)], FOLD_BIN) for g, y in stretches]
    raw_t, raw_y = np.concatenate([g for g, _ in b]), np.concatenate([y for _, y in b])
    ok = np.isfinite(raw_y)
    t, y = raw_t[ok], raw_y[ok]
    s = robust_std(y)
    if t.size < 100 or not s > 0:
        return none
    c = np.clip(y - np.median(y), -FOLD_CLIP * s, FOLD_CLIP * s)
    span = np.ptp(t)
    pmax = pmax or span / 2
    f = np.arange(1 / pmax, 1 / pmin, 0.5 * FOLD_DUR[0] / span)
    red = {d: _red_factor(b, FOLD_BIN, d) for d in FOLD_DUR}
    out = {}
    for sign in (1, -1):
        # Rank on ``power``, never ``depth_snr``: at a trial period where no dip fits, astropy 7.1 leaves ``depth_snr`` uninitialised (random
        # values, 1e3-1e9, different on every call; seen 2026-12-22), while ``power`` is -inf there.
        m = BoxLeastSquares(t, sign * c / s, dy=1.0)
        rs = [m.power(1 / f, d, objective="snr") for d in FOLD_DUR]
        z = np.array([np.where(np.isfinite(r.power), r.power, 0.0) / red[d] for r, d in zip(rs, FOLD_DUR)])
        i, k = np.unravel_index(int(np.argmax(z)), z.shape)
        out[sign] = (float(z[i, k]), float(rs[i].period[k]), float(rs[i].transit_time[k]), FOLD_DUR[i])
    snr, P, t0, dur = out[1]
    n = np.round((t - t0) / P)
    hit = np.abs(t - t0 - n * P) < dur / 2
    d = np.array([-np.mean(y[hit & (n == e)]) for e in np.unique(n[hit])])
    med = float(np.median(d)) if d.size else np.nan
    return dict(snr=snr, ratio=snr / max(out[-1][0], 1e-9), period=P, t0=t0, dur=dur, depth=med, n_events=int(d.size),
                present=float(np.mean(d > 0.5 * med)) if d.size and med > 0 else 0.0, bump_snr=out[-1][0])


def measure_star(fluxes: dict) -> dict:
    """``fluxes``: {"sap": [(sector, t, relative flux), ...], "pdcsap": [...]}. Returns {flux: dict(dips, bumps, folds)}; every event has its sector."""
    out = {}
    for name, secs in fluxes.items():
        secs = sorted(((int(s), *flatten_one) for s, *flatten_one in secs), key=lambda x: x[0])
        flat = [flatten(t, f) for _, t, f in secs]
        ev = {k: [dict(e, sector=s) for (s, *_), st in zip(secs, flat) for e in find_events(st, sg)] for k, sg in (("dips", -1), ("bumps", 1))}
        ev["folds"] = [dict(fold([p for i in c for p in flat[i]]), sectors=[secs[i][0] for i in c]) for c in chunks([s for s, *_ in secs])]
        out[name] = ev
    return out


def scores(m: dict, flip: bool = False) -> dict:
    """Star-level numbers per flux from ``measure_star``. ``flip`` swaps dips and bumps (the noise control; folds are swapped by S/N only)."""
    a, b = ("bumps", "dips") if flip else ("dips", "bumps")
    out = {}
    for k, v in m.items():
        good = [e for e in v[a] if e["edge"] >= EDGE_DAYS]
        top = max(good, key=lambda e: e["snr"], default=None)
        other = {o: [e["t"] for e in w[a] if e["snr"] >= 0.3 * (top["snr"] if top else 0)] for o, w in m.items() if o != k}
        both = bool(top) and all(any(abs(top["t"] - x) < 0.15 for x in ts) for ts in other.values())
        p, q = pair_snr(v[a]), pair_snr(v[b])
        q1 = max((e["snr"] for e in v[b] if e["edge"] >= EDGE_DAYS), default=0.0)
        fo = [f for f in v["folds"] if f["n_events"] >= 2]
        z = [(f["bump_snr"], 1 / max(f["ratio"], 1e-9), 1.0) if flip else (f["snr"], f["ratio"], f["present"]) for f in fo]
        out[k] = dict(pair_snr=p, pair_ratio=p / max(q, EVENT_MIN), single_snr=top["snr"] if top else 0.0, single_both=both,
                      single_ratio=(top["snr"] if top else 0.0) / max(q1, EVENT_MIN), folds=z)
    return out


def decide(s: dict, lim: Limits = Limits()) -> list:
    """Routes that flag the star, e.g. ``["pair:sap", "fold:pdcsap"]``; empty list: not flagged."""
    out = []
    for k, v in s.items():
        x = lim.sap_factor if k == "sap" else 1.0
        if v["pair_snr"] >= x * lim.pair_snr and v["pair_ratio"] >= lim.pair_ratio:
            out.append(f"pair:{k}")
        if v["single_both"] and v["single_snr"] >= x * lim.single_snr and v["single_ratio"] >= lim.single_ratio:
            out.append(f"single:{k}")
        if any(z >= x * lim.fold_snr and r >= lim.fold_ratio and p >= lim.fold_present for z, r, p in v["folds"]):
            out.append(f"fold:{k}")
    return out
