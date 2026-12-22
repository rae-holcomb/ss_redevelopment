"""
noise_pool.py

Choosing real light curves to use as *noise* for injection-recovery training sets (P102).

Principle: **label, don't just cut.** Every candidate gets a class and the reasons for it; nothing here picks "the
flattest" stars. Picking the flattest would make the noise unrealistically clean, which is the opposite of what the
training set needs (the ranker must see TESS's orbit-locked systematics in its noise).

Survey-agnostic by design (a possible future SING tool): nothing below knows about TESS except the explicit
``TESS_*`` defaults, which callers may replace. Light-curve checks take plain ``(time, flux)`` arrays in days and
relative flux; coverage takes a sector (or visit) list plus two mappings (visit -> year, visit -> cadence).

Classes (``CLASSES``):

- ``quiet``                   noise pool.
- ``systematic_common_mode``  noise pool (kept on purpose: its strongest signal is shared by its detector neighbours,
                              i.e. instrumental).
- ``contaminated_neighbour``  labelled subset (a known variable within the aperture-scale radius).
- ``periodic_low_amplitude``  out of the noise pool (persistent weak periodicity of its own).
- ``variable``                out of the noise pool (catalogue variable / rotator, or clear light-curve variability:
                              EB-like dips, strong periodicity, flaring). Clear EBs and pulsators are future labelled
                              periodic variables with their true period (EBs: orbital), not decline negatives
                              (Rae, 2026-12-16): the ranker reports any periodic signal and a type flag runs after it.

``catalog_class`` is applied to every candidate from catalogues alone; ``lc_class`` refines it for stars whose light
curves were checked.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Iterable, Mapping, Optional, Sequence

import numpy as np
import pandas as pd

CLASSES = ("quiet", "systematic_common_mode", "contaminated_neighbour", "periodic_low_amplitude", "variable")
NOISE_POOL_CLASSES = ("quiet", "systematic_common_mode")

# ---------------------------------------------------------------------------------------------------------------
# TESS defaults (replaceable)
# ---------------------------------------------------------------------------------------------------------------
#: First sector of each TESS cycle (year); cycle N runs to TESS_CYCLE_STARTS[N] - 1. Cycle 8 starts at S97 (longer
#: Year-8 pointings); cycle 9's start (S112) is the planned one.
TESS_CYCLE_STARTS = {1: 1, 2: 14, 3: 27, 4: 40, 5: 56, 6: 70, 7: 84, 8: 97, 9: 112}


def tess_cycle(sector: int) -> int:
    """TESS cycle (observing year) of a sector."""
    s = int(sector)
    if s < 1:
        raise ValueError(f"bad sector {sector}")
    return max(c for c, s0 in TESS_CYCLE_STARTS.items() if s >= s0)


def tess_ffi_cadence_s(sector: int) -> int:
    """FFI cadence in seconds: 1800 (S1-26), 600 (S27-55), 200 (S56+)."""
    s = int(sector)
    return 1800 if s <= 26 else (600 if s <= 55 else 200)


# ---------------------------------------------------------------------------------------------------------------
# Coverage signature
# ---------------------------------------------------------------------------------------------------------------
def longest_run(visits: Iterable[int]) -> int:
    """Length of the longest run of consecutive visit numbers (e.g. sectors 1,2,3,7 -> 3)."""
    v = sorted(set(int(x) for x in visits))
    if not v:
        return 0
    best = cur = 1
    for a, b in zip(v[:-1], v[1:]):
        cur = cur + 1 if b == a + 1 else 1
        best = max(best, cur)
    return best


def coverage_signature(visits: Iterable[int], year_of: Callable[[int], int] = tess_cycle,
                       cadence_of: Callable[[int], int] = tess_ffi_cadence_s) -> dict:
    """Summary of one star's coverage: number of visits, years, longest unbroken run, cadences, cadence mix label.

    ``cadence_mix`` is the sorted set of cadences in seconds joined by '+', e.g. ``"200"`` or ``"200+600+1800"``.
    """
    v = sorted(set(int(x) for x in visits))
    cads = sorted({int(cadence_of(s)) for s in v}, reverse=True)
    years = sorted({int(year_of(s)) for s in v})
    return dict(n_sectors=len(v), n_years=len(years), longest_run=longest_run(v),
                first_sector=v[0] if v else np.nan, last_sector=v[-1] if v else np.nan,
                cadence_mix="+".join(str(c) for c in sorted(cads)) if v else "",
                years="-".join(str(y) for y in years))


def coverage_class(sig: Mapping) -> str:
    """Coarse coverage class used for oversampling rare cases.

    ``cvz_multiyear`` (>= 3 years and a run of >= 6 sectors), ``multiyear`` (>= 2 years), ``single_sector``,
    ``single_year_multi``; ``none`` if no sector.
    """
    n, ny, run = sig["n_sectors"], sig["n_years"], sig["longest_run"]
    if n == 0:
        return "none"
    if ny >= 3 and run >= 6:
        return "cvz_multiyear"
    if ny >= 2:
        return "multiyear"
    if n == 1:
        return "single_sector"
    return "single_year_multi"


# ---------------------------------------------------------------------------------------------------------------
# Sky strata
# ---------------------------------------------------------------------------------------------------------------
#: Ecliptic-latitude band edges (|beta|, deg). 0-6: the ecliptic strip TESS skipped in Years 1-4; 78-90: the CVZ.
ECL_EDGES = (0.0, 6.0, 30.0, 54.0, 78.0, 90.0001)
ECL_LABELS = ("ecl00-06", "ecl06-30", "ecl30-54", "ecl54-78", "cvz78-90")
#: Galactic-latitude band edges (|b|, deg).
GAL_EDGES = (0.0, 10.0, 30.0, 90.0001)
GAL_LABELS = ("plane", "mid", "high")


def _band(x, edges, labels):
    x = np.abs(np.asarray(x, float))
    idx = np.clip(np.searchsorted(edges, x, side="right") - 1, 0, len(labels) - 1)
    return np.asarray(labels, dtype=object)[idx]


def sky_cell(ecl_lat, gal_lat) -> np.ndarray:
    """Stratum label ``<ecl band>_<N|S>_<gal band>`` from ecliptic and galactic latitude (deg); arrays allowed."""
    beta = np.asarray(ecl_lat, float)
    hemi = np.where(beta >= 0, "N", "S")
    e, g = _band(beta, ECL_EDGES, ECL_LABELS), _band(gal_lat, GAL_EDGES, GAL_LABELS)
    return np.array([f"{a}_{h}_{c}" for a, h, c in zip(np.atleast_1d(e), np.atleast_1d(hemi), np.atleast_1d(g))],
                    dtype=object)


def allocate(pop_counts: Mapping[str, float], n_total: int, floor: int, available: Optional[Mapping[str, int]] = None
             ) -> dict:
    """Stratified allocation: roughly proportional to ``pop_counts`` with at least ``floor`` per non-empty cell.

    Cells are capped at ``available[cell]`` when given; the shortfall is re-spread proportionally over cells with
    room. Returns ``{cell: n}`` with sum <= n_total (== n_total unless the caps bind everywhere).
    """
    cells = [c for c, v in pop_counts.items() if v > 0]
    cap = {c: (int(available[c]) if available is not None else 10 ** 12) for c in cells}
    lo = {c: min(floor, cap[c]) for c in cells}
    fixed: dict = {}
    share: dict = {}
    for _ in range(len(cells) + 1):  # pin cells whose proportional share falls below the floor or above the cap
        free = [c for c in cells if c not in fixed]
        budget = n_total - sum(fixed.values())
        if not free or budget <= 0:
            break
        w = sum(pop_counts[c] for c in free)
        share = {c: budget * pop_counts[c] / w for c in free}
        pin = {c: (lo[c] if share[c] < lo[c] else cap[c]) for c in free if share[c] < lo[c] or share[c] > cap[c]}
        if not pin:
            break
        fixed.update(pin)
    n = {c: fixed.get(c, lo[c]) for c in cells}
    free = [c for c in cells if c not in fixed]
    if free and share:
        for c in free:
            n[c] = int(np.floor(share[c]))
        left = n_total - sum(n.values())
        for c in sorted(free, key=lambda c: share[c] - n[c], reverse=True):
            if left <= 0:
                break
            if n[c] < cap[c]:
                n[c] += 1
                left -= 1
    return n


def choose_pipeline(sectors_by_pipeline: Mapping[str, Sequence[int]], preferred: str = "spoc",
                    fallback: str = "qlp") -> str:
    """One pipeline per star, never mixed within a light curve (Rae, 2026-12-16): ``preferred`` when it covers every
    sector the star has in any pipeline, else ``fallback`` for all sectors (``none`` when neither has any sector).
    A fallback star loses the sectors only ``preferred`` has; the caller should record that."""
    allsec = set().union(*[set(v) for v in sectors_by_pipeline.values()]) if sectors_by_pipeline else set()
    if not allsec:
        return "none"
    if allsec <= set(sectors_by_pipeline.get(preferred, ())):
        return preferred
    return fallback if sectors_by_pipeline.get(fallback) else preferred


def pick_groups(group_sizes: Mapping, n_min: Optional[int], seed: int) -> list:
    """Whole groups (e.g. sky cones, whose members are each other's common-mode neighbours) in a seeded random order
    until their sizes sum to at least ``n_min``; all groups when ``n_min`` is None. Returns the sorted group ids."""
    ids = np.array(sorted(group_sizes))
    if n_min is None:
        return ids.tolist()
    order = np.random.default_rng(seed).permutation(ids)
    cum = np.cumsum([group_sizes[g] for g in order])
    k = int(min(np.searchsorted(cum, n_min) + 1, len(order)))
    return sorted(order[:k].tolist())


def cap_class_share(groups, classes, capped: str, keep: Sequence[str], max_share, floor: int = 0,
                    seed: int = 0) -> np.ndarray:
    """Which kept stars go into the pool when class ``capped`` may be at most ``max_share`` of each group's pool.
    ``max_share`` is one float, or a mapping group -> share with an optional ``"default"`` entry.

    Stars whose class is in ``keep`` are eligible; all eligible non-``capped`` stars enter. Per group, ``capped`` stars
    enter up to ``floor(max_share / (1 - max_share) * n_other)``, raised (if needed) so the group's pool reaches ``floor``
    stars; which ones is a seeded random choice. Returns a boolean array aligned with the inputs.
    """
    shares = dict(max_share) if isinstance(max_share, Mapping) else {"default": max_share}
    if any(not 0 <= v < 1 for v in shares.values()):
        raise ValueError("max_share must be in [0, 1)")
    g = np.asarray(groups, dtype=object)
    c = np.asarray(classes, dtype=object)
    elig = np.isin(c, list(keep))
    is_cap = elig & (c == capped)
    out = elig & ~is_cap
    rng = np.random.default_rng(seed)
    for grp in sorted(set(g[elig].tolist()), key=str):
        idx = np.flatnonzero(is_cap & (g == grp))
        n_other = int((out & (g == grp)).sum())
        sh = shares[grp] if grp in shares else shares["default"]
        n_cap = max(int(np.floor(sh / (1 - sh) * n_other + 1e-9)), floor - n_other, 0)
        out[rng.permutation(idx)[:min(n_cap, len(idx))]] = True
    return out


def spread_draw(bins, cells, cones, n_per_bin: int, cone_cap, seed: int = 0, bin_order=None, priority=None,
                weights=None, min_per_cell: int = 0) -> np.ndarray:
    """Draw up to ``n_per_bin`` stars per bin (e.g. Tmag), spread evenly over sky cells and capped per cone.

    Within a bin, cells are visited round-robin (in a seeded random order), each time taking the next star of that cell
    whose cone holds fewer than its cap of drawn stars, over all bins (``cone_cap``: an int, or a mapping cone -> cap with
    an optional ``"default"``). ``priority`` stars (boolean array) are all taken first, round-robin over cells, before
    any other star; the rest are taken in a seeded order that favours larger ``weights`` (sampling without replacement
    with probability proportional to weight; Efraimidis & Spirakis keys). Bins are filled scarcest first (or in
    ``bin_order``) so the cone cap does not starve a thin bin. ``min_per_cell`` > 0 first gives every cell of a bin up
    to that many stars (priority stars first, then by weight), so a priority tier that is plentiful in a few cells (e.g.
    many-sector CVZ stars) cannot fill a bin alone. Returns a boolean array aligned with the inputs.
    """
    b = np.asarray(bins, dtype=object)
    c = np.asarray(cells, dtype=object)
    k = np.asarray(cones)
    pr = np.zeros(len(b), bool) if priority is None else np.asarray(priority, bool)
    w = np.ones(len(b)) if weights is None else np.asarray(weights, float)
    if np.any(w <= 0):
        raise ValueError("weights must be positive")
    caps = dict(cone_cap) if isinstance(cone_cap, Mapping) else {"default": cone_cap}
    cap_of = lambda cone: caps.get(cone, caps.get("default"))  # noqa: E731
    rng = np.random.default_rng(seed)
    key = -np.log(rng.random(len(b))) / w  # smaller key = earlier; ~ draw proportional to w without replacement
    out = np.zeros(len(b), bool)
    used: dict = {}
    order = list(bin_order) if bin_order is not None else sorted(set(b.tolist()), key=lambda x: ((b == x).sum(), str(x)))
    def take(i):
        out[i] = True
        used[k[i]] = used.get(k[i], 0) + 1

    for bn in order:
        n = 0
        if min_per_cell > 0:
            sel = b == bn
            for cl in rng.permutation(sorted(set(c[sel].tolist()), key=str)):
                idx = np.flatnonzero(sel & (c == cl))
                idx = idx[np.lexsort((key[idx], ~pr[idx]))]
                got = 0
                for i in idx:
                    if got >= min_per_cell or n >= n_per_bin:
                        break
                    if used.get(k[i], 0) < cap_of(k[i]):
                        take(i)
                        got += 1
                        n += 1
        for tier in (True, False):
            if n >= n_per_bin:
                break
            sel = (b == bn) & (pr == tier) & ~out
            queues = {cl: list(np.flatnonzero(sel & (c == cl))[np.argsort(key[sel & (c == cl)], kind="stable")])
                      for cl in sorted(set(c[sel].tolist()), key=str)}
            cell_order = list(rng.permutation(sorted(queues, key=str))) if queues else []
            while n < n_per_bin and cell_order:
                for cl in list(cell_order):
                    q = queues[cl]
                    while q and used.get(k[q[0]], 0) >= cap_of(k[q[0]]):
                        q.pop(0)
                    if not q:
                        cell_order.remove(cl)
                        continue
                    i = q.pop(0)
                    out[i] = True
                    used[k[i]] = used.get(k[i], 0) + 1
                    n += 1
                    if n >= n_per_bin:
                        break
    return out


def restore_weights(pop_counts: Mapping[str, float], drawn_counts: Mapping[str, int]) -> dict:
    """Per-star weight for each cell so that weighted drawn counts reproduce the population mix (mean weight 1)."""
    cells = [c for c in drawn_counts if drawn_counts[c] > 0 and pop_counts.get(c, 0) > 0]
    P = sum(pop_counts[c] for c in cells)
    N = sum(drawn_counts[c] for c in cells)
    return {c: (pop_counts[c] / P) / (drawn_counts[c] / N) for c in cells}


def coverage_stratum(sig: Mapping) -> str:
    """Coverage stratum for the draw: ``coverage_class`` with ``200s_only`` split out (stars seen only at 200 s)."""
    c = coverage_class(sig)
    if sig.get("cadence_mix") == "200" and c in ("single_sector", "single_year_multi"):
        return c + "_200s"
    return c


def stratified_draw(strata: Sequence[str], pop_weight: Sequence[float], n_total: int, floor: int, seed: int = 0):
    """Draw ``n_total`` items stratified by ``strata``: in proportion to each stratum's summed ``pop_weight`` (the
    population each item stands for), at least ``floor`` per stratum, capped by what the stratum holds.

    Returns ``(selected_mask, restore_weight)``: ``restore_weight`` (on selected items, NaN elsewhere) makes weighted
    stratum counts reproduce the population mix, with mean 1 over the selection. Within a stratum items are drawn
    with probability proportional to ``pop_weight``.
    """
    strata = np.asarray(strata, dtype=object)
    w = np.asarray(pop_weight, float)
    rng = np.random.default_rng(seed)
    cells = np.unique(strata)
    pop = {c: float(w[strata == c].sum()) for c in cells}
    avail = {c: int((strata == c).sum()) for c in cells}
    n = allocate(pop, n_total, floor, available=avail)
    sel = np.zeros(strata.size, bool)
    for c, k in n.items():
        idx = np.flatnonzero(strata == c)
        if k <= 0:
            continue
        p = w[idx] / w[idx].sum()
        sel[rng.choice(idx, size=k, replace=False, p=p)] = True
    rw = restore_weights(pop, {c: int((sel & (strata == c)).sum()) for c in cells})
    out = np.full(strata.size, np.nan)
    out[sel] = [rw[c] for c in strata[sel]]
    return sel, out


# ---------------------------------------------------------------------------------------------------------------
# Light-curve checks (plain arrays: time in days, relative flux)
# ---------------------------------------------------------------------------------------------------------------
def robust_std(y) -> float:
    """1.4826 x MAD of the finite values."""
    y = np.asarray(y, float)
    y = y[np.isfinite(y)]
    if y.size == 0:
        return np.nan
    return float(1.4826 * np.median(np.abs(y - np.median(y))))


def split_segments(t, gap_days: float = 1.0) -> list:
    """Index arrays of contiguous stretches separated by gaps > ``gap_days`` (orbits within a sector, sectors)."""
    t = np.asarray(t, float)
    if t.size == 0:
        return []
    br = np.flatnonzero(np.diff(t) > gap_days) + 1
    return [np.arange(a, b) for a, b in zip(np.r_[0, br], np.r_[br, t.size])]


def detrend_segments(t, y, gap_days: float = 1.0, deg: int = 2) -> np.ndarray:
    """Subtract a polynomial of degree ``deg`` from each contiguous stretch (for SAP-like fluxes with orbit ramps)."""
    y = np.asarray(y, float).copy()
    t = np.asarray(t, float)
    for idx in split_segments(t, gap_days):
        m = idx[np.isfinite(y[idx])]
        if m.size > deg + 2:
            c = np.polyfit(t[m] - t[m].mean(), y[m], deg)
            y[idx] -= np.polyval(c, t[idx] - t[m].mean())
    return y


def sigma_clip_mask(y, nsig: float = 5.0) -> np.ndarray:
    """True for finite points within ``nsig`` robust sigma of the median."""
    y = np.asarray(y, float)
    s = robust_std(y)
    ok = np.isfinite(y)
    if np.isfinite(s) and s > 0:
        ok &= np.abs(y - np.nanmedian(y)) < nsig * s
    return ok


@dataclass
class Peak:
    """Strongest Lomb-Scargle peak of one segment."""
    period: float
    power: float
    snr: float
    amp: float          # semi-amplitude of the best-fit sinusoid (relative flux)
    span: float         # time span of the segment (d)


def ls_peak(t, y, pmin: float = 0.04, pmax: Optional[float] = None, oversample: int = 5) -> Optional[Peak]:
    """Top LS peak in [pmin, pmax] with a local S/N (peak power / median power in a band around it).

    ``pmax`` defaults to a third of the time span. The S/N band is |f - f0| in [2/T, max(0.25 f0, 20/T)] (T = span),
    i.e. the T20 "3-25% offset" band widened to at least 20 resolution elements for long periods in short segments.
    Returns None if fewer than 50 good points.
    """
    from astropy.timeseries import LombScargle
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    ok = np.isfinite(t) & np.isfinite(y)
    t, y = t[ok], y[ok]
    if t.size < 50:
        return None
    T = float(t.max() - t.min())
    pmax = min(pmax or T / 3.0, T / 2.0)
    if pmax <= pmin:
        return None
    df = 1.0 / (oversample * T)
    f = np.arange(1.0 / pmax, 1.0 / pmin, df)
    ls = LombScargle(t, y - np.median(y))
    p = ls.power(f, method="fast")
    i = int(np.argmax(p))
    f0 = f[i]
    d = np.abs(f - f0)
    band = (d >= 2.0 / T) & (d <= max(0.25 * f0, 20.0 / T))
    snr = float(p[i] / np.median(p[band])) if band.sum() > 10 else np.nan
    mp = ls.model_parameters(f0)
    amp = float(np.hypot(mp[1], mp[2])) if len(mp) >= 3 else np.nan
    return Peak(period=float(1 / f0), power=float(p[i]), snr=snr, amp=amp, span=T)


def _same_period(p1: float, p2: float, tol: float, harmonics: bool = True) -> bool:
    ratios = (1.0, 0.5, 2.0) if harmonics else (1.0,)
    return any(abs(p1 / (p2 * r) - 1) < tol for r in ratios)


def snr_spectrum(t, y, f: np.ndarray, n_anchor: int = 150, rel_width: float = 0.25, min_bins: float = 20.0):
    """LS power on the frequency grid ``f`` divided by its local median (S/N spectrum) and the LS object.

    The local median at each of ``n_anchor`` log-spaced anchors is taken over |f - f_a| <= max(rel_width f_a,
    min_bins / T) (T = span), then interpolated in log f. This is the T20 local-band S/N, evaluated everywhere.
    """
    from astropy.timeseries import LombScargle
    T = float(t.max() - t.min())
    ls = LombScargle(t, y - np.median(y))
    p = ls.power(f, method="fast")
    anchors = np.exp(np.linspace(np.log(f[0]), np.log(f[-1]), n_anchor))
    med = np.empty(n_anchor)
    for k, fa in enumerate(anchors):
        w = max(rel_width * fa, min_bins / T)
        lo, hi = np.searchsorted(f, [fa - w, fa + w])
        med[k] = np.median(p[lo:max(hi, lo + 5)])
    base = np.exp(np.interp(np.log(f), np.log(anchors), np.log(np.maximum(med, 1e-30))))
    return p / base, ls


def persistent_periodicity(segments: Sequence[tuple], snr_min: float = 12.0, pmin: float = 0.04,
                           pmax: Optional[float] = None, oversample: int = 5, match_bins: int = 2,
                           min_frac: float = 0.0) -> dict:
    """Is there a periodogram peak above ``snr_min`` at the same frequency in at least two independent segments?

    ``min_frac`` > 0 asks for at least ``max(2, ceil(min_frac x n_segments))`` segments: the joint statistic is then the
    S/N that many segments reach at one frequency. With the default of any two segments the chance of a match grows
    with their number (P113, 2026-12-21: 1 / 26 / 68% of mixed unrelated stars at 5 / 16 / 32 sectors).

    ``segments`` is a list of ``(t, y)`` arrays (independent sectors, or the two halves of a single sector). Every
    segment's S/N spectrum (``snr_spectrum``) is computed on one common grid (resolution of the shortest segment,
    ``oversample`` x), widened by a maximum filter of ``match_bins`` cells so slightly drifting peaks still match. The
    joint statistic at each frequency is the **second-largest** segment S/N, i.e. the weaker of the best agreeing pair;
    the star is ``persistent`` when its maximum reaches ``snr_min``. A top-peak-only match is not enough: in a 27-d
    sector the top peak is usually red noise or an orbit ramp, which hides weak coherent signals (the T20 misses).

    Also returns the strongest single-segment peak (``P_ref``, ``snr_ref``, ``amp_ref``: the star's own weak
    periodicity, recorded even when not persistent, like T20's ``P_ref``) and ``amp_persist``, the median best-fit
    semi-amplitude at ``P_persist`` over the segments, and ``n_seg_above``, how many segments reach ``snr_min`` there.
    """
    from scipy.ndimage import maximum_filter1d
    segs = []
    for t, y in segments:
        t, y = np.asarray(t, float), np.asarray(y, float)
        ok = np.isfinite(t) & np.isfinite(y)
        if ok.sum() >= 50:
            segs.append((t[ok], y[ok]))
    out = dict(n_segments=len(segs), persistent=False, P_persist=np.nan, snr_persist=np.nan, amp_persist=np.nan,
               P_ref=np.nan, snr_ref=np.nan, amp_ref=np.nan, n_seg_above=0)
    if not segs:
        return out
    Tmin = min(t.max() - t.min() for t, _ in segs)
    pmax = min(pmax or Tmin / 3.0, Tmin / 2.0)
    if pmax <= pmin:
        return out
    f = np.arange(1.0 / pmax, 1.0 / pmin, 1.0 / (oversample * Tmin))
    S, L = [], []
    for t, y in segs:
        s, ls = snr_spectrum(t, y, f)
        S.append(s)
        L.append(ls)
    S = np.array(S)
    i = np.unravel_index(int(np.argmax(S)), S.shape)
    mp = L[i[0]].model_parameters(f[i[1]])
    out.update(P_ref=float(1 / f[i[1]]), snr_ref=float(S[i]), amp_ref=float(np.hypot(mp[1], mp[2])))
    if len(segs) < 2:
        return out
    W = maximum_filter1d(S, size=2 * match_bins + 1, axis=1)
    k = max(2, int(np.ceil(min_frac * len(segs) - 1e-9)))
    joint = np.sort(W, axis=0)[-k]
    j = int(np.argmax(joint))
    amps = []
    for s_k, ls in zip(S, L):  # each segment's own local maximum near f[j]
        lo, hi = max(0, j - match_bins), min(len(f), j + match_bins + 1)
        fk = f[lo + int(np.argmax(s_k[lo:hi]))]
        amps.append(np.hypot(*ls.model_parameters(fk)[1:3]))
    out.update(P_persist=float(1 / f[j]), snr_persist=float(joint[j]), amp_persist=float(np.median(amps)),
               persistent=bool(joint[j] >= snr_min),
               n_seg_above=int((W[:, j] >= snr_min).sum()))  # recorded: with many segments, 2 agreeing ones is a low bar
    return out


def star_segments(t, y, min_points: int = 200, gap_days: float = 1.0) -> list:
    """Independent segments of one star for ``persistent_periodicity``: its sectors if >= 2 (``t`` jumps > 5 d),
    otherwise the two halves of its only sector (orbits, or a split at the midpoint)."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    secs = [i for i in split_segments(t, 5.0) if i.size >= min_points]
    if len(secs) >= 2:
        return [(t[i], y[i]) for i in secs]
    if not secs:
        return []
    i = secs[0]
    orbits = [j for j in split_segments(t[i], gap_days) if j.size >= min_points // 2]
    if len(orbits) >= 2:
        return [(t[i][j], y[i][j]) for j in orbits[:2]] if len(orbits) == 2 else _halves(t[i], y[i])
    return _halves(t[i], y[i])


def _halves(t, y):
    mid = 0.5 * (t.min() + t.max())
    a, b = t < mid, t >= mid
    return [(t[a], y[a]), (t[b], y[b])]


def snr_at(t, y, period: float, pmin: float = 0.04, oversample: int = 5, match_bins: int = 2) -> float:
    """Local S/N (``snr_spectrum``) of one light curve at ``period`` (max within ``match_bins`` grid cells), NaN if the
    period is outside the searchable range (more than half the span) or there are < 50 points."""
    t, y = np.asarray(t, float), np.asarray(y, float)
    ok = np.isfinite(t) & np.isfinite(y)
    t, y = t[ok], y[ok]
    if t.size < 50:
        return np.nan
    T = t.max() - t.min()
    if not (pmin <= period <= T / 2):
        return np.nan
    f = np.arange(1.0 / (T / 2), 1.0 / pmin, 1.0 / (oversample * T))
    s, _ = snr_spectrum(t, y, f)
    j = int(np.argmin(np.abs(f - 1.0 / period)))
    return float(s[max(0, j - match_bins): j + match_bins + 1].max())


def common_mode_from_snr(neighbour_snr: Sequence[float], snr_min: float = 8.0, min_frac: float = 0.5,
                         min_neighbours: int = 2) -> dict:
    """Common-mode decision from the neighbours' S/N at the star's period (``snr_at`` on each neighbour, same sector).
    True when >= ``min_neighbours`` neighbours have data and >= ``min_frac`` of them reach ``snr_min``."""
    v = np.array([x for x in neighbour_snr if x is not None and np.isfinite(x)], float)
    hits = int((v >= snr_min).sum())
    frac = hits / v.size if v.size else np.nan
    return dict(n_neighbours=int(v.size), n_neighbours_sharing=hits, frac_sharing=frac,
                common_mode=bool(v.size >= min_neighbours and frac >= min_frac))


def is_eclipsing_class(cls) -> bool:
    """Gaia DR3 ``ECL``; VSX EA / EB / EW / E / ELL (and their uncertain or combined forms). Their strongest
    photometric peak is often at half the orbital period, so leak tests also try P/2."""
    c = str(cls).upper().split("|")[0].split("+")[0].rstrip(":")
    return c.startswith(("ECL", "EA", "EB", "EW", "ELL")) or c == "E"


def neighbour_leak(segments: Sequence[tuple], periods: Sequence[tuple], snr_min: float = 8.0,
                   min_frac: float = 0.3) -> dict:
    """Does a catalogued variable neighbour's period show up in the star's own light curve?

    ``segments``: the star's sectors as ``(t, y)``; ``periods``: ``(neighbour_id, period, is_eclipsing)``. For each
    neighbour, the share of sectors where the star's S/N (``snr_at``) at the period (or at P/2 for eclipsing
    neighbours) reaches ``snr_min``; the star leaks when any neighbour reaches ``min_frac`` (the common-mode rule).
    Replaces the catalogue dG cut for ``contaminated_neighbour`` (Rae, 2026-12-16: a variable's period was found in
    75 / 63 / 52 / 38% of stars at dG < 2 / 2-4 / 4-5.5 / 5.5-7, against ~15% by chance).
    """
    best = dict(nb_leak=False, nb_leak_id=None, nb_leak_period=np.nan, nb_leak_frac=np.nan, n_nb_var_tested=0)
    n_tested = 0
    for nb_id, P, eb in periods:
        trial = [P, P / 2] if eb else [P]
        snr = []
        for t, y in segments:
            v = [x for x in (snr_at(t, y, q) for q in trial) if np.isfinite(x)]
            if v:
                snr.append(max(v))
        if not snr:
            continue
        n_tested += 1
        frac = float(np.mean(np.array(snr) >= snr_min))
        if not np.isfinite(best["nb_leak_frac"]) or frac > best["nb_leak_frac"]:
            best.update(nb_leak_id=nb_id, nb_leak_period=float(P), nb_leak_frac=frac)
    best["n_nb_var_tested"] = n_tested
    best["nb_leak"] = bool(np.isfinite(best["nb_leak_frac"]) and best["nb_leak_frac"] >= min_frac)
    return best


def shared_noise(excess, cone, sector, ex_star: float = 3.0, ex_nb: float = 2.0, min_frac: float = 0.5,
                 min_nb: int = 3) -> np.ndarray:
    """Per sector row: is its excess noise shared by the cone? True when the row is >= ``ex_star`` and >= ``min_frac``
    of the other stars of the same cone and sector (at least ``min_nb``) are >= ``ex_nb``: a sector/CCD systematic,
    not the star (Rae, 2026-12-16; P102 batch 1: 48 of 90 stars 'variable' only through excess noise)."""
    df = pd.DataFrame(dict(ex=np.asarray(excess, float), cone=np.asarray(cone), sector=np.asarray(sector)))
    hi = (df.ex >= ex_nb).astype(float)
    g = hi.groupby([df.cone, df.sector])
    n_other = g.transform("size") - 1
    frac = (g.transform("sum") - hi) / np.maximum(n_other, 1)
    return ((df.ex >= ex_star) & (n_other >= min_nb) & (frac >= min_frac)).values


def box_dip_search(t, y, pmin: float = 0.3, pmax: Optional[float] = None,
                   durations: Sequence[float] = (0.04, 0.08, 0.16, 0.3)) -> dict:
    """BLS search for periodic box-shaped dips (eclipses, transits), with a dip-versus-bump check.

    Returns the best period, depth, depth S/N (depth / its white-noise uncertainty), the number of observed events, and
    ``bls_dip_to_bump``: the best dip's S/N divided by the best *upward* box's S/N on the same light curve (BLS on -y).
    Red noise and systematics make boxes of both signs about equally significant (ratio ~1), so the depth S/N alone is
    inflated on real light curves (P102 pilot: median 12 on catalogue-quiet stars); real eclipses give a ratio well
    above 1. ``pmax`` defaults to half the span.
    """
    from astropy.timeseries import BoxLeastSquares
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    ok = np.isfinite(t) & np.isfinite(y)
    t, y = t[ok], y[ok]
    out = dict(bls_period=np.nan, bls_depth=np.nan, bls_depth_snr=np.nan, bls_n_events=0, bls_dip_to_bump=np.nan)
    if t.size < 100:
        return out
    T = t.max() - t.min()
    pmax = pmax or T / 2.0
    if pmax <= pmin:
        return out
    yc = y - np.median(y)
    dy = np.full(t.size, max(robust_std(y), 1e-9))
    periods = np.exp(np.linspace(np.log(pmin), np.log(pmax), 3000))
    durs = [d for d in durations if d < pmin]
    res = BoxLeastSquares(t, yc, dy=dy).power(periods, durs, objective="snr")
    bump = BoxLeastSquares(t, -yc, dy=dy).power(periods, durs, objective="snr")
    i = int(np.argmax(res.power))
    P, t0, dur = res.period[i], res.transit_time[i], res.duration[i]
    ph = ((t - t0 + 0.5 * P) % P) - 0.5 * P
    in_tr = np.abs(ph) < 0.5 * dur
    n_ev = len(np.unique(np.round((t[in_tr] - t0) / P))) if in_tr.any() else 0
    snr_dip = float(res.depth[i] / res.depth_err[i]) if res.depth_err[i] > 0 else np.nan
    j = int(np.argmax(bump.power))
    snr_bump = float(bump.depth[j] / bump.depth_err[j]) if bump.depth_err[j] > 0 else np.nan
    out.update(bls_period=float(P), bls_depth=float(res.depth[i]), bls_depth_snr=snr_dip, bls_n_events=int(n_ev),
               bls_dip_to_bump=snr_dip / snr_bump if snr_bump and snr_bump > 0 else np.nan)
    return out


def flare_search(t, y, nsig: float = 4.0, min_run: int = 2, smooth_days: float = 0.5) -> dict:
    """Count upward outlier events: runs of >= ``min_run`` consecutive points above ``nsig`` robust sigma after a
    running-median high-pass of width ``smooth_days``. Also counts single-point > 6 sigma outliers (either sign)."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    ok = np.isfinite(t) & np.isfinite(y)
    t, y = t[ok], y[ok]
    out = dict(n_flares=0, flare_rate_per_day=0.0, n_outliers=0)
    if t.size < 50:
        return out
    dt = np.median(np.diff(t))
    w = max(3, int(round(smooth_days / dt)) | 1)
    from scipy.ndimage import median_filter
    r = y - median_filter(y, size=w, mode="nearest")
    s = robust_std(r)
    if not np.isfinite(s) or s == 0:
        return out
    up = r > nsig * s
    # runs of consecutive True (no time gap)
    n_fl, run = 0, 0
    for k in range(t.size):
        if up[k] and (k == 0 or not up[k - 1] or t[k] - t[k - 1] < 1.5 * dt):
            run += 1
        else:
            if run >= min_run:
                n_fl += 1
            run = 1 if up[k] else 0
    if run >= min_run:
        n_fl += 1
    span = sum(t[i].max() - t[i].min() for i in split_segments(t, 1.0) if i.size > 1)
    out.update(n_flares=int(n_fl), flare_rate_per_day=float(n_fl / span) if span > 0 else 0.0,
               n_outliers=int((np.abs(r) > 6 * s).sum()))
    return out


def excess_rms(rms, mag, groups=None, deg: int = 2, n_iter: int = 3, fit_on=None) -> np.ndarray:
    """Ratio of each star's RMS to the RMS expected for its magnitude among its peers.

    Within each group (e.g. camera/CCD/sector, or product x cadence era when peers are few), fits log10(rms) as a
    polynomial in magnitude with iterative 3-sigma clipping and returns rms / fit. Groups with < 3 * (deg + 1) stars
    use the fit of all stars together. ``fit_on`` (mask) limits the peers to some rows, so adding stars to a run does not move
    the reference of the others (P113).
    """
    rms = np.asarray(rms, float)
    mag = np.asarray(mag, float)
    groups = np.zeros(rms.size, int) if groups is None else np.asarray(groups)
    out = np.full(rms.size, np.nan)
    use = np.ones(rms.size, bool) if fit_on is None else np.asarray(fit_on, bool)

    def fit(idx):
        idx = idx[use[idx]]
        m = idx[np.isfinite(rms[idx]) & (rms[idx] > 0) & np.isfinite(mag[idx])]
        if m.size < deg + 2:
            return None
        keep = m
        for _ in range(n_iter):
            c = np.polyfit(mag[keep], np.log10(rms[keep]), deg)
            res = np.log10(rms[m]) - np.polyval(c, mag[m])
            s = robust_std(res[np.isin(m, keep)])
            keep = m[np.abs(res) < 3 * max(s, 1e-6)]
            if keep.size < deg + 2:
                break
        return c

    allfit = fit(np.arange(rms.size))
    for g in np.unique(groups):
        idx = np.flatnonzero(groups == g)
        c = fit(idx) if use[idx].sum() >= 3 * (deg + 1) else None
        c = allfit if c is None else c
        if c is not None:
            out[idx] = rms[idx] / 10 ** np.polyval(c, mag[idx])
    return out


def shares_neighbour_signal(period: float, neighbour_peaks: Sequence[Optional[Peak]], snr_min: float = 8.0,
                            tol: float = 0.03, min_frac: float = 0.5, min_neighbours: int = 2) -> dict:
    """Is a star's strongest period also a significant peak in its detector neighbours (same CCD, same sector)?

    ``neighbour_peaks`` are the neighbours' top peaks in the same sector. True when at least ``min_neighbours``
    neighbours have data and at least ``min_frac`` of them have an S/N >= ``snr_min`` top peak at the same period
    (harmonics count). That marks the signal as instrumental (``systematic_common_mode``).
    """
    nb = [p for p in neighbour_peaks if p is not None and np.isfinite(p.snr)]
    hits = [p for p in nb if p.snr >= snr_min and _same_period(p.period, period, tol)]
    frac = len(hits) / len(nb) if nb else np.nan
    return dict(n_neighbours=len(nb), n_neighbours_sharing=len(hits), frac_sharing=frac,
                common_mode=bool(len(nb) >= min_neighbours and frac >= min_frac))


# ---------------------------------------------------------------------------------------------------------------
# Classification
# ---------------------------------------------------------------------------------------------------------------
#: Catalogue flags that make a star ``variable`` outright (out of the noise pool).
CATALOG_VARIABLE_FLAGS = ("known_rotator", "gaia_variable_class", "gaia_rotation_modulation", "vsx_variable",
                          "eb_catalog")
#: Catalogue flags recorded but not class-changing.
CATALOG_INFO_FLAGS = ("high_ruwe", "near_lmc", "near_smc", "blend_contratio", "bright_neighbour",
                      "gaia_varflag_unclassified")


def catalog_class(flags: Mapping[str, bool]) -> tuple:
    """Class from catalogue flags alone: ``variable`` > ``contaminated_neighbour`` > ``quiet`` (provisional).

    Returns ``(class, reasons)`` where reasons is a ';'-joined string of the flags that were set.
    """
    set_flags = [k for k, v in flags.items() if bool(v)]
    reasons = ";".join(sorted(set_flags))
    if any(flags.get(k) for k in CATALOG_VARIABLE_FLAGS):
        return "variable", reasons
    if flags.get("variable_neighbour"):
        return "contaminated_neighbour", reasons
    return "quiet", reasons


@dataclass
class LCThresholds:
    """Light-curve decision thresholds (calibrated in reports/2026-12-16_p102-quiet-stars/)."""
    persist_snr: float = 12.0          # S/N in each agreeing segment for persistent periodicity
    strong_amp: float = 0.01           # semi-amplitude above which a persistent signal is "variable", not low-amp
    excess_rms: float = 3.0            # rms / peer-fit above which the star is "variable"
    bls_snr: float = 12.0              # BLS depth S/N for an EB/transit-like detection
    bls_min_events: int = 2
    bls_dip_to_bump: float = 2.0       # best dip S/N over best upward-box S/N (red noise gives ~1)
    flare_rate: float = 0.15           # flares per day above which the star is "variable" (active)


def lc_class(cat_cls: str, cat_reasons: str, lc: Mapping, th: LCThresholds = LCThresholds()) -> tuple:
    """Final class from the catalogue class plus light-curve results.

    ``lc`` keys used: ``persistent``, ``amp_persist`` (or ``amp_ref``), ``common_mode`` (bool: the persistent or
    strongest signal is shared by neighbours), ``excess_rms``, ``bls_depth_snr``, ``bls_n_events``, ``bls_dip_to_bump``,
    ``flare_rate_per_day``, optionally ``noise_common_mode``. Precedence: catalogue ``variable`` > light-curve variable (EB-like dips, flaring,
    excess RMS, strong persistent signal) > ``periodic_low_amplitude`` (persistent, not common mode) >
    ``contaminated_neighbour`` > ``systematic_common_mode`` (persistent or strongest signal shared) > ``quiet``.
    """
    reasons = [r for r in str(cat_reasons or "").split(";") if r]
    if cat_cls == "variable":
        return "variable", ";".join(reasons)
    var = []
    if (lc.get("bls_depth_snr", 0) >= th.bls_snr and lc.get("bls_n_events", 0) >= th.bls_min_events
            and lc.get("bls_dip_to_bump", np.inf) >= th.bls_dip_to_bump):
        var.append("lc_box_dips")
    if lc.get("flare_rate_per_day", 0) >= th.flare_rate:
        var.append("lc_flaring")
    if np.isfinite(lc.get("excess_rms", np.nan)) and lc["excess_rms"] >= th.excess_rms:
        var.append("lc_excess_rms")
    persistent = bool(lc.get("persistent", False))
    cm = bool(lc.get("common_mode", False))
    noise_cm = bool(lc.get("noise_common_mode", False))  # excess noise shared by the cone (``shared_noise``)
    amp = lc.get("amp_persist", lc.get("amp_ref", np.nan))
    if persistent and not cm and np.isfinite(amp) and amp >= th.strong_amp:
        var.append("lc_strong_periodic")
    if var:
        return "variable", ";".join(reasons + var)
    if persistent and not cm:
        return "periodic_low_amplitude", ";".join(reasons + ["lc_persistent_periodic"])
    if cat_cls == "contaminated_neighbour":
        return "contaminated_neighbour", ";".join(reasons + (["lc_common_mode"] if cm else []))
    if cm or noise_cm:
        return "systematic_common_mode", ";".join(reasons + (["lc_common_mode"] if cm else [])
                                                   + (["lc_shared_noise"] if noise_cm else []))
    return "quiet", ";".join(reasons)


# ---------------------------------------------------------------------------------------------------------------
# Light-curve record (every light curve carries its flux product)
# ---------------------------------------------------------------------------------------------------------------
@dataclass
class LightCurveRecord:
    """One light curve of one star: where it came from and which flux it is. ``flux_kind`` is ``"sap_like"`` or
    ``"pdc_like"`` so a survey-agnostic consumer need not know column names."""
    star_id: str
    survey: str
    product: str            # e.g. "spoc", "qlp"
    flux_column: str        # e.g. "SAP_FLUX", "PDCSAP_FLUX"
    flux_kind: str          # "sap_like" | "pdc_like"
    visit: int              # sector for TESS
    cadence_s: float
    relpath: str = ""
    extra: dict = field(default_factory=dict)
