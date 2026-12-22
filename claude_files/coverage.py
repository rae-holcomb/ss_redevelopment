"""
coverage.py

Sector-coverage patterns for patchy-coverage studies (task T16).

Real TESS stars rarely get 13 consecutive sectors: of the 3,438 stars with
Cycle-1 data in `target_df_shortform.csv`, 74% have a single sector. This
module holds everything about *which sectors a star was observed in*, kept
separate from the pipeline itself:

- cycles: TESS observing years 1-7 (CYCLE_SECTORS). Each star's sectors within
  one cycle form one "star-season" pattern, expressed relative to the cycle's
  first sector and fitted into the 13-sector SMARTS year (`fit_to_year`):
  cycles 4-6 have 14-16 sectors, so late patterns are shifted earlier and
  patterns spanning > 13 sectors are truncated to their best 13-sector window.

- patterns: a pattern is a sorted tuple of 1-indexed sector numbers within
  the 13-sector SMARTS year, e.g. (1, 2, 13). Written as "1-2-13" in CSVs and
  dataset strings (`format_pattern` / `parse_pattern`).
- classes: `coverage_class` buckets a pattern into one of COVERAGE_CLASSES.
- library: `build_library` counts how many real stars share each pattern
  per cycle, and `combine_libraries` pools cycles (tools/build_coverage_library.py
  writes datasets/coverage/cycle<N>_patterns.csv and all_cycles_patterns.csv;
  `load_library` reads them back; all_cycles is the default).
- sampling: `sample_patterns` draws one pattern per star for the scorecard's
  `--coverage` option.
- descriptors: `coverage_descriptors` measures what a star's (time, flux)
  arrays actually cover (baseline, longest contiguous stretch, largest gap,
  duty cycle).
- searchable range (T16c, D4): `searchable_range` gives the period range a
  light curve or one contiguous batch can search, from its time sampling
  only: P_min (cadence), the ACF reach R and P_max = R/2.

The same pattern means the same thing for synthetic stars
(`synthetic.make_lightcurve(sectors=...)`) and SMARTS FITS files
(`preprocessing.load_smarts_fits(sectors=...)`): sector s is orbits 2s-1 and
2s of the year, unobserved sectors are dropped, and the time grid starts at
the first kept cadence.
"""

from __future__ import annotations

from ast import literal_eval
from pathlib import Path
from typing import Iterable, Optional, Sequence

import numpy as np
import pandas as pd

N_SECTORS_YEAR = 13  # sectors in one SMARTS year (= TESS Cycle 1, sectors 1-13)

# Coverage classes, in display order. See coverage_class for definitions.
COVERAGE_CLASSES = ("single", "consecutive-2", "gapped-2", "consecutive-3-5", "gapped-3-5",
                    "consecutive-6-12", "gapped-6-12", "full")
# Coarser groups accepted by sample_patterns (draws from all their patterns).
CLASS_GROUPS = {"3-5": ("consecutive-3-5", "gapped-3-5"), "6-12": ("consecutive-6-12", "gapped-6-12")}

# TESS observing cycles (years) as inclusive sector ranges, as in tess-point
# (tess_stars2px 0.9.2: Year 5 = S56-69, Year 6 = S70-83, Year 7 = S84-96).
# Cycle 4 has 16 sectors and cycles 5-6 have 14, more than a SMARTS year holds.
# Their sectors are normal length (median 26.9-27.7 d start to start, TESS Science
# Office orbit times, fetched 2026-10-15); the cycles themselves are longer than a
# year: 434 d (4), 383 d (5), 376 d (6), versus 349-358 d for 1-3 and 7.
CYCLE_SECTORS = {1: (1, 13), 2: (14, 26), 3: (27, 39), 4: (40, 55), 5: (56, 69), 6: (70, 83), 7: (84, 96)}

# Gaps longer than this split the light curve into separate "contiguous"
# stretches (coverage_descriptors). TESS orbit/sector downlink gaps are
# ~1 d (a few Cycle-1 interruptions reach ~2-4 d); a missing sector is
# >= ~27 d. 5 d sits safely between the two.
GAP_SPLIT_DAYS = 5.0

LIBRARY_DIR = Path(__file__).resolve().parents[1] / "datasets" / "coverage"
# Default: patterns pooled over TESS cycles 1-7 (Rae, 2026-10-15: don't tune to Year 1's quirks).
DEFAULT_LIBRARY = LIBRARY_DIR / "all_cycles_patterns.csv"

# --coverage specs that are not a single class
FULL = "full"
REAL_WEIGHTED = "real-weighted"


def normalize_pattern(sectors: Iterable[int], n_total: int = N_SECTORS_YEAR) -> tuple:
    """Return `sectors` as a sorted tuple of unique ints, validated to lie in 1..n_total.

    Parameters
    ----------
    sectors : iterable of sector numbers (1-indexed).
    n_total : number of sectors in the year.

    Returns
    -------
    tuple of int

    Raises
    ------
    ValueError if empty or out of range.
    """
    pat = tuple(sorted(set(int(s) for s in sectors)))
    if not pat:
        raise ValueError("empty sector pattern")
    if pat[0] < 1 or pat[-1] > n_total:
        raise ValueError(f"sector pattern {pat} outside 1..{n_total}")
    return pat


def format_pattern(sectors: Iterable[int]) -> str:
    """Pattern -> canonical string, e.g. (1, 2, 13) -> "1-2-13"."""
    return "-".join(str(s) for s in normalize_pattern(sectors, n_total=10**6))


def parse_pattern(text) -> tuple:
    """Parse a pattern string ("1-2-13", "1,2,13", "1 2 13" or "[1, 2, 13]") to a tuple.

    Also accepts an iterable of ints, so callers can pass either form.
    """
    if isinstance(text, (list, tuple, np.ndarray)):
        return normalize_pattern(text, n_total=10**6)
    s = str(text).strip().strip("[]()")
    for sep in (",", " "):
        s = s.replace(sep, "-")
    return normalize_pattern([int(x) for x in s.split("-") if x], n_total=10**6)


def is_consecutive(sectors: Sequence[int]) -> bool:
    """True if the sector numbers form one unbroken run (a single sector counts)."""
    pat = normalize_pattern(sectors, n_total=10**6)
    return pat[-1] - pat[0] == len(pat) - 1


def coverage_class(sectors: Sequence[int], n_total: int = N_SECTORS_YEAR) -> str:
    """Bucket a sector pattern into one of COVERAGE_CLASSES.

    - single              : 1 sector
    - consecutive-2       : 2 adjacent sectors (s, s+1)
    - gapped-2            : 2 non-adjacent sectors. Note (1, 13) is the commonest
                            gapped pair in Cycle 1: adjacent on the sky, ~11
                            months apart in time.
    - consecutive-3-5     : 3-5 sectors in one unbroken run
    - gapped-3-5          : 3-5 sectors with at least one missing in between
    - consecutive-6-12    : 6-12 sectors in one unbroken run
    - gapped-6-12         : 6-12 sectors with gaps (in Cycle 1 mostly near-full
                            years missing one or two sectors)
    - full                : all n_total sectors

    The consecutive/gapped split of 3-5 and 6-12 is Rae's decision (2026-10-15).

    Parameters
    ----------
    sectors : the pattern.
    n_total : sectors in the year (13).

    Returns
    -------
    str
    """
    pat = normalize_pattern(sectors, n_total)
    n = len(pat)
    if n == n_total:
        return "full"
    if n == 1:
        return "single"
    kind = "consecutive" if pat[-1] - pat[0] == n - 1 else "gapped"
    if n == 2:
        return f"{kind}-2"
    if n <= 5:
        return f"{kind}-3-5"
    return f"{kind}-6-12"


def cycle_patterns_from_targets(target_df: pd.DataFrame, cycle: int = 1) -> pd.Series:
    """Per-star raw pattern within one TESS cycle, relative to the cycle's first sector.

    Parameters
    ----------
    target_df : DataFrame with a `sec` column holding each star's observed
        sector list (a list, or its string repr as in target_df_shortform.csv).
    cycle : TESS cycle (key of CYCLE_SECTORS). Cycle 1 reproduces
        ss_claude_sandbox.ipynb cell 10 (sectors 1-13 kept as-is).

    Returns
    -------
    pd.Series of tuples of relative sector numbers (1 = the cycle's first
    sector; may exceed 13 for cycles 4-6), empty for stars not observed in
    the cycle; indexed like target_df.
    """
    first, last = CYCLE_SECTORS[cycle]
    sec = target_df["sec"].apply(lambda x: literal_eval(x) if isinstance(x, str) else list(x))
    return sec.apply(lambda s: tuple(sorted(set(int(v) - first + 1 for v in s if first <= int(v) <= last))))


def cycle1_patterns_from_targets(target_df: pd.DataFrame) -> pd.Series:
    """Per-star Cycle-1 pattern (shorthand for cycle_patterns_from_targets(df, 1))."""
    return cycle_patterns_from_targets(target_df, 1)


def fit_to_year(rel_pattern: Sequence[int], n_total: int = N_SECTORS_YEAR) -> tuple:
    """Fit a within-cycle pattern into the n_total-sector SMARTS year.

    - Patterns already inside 1..n_total are kept as they are ("none").
    - Patterns spanning <= n_total sectors but ending after n_total (cycles with
      14-16 sectors) are shifted earlier so they end at n_total, keeping their
      spacing ("shifted").
    - Patterns spanning > n_total sectors keep only the n_total-sector window
      holding the most observed sectors (earliest window on ties), re-based to
      start at 1 ("truncated"). Only cycles 4 and 6 have these.

    Parameters
    ----------
    rel_pattern : sector numbers relative to the cycle start (>= 1).
    n_total : sectors in the SMARTS year.

    Returns
    -------
    (pattern tuple, action str)
    """
    pat = tuple(sorted(set(int(s) for s in rel_pattern)))
    start, action = year_window(pat, n_total)
    kept = [s for s in pat if start <= s < start + n_total]
    return tuple(s - start + 1 for s in kept), action


def year_window(rel_pattern: Sequence[int], n_total: int = N_SECTORS_YEAR) -> tuple:
    """The n_total-sector window of a within-cycle pattern that fit_to_year keeps.

    Returns
    -------
    (start, action): the window covers relative sectors start..start+n_total-1;
    action is "none", "shifted" or "truncated" (see fit_to_year).
    """
    pat = tuple(sorted(set(int(s) for s in rel_pattern)))
    if pat[-1] <= n_total:
        return 1, "none"
    if pat[-1] - pat[0] + 1 <= n_total:
        return pat[-1] - n_total + 1, "shifted"
    arr = np.array(pat)
    best = max(range(pat[0], pat[-1] - n_total + 2),
               key=lambda a: (np.sum((arr >= a) & (arr < a + n_total)), -a))
    return int(best), "truncated"


def _library_rows(patterns: pd.Series, n_total: int) -> pd.DataFrame:
    """Shared table construction: count `patterns` (tuples) and add the descriptive columns."""
    rows = []
    for pat, n in patterns.value_counts().items():
        rows.append(dict(
            pattern=format_pattern(pat), n_stars=int(n), n_sectors=len(pat),
            consecutive=is_consecutive(pat), **{"class": coverage_class(pat, n_total)},
            first_sector=pat[0], last_sector=pat[-1], span_sectors=pat[-1] - pat[0] + 1,
            max_missing_run=int(max(np.diff(pat)) - 1) if len(pat) > 1 else 0,
        ))
    lib = pd.DataFrame(rows)
    lib.insert(2, "frac_stars", lib["n_stars"] / lib["n_stars"].sum())
    return lib


def _sort_library(lib: pd.DataFrame) -> pd.DataFrame:
    """Sort by class order, then n_stars descending, then pattern."""
    order = {c: i for i, c in enumerate(COVERAGE_CLASSES)}
    return (lib.assign(_c=lib["class"].map(order))
               .sort_values(["_c", "n_stars", "pattern"], ascending=[True, False, True])
               .drop(columns="_c").reset_index(drop=True))


def build_library(target_df: pd.DataFrame, cycle: int = 1, n_total: int = N_SECTORS_YEAR) -> pd.DataFrame:
    """Count how many stars share each sector pattern within one TESS cycle.

    Stars not observed in the cycle are dropped. Patterns are relative to the
    cycle start and fitted into the SMARTS year with fit_to_year.

    Parameters
    ----------
    target_df : see cycle_patterns_from_targets.
    cycle : TESS cycle (1-7).
    n_total : sectors in the SMARTS year.

    Returns
    -------
    DataFrame with columns pattern (str, "1-2-13"), n_stars, frac_stars,
    n_sectors, consecutive, class, first_sector, last_sector, span_sectors,
    max_missing_run, n_shifted, n_truncated (stars whose raw pattern needed
    fit_to_year's shift / truncation), cycle; sorted by class order, then
    n_stars descending, then pattern.
    """
    raw = cycle_patterns_from_targets(target_df, cycle)
    raw = raw[raw.str.len() > 0]
    fitted = raw.apply(lambda p: fit_to_year(p, n_total))
    pats, actions = fitted.str[0], fitted.str[1]
    lib = _library_rows(pats, n_total)
    act = pd.crosstab(pats.apply(format_pattern), actions)
    for a in ("shifted", "truncated"):
        lib[f"n_{a}"] = lib["pattern"].map(act[a] if a in act else {}).fillna(0).astype(int)
    lib["cycle"] = cycle
    return _sort_library(lib)


def combine_libraries(libs: Sequence[pd.DataFrame]) -> pd.DataFrame:
    """Pool per-cycle libraries into one.

    Parameters
    ----------
    libs : per-cycle libraries from build_library.

    Returns
    -------
    DataFrame with the build_library columns, where n_stars / frac_stars count
    star-seasons (a star observed in two cycles counts once per cycle), plus
    n_cycles (cycles in which the pattern occurs) and cycles ("1 2 5"); no
    `cycle` column. Sorted like build_library.
    """
    allc = pd.concat(libs, ignore_index=True)
    desc = ["n_sectors", "consecutive", "class", "first_sector", "last_sector", "span_sectors", "max_missing_run"]
    g = allc.groupby("pattern", sort=False)
    lib = g[desc].first()
    lib["n_stars"] = g["n_stars"].sum()
    lib["n_shifted"] = g["n_shifted"].sum()
    lib["n_truncated"] = g["n_truncated"].sum()
    lib["n_cycles"] = g["cycle"].nunique()
    lib["cycles"] = g["cycle"].apply(lambda c: " ".join(str(v) for v in sorted(c)))
    lib = lib.reset_index()
    lib.insert(2, "frac_stars", lib["n_stars"] / lib["n_stars"].sum())
    lib = lib[["pattern", "n_stars", "frac_stars", *desc, "n_shifted", "n_truncated", "n_cycles", "cycles"]]
    return _sort_library(lib)


def load_library(path: Optional[Path] = None) -> pd.DataFrame:
    """Read a committed coverage library (default datasets/coverage/all_cycles_patterns.csv)."""
    lib = pd.read_csv(path or DEFAULT_LIBRARY, comment="#")
    lib["pattern"] = lib["pattern"].astype(str)
    return lib


def valid_coverage_specs() -> list:
    """Every value accepted by sample_patterns' `spec` (besides 'pattern:<p>')."""
    return [FULL, REAL_WEIGHTED] + [c for c in COVERAGE_CLASSES if c != FULL] + list(CLASS_GROUPS)


def sample_patterns(spec: str, n: int, seed: int = 0, library: Optional[pd.DataFrame] = None,
                    weighting: str = "frequency") -> list:
    """Draw one sector pattern per star.

    Parameters
    ----------
    spec : what to draw from:
        - 'full'           : every star gets None (= all sectors, the legacy default);
        - 'real-weighted'  : any library pattern, weighted by its n_stars;
        - a class name     : a pattern of that class (see coverage_class);
        - '3-5' or '6-12'  : a pattern of either the consecutive or the gapped
                             class of that size (CLASS_GROUPS);
        - 'pattern:1-2-13' : that exact pattern for every star.
    n : number of stars.
    seed : RNG seed (independent of the synthetic-suite seed, so the same
        stars can be re-run under different coverage draws).
    library : coverage library (default: load_library()).
    weighting : for a class spec, 'frequency' (weighted by n_stars; the default,
        Rae 2026-10-15, once the library pooled TESS years 1-7) or 'uniform' (each
        pattern in the class equally likely). Ignored otherwise.

    Returns
    -------
    list of length n: a tuple per star, or None for 'full'.
    """
    if spec == FULL:
        return [None] * n
    if spec.startswith("pattern:"):
        return [parse_pattern(spec[len("pattern:"):])] * n
    lib = load_library() if library is None else library
    if spec == REAL_WEIGHTED:
        pool, w = lib, lib["n_stars"].to_numpy(float)
    elif spec in COVERAGE_CLASSES or spec in CLASS_GROUPS:
        pool = lib[lib["class"].isin(CLASS_GROUPS.get(spec, (spec,)))]
        if pool.empty:
            raise ValueError(f"no library patterns in class {spec!r}")
        if weighting == "uniform":
            w = np.ones(len(pool))
        elif weighting == "frequency":
            w = pool["n_stars"].to_numpy(float)
        else:
            raise ValueError(f"weighting must be 'uniform' or 'frequency', got {weighting!r}")
    else:
        raise ValueError(f"unknown coverage spec {spec!r}; expected one of "
                         f"{valid_coverage_specs()} or 'pattern:<sectors>'")
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(pool), size=n, p=w / w.sum())
    pats = pool["pattern"].to_numpy()
    return [parse_pattern(pats[i]) for i in idx]


def contiguous_segments(time: np.ndarray, flux: np.ndarray,
                        gap_split_days: float = GAP_SPLIT_DAYS) -> tuple:
    """Split a light curve's finite-flux sampling into contiguous stretches.

    Uses only *where* the flux is finite, never its values or any sector
    label, so it behaves identically on synthetic, SMARTS and real TESS data
    (and at inference). Shared by coverage_descriptors and the T16e
    coverage-context ML features (ml_features._coverage_context_features).

    Parameters
    ----------
    time : sample times (days).
    flux : flux, NaN (or inf) at missing cadences.
    gap_split_days : a gap between consecutive finite cadences longer than
        this ends a stretch (default GAP_SPLIT_DAYS = 5 d: longer than TESS
        orbit/sector downlink gaps, shorter than a missing sector).

    Returns
    -------
    (t, starts, ends, dt): t = times of the finite cadences; starts / ends =
    integer indices into t of each stretch's first and last cadence (equal
    length, in time order); dt = np.diff(t). For fewer than 2 finite points,
    starts / ends / dt are empty.
    """
    t = np.asarray(time, float)[np.isfinite(np.asarray(flux, float))]
    if len(t) < 2:
        empty = np.array([], dtype=int)
        return t, empty, empty, np.array([], dtype=float)
    dt = np.diff(t)
    breaks = np.flatnonzero(dt > gap_split_days)
    starts = np.r_[0, breaks + 1]
    ends = np.r_[breaks, len(t) - 1]
    return t, starts, ends, dt


def sampling_descriptors(time: np.ndarray, flux: np.ndarray,
                         gap_split_days: float = GAP_SPLIT_DAYS) -> dict:
    """The time-sampling part of coverage_descriptors (no sector label needed).

    Parameters
    ----------
    time, flux, gap_split_days : see contiguous_segments.

    Returns
    -------
    dict with total_baseline_days, longest_contiguous_days, largest_gap_days,
    duty_cycle (definitions in coverage_descriptors), plus
        segment_days : np.ndarray of each contiguous stretch's span (first to
                       last finite cadence), in time order (empty if < 2 points).
    """
    t, starts, ends, dt = contiguous_segments(time, flux, gap_split_days)
    if len(t) < 2:
        return dict(total_baseline_days=0.0, longest_contiguous_days=0.0,
                    largest_gap_days=0.0, duty_cycle=float(len(t) > 0),
                    segment_days=np.zeros(len(t)))
    cadence = float(np.median(dt))
    baseline = float(t[-1] - t[0])
    seg = t[ends] - t[starts]
    return dict(
        total_baseline_days=baseline,
        longest_contiguous_days=float(np.max(seg)),
        largest_gap_days=float(dt.max()),
        duty_cycle=float(len(t) / (round(baseline / cadence) + 1)),
        segment_days=seg,
    )


def coverage_descriptors(time: np.ndarray, flux: np.ndarray, sectors: Sequence[int],
                         gap_split_days: float = GAP_SPLIT_DAYS) -> dict:
    """Describe what a light curve actually covers.

    Parameters
    ----------
    time : evenly sampled times (days), as from load_smarts_fits / synthetic.
    flux : flux with NaN at missing cadences.
    sectors : the sectors present (pattern), used for n_sectors / sectors /
        coverage_class.
    gap_split_days : gaps longer than this end a contiguous stretch.

    Returns
    -------
    dict with
        n_sectors, sectors ("1-2-13"), coverage_class,
        total_baseline_days      : last minus first finite cadence;
        longest_contiguous_days  : longest stretch with no gap > gap_split_days
                                   (first to last finite cadence of the stretch);
        largest_gap_days         : largest difference between consecutive finite
                                   cadences (0 if < 2 points);
        duty_cycle               : finite cadences / cadences spanned by the
                                   baseline (first to last finite cadence, inclusive).
    The four time-based values come from sampling_descriptors.
    """
    pat = normalize_pattern(sectors, n_total=10**6)
    out = dict(n_sectors=len(pat), sectors=format_pattern(pat),
               coverage_class=coverage_class(pat) if pat[-1] <= N_SECTORS_YEAR else None)
    samp = sampling_descriptors(time, flux, gap_split_days)
    samp.pop("segment_days")
    return out | samp


# --------------------------------------------------------------------------
# Searchable period range (T16c, decision D4 2026-10-22)
# --------------------------------------------------------------------------

# Valid-pair fraction that defines the ACF reach R (D4): the same 0.3 as
# acf_utils.compute_acf's default min_valid_frac and evaluation.acf_reach's
# frozen value (T23). Kept separate from compute_acf's argument on purpose:
# changing the pipeline's ACF truncation must not move the searchable range.
REACH_MIN_VALID_FRAC = 0.3
# R is also capped at REACH_MAX_LAG_FRAC x baseline, as compute_acf (default
# max_lag_frac=0.7) and evaluation.acf_reach both do. On contiguous data the
# 0.3 pair-fraction breach lands one cadence past this cap, so without it the
# ranker's P_over_reach used a slightly larger R than the comb fit and scoring
# (P22a cross-check, 2026-11-09). Fixed here, like the fraction above.
REACH_MAX_LAG_FRAC = 0.7
# P_max = REACH_PERIOD_FRAC * R (D4: success is flat to P/R = 0.5, ~0 beyond).
REACH_PERIOD_FRAC = 0.5
# P_min = max(PMIN_CADENCES x cadence, PMIN_DAYS): the shortest period the pipeline searches or reports (Rae, 2026-12-22,
# P106; it was 4 x cadence for Stage 1 and not enforced on the fit). These two numbers are defined here only; everything
# else calls shortest_period().
# 6 cadences: the comb fit needs at least 4 ACF points in its +/- 0.25 P window, and has them from about 6 cadences up
# (reports/2026-12-16_p103-periodic-vars-scope/).
# 1 hour: faster rotation is probably not physical, and without it 200-s or 2-min data would be searched far below that.
# 30-min data therefore start at 0.125 d, Roman's 12.1-min data at 0.0504 d, and 10-min or faster data at 1 h.
# The limit is on periods, not lags: ACF peak finding still starts at 3 cadences, because peaks at short lags also measure
# the spacing of allowed periods.
PMIN_CADENCES = 6.0
PMIN_DAYS = 1.0 / 24.0
# Relative slack when comparing a period with the limit. Time stamps carry rounding errors, and at a 10-min cadence the two
# limits coincide, so an exact comparison there would depend on the last digits.
PMIN_REL_SLACK = 1e-6


def shortest_period(cadence: float) -> float:
    """Shortest period searched and reported (days) for a cadence in days: max(6 x cadence, 1 hour). NaN in, NaN out."""
    cadence = float(cadence)
    return max(PMIN_CADENCES * cadence, PMIN_DAYS) if np.isfinite(cadence) else float("nan")


def is_too_short(period: float, p_min: float) -> bool:
    """True if `period` is below the limit `p_min` by more than rounding error."""
    return bool(period < p_min * (1.0 - PMIN_REL_SLACK))


def reach_from_pair_counts(lags: np.ndarray, counts: np.ndarray,
                           min_valid_frac: float = REACH_MIN_VALID_FRAC) -> float:
    """ACF reach R from per-lag valid-pair counts.

    R is the last lag before the valid-pair count first drops below
    min_valid_frac x the count at lag 0 (the lag-0 count is the number of
    finite cadences). This is the one place the reach rule lives:
    searchable_range applies it to the counts of the sampling mask, and
    comb_fit.fit_rotation_period to compute_acf's returned counts.

    Parameters
    ----------
    lags : lags (days), starting at 0, evenly spaced.
    counts : valid (i, i+k) pair count at each lag (same length as lags).
    min_valid_frac : threshold fraction (default REACH_MIN_VALID_FRAC = 0.3).

    Returns
    -------
    float R (days). If the counts never drop below the threshold within the
    given lags (e.g. an ACF that compute_acf already truncated at the
    breach), R = lags[-1], a lower bound on the full-lag value. NaN for
    empty input or a zero lag-0 count.
    """
    lags = np.asarray(lags, float)
    counts = np.asarray(counts, float)
    if len(lags) == 0 or not counts[0] > 0:
        return float("nan")
    below = counts < min_valid_frac * counts[0]
    if not np.any(below):
        return float(lags[-1])
    first_bad = int(np.argmax(below))
    return float(lags[max(first_bad - 1, 0)])


def sampling_pair_counts(time: np.ndarray, flux: np.ndarray) -> tuple:
    """Valid-pair counts of a light curve's finite-flux sampling, per lag.

    The time-sampling-only counterpart of compute_acf(..., return_counts=True):
    the finite cadences are placed on a regular grid of the median cadence
    (so it works on gridded arrays with NaN gaps, as from load_smarts_fits /
    synthetic, and on arrays with the gaps removed), and the grid's 0/1 mask
    is autocorrelated with the same zero-padded FFT that compute_acf uses.
    On an already-gridded light curve the counts equal compute_acf's.

    Parameters
    ----------
    time : sample times (days).
    flux : flux, NaN (or inf) at missing cadences. Only finiteness is used.

    Returns
    -------
    (lags, counts, cadence): lags = k * cadence for k = 0..n_grid-1; counts =
    number of finite (i, i+k) pairs at each lag (rounded to integers);
    cadence = median spacing of consecutive finite cadences. Empty arrays and
    NaN cadence for fewer than 2 finite points.
    """
    t = np.asarray(time, float)[np.isfinite(np.asarray(flux, float))]
    if len(t) < 2:
        return np.array([]), np.array([]), float("nan")
    cadence = float(np.median(np.diff(t)))
    idx = np.rint((t - t[0]) / cadence).astype(int)
    m = np.zeros(idx[-1] + 1)
    m[idx] = 1.0
    n = len(m)
    fm = np.fft.fft(m, n=2 * n)
    counts = np.rint(np.clip(np.fft.ifft(fm * np.conj(fm)).real[:n], 0, None))
    return np.arange(n) * cadence, counts, cadence


def searchable_range(time: np.ndarray, flux: np.ndarray,
                     min_valid_frac: float = REACH_MIN_VALID_FRAC,
                     reach_period_frac: float = REACH_PERIOD_FRAC) -> dict:
    """The period range a light curve (or one contiguous batch of it) can search.

    Decision D4 (2026-10-22): P_max = R/2, where the ACF reach R is the lag
    out to which at least min_valid_frac of the light curve still overlaps
    itself (valid-pair fraction >= 0.3; ~0.69x the longest contiguous segment,
    and it does not bridge sector gaps). Uses only the time sampling (which
    cadences are finite), never the flux values, so it behaves identically on
    synthetic, SMARTS and real TESS data and is known before any search.

    Per batch: pass the time/flux of one batch (e.g. one sector cluster) to
    get that batch's range; batch-wise search (T16h) calls this per batch and
    takes the union. Passing the whole light curve gives the range of a
    single search over all of it (what the pipeline does today).

    Parameters
    ----------
    time, flux : the light curve or batch (flux NaN at missing cadences).
    min_valid_frac : valid-pair fraction that defines R (default 0.3, D4).
    reach_period_frac : P_max / R (default 0.5, D4).

    Returns
    -------
    dict with
        p_min   : shortest_period(cadence) (days), the shortest period searched;
        reach   : R (days);
        p_max   : reach_period_frac x R (days);
        cadence : median spacing of finite cadences (days);
        min_valid_frac, reach_period_frac : the parameters used.
    All NaN for fewer than 2 finite points.
    """
    lags, counts, cadence = sampling_pair_counts(time, flux)
    reach = reach_from_pair_counts(lags, counts, min_valid_frac) if len(lags) else float("nan")
    if len(lags) and np.isfinite(reach):
        # The cap's baseline is the full input array, NaN padding included, as in
        # compute_acf and evaluation.acf_reach (sampling_pair_counts trims to the
        # finite span, which would put the cap lower than theirs).
        t_all = np.asarray(time, dtype=float)
        cap = REACH_MAX_LAG_FRAC * (t_all.size - 1) * np.median(np.diff(t_all))
        reach = min(reach, np.floor(cap / cadence + 1e-9) * cadence)
    return dict(p_min=shortest_period(cadence), reach=reach, p_max=reach_period_frac * reach,
                cadence=cadence, min_valid_frac=float(min_valid_frac),
                reach_period_frac=float(reach_period_frac))
