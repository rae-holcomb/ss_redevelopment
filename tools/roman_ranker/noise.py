"""The noise in the Roman ranker's training light curves: the one place to change when real Roman noise arrives.

A noise source is a function ``(row, f146) -> (t, dmag)``: time stamps in days from the season start and the noise at each, in magnitudes.
It may return its own time grid (gaps included); the spot signal is computed on whatever it returns. Its entry in ``SOURCES`` also names
the function giving the per-point noise in mmag, which only the amplitude / noise labels use.

To add one: write both functions, add an entry, and run ``run_all.sh <new ranker name> <noise name>``. Nothing else needs to change.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "claude_files"), str(ROOT / "tools")]
import determinism  # noqa: E402

determinism.pin_blas_threads()

import numpy as np  # noqa: E402

import make_roman_rotators as mr  # noqa: E402
import make_romrot_v2a as v2a  # noqa: E402
from evaluation import active_band_period_range  # noqa: E402


def white(row, f146: int) -> tuple:
    """White noise of romrot_v2a: same random stream as ``make_romrot``, so its light curves are reproduced bit for bit."""
    t = v2a.season_grid()
    rng = np.random.default_rng([int(row["seed"]), 2, int(f146)])
    return t, rng.normal(0.0, white_sigma_mmag(row, f146) / 1000.0, t.size)


def white_sigma_mmag(row, f146: int) -> float:
    return float(row[f"sigma_mmag_m{f146}"])


# --- less ideal noise (P158, NOISE_PLAN.md): shapes and levels are guesses, in units of the star's own white noise per point -------------------
LEVELS = {"trend": (0.3, 1.0, 3.0), "jumps": (0.3, 1.0, 3.0), "red": (0.3, 1.0, 3.0), "outliers": (0.001, 0.005, 0.02), "gaps": (0.03, 0.10, 0.30)}
TYPES = tuple(LEVELS)
LEVEL_NAMES = ("low", "mid", "high")
RANGE_PER_SD = 3.29   # 5-95% range of a normal distribution


def _trend(t, size, rng):
    x = (t - t[0]) / (t[-1] - t[0])
    y = sum(rng.normal() / k * np.cos(np.pi * k * x) for k in (1, 2, 3))
    return size * y / np.subtract(*np.percentile(y, [95, 5]))


def _jumps(t, size, rng):
    n = 1 + rng.poisson(2)
    at, step = rng.uniform(t[0], t[-1], n), rng.normal(size=n)
    return size * (step * (t[:, None] >= at)).sum(axis=1)


def _red(t, size, rng):
    """Damped random walk: exact on an even grid."""
    from scipy.signal import lfilter
    a = np.exp(-(t[1] - t[0]) / (0.1 * 30 ** rng.uniform()))
    e = rng.normal(size=t.size)
    e[1:] *= np.sqrt(1 - a * a)
    return size / RANGE_PER_SD * lfilter([1.0], [1.0, -a], e)


def _outliers(t, share, rng):
    hit, size, sign = rng.uniform(size=t.size), 5 * 10 ** rng.uniform(size=t.size), rng.choice([-1.0, 1.0], t.size)
    return np.where(hit < share, sign * size, 0.0)


def _gaps(t, share, rng):
    """0 where observed, NaN in the missing blocks. Blocks are added until the share is reached; the last one is cut to fit."""
    lost, want = np.zeros(t.size, bool), int(round(share * t.size))
    while lost.sum() < want:
        i, n = rng.integers(t.size), int(0.25 * 20 ** rng.uniform() / (t[1] - t[0]))
        new = np.flatnonzero(~lost[i:i + n])[:want - lost.sum()]
        lost[i + new] = True
    return np.where(lost, np.nan, 0.0)


_ADD = dict(trend=_trend, jumps=_jumps, red=_red, outliers=_outliers, gaps=_gaps)


def extra(row, f146: int, sizes: dict) -> np.ndarray:
    """Extra noise in units of white sigma. Each type has its own random stream per star and magnitude, so a level only rescales the same draw."""
    t = v2a.season_grid()
    return sum((_ADD[k](t, v, np.random.default_rng([int(row["seed"]), 100 + TYPES.index(k), int(f146)])) for k, v in sizes.items()), np.zeros(t.size))


def with_extra(sizes_of):
    """Noise source: white noise as in ``white_v0`` plus the types and sizes that ``sizes_of(row, f146)`` returns."""
    def source(row, f146):
        t, d = white(row, f146)
        return t, d + extra(row, f146, sizes_of(row, f146)) * white_sigma_mmag(row, f146) / 1000.0
    return source


def mixed_sizes(row, f146: int) -> dict:
    """``mixed_v0``: a third of light curves white only; otherwise each type with probability 1/2, level log-uniform from low to high."""
    rng = np.random.default_rng([int(row["seed"]), 99, int(f146)])
    white_only, on, u = rng.uniform() < 1 / 3, rng.uniform(size=len(TYPES)) < 0.5, rng.uniform(size=len(TYPES))
    return {} if white_only else {k: LEVELS[k][0] * (LEVELS[k][2] / LEVELS[k][0]) ** u[i] for i, k in enumerate(TYPES) if on[i]}


SOURCES = {"white_v0": (white, white_sigma_mmag), "mixed_v0": (with_extra(mixed_sizes), white_sigma_mmag)}
for _i, _lev in enumerate(LEVEL_NAMES):
    for _k in TYPES:
        SOURCES[f"{_k}_{_lev}"] = (with_extra(lambda r, m, k=_k, i=_i: {k: LEVELS[k][i]}), white_sigma_mmag)
    SOURCES[f"combined_{_lev}"] = (with_extra(lambda r, m, i=_i: {k: LEVELS[k][i] for k in TYPES}), white_sigma_mmag)
TRAINING = os.environ.get("ROMAN_NOISE", "white_v0")   # noise source of the training stars; romrot_v2a itself is always white_v0


def light_curve(row, f146: int, noise: str = "white_v0") -> mr.RomanRotator:
    """One training light curve: the star's spots, diluted by its neighbours, plus the noise source. As ``make_romrot`` otherwise."""
    t, dmag = SOURCES[noise][0](row, f146)
    rel = np.clip(1.0 + float(row[f"f_blend_m{f146}"]) * v2a.romrot_signal(row, t), 1e-3, None)
    mag = -2.5 * np.log10(rel) + dmag
    P = float(row["P_eq"])
    band = active_band_period_range(P, float(row["shear"]), float(row["minlat"]), float(row["maxlat"]))
    return mr.RomanRotator(time=t, flux=10 ** (-0.4 * (mag - np.nanmedian(mag))) - 1.0, true_period=P, star_id=str(row["star_id"]),
                           params=dict(period=P, period_range=band, f146=int(f146), seed=int(row["seed"]), sectors=[1], n_sectors=1))


def amplitude_over_noise(rows, f146: int, noise: str = "white_v0"):
    """5-95% range of the season after dilution over the noise of one point; ``rows`` is a table (one value per row)."""
    sigma = np.array([SOURCES[noise][1](r, f146) for r in rows.to_dict("records")])
    return rows["rvar_season_mmag"].to_numpy() * rows[f"f_blend_m{f146}"].to_numpy() / sigma
