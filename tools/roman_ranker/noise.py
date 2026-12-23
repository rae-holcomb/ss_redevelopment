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


SOURCES = {"white_v0": (white, white_sigma_mmag)}
TRAINING = os.environ.get("ROMAN_NOISE", "white_v0")   # noise source of the training stars; romrot_v2a itself is always white_v0


def light_curve(row, f146: int, noise: str = "white_v0") -> mr.RomanRotator:
    """One training light curve: the star's spots, diluted by its neighbours, plus the noise source. As ``make_romrot`` otherwise."""
    t, dmag = SOURCES[noise][0](row, f146)
    rel = np.clip(1.0 + float(row[f"f_blend_m{f146}"]) * v2a.romrot_signal(row, t), 1e-3, None)
    mag = -2.5 * np.log10(rel) + dmag
    P = float(row["P_eq"])
    band = active_band_period_range(P, float(row["shear"]), float(row["minlat"]), float(row["maxlat"]))
    return mr.RomanRotator(time=t, flux=10 ** (-0.4 * (mag - np.median(mag))) - 1.0, true_period=P, star_id=str(row["star_id"]),
                           params=dict(period=P, period_range=band, f146=int(f146), seed=int(row["seed"]), sectors=[1], n_sectors=1))


def amplitude_over_noise(rows, f146: int, noise: str = "white_v0"):
    """5-95% range of the season after dilution over the noise of one point; ``rows`` is a table (one value per row)."""
    sigma = np.array([SOURCES[noise][1](r, f146) for r in rows.to_dict("records")])
    return rows["rvar_season_mmag"].to_numpy() * rows[f"f_blend_m{f146}"].to_numpy() / sigma
