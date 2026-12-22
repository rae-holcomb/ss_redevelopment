"""Compare CSV or JSON text up to last-digit rounding.

Rebuilding a committed table on another CPU changes floats in the 15th-16th digit (libm, FMA, long double),
which is not staleness. Everything else must match exactly.
"""
from __future__ import annotations

import csv
import io
import json
import math

RTOL = 1e-12  # relative float tolerance across machines (Rae, 2026-12-21)


def _is_float_text(s: str) -> bool:
    """True for text written as a finite decimal float ('1.5', '2e-05'), False for integers, IDs and words."""
    try:
        return any(c in s for c in ".eE") and math.isfinite(float(s))
    except ValueError:
        return False


def same_cell(a: str, b: str, rtol: float = RTOL) -> bool:
    """Equal text, or two floats within rtol (integers, IDs, words and blanks must be equal text)."""
    return a == b or (_is_float_text(a) and _is_float_text(b) and math.isclose(float(a), float(b), rel_tol=rtol, abs_tol=0.0))


def same_csv(a: str, b: str, rtol: float = RTOL) -> bool:
    """True if two CSV texts have the same shape and every cell matches by same_cell."""
    ra, rb = list(csv.reader(io.StringIO(a))), list(csv.reader(io.StringIO(b)))
    return len(ra) == len(rb) and all(
        len(x) == len(y) and all(same_cell(p, q, rtol) for p, q in zip(x, y)) for x, y in zip(ra, rb))


def _same_value(x, y, rtol: float) -> bool:
    """Same type and value, recursing into lists and dicts; only float pairs get the tolerance."""
    if type(x) is not type(y):
        return False
    if isinstance(x, dict):
        return list(x) == list(y) and all(_same_value(x[k], y[k], rtol) for k in x)
    if isinstance(x, list):
        return len(x) == len(y) and all(_same_value(p, q, rtol) for p, q in zip(x, y))
    return x == y or (isinstance(x, float) and math.isclose(x, y, rel_tol=rtol, abs_tol=0.0))


def same_json(a: str, b: str, rtol: float = RTOL) -> bool:
    """True if two JSON texts hold the same keys (same order), types and values, floats within rtol."""
    return _same_value(json.loads(a), json.loads(b), rtol)
