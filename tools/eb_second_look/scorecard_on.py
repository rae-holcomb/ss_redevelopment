#!/usr/bin/env python3
"""P136: benchmarks/scorecard.py with the second look switched on. Same arguments, same metrics; scorecard.py itself is not changed.

After the unchanged pipeline declines a star, the second look may supply a period; every star with an answer goes through untouched.
Each star's eclipse measurements are kept in rows.jsonl under ``second_look``. Limits: $SECOND_LOOK_LIMITS (JSON), else the module defaults.
"""
from __future__ import annotations

import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(Path(__file__).resolve().parent), str(REPO / "claude_files"), str(REPO / "benchmarks")]
import determinism  # noqa: E402

determinism.pin_blas_threads()
import dataclasses  # noqa: E402
import json  # noqa: E402
import os  # noqa: E402

import eclipse_look as el  # noqa: E402
import scorecard as sc  # noqa: E402

LIMITS = el.Limits(**json.loads(os.environ.get("SECOND_LOOK_LIMITS", "{}")))
_plain_score, _plain_load, _plain_fit = sc.score_one_star, sc._load, sc.fit_rotation_period


def score_with_look(task: dict, pipeline_methods: tuple, rel_tol: float) -> dict:
    keep = {}

    def load(tk):
        out = _plain_load(tk)
        keep["tf"] = out[1], out[2]
        return out

    def fit(*a, **k):
        r = _plain_fit(*a, **k)
        keep["look"] = look = el.second_look(*keep["tf"], r, LIMITS)
        if look["period"] is None:
            return r
        return dataclasses.replace(r, success=True, message="second look: eclipses", best_fit=dataclasses.replace(r.best_fit, P=look["period"]))

    sc._load, sc.fit_rotation_period = load, fit
    try:
        rec = _plain_score(task, pipeline_methods, rel_tol)
    finally:
        sc._load, sc.fit_rotation_period = _plain_load, _plain_fit
    look = keep.get("look")
    rec["second_look"] = None if look is None else dict(period=look["period"], measurements=look["measurements"])
    return rec


if __name__ == "__main__":
    import scorecard_on  # the importable copy, so worker processes can find the function

    sc.score_one_star = scorecard_on.score_with_look
    sys.exit(sc.main())
