#!/usr/bin/env python3
"""P136: what would relaxing the checks cost? Analysis only, from saved scorecard runs of the unchanged pipeline (per_candidate.csv, per_star.csv).

A declined star takes its best-fitting candidate (lowest redchi, the pipeline's own order) that fails nothing except the listed gates.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "claude_files"))
RUNS = {"A full-year": "c2_a_fy", "A assigned": "c2_a_as", "B full-year": "c2_b_fy", "B assigned": "c2_b_as"}
SETS = {
    "mean_height_snr only": {"mean_height_snr"},
    "+ frac_positive_heights": {"mean_height_snr", "frac_positive_heights"},
    "+ half_lag_consistency": {"mean_height_snr", "frac_positive_heights", "half_lag_consistency"},
    "all four gates": {"mean_height_snr", "frac_positive_heights", "half_lag_consistency", "frac_vertex_tol"},
}


def rescued(cand: pd.DataFrame, declined, allowed: set) -> pd.DataFrame:
    """Best allowed candidate of each declined star. ``failed_gates`` is ';'- or '+'-separated text."""
    c = cand[cand.star_id.isin(declined) & cand.P_fit.notna()].copy()
    c = c[[set(str(x).replace("+", ";").split(";")) - {"", "nan"} <= allowed for x in c.failed_gates]]
    return c.sort_values("redchi").drop_duplicates("star_id")


def main(root: str, out: str) -> None:
    rows = []
    for name, d in RUNS.items():
        s = pd.read_csv(f"{root}/{d}/per_star.csv")
        c = pd.read_csv(f"{root}/{d}/per_candidate.csv", low_memory=False)
        dec = s.star_id[s.final_period.isna()]
        base = int((s.final_outcome == "wrong").sum())
        for k, g in SETS.items():
            v = rescued(c, dec, g).outcome.value_counts()
            rows.append(dict(run=name, relaxed=k, declined=len(dec), wrong_now=base, wrong_added=int(v.get("wrong", 0)),
                             right_added=int(v.get("correct", 0) + v.get("diffrot", 0)), half_double_added=int(v.get("half", 0) + v.get("double", 0))))
    t = pd.DataFrame(rows)
    t.to_csv(out, index=False)
    print(t.to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:3])
