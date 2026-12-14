#!/usr/bin/env python3
"""P68: the missing-candidate pool and the samples, from the ranker v1 loss audit and the feature tables.

Pool = ``no_correct_cand_searchable`` in ``reports/2026-11-21_ranker-v1/data/loss_categories.csv`` (430
star-tables), joined to the P31 l0x tables' stars.csv.gz (Stage-1 outcomes per method, coverage, reach)
and to each star's set of candidate outcomes. Writes data/pool.csv, data/sample.csv (the visual-pass
sample: 15 per <1 d cell, 12 per other (mode, bin) cell, seed 68) and data/control_sample.csv (20
answered-right star-tables per cell, seed 68).

    python reports/2026-11-22_p68-missing-candidates/build_pool.py
"""
from __future__ import annotations

import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
MAIN_RUNS = "/Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs"
TABLES = {"dev_medium": "p31_l0x_dev_medium", "dev_medium_b": "p31_l0x_dev_medium_b"}
POOLED = ["stage1_acf_fft_outcome", "stage1_lombscargle_outcome", "stage1_pairwise_histogram_outcome"]
SUC = ["correct", "diffrot"]


def main():
    """Write pool.csv, sample.csv and control_sample.csv into data/."""
    L = pd.read_csv(os.path.join(HERE, "..", "2026-11-21_ranker-v1", "data", "loss_categories.csv"))
    parts = []
    for s, tab in TABLES.items():
        for m in ("fullyear", "assigned"):
            st = pd.read_csv(os.path.join(MAIN_RUNS, f"{tab}_{m}", "stars.csv.gz"))
            c = pd.read_csv(os.path.join(MAIN_RUNS, f"{tab}_{m}", "candidates.csv.gz"), usecols=["star_id", "outcome"])
            st["cand_outcomes"] = st.star_id.map(c.groupby("star_id").outcome.agg(lambda x: ";".join(sorted(set(x)))))
            st["set"], st["mode"] = s, m
            parts.append(st)
    S = pd.concat(parts)
    P = L[L.category == "no_correct_cand_searchable"].merge(S, on=["set", "mode", "star_id"], suffixes=("", "_st"))
    P["has_alias"] = P.cand_outcomes.fillna("").str.contains("half|double")
    s1 = [c for c in S.columns if c.startswith("stage1_") and c.endswith("_outcome")]
    P["any_stage1_ok"] = P[s1].isin(SUC).any(axis=1)
    P["pooled_stage1_ok"] = P[POOLED].isin(SUC).any(axis=1)
    keep = ["set", "mode", "star_id", "period_bin", "true_period", "amp_tier", "shear_class", "coverage_class",
            "band_width_class", "n_sectors", "acf_reach", "P_over_reach", "flux_amp", "top_period", "top_outcome",
            "noise_classification", "cand_outcomes", "has_alias", "pooled_stage1_ok", "any_stage1_ok"] + s1
    P[keep].to_csv(os.path.join(HERE, "data", "pool.csv"), index=False)
    smp = pd.concat([g.sample(min(15 if b == "<1d" else 12, len(g)), random_state=68)
                     for (m, b), g in P.groupby(["mode", "period_bin"])])
    smp[["set", "mode", "star_id", "period_bin", "true_period"]].to_csv(os.path.join(HERE, "data", "sample.csv"), index=False)
    A = L[L.category == "answered_success"]
    ctl = pd.concat([g.sample(min(20, len(g)), random_state=68) for _, g in A.groupby(["mode", "period_bin"])])
    ctl[["set", "mode", "star_id", "period_bin", "true_period"]].to_csv(os.path.join(HERE, "data", "control_sample.csv"), index=False)
    print(len(P), "pool;", len(smp), "sample;", len(ctl), "control")
    print(pd.crosstab([P["mode"]], P.period_bin))


if __name__ == "__main__":
    main()
