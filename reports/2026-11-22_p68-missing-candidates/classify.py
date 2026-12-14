#!/usr/bin/env python3
"""P68: one primary cause per missing-candidate star-table, from the rerun and spectral metrics.

Causes, in priority order:
- ``beyond_reach``: the comb fit seeded at the true period puts it beyond the searchable range
  (search range / reach cap);
- ``detected_at_P``: some Stage-1 spectrum has a peak at P (success window) whose contrast beats the
  95th percentile of the pool's own null (same contrast at random off-target periods, per bin),
  yet no fitted candidate lands in the window (a method miss);
- ``near_miss``: no peak at P beats the null, but one in [0.75P, 1.33P] outside the window beats the
  near-annulus null (signal present, period off by 10-33%: resolution, spot evolution, or a nearby
  systematic peak);
- ``harmonic_only``: no peak at P or near it beats the null, but one at P/2 or 2P does (harmonic structure);
- ``below_noise``: nothing at P, P/2 or 2P beats the null (amplitude below the noise / systematics).

Also merges the control (answered-right) stars with the same detection flags, and the feature-table
facts per star (``fit_drift``: a candidate's P0 was in the window but its fitted P left it).

    python reports/2026-11-22_p68-missing-candidates/classify.py
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "claude_files"))
import evaluation as ev  # noqa: E402

DATA = os.path.join(HERE, "data")
MAIN_RUNS = "/Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs"
TABLES = {"dev_medium": "p31_l0x_dev_medium", "dev_medium_b": "p31_l0x_dev_medium_b"}
BINS = ["<1d", "1-3d", "3-10d", "10-30d", ">30d"]
N_NULL = 20
NULL_Q = 0.95
CAUSES = ["below_noise", "harmonic_only", "near_miss", "detected_at_P", "beyond_reach"]


def load(name: str, sample: str) -> pd.DataFrame:
    """Sample rows + rerun summary + spectral metrics for 'pool' or 'control'."""
    d = pd.read_csv(os.path.join(DATA, sample))
    for f in (f"rerun_{name}.csv", f"spectral_{name}.csv"):
        x = pd.read_csv(os.path.join(DATA, f))
        x = x.drop(columns=[c for c in x.columns if c in d.columns and c not in ("set", "mode", "star_id")])
        d = d.merge(x, on=["set", "mode", "star_id"], how="left")
    man = pd.concat([pd.read_csv(os.path.join(HERE, "..", "..", "datasets", f"{s}_clean.csv")).assign(set=s)
                     for s in TABLES])[["set", "star_id", "amp_tier", "amp_proxy", "incl", "activity"]]
    return d.drop(columns=[c for c in ("amp_tier",) if c in d]).merge(man, on=["set", "star_id"], how="left")


def fit_drift(pool: pd.DataFrame) -> pd.Series:
    """True where some candidate's P0 is in the success class but its fitted period is not."""
    hits = set()
    for s, tab in TABLES.items():
        for m in ("fullyear", "assigned"):
            c = pd.read_csv(os.path.join(MAIN_RUNS, f"{tab}_{m}", "candidates.csv.gz"),
                            usecols=["star_id", "period", "true_period", "period_lo", "period_hi"])
            c = c[c.star_id.isin(pool.loc[(pool["set"] == s) & (pool["mode"] == m), "star_id"])]
            for r in c.itertuples():
                pr = (r.period_lo, r.period_hi) if np.isfinite(r.period_lo) else None
                if ev.classify_period(r.period, r.true_period, 0.1, pr) in (ev.CORRECT, ev.DIFFROT):
                    hits.add((s, m, r.star_id))
    return pd.Series([(a, b, c) in hits for a, b, c in zip(pool["set"], pool["mode"], pool.star_id)], index=pool.index)


def main():
    """Write data/causes.csv (pool) and data/control_flags.csv; print the tables."""
    pool, ctrl = load("pool", "pool.csv"), load("control", "control_sample.csv")
    nulls = [f"null_best_snr_{i}" for i in range(N_NULL)]
    thr = pool.melt(id_vars=["period_bin"], value_vars=nulls).groupby("period_bin").value.quantile(NULL_Q)
    thr_alias = {x: pool.melt(id_vars=["period_bin"], value_vars=[f"null_{x}_snr_{i}" for i in range(N_NULL)])
                 .groupby("period_bin").value.quantile(NULL_Q) for x in ("half", "dbl")}
    nnull = [f"null_near_snr_{i}" for i in range(N_NULL)]
    thr_near = pool.melt(id_vars=["period_bin"], value_vars=nnull).groupby("period_bin").value.quantile(NULL_Q)
    for d in (pool, ctrl):
        t = d.period_bin.map(thr)
        d["det_P"] = d["best_P_snr"].fillna(0) > t
        for x in ("half", "dbl"):
            d[f"det_{x}"] = d[f"best_{x}_snr"].fillna(0) > d.period_bin.map(thr_alias[x])
        # each star's contrast percentile within its own nulls (0.5 on average for pure noise)
        for x, nm in (("P", "best"), ("half", "half"), ("dbl", "dbl")):
            N = d[[f"null_{nm}_snr_{i}" for i in range(N_NULL)]].fillna(0).to_numpy()
            v = d[f"best_{x}_snr"].fillna(0).to_numpy()[:, None]
            d[f"pct_{x}"] = ((N < v).sum(1) + 0.5 * (N == v).sum(1)) / N_NULL
        d["null_thr"] = t
        d["det_near"] = d["near_snr"].fillna(0) > d.period_bin.map(thr_near)
        d["null_thr_near"] = d.period_bin.map(thr_near)
        d["near_ratio"] = d["near_period"] / d["true_period"]
    pool["fit_drift"] = fit_drift(pool)
    pool["cause"] = np.select(
        [pool.oracle_decline_kind == "all_beyond_reach", pool.det_P, pool.det_near, pool.det_half | pool.det_dbl],
        ["beyond_reach", "detected_at_P", "near_miss", "harmonic_only"], "below_noise")
    pool.to_csv(os.path.join(DATA, "causes.csv"), index=False)
    ctrl.to_csv(os.path.join(DATA, "control_flags.csv"), index=False)
    pd.set_option("display.width", 200)
    print("null threshold per bin:", thr.round(1).to_dict(), "near:", thr_near.round(1).to_dict())
    print(pd.crosstab([pool["mode"], pool.period_bin], pool.cause, margins=True).reindex(columns=CAUSES + ["All"]))
    print("control detection at P:", ctrl.groupby("period_bin").det_P.mean().round(2).to_dict())
    print("control near (no P):", (ctrl.det_near & ~ctrl.det_P).groupby(ctrl.period_bin).mean().round(2).to_dict())
    print("mean percentile pool:", pool.groupby("period_bin")[["pct_P", "pct_half", "pct_dbl"]].mean().round(2))
    print("mean percentile control:", ctrl.groupby("period_bin")[["pct_P", "pct_half", "pct_dbl"]].mean().round(2))
    print("pool det rates:", pool.groupby("period_bin")[["det_P", "det_near", "det_half", "det_dbl"]].mean().round(2))
    print(pool[pool.cause == "near_miss"].groupby("period_bin").near_ratio.describe().round(2))
    print(pd.crosstab(pool.amp_tier, pool.cause))
    print("fit_drift by cause:", pd.crosstab(pool.cause, pool.fit_drift).to_dict())


if __name__ == "__main__":
    main()
