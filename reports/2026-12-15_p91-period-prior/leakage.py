"""P91: how much of the candidate period can the model rebuild after the period columns are dropped? ~2 min.

On the four dev tables (dev_medium on `_clean_v2`), regress log10(candidate period) on each run's input columns with a
small XGBoost model, 5-fold GroupKFold by star, on 40,000 sampled candidate rows. R^2 near 1 means the period is still
in the features (as durations in days, coverage ratios, wavelet scales), so dropping `period`/`log_period` cannot stop
the ranker from learning a period prior. Writes data/leakage.csv.
Usage (repo root): python reports/2026-12-15_p91-period-prior/leakage.py --runs C=<dir> C_strict=<dir> ...
"""
from __future__ import annotations

import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path[:0] = [os.path.join(ROOT, "claude_files"), os.path.join(ROOT, "tools"),
                os.path.join(ROOT, "reports", "2026-12-15_p81-spot-count-features")]
import determinism  # noqa: E402

determinism.pin_blas_threads()
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import xgboost as xgb  # noqa: E402
from sklearn.model_selection import GroupKFold  # noqa: E402

import ranking_model as rm  # noqa: E402
from shap_p81 import dev_rows  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", nargs="+", required=True)
    ap.add_argument("--n", type=int, default=40000)
    args = ap.parse_args()
    out = []
    for name, run in (x.split("=", 1) for x in args.runs):
        cols = json.load(open(os.path.join(run, "config.json")))["columns"]
        c, _ = dev_rows(cols)
        c = c[np.isfinite(c.period.astype(float)) & (c.period.astype(float) > 0)]
        c = c.sample(min(args.n, len(c)), random_state=0).reset_index(drop=True)
        X = rm.feature_matrix(c, cols)[0]
        y = np.log10(c.period.astype(float).values)
        pred = np.full(len(y), np.nan)
        for tr_i, te_i in GroupKFold(5).split(X, y, c.star_id):
            m = xgb.XGBRegressor(n_estimators=200, max_depth=4, learning_rate=0.1, tree_method="hist", n_jobs=1)
            m.fit(X.iloc[tr_i], y[tr_i])
            pred[te_i] = m.predict(X.iloc[te_i])
        r2 = 1 - np.sum((y - pred) ** 2) / np.sum((y - y.mean()) ** 2)
        mad = np.median(np.abs(y - pred))
        out.append(dict(run=name, n_features=len(cols), n_rows=len(y), r2=r2, median_abs_err_dex=mad,
                        frac_within_0p1dex=np.mean(np.abs(y - pred) < 0.1)))
        print(out[-1], flush=True)
    pd.DataFrame(out).to_csv(os.path.join(HERE, "data", "leakage.csv"), index=False)


if __name__ == "__main__":
    main()
