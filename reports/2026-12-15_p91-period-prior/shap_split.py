"""P91 step 2: split the period features' SHAP into main effect (prior) and interactions (context). ~3 min.

TreeSHAP interaction values (XGBoost `pred_interactions=True`): phi[i, j] per row, with phi[i, i] the main effect of
feature i and phi[i, j] (j != i) half of the i-j interaction, so a row's contributions add up to its score.
"Period group" G = the features that are functions of the candidate period alone (`period`, `log_period`,
`fitted_P`, `tess_timescale_rel_dist`, whichever the run has):
  main(G)  = sum_{i,j in G} phi[i, j]       (the group's effect on its own: a prior over candidate periods)
  inter(G) = sum_{i in G, j not in G} 2 phi[i, j]   (how the group modulates other features, and vice versa: context)

Ranking depends only on score differences within a star, so the measure is the push between a star's correct row and
its half (P/2) or double (2P) row: push_main = main(correct) - main(alias), push_inter likewise. Per run, on up to 1,500
pairs per alias kind sampled from the four dev tables (rotators; dev_medium on `_clean_v2`), fold models averaged.

Writes data/shap_split_<name>.csv (per pair) and data/shap_split_summary.csv, figures/fig_shap_split.png.
Usage (repo root): python reports/2026-12-15_p91-period-prior/shap_split.py --runs base=<dir> A=<dir> ...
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
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import xgboost as xgb  # noqa: E402

import ranking_model as rm  # noqa: E402
from shap_p81 import dev_rows, load_models  # noqa: E402

DATA, FIG = os.path.join(HERE, "data"), os.path.join(HERE, "figures")
GROUP = ["period", "log_period", "fitted_P", "tess_timescale_rel_dist", "log_P_over_cadence"]
BINS = [0.1, 1, 3, 10, 30, 60, 120, 180.01]
LABELS = ["<1d", "1-3d", "3-10d", "10-30d", "30-60d", "60-120d", "120-180d"]
BLUE, ORANGE, GREY = "#2a6f97", "#c2571a", "#9aa5ab"


def pairs(c, n_per_kind=1500, seed=0):
    """Row indices (correct, alias) per star-table and kind: best-scoring correct and alias rows."""
    rng = np.random.default_rng(seed)
    out = []
    cor = c[c.relevance == 2].sort_values("score", ascending=False).groupby("qid").head(1).set_index("qid")["row"]
    for kind in ("half", "double"):
        al = c[c.alias_class == kind].sort_values("score", ascending=False).groupby("qid").head(1).set_index("qid")["row"]
        q = cor.index.intersection(al.index)
        q = q[rng.permutation(len(q))[:n_per_kind]]
        out.append(pd.DataFrame(dict(qid=q, kind=kind, r_cor=cor.loc[q].values, r_al=al.loc[q].values)))
    return pd.concat(out, ignore_index=True)


def split_run(run):
    cols = json.load(open(os.path.join(run, "config.json")))["columns"]
    rankers = load_models(run, "ranker")
    c, _ = dev_rows(cols)
    if "log_P_over_cadence" in cols:
        c["log_P_over_cadence"] = np.log10(c["period"].astype(float) / (1800 / 86400))
    X = rm.feature_matrix(c, cols)[0]
    c["score"] = rm.predict(rankers, X)
    c["row"] = np.arange(len(c))
    pr = pairs(c)
    rows = np.r_[pr.r_cor.values, pr.r_al.values]
    g = np.array([f in GROUP for f in cols])
    main = np.zeros(len(rows))
    inter = np.zeros(len(rows))
    total = np.zeros(len(rows))
    d = xgb.DMatrix(X.iloc[rows], missing=np.nan)
    for m in rankers:  # mean over folds, accumulated one model at a time to bound memory
        phi = m.predict(d, pred_interactions=True)[:, :-1, :-1]
        main += phi[:, g][:, :, g].sum(axis=(1, 2)) / len(rankers)
        inter += 2 * phi[:, g][:, :, ~g].sum(axis=(1, 2)) / len(rankers)
        total += phi.sum(axis=(1, 2)) / len(rankers)
    n = len(pr)
    pr["push_main"] = main[:n] - main[n:]
    pr["push_inter"] = inter[:n] - inter[n:]
    pr["push_total"] = total[:n] - total[n:]
    pr["true_period"] = c.true_period.values[pr.r_cor.values].astype(float)
    pr["group"] = ",".join(f for f in cols if f in GROUP)
    return pr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", nargs="+", required=True)
    args = ap.parse_args()
    runs = dict(x.split("=", 1) for x in args.runs)
    summ, per = [], {}
    for name, run in runs.items():
        pr = split_run(run)
        per[name] = pr
        pr.to_csv(os.path.join(DATA, f"shap_split_{name}.csv"), index=False)
        pr["bin"] = pd.cut(pr.true_period, BINS, labels=LABELS, right=False).astype(str)
        for (kind, b), g in list(pr.groupby(["kind", "bin"])) + [((k, "all"), g) for k, g in pr.groupby("kind")]:
            summ.append(dict(run=name, kind=kind, bin=b, n=len(g), group=pr.group.iloc[0],
                             mean_push_main=g.push_main.mean(), mean_push_inter=g.push_inter.mean(),
                             mean_abs_main=g.push_main.abs().mean(), mean_abs_inter=g.push_inter.abs().mean(),
                             mean_abs_total=g.push_total.abs().mean(),
                             main_share=g.push_main.abs().mean() / (g.push_main.abs().mean() + g.push_inter.abs().mean())))
        print(name, "done", flush=True)
    s = pd.DataFrame(summ)
    s.to_csv(os.path.join(DATA, "shap_split_summary.csv"), index=False)
    print(s[s.bin == "all"].round(3).to_string(index=False))

    names = [n for n in runs if per[n].group.iloc[0]]
    fig, ax = plt.subplots(1, len(names), figsize=(6 * len(names), 4.5), squeeze=False)
    for a, name in zip(ax[0], names):
        t = s[(s.run == name) & (s.bin != "all")]
        for kind, ls in (("half", "-"), ("double", "--")):
            u = t[t.kind == kind].set_index("bin").reindex(LABELS)
            a.plot(LABELS, u.mean_push_main, "o" + ls, color=ORANGE, label=f"main effect (prior), correct vs {kind}")
            a.plot(LABELS, u.mean_push_inter, "s" + ls, color=BLUE, label=f"interactions (context), correct vs {kind}")
        a.axhline(0, color="k", lw=0.7)
        a.set(xlabel="true period bin", ylabel="mean SHAP push toward the correct row",
              title=f"{name}: period group = {per[name].group.iloc[0]}")
        a.tick_params(axis="x", labelsize=8)
        a.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_shap_split.png"), dpi=120)


if __name__ == "__main__":
    main()
