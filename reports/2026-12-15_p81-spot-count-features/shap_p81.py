"""P81 (a): how much does the shipped ranker (P62, `runs/ranker_p62/base`) use the amplitude features? ~2 min.

TreeSHAP (XGBoost `pred_contribs`), averaged over the 5 fold models, on every candidate row of the four dev tables
(rotators only; dev_medium restricted to `dev_medium_clean_v2`).

A star-level feature such as `r_var` has the same value on all of a star's rows, so its *main* effect is a constant
within the query and cannot change the ranking. Only its interactions with candidate-level features can. So the
ranking-relevant measure is the SHAP *difference* between the correct row and an alias row of the same star:
  push_f = SHAP_f(correct row) - SHAP_f(alias row),
positive when feature f favours the correct candidate over its half (P/2) or double (2P). The decline model (head)
scores one row per star, so there the plain mean |SHAP| is the right measure.

Writes data/shap_push.csv (per feature, per alias kind), data/shap_head.csv, data/shap_push_rvar.csv (per pair: r_var,
push of the amplitude group), figures/fig_shap_amplitude.png.
Usage (repo root): python reports/2026-12-15_p81-spot-count-features/shap_p81.py [--run <main>/runs/ranker_p62/base]
"""
from __future__ import annotations

import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path[:0] = [os.path.join(ROOT, "claude_files"), os.path.join(ROOT, "tools")]
import determinism  # noqa: E402

determinism.pin_blas_threads()
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import xgboost as xgb  # noqa: E402

import ranking_model as rm  # noqa: E402
import train_ranker_v1 as tr  # noqa: E402

DATA, FIG = os.path.join(HERE, "data"), os.path.join(HERE, "figures")
AMPLITUDE = ["r_var", "flux_std", "flicker_std", "acf_std", "mean_peak_trough_depth", "min_peak_trough_depth",
             "std_peak_trough_depth"]
BLUE, ORANGE, GREY = "#2a6f97", "#c2571a", "#9aa5ab"


def load_models(run, kind):
    out = []
    for k in range(5):
        b = xgb.Booster()
        b.load_model(os.path.join(run, "models", f"{kind}_fold{k}.json"))
        out.append(b)
    return out


def dev_rows(cols):
    frames = []
    for (s, m), path in tr.DEV.items():
        c, st = rm.load_table(path)
        if s == "dev_medium":
            keep = set(pd.read_csv(tr.DEV_MEDIUM_MANIFEST).star_id)
            c, st = c[c.star_id.isin(keep)], st[st.star_id.isin(keep)]
        c = c.assign(set=s, mode=m, qid=s + "|" + m + "|" + c.star_id)
        frames.append((c.reset_index(drop=True), st.assign(set=s, mode=m)))
    c = pd.concat([f[0] for f in frames], ignore_index=True)
    return c, pd.concat([f[1] for f in frames], ignore_index=True)


def push_table(c, S, cols):
    """Per (star, alias kind): SHAP(correct) - SHAP(alias), for every feature. Uses the best-scoring correct row."""
    S = S.assign(qid=c.qid.values, relevance=c.relevance.values, alias=c.alias_class.fillna("").values,
                 score=c.score.values)
    cor = S[S.relevance == 2].sort_values("score", ascending=False).groupby("qid").head(1).set_index("qid")
    out = []
    for kind in ("half", "double"):
        al = S[S.alias == kind].sort_values("score", ascending=False).groupby("qid").head(1).set_index("qid")
        q = cor.index.intersection(al.index)
        d = cor.loc[q, cols] - al.loc[q, cols]
        d["kind"] = kind
        d["score_gap"] = cor.loc[q, "score"] - al.loc[q, "score"]
        out.append(d)
    return pd.concat(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", default=f"{tr.MAIN}/runs/ranker_p62/base")
    args = ap.parse_args()
    cols = json.load(open(os.path.join(args.run, "config.json")))["columns"]
    rankers, heads = load_models(args.run, "ranker"), load_models(args.run, "head")
    c, st = dev_rows(cols)
    X = rm.feature_matrix(c, cols)[0]
    c["score"] = rm.predict(rankers, X)
    S = rm.shap_contributions(rankers, X)
    P = push_table(c, S, cols)
    rows = []
    for kind, g in P.groupby("kind"):
        for f in cols:
            rows.append(dict(kind=kind, feature=f, family=rm.feature_family(f), amplitude=f in AMPLITUDE,
                             mean_push=g[f].mean(), mean_abs_push=g[f].abs().mean(), n_pairs=len(g)))
    push = pd.DataFrame(rows)
    tot = push.groupby("kind").mean_abs_push.transform("sum")
    push["share_abs_push"] = push.mean_abs_push / tot
    push.to_csv(os.path.join(DATA, "shap_push.csv"), index=False)

    # head: top-1 row per star, SHAP of the decline model
    H = rm.head_features(c.assign(star_id=c.qid), c.score.values, X)
    Hx = rm._head_X(H)
    hs = np.mean([m.predict(xgb.DMatrix(Hx, missing=np.nan), pred_contribs=True) for m in heads], axis=0)
    hs = pd.DataFrame(hs, columns=list(Hx.columns) + ["bias"])
    head = pd.DataFrame(dict(feature=Hx.columns, mean_abs_shap=hs[Hx.columns].abs().mean().values))
    head["amplitude"] = head.feature.isin(AMPLITUDE)
    head["share"] = head.mean_abs_shap / head.mean_abs_shap.sum()
    head = head.sort_values("mean_abs_shap", ascending=False)
    head.to_csv(os.path.join(DATA, "shap_head.csv"), index=False)

    # per pair: r_var vs the amplitude group's push
    rv = c.groupby("qid").r_var.first()
    P["r_var_value"] = P.index.map(rv).astype(float)
    P["true_period"] = P.index.map(c.groupby("qid").true_period.first()).astype(float)
    P["amp_push"] = P[AMPLITUDE].sum(axis=1)
    P["all_abs_push"] = P[cols].abs().sum(axis=1)
    P[["kind", "r_var_value", "true_period", "amp_push", "all_abs_push", "score_gap", "r_var"]].to_csv(
        os.path.join(DATA, "shap_push_rvar.csv"))

    s = push[push.amplitude].groupby("kind")[["share_abs_push"]].sum()
    print("amplitude-group share of |push|:\n", s.round(4))
    print(push.sort_values(["kind", "mean_abs_push"], ascending=[True, False]).groupby("kind").head(12)
          [["kind", "feature", "mean_push", "mean_abs_push", "share_abs_push"]].round(4).to_string(index=False))
    print(push[push.amplitude][["kind", "feature", "mean_push", "mean_abs_push", "share_abs_push"]].round(4).to_string(index=False))
    print("head amplitude share:", head[head.amplitude].share.sum().round(4))
    print(head.head(15).round(4).to_string(index=False))

    # ---- figure
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
    top = push[push.kind == "double"].nlargest(20, "mean_abs_push")
    for i, kind in enumerate(("half", "double")):
        t = push[push.kind == kind].set_index("feature").loc[top.feature]
        ax[0].barh(np.arange(20) + 0.2 * (2 * i - 1), t.share_abs_push, height=0.4,
                   color=[(ORANGE if a else (BLUE if i else GREY)) for a in t.amplitude],
                   label=f"correct vs {kind}")
    ax[0].set_yticks(np.arange(20), top.feature, fontsize=7)
    ax[0].invert_yaxis()
    ax[0].set(xlabel="share of mean |SHAP push| (correct row minus alias row)",
              title="Ranker: top 20 features by push (orange = amplitude)")
    ax[0].legend(fontsize=7)
    for a, kind in zip(ax[1:], ("half", "double")):
        g = P[P.kind == kind]
        sc = a.scatter(1e3 * g.r_var_value, g.amp_push, c=np.log10(g.true_period), s=6, cmap="viridis")
        a.axhline(0, color="k", lw=0.7)
        a.set(xscale="log", xlabel="r_var (ppt)", ylabel="amplitude-group SHAP push (correct minus alias)",
              title=f"correct vs {'P/2' if kind == 'half' else '2P'} row, {len(g)} dev star-tables")
        plt.colorbar(sc, ax=a, label="log10 true P (d)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_shap_amplitude.png"), dpi=120)


if __name__ == "__main__":
    main()
