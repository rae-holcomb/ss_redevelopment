#!/usr/bin/env python3
"""P62 report: compare ranker v1 with the full-year-trained retrain (and its no-persistent-cut ablation).

Reads `tools/train_ranker_v1.py` run directories; writes small tables to `data/` (figures.py and
the notebook read only those):
- `summary_all.csv`   run x rule x set x mode x bin outcome fractions (the runs' summary.csv);
- `tuning.csv`        two-set protocol per run: pick on one dev set, judge on the other, both directions;
- `picks.json`        each run's operating point (a per-bin precision target passing in both directions);
- `headline.csv`      per run at its pick (+ hand): overall success / wrong / alias / declined / FP rate;
- `perbin.csv`        per run at its pick (+ hand): per true-period bin success / wrong / declined rates;
- `declined_right.csv` per run at its pick: rotators whose top-1 is right but declined, per true-period bin;
- `fp.csv`            non-rotator FP rate by mode (dev_medium + train OOF negatives), per run + hand;
- `curves.csv`, `cutoffs.csv`  precision vs answer rate (decline-score sweep) per run and panel;
- `v1_vs_p62.csv`     per dev star: v1 and P62 decided outcomes at their picks (flips);
- `ranker_metrics_<set>_<mode>.json`  scorecard-shaped `final` block of P62's pick for check_goals.py.

v1's OOF scores on the full-year training rotators are computed here from v1's fold models: the full-year
copy of a train star has the same noise_tic, hence the same fold, so its fold model never saw that star.

Usage (repo root)::

    python reports/2026-11-22_p62-fullyear-train/analysis.py --v1 <main>/runs/ranker_v1/nohalf \
        --p62 <main>/runs/ranker_p62/base --p62kp <main>/runs/ranker_p62/keeppers
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path[:0] = [os.path.join(ROOT, "claude_files"), os.path.join(ROOT, "tools")]
import determinism  # noqa: E402

determinism.pin_blas_threads()

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import evaluation as ev  # noqa: E402
import ranking_model as rm  # noqa: E402
import train_ranker_v1 as tr  # noqa: E402

DATA = os.path.join(HERE, "data")
SETS = [("dev_medium", "fullyear"), ("dev_medium", "assigned"), ("dev_medium_b", "fullyear"),
        ("dev_medium_b", "assigned")]
BINS = list(ev.PERIOD_BIN_LABELS)
GRID = [round(x, 2) for x in np.arange(0.80, 0.985, 0.01)]
BASELINES = {("dev_medium", "fullyear"): "dev_medium_clean_fullyear_v9",
             ("dev_medium", "assigned"): "dev_medium_clean_assigned_v9",
             ("dev_medium_b", "fullyear"): "dev_medium_b_clean_fullyear_v9",
             ("dev_medium_b", "assigned"): "dev_medium_b_clean_assigned_v9"}
FULL_TABLE = f"{tr.TT}/train_1k_fullyear"


def rule(p: float) -> str:
    return f"head_perbin_p{p:.2f}"


def tuning(summ: pd.DataFrame) -> tuple:
    """Two-set protocol on the per-bin grid. Returns (rows, operating point).

    Each direction picks the target with the most tuning-set success (both modes summed) whose wrong rate
    is <= hand's in both modes on the tuning set. The operating point is the stricter (higher) of the two
    picks, raised along the grid until it passes (wrong <= hand) on all four dev tables: Rae's v1 rule
    that a pick must pass in both tuning directions.
    """
    a = summ[summ.bin == "all"]
    hand = a[a.rule == "hand"].set_index(["set", "mode"])
    g = a[a.rule.str.startswith("head_perbin_p")].copy()
    g["p"] = g.rule.str[len("head_perbin_p"):].astype(float)
    W = g.set_index(["p", "set", "mode"])
    ok_on = {s: [p for p in GRID if all(W.loc[(p, s, m), "wrong"] <= hand.loc[(s, m), "wrong"] + 1e-12
                                        for m in ("fullyear", "assigned"))] for s in ("dev_medium", "dev_medium_b")}
    rows, picks = [], []
    for tune, judge in (("dev_medium", "dev_medium_b"), ("dev_medium_b", "dev_medium")):
        cand = ok_on[tune]
        pick = max(cand, key=lambda p: (W.loc[(p, tune, "fullyear"), "success"]
                                        + W.loc[(p, tune, "assigned"), "success"], -p)) if cand else np.nan
        picks.append(pick)
        for m in ("fullyear", "assigned"):
            r = W.loc[(pick, judge, m)] if np.isfinite(pick) else None
            h = hand.loc[(judge, m)]
            rows.append(dict(tuned_on=tune, judged_on=judge, mode=m, pick=pick,
                             success=r.success if r is not None else np.nan,
                             wrong=r.wrong if r is not None else np.nan,
                             hand_success=h.success, hand_wrong=h.wrong,
                             passes=bool(r is not None and r.wrong <= h.wrong + 1e-12)))
    both = [p for p in GRID if p >= np.nanmax(picks) and p in ok_on["dev_medium"] and p in ok_on["dev_medium_b"]]
    op = both[0] if both else np.nan
    return pd.DataFrame(rows), dict(direction_picks=picks, operating_point=op,
                                    passes_all_four=sorted(set(ok_on["dev_medium"]) & set(ok_on["dev_medium_b"])))


def dev_top(run: str, s: str, m: str) -> pd.DataFrame:
    return pd.read_csv(os.path.join(run, f"dev_top1_{s}_{m}.csv"))


def v1_full_oof(v1: str) -> pd.DataFrame:
    """v1's OOF top-1 + decline score on the full-year training rotators (same folds as v1)."""
    import xgboost as xgb
    cfg = json.load(open(os.path.join(v1, "config.json")))
    cols = cfg["columns"]
    rot = tr.load(f"{tr.TT}/train_3k")
    neg = tr.load(f"{tr.TT}/neg_train")
    fold_tic = rm.grouped_folds_by_tic(pd.concat([rot[1].noise_tic, neg[1].noise_tic]), 5, 0)
    c, s = tr.load(FULL_TABLE)
    rk = [xgb.Booster(model_file=os.path.join(v1, "models", f"ranker_fold{k}.json")) for k in range(5)]
    hd = [xgb.Booster(model_file=os.path.join(v1, "models", f"head_fold{k}.json")) for k in range(5)]
    X = rm.feature_matrix(c, cols)[0]
    rf = c.star_id.map(s.set_index("star_id").noise_tic).map(fold_tic).to_numpy()
    sc_ = np.full(len(c), np.nan)
    for k in range(5):
        sc_[rf == k] = rm.predict(rk[k], X[rf == k])
    top = rm.top1_any(c, sc_, s)
    H = rm.head_features(c, sc_, X)
    hf = H.star_id.map(s.set_index("star_id").noise_tic).map(fold_tic).to_numpy()
    p = np.full(len(H), np.nan)
    for k in range(5):
        p[hf == k] = rm.predict_head(hd[k], H[hf == k])
    top["score_v1"] = top.star_id.map(pd.Series(p, index=H.star_id)).to_numpy()
    top["star_id"] = top["star_id"] + tr.FULL_SUFFIX
    top["set"] = "rot"
    return top


def oof_panels(run: str, name: str, v1_full: pd.DataFrame) -> dict:
    """Training OOF top-1 tables per mode (rotators + the run's negatives of that mode)."""
    o = pd.read_csv(os.path.join(run, "oof_top1.csv"))
    full_rot = o.star_id.str.endswith(tr.FULL_SUFFIX)
    a = o[(o.set == "rot") & ~full_rot | (o.set == "neg_tr")]
    if name == "v1":  # never trained on full-year rows: rotators scored above, negatives scored OOF in the run
        f = pd.concat([v1_full, o[o.set == "neg_full"]], ignore_index=True)
    else:
        f = o[(o.set == "rot") & full_rot | (o.set == "neg_full")]
    return {("train_oof", "assigned"): a.reset_index(drop=True), ("train_oof", "fullyear"): f.reset_index(drop=True)}


def main(argv=None):
    """CLI entry point."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--v1", required=True)
    ap.add_argument("--p62", required=True)
    ap.add_argument("--p62kp", required=True, help="P62 retrain with --keep-persistent")
    args = ap.parse_args(argv)
    os.makedirs(DATA, exist_ok=True)
    runs = {"v1": args.v1, "p62": args.p62, "p62_keeppers": args.p62kp}
    thr = {k: json.load(open(os.path.join(v, "thresholds.json"))) for k, v in runs.items()}
    cfg = {k: json.load(open(os.path.join(v, "config.json"))) for k, v in runs.items()}
    summ = pd.concat([pd.read_csv(os.path.join(v, "summary.csv")).assign(run=k) for k, v in runs.items()],
                     ignore_index=True)
    summ.to_csv(os.path.join(DATA, "summary_all.csv"), index=False)

    tun, picks = [], {}
    for k in runs:
        t, op = tuning(summ[summ.run == k])
        tun.append(t.assign(run=k))
        picks[k] = op
    pd.concat(tun).to_csv(os.path.join(DATA, "tuning.csv"), index=False)
    pick_rule = {k: rule(v["operating_point"]) for k, v in picks.items()}
    with open(os.path.join(DATA, "picks.json"), "w") as fh:
        json.dump(dict(picks=picks, pick_rule=pick_rule, runs=runs,
                       config={k: {kk: vv for kk, vv in c.items() if kk != "columns"} for k, c in cfg.items()},
                       thresholds={k: {"pick": thr[k]["rules"][pick_rule[k]], "v1_pick_0.86": thr[k]["rules"][rule(0.86)]}
                                   for k in runs}),
                  fh, indent=1, default=float)
    print("picks:", json.dumps(picks, default=float))

    # ---- headline, per-bin (from summary at each run's pick; hand from the v1 run)
    hl, pb = [], []
    for k in runs:
        for rl, label in ((pick_rule[k], k), (rule(0.86), f"{k}@0.86")):
            sub = summ[(summ.run == k) & (summ.rule == rl)]
            hl.append(sub[sub.bin == "all"].assign(system=label, rule_name=rl))
            pb.append(sub[sub.bin != "all"].assign(system=label, rule_name=rl))
    h = summ[(summ.run == "v1") & (summ.rule == "hand")]
    hl.append(h[h.bin == "all"].assign(system="hand", rule_name="hand"))
    pb.append(h[h.bin != "all"].assign(system="hand", rule_name="hand"))
    pd.concat(hl).to_csv(os.path.join(DATA, "headline.csv"), index=False)
    pd.concat(pb).to_csv(os.path.join(DATA, "perbin.csv"), index=False)

    # ---- declined-right per bin, FP by mode, flips
    v1_full = v1_full_oof(args.v1)
    dr, fp, flips, cv, cuts = [], [], [], [], []
    for k, run in runs.items():
        T = {(s, m): dev_top(run, s, m) for s, m in SETS}
        T.update(oof_panels(run, k, v1_full))
        for (s, m), t in T.items():
            rot = t.is_rotator.astype(bool).to_numpy()
            ans = rm.apply_thresholds(t, thr[k]["rules"][pick_rule[k]], "score_v1")
            top_ok = rm._success(t.top_outcome)
            for b in BINS + ["all"]:
                mb = rot & ((t.period_bin == b).to_numpy() if b != "all" else True)
                dr.append(dict(run=k, set=s, mode=m, bin=b, n=int(mb.sum()),
                               declined_right=int((mb & ~ans & top_ok).sum()),
                               answered_right=int((mb & ans & top_ok).sum()),
                               top1_right=int((mb & top_ok).sum())))
            if (~rot).any():
                fp.append(dict(run=k, set=s, mode=m, n_neg=int((~rot).sum()), n_answered=int(ans[~rot].sum()),
                               fp_rate=float(ans[~rot].mean())))
                if k == "v1" and "final_outcome" in t and s != "train_oof":
                    hans = t.final_outcome.ne(ev.NONE).to_numpy()
                    fp.append(dict(run="hand", set=s, mode=m, n_neg=int((~rot).sum()),
                                   n_answered=int(hans[~rot].sum()), fp_rate=float(hans[~rot].mean())))
            # purity-completeness (negatives at r = 1 per rotator; rotators-only where there are none)
            c = rm.weighted_curve(t, 1.0, "score_v1")
            idx = np.unique(np.linspace(0, len(c) - 1, min(len(c), 400)).astype(int))
            cv.append(c.iloc[idx].assign(run=k, set=s, mode=m))
            w = rm.neg_weights(t, 1.0)
            succ = top_ok & rot
            for rl in (pick_rule[k],):
                a_ = rm.apply_thresholds(t, thr[k]["rules"][rl], "score_v1")
                cuts.append(dict(run=k, set=s, mode=m, rule=rl, answer_rate=a_[rot].mean(),
                                 success=succ[a_].sum() / rot.sum(), precision=succ[a_].sum() / (w * a_).sum(),
                                 fp_rate=a_[~rot].mean() if (~rot).any() else np.nan))
            if k == "v1" and s != "train_oof":
                hans = t.final_outcome.ne(ev.NONE).to_numpy()
                hsucc = rm._success(t.final_outcome) & rot
                cuts.append(dict(run="hand", set=s, mode=m, rule="hand", answer_rate=hans[rot].mean(),
                                 success=hsucc.sum() / rot.sum(), precision=hsucc[hans].sum() / (w * hans).sum(),
                                 fp_rate=hans[~rot].mean() if (~rot).any() else np.nan))
            if s != "train_oof":
                t = t.assign(**{f"out_{k}": rm.decided_outcomes(t, ans), f"score_{k}": t.score_v1,
                                f"top_{k}": t.top_outcome})
                flips.append((k, s, m, t))
    pd.DataFrame(dr).to_csv(os.path.join(DATA, "declined_right.csv"), index=False)
    pd.DataFrame(fp).to_csv(os.path.join(DATA, "fp.csv"), index=False)
    pd.concat(cv).to_csv(os.path.join(DATA, "curves.csv"), index=False)
    pd.DataFrame(cuts).to_csv(os.path.join(DATA, "cutoffs.csv"), index=False)
    fl = []
    for s, m in SETS:
        a = [t for k, s_, m_, t in flips if (s_, m_) == (s, m) and k == "v1"][0]
        b = [t for k, s_, m_, t in flips if (s_, m_) == (s, m) and k == "p62"][0]
        j = a[["star_id", "is_rotator", "period_bin", "true_period", "final_outcome", "out_v1", "score_v1",
               "top_v1", "top_bin"]].rename(columns={"score_v1": "score_v1run", "top_bin": "top_bin_v1"}).merge(
            b[["star_id", "out_p62", "score_p62", "top_p62", "top_bin"]].rename(columns={"top_bin": "top_bin_p62"}),
            on="star_id")
        fl.append(j.assign(set=s, mode=m))
    pd.concat(fl).to_csv(os.path.join(DATA, "v1_vs_p62.csv"), index=False)

    # ---- scorecard-shaped metrics for check_goals (P62 at its pick)
    commit = subprocess.run(["git", "-C", ROOT, "rev-parse", "--short", "HEAD"], capture_output=True,
                            text=True).stdout.strip()
    for s, m in SETS:
        t = dev_top(args.p62, s, m)
        t = t[t.is_rotator.astype(bool)].reset_index(drop=True)
        out = rm.decided_outcomes(t, rm.apply_thresholds(t, thr["p62"]["rules"][pick_rule["p62"]], "score_v1"))
        base = json.load(open(os.path.join(ROOT, "benchmarks", "baselines", BASELINES[(s, m)] + ".json")))
        cov = t.star_id.map(pd.read_csv(os.path.join(tr.DEV[(s, m)], "stars.csv.gz")).set_index("star_id")
                            .coverage_class)
        final = dict(overall=ev.outcome_fractions(out),
                     by_bin={b: ev.outcome_fractions(out[t.period_bin == b]) for b in BINS},
                     by_coverage_class={c: ev.outcome_fractions(out[cov == c]) for c in sorted(cov.dropna().unique())})
        doc = dict(final=final, config=dict(base["config"], git_commit=commit,
                                            system=f"ranker P62 ({pick_rule['p62']})", run=args.p62))
        with open(os.path.join(DATA, f"ranker_metrics_{s}_{m}.json"), "w") as fh:
            json.dump(doc, fh, indent=1, default=float)


if __name__ == "__main__":
    main()
