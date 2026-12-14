"""Score the frozen ranker (P62, per-bin 0.85) and hand arbitration on the unlocked real-TESS validation stars (P64).

Nothing is trained or tuned here. Reads runs/p64_tessval_<set>/ and runs/ranker_p62/base/; writes data/per_star.csv and
data/summary.csv.   Run: nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python score.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MAIN = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment")
sys.path.insert(0, str(ROOT / "claude_files"))
import determinism  # noqa: E402

determinism.pin_blas_threads()
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import xgboost as xgb  # noqa: E402

import evaluation as ev  # noqa: E402
import ranking_model as rm  # noqa: E402

SETS = ("sap", "pdcsap", "sap_neg", "sap_eb", "sap_eu")
RANKER = MAIN / "runs" / "ranker_p62" / "base"
COLS = json.loads((RANKER / "config.json").read_text())["columns"]
THR = {k: float(v) for k, v in json.loads((RANKER / "thresholds.json").read_text())["rules"]["head_perbin_p0.85"].items()}


def models(kind):
    """The five fold models of one kind ('ranker' or 'head')."""
    out = []
    for k in range(5):
        b = xgb.Booster()
        b.load_model(str(RANKER / "models" / f"{kind}_fold{k}.json"))
        out.append(b)
    return out


def score_table(path, rankers, heads):
    """One row per star: hand and ranker answers, outcomes, decline score."""
    c, s = rm.load_table(str(path))
    X = rm.feature_matrix(c, COLS)[0]
    sc = rm.predict(rankers, X)
    top = rm.top1_any(c, sc, s)
    H = rm.head_features(c, sc, X)
    top["score_v1"] = top["star_id"].map(pd.Series(rm.predict_head(heads, H), index=H["star_id"])).to_numpy()
    ans = rm.apply_thresholds(top, THR, "score_v1")
    top["ranker_outcome"] = rm.decided_outcomes(top, ans)
    top["ranker_period"] = np.where(ans, top["top_period"].astype(float), np.nan)
    keep = ["star_id", "noise_tic", "tessval_label", "source", "star_type", "pulsation_class", "product", "n_files", "Tmag",
            "total_baseline_days", "error"]
    m = s[[k for k in keep if k in s]].copy()
    h = s.set_index("star_id")
    top["hand_outcome"] = top["star_id"].map(h["final_outcome"])
    top["hand_period"] = top["star_id"].map(h["final_period"])
    # is any correct candidate on the list?
    top["has_correct"] = top["star_id"].map(c.groupby("star_id")["relevance"].max() >= 2).eq(True)
    cols = ["star_id", "is_rotator", "true_period", "top_period", "top_outcome", "top_bin", "score_v1", "ranker_outcome",
            "ranker_period", "hand_outcome", "hand_period", "has_correct"]
    return top[cols].merge(m, on="star_id")


def main():
    """Score every set, check hand against the existing scorecard runs, write the tables."""
    rk, hd = models("ranker"), models("head")
    parts = []
    for name in SETS:
        d = score_table(MAIN / "runs" / f"p64_tessval_{name}", rk, hd)
        old = pd.read_csv(MAIN / "runs" / f"tessval_v1_l0x_{name}" / "per_star.csv").set_index("star_id")["final_period"]
        a, b = d.set_index("star_id")["hand_period"].astype(float), old.astype(float)
        same = np.isclose(a, b.reindex(a.index), rtol=1e-9, equal_nan=True)
        print(f"{name}: {len(d)} stars, errors {int(d.error.notna().sum())}; hand period matches the scorecard run for "
              f"{int(same.sum())}/{len(same)}; stars missing {sorted(set(b.index) - set(a.index))}")
        parts.append(d.assign(set=name))
    df = pd.concat(parts, ignore_index=True)
    df.to_csv(HERE / "data" / "per_star.csv", index=False)
    rows = []
    for name, g in df.groupby("set", sort=False):
        for grp, gg in [("all", g)] + [(p, x) for p, x in g.groupby("product")] + [(f"type:{t}", x) for t, x in g.groupby("star_type")]:
            for who in ("hand", "ranker"):
                o = gg[f"{who}_outcome"]
                n, ans = len(gg), o.ne(ev.NONE)
                r = dict(set=name, group=grp, who=who, n=n, answered=int(ans.sum()))
                if name.endswith(("_neg", "_eu")):
                    cls = [ev.classify_negative(p, c if isinstance(c, str) and c else None) for p, c in
                           zip(gg[f"{who}_period"], gg["pulsation_class"])]
                    r.update(false_pos=cls.count(ev.ANSWER), pulsation=cls.count(ev.PULSATION))
                else:
                    r.update({k: int(o.eq(k).sum()) for k in (ev.CORRECT, ev.HALF, ev.DOUBLE, ev.WRONG, ev.NONE)})
                rows.append(r)
    out = pd.DataFrame(rows)
    out.to_csv(HERE / "data" / "summary.csv", index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
