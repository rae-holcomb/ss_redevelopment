"""Score step 2 of the SPOC pilot by PROTOCOL_STEP2.md. Usage: python tools/spoc_training/judge2.py <output folder> [flux ...]

Writes per_star_<flux>.csv.gz (1,500-star rankers), curve_<flux>.csv (learning curve and trade-off) and rules_<flux>.json. Main result: without the
eclipsing binary of PROTOCOL_STEP2.md (quiet version and injected signals). The same again with it, retrained, in with_<TIC>/.
"""
import json
import sys
from pathlib import Path

import judge as j  # pins BLAS threads before numpy
import numpy as np
import pandas as pd

import evaluation as ev
import ranking_model as rm

SIZES = (300, 750, 1500)
RUN = "p139b"
EB = 233738966  # eclipsing binary in the quiet-star list; dropped by Rae 2026-12-22, before scoring


def limit(conf, n_allowed: int) -> float:
    """Confidence above which at most n_allowed quiet stars are answered (NaN = no candidate, never answered)."""
    c = np.sort(np.nan_to_num(np.asarray(conf, float), nan=-np.inf))[::-1]
    return float(c[n_allowed]) if n_allowed < len(c) else -np.inf


def tops(c, s, scores, head) -> pd.DataFrame:
    """First choice and its confidence per star, indexed by star_id in the order of s."""
    top = rm.top1_any(c, scores, s).set_index("star_id")
    H = rm.head_features(c, scores, rm.feature_matrix(c, j.COLS)[0])
    conf = pd.Series(np.asarray(head(H), float), index=H["star_id"])
    return pd.DataFrame(dict(first_period=top.top_period.astype(float), first=top.top_outcome, conf=conf.reindex(top.index))).reindex(s.star_id)


def decide(t: pd.DataFrame, thr) -> pd.DataFrame:
    a = (t.conf > thr).to_numpy()
    return t.assign(period=np.where(a, t.first_period, np.nan), outcome=np.where(a, t["first"], ev.NONE))


def train(c, s, cA, sA, seed: int) -> tuple:
    """(out-of-fold answers with nested limits, answers on the real rotators, their limit)."""
    fold = rm.grouped_folds_by_tic(s["block"], 5, seed)
    sf = s.set_index("star_id")["block"].map(fold)
    cf = c["star_id"].map(sf).to_numpy()
    X, XA = rm.feature_matrix(c, j.COLS)[0], rm.feature_matrix(cA, j.COLS)[0]
    y, rot = c["relevance"].astype(float).to_numpy(), c["is_rotator"].astype(bool).to_numpy()
    rs = s[s.is_rotator.astype(bool)]
    w = pd.Series(rm.log_flat_weights(rs["true_period"], 0.125, 100.0), index=rs["star_id"].to_numpy())
    w_neg = float(w.sum() / (~s.is_rotator.astype(bool)).sum())  # quiet stars together weigh as much as the signals together
    rk, sc = [], np.full(len(c), np.nan)
    for k in range(5):
        tr = rot & (cf != k)
        rk.append(rm.train_ranker(X[tr], y[tr], c["star_id"].values[tr], w, dict(j.RANK, seed=seed), j.ROUNDS))
        sc[cf == k] = rm.predict(rk[-1], X[cf == k])
    top, H = rm.top1_any(c, sc, s), rm.head_features(c, sc, X)
    lab = pd.Series(np.isin(top["top_outcome"], j.GOOD) & top["is_rotator"].to_numpy(bool), index=top["star_id"]).loc[H["star_id"]].to_numpy(float)
    hf, wh = H["star_id"].map(sf).to_numpy(), H["star_id"].map(w).fillna(w_neg).to_numpy()
    hd, p = [], np.full(len(H), np.nan)
    for k in range(5):
        hd.append(rm.train_head(H[hf != k], lab[hf != k], params=dict(nthread=2, seed=seed), weight=wh[hf != k]))
        p[hf == k] = rm.predict_head(hd[-1], H[hf == k])
    t = tops(c, s, sc, lambda _: p)
    quiet = ~s.is_rotator.astype(bool).to_numpy()
    hand = s.final_outcome.ne(ev.NONE).to_numpy()
    f, thr = s["block"].map(fold).to_numpy(), np.full(len(s), np.nan)
    for k in range(5):  # nested: the limit for a fold comes from the quiet stars of the other four
        o = quiet & (f != k)
        thr[f == k] = limit(t.conf[o], int(hand[o].sum()))
    full = limit(t.conf[quiet], int(hand[quiet].sum()))
    return decide(t, thr), decide(tops(cA, sA, rm.predict(rk, XA), lambda H_: rm.predict_head(hd, H_)), full), full


def current_conf(c, s) -> pd.DataFrame:
    """The frozen ranker's first choices and confidences."""
    import xgboost as xgb
    m = {}
    for kind in ("ranker", "head"):
        m[kind] = []
        for k in range(5):
            b = xgb.Booster()
            b.load_model(str(j.CURRENT / "models" / f"{kind}_fold{k}.json"))
            m[kind].append(b)
    return tops(c, s, rm.predict(m["ranker"], rm.feature_matrix(c, j.COLS)[0]), lambda H: rm.predict_head(m["head"], H))


def without(c, s, tic: int) -> tuple:
    """The table without one star: its quiet version and its injected signals."""
    s = s[s.noise_tic.ne(tic)].reset_index(drop=True)
    return c[c.star_id.isin(set(s.star_id))].reset_index(drop=True), s


def count(o, good: bool) -> int:
    return int(o.isin(j.GOOD).sum()) if good else int((~o.isin([*j.GOOD, ev.NONE])).sum())


def run(c, s, cA, sA, flux: str, out: Path) -> dict:
    """s needs `block` and `size` (nested learning-curve size of its quiet star)."""
    quiet = ~s.is_rotator.astype(bool)
    cur, curA = j.current(c, s).reindex(s.star_id), j.current(cA, sA).reindex(sA.star_id)
    n_hand = int(s.final_outcome[quiet].ne(ev.NONE).sum())
    nA = int(curA.period.notna().sum())
    slow = sA.set_index("star_id").true_period.reindex(curA.index) > 10
    # the current ranker at the same quiet-star limit as the new one
    tc, tA = current_conf(c, s), current_conf(cA, sA)
    qthr = limit(tc.conf[quiet.to_numpy()], n_hand)
    same, sameA = decide(tc, qthr), decide(tA, qthr)
    rows, res, trade = [], {}, []
    oA = tA.sort_values("conf", ascending=False)["first"].isin(j.GOOD).cumsum().to_numpy()
    trade += [dict(who="current", answered=i + 1, right=int(oA[i]), wrong=int(i + 1 - oA[i])) for i in range(len(oA))]
    for size in SIZES:
        m = s["size"].le(size)
        ss = s[m].reset_index(drop=True)
        cc = c[c.star_id.isin(set(ss.star_id))].reset_index(drop=True)
        for k in j.SEEDS:
            q, a, thr = train(cc, ss, cA, sA, k)
            o = a.sort_values("conf", ascending=False)
            ok = o["first"].isin(j.GOOD).cumsum().to_numpy()
            nq = ~ss.is_rotator.astype(bool).to_numpy()
            rows.append(dict(size=size, seed=k, right=count(a.outcome, True), wrong=count(a.outcome, False), right_same_number=int(ok[nA - 1]), wrong_same_number=int(nA - ok[nA - 1]),
                             first_right=int(ok[-1]), right_over10=count(a.outcome[slow.to_numpy()], True), false_quiet=int(q.period[nq].notna().sum()), hand_quiet=int(ss.final_outcome[nq].ne(ev.NONE).sum()), n_quiet=int(nq.sum())))
            if size == SIZES[-1]:
                res[k] = (q, a)
                trade += [dict(who=f"new{k}", answered=i + 1, right=int(ok[i]), wrong=int(i + 1 - ok[i])) for i in range(len(o))]
    cv = pd.DataFrame(rows)
    b = cv[cv["size"] == SIZES[-1]]
    r = dict(flux=flux, n_quiet=int(quiet.sum()), n_signals=int((~quiet).sum()), n_real=len(sA), current=dict(right=count(curA.outcome, True), wrong=count(curA.outcome, False), right_over10=count(curA.outcome[slow.to_numpy()], True),
             false_quiet=int(cur.period[quiet.to_numpy()].notna().sum())), hand=dict(right=count(sA.final_outcome, True), wrong=count(sA.final_outcome, False), right_over10=count(sA.final_outcome[slow.to_numpy()], True), false_quiet=n_hand),
             current_same_limit=dict(right=count(sameA.outcome, True), wrong=count(sameA.outcome, False), right_over10=count(sameA.outcome[slow.to_numpy()], True), false_quiet=int(same.period[quiet.to_numpy()].notna().sum())),
             new={k: float(b[k].mean()) for k in ("right", "wrong", "right_over10", "false_quiet", "right_same_number", "first_right")})
    r["rule1"] = bool(r["current"]["right"] - r["new"]["right"] > 8 or r["new"]["wrong"] - r["current"]["wrong"] > 5)
    r["rule2"] = bool(r["new"]["false_quiet"] > 1.5 * n_hand)
    r["net"] = {w: r[w]["right"] - r[w]["wrong"] for w in ("hand", "current", "current_same_limit", "new")}
    r["recommend_full_build"] = bool(not r["rule1"] and not r["rule2"] and r["net"]["new"] > r["net"]["current_same_limit"])
    parts = []
    for st, tab, cu, n in (("train", s, cur, 0), ("real", sA, curA, 1)):
        d = tab.rename(columns=dict(final_period="hand_period", final_outcome="hand_outcome")).copy()
        for w, x in {"current": cu, "same": (same, sameA)[n], **{f"new{k}": res[k][n] for k in j.SEEDS}}.items():
            d[f"{w}_period"], d[f"{w}_outcome"] = x.period.to_numpy(), x.outcome.fillna(ev.NONE).to_numpy()
        parts.append(d.assign(set=st))
    d = pd.concat(parts, ignore_index=True)
    d.loc[d.set.eq("real"), ["star_id", "noise_tic"]] = None  # validation stars: no identifiers in the repository
    d["noise_tic"] = pd.to_numeric(d["noise_tic"]).astype("Int64")
    keep = [k for k in ("set", "star_id", "noise_tic", "group", "size", "signal", "p_max", "is_rotator", "true_period", "flux_amp", "inj_rvar_pct", "max_relevance") if k in d]
    out.mkdir(parents=True, exist_ok=True)
    d[keep + [k for k in d if k.split("_")[0] in ("hand", "current", "same", "new0", "new1", "new2") and k.endswith(("_period", "_outcome"))]].to_csv(out / f"per_star_{flux}.csv.gz", index=False, float_format="%.5g")
    cv.to_csv(out / f"curve_{flux}.csv", index=False)
    pd.DataFrame(trade).to_csv(out / f"tradeoff_{flux}.csv", index=False)
    (out / f"rules_{flux}.json").write_text(json.dumps(r, indent=1))
    return r


if __name__ == "__main__":
    info = pd.read_csv(j.HERE / "step2_stars.csv").set_index("tic")
    for flux in sys.argv[2:] or ("sap", "pdcsap"):
        c, s = rm.load_table(str(j.RUNS / f"{RUN}_{flux}"))
        s["block"], s["size"] = s.noise_tic.map(info.block), s.noise_tic.map(info["size"])
        cA, sA = rm.load_table(str(j.RUNS / f"p139_seta_{flux}"))
        sA = sA[sA["product"].eq("spoc")].reset_index(drop=True)
        cA, out = cA[cA.star_id.isin(set(sA.star_id))].reset_index(drop=True), Path(sys.argv[1])
        assert s.noise_tic.eq(EB).any()
        r = {"without": run(*without(c, s, EB), cA, sA, flux, out), "with": run(c, s, cA, sA, flux, out / f"with_{EB}")}
        for k, v in r.items():
            print(k, json.dumps(v))
        for k in ("rule1", "rule2", "recommend_full_build"):
            print(flux, k, "SAME" if r["with"][k] == r["without"][k] else "DIFFERENT", "without:", r["without"][k], "with:", r["with"][k])
