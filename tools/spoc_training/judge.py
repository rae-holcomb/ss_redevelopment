"""Score the SPOC pilot (P139) by PROTOCOL.md: hand rules, the current ranker (frozen) and a pilot ranker (3 seeds), per flux type.

Usage: python tools/spoc_training/judge.py <output folder>   (tables from pilot.py; writes per_star.csv.gz, summary.csv, stop_rules.json)
Injected stars and quiet stars are scored by the pilot ranker out of fold (folds by sky block); real rotators by the mean of the 5 fold models.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "claude_files"))
import determinism  # noqa: E402

determinism.pin_blas_threads()
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import xgboost as xgb  # noqa: E402

import evaluation as ev  # noqa: E402
import ranking_model as rm  # noqa: E402

RUNS = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs")
CURRENT = RUNS / "ranker_p62" / "base"
COLS = json.loads((CURRENT / "config.json").read_text())["columns"]
THR = {k: float(v) for k, v in json.loads((CURRENT / "thresholds.json").read_text())["rules"]["head_perbin_p0.85"].items()}
RANK = dict(rm.DEFAULT_PARAMS, objective="rank:ndcg", max_depth=3, eta=0.1, min_child_weight=1.0, nthread=2)  # as train_ranker_v1.py
ROUNDS, TARGET, SEEDS = 150, 0.85, (0, 1, 2)
CELLS = [0, 1, 3, 10, 20]
GOOD = (ev.CORRECT, ev.DIFFROT)


def near_orbit(p) -> np.ndarray:
    """Period within 10% of 13.7 d (the P98 definition); no period -> False."""
    return (np.abs(np.asarray(p, float) / 13.7 - 1) <= 0.1)


def answers(c, s, scores, head, thr) -> pd.DataFrame:
    """One row per star: answered period (NaN = declined) and outcome, given candidate scores and a head(H) -> probability."""
    top = rm.top1_any(c, scores, s)
    H = rm.head_features(c, scores, rm.feature_matrix(c, COLS)[0])
    top["score_v1"] = top["star_id"].map(pd.Series(head(H), index=H["star_id"])).to_numpy()
    a = rm.apply_thresholds(top, thr, "score_v1")
    return pd.DataFrame(dict(period=np.where(a, top["top_period"].astype(float), np.nan), outcome=rm.decided_outcomes(top, a), first=top["top_outcome"].to_numpy()),
                        index=top["star_id"].to_numpy())


def current(c, s) -> pd.DataFrame:
    """The frozen ranker's answers."""
    def load(kind):
        out = []
        for k in range(5):
            b = xgb.Booster()
            b.load_model(str(CURRENT / "models" / f"{kind}_fold{k}.json"))
            out.append(b)
        return out
    hd = load("head")
    return answers(c, s, rm.predict(load("ranker"), rm.feature_matrix(c, COLS)[0]), lambda H: rm.predict_head(hd, H), THR)


def pilot(c, s, cA, sA, seed: int) -> tuple:
    """Train on the pilot table; (out-of-fold answers on it, answers on set A)."""
    fold = rm.grouped_folds_by_tic(s["block"], 5, seed)
    sf = s.set_index("star_id")["block"].map(fold)
    cf = c["star_id"].map(sf).to_numpy()
    X, XA = rm.feature_matrix(c, COLS)[0], rm.feature_matrix(cA, COLS)[0]
    y, rot_row = c["relevance"].astype(float).to_numpy(), c["is_rotator"].astype(bool).to_numpy()
    rs = s[s.is_rotator.astype(bool)]
    w = pd.Series(rm.log_flat_weights(rs["true_period"], 0.125, 100.0), index=rs["star_id"].to_numpy())
    rk, sc = [], np.full(len(c), np.nan)
    for k in range(5):
        tr = rot_row & (cf != k)
        rk.append(rm.train_ranker(X[tr], y[tr], c["star_id"].values[tr], w, dict(RANK, seed=seed), ROUNDS))
        sc[cf == k] = rm.predict(rk[-1], X[cf == k])
    top, H = rm.top1_any(c, sc, s), rm.head_features(c, sc, X)
    lab = pd.Series(np.isin(top["top_outcome"], GOOD) & top["is_rotator"].to_numpy(bool), index=top["star_id"]).loc[H["star_id"]].to_numpy(float)
    hf, wh = H["star_id"].map(sf).to_numpy(), H["star_id"].map(w).fillna(1.0).to_numpy()
    hd, p = [], np.full(len(H), np.nan)
    for k in range(5):
        hd.append(rm.train_head(H[hf != k], lab[hf != k], params=dict(nthread=2, seed=seed), weight=wh[hf != k]))
        p[hf == k] = rm.predict_head(hd[-1], H[hf == k])
    top["score_v1"] = top["star_id"].map(pd.Series(p, index=H["star_id"])).to_numpy()
    thr = rm.perbin_thresholds(top, TARGET, 1.0, "score_v1")
    oof = answers(c, s, sc, lambda H_: p, thr)
    return oof, answers(cA, sA, rm.predict(rk, XA), lambda H_: rm.predict_head(hd, H_), thr)


def too_easy(d: pd.DataFrame, a: pd.DataFrame, n_boot: int = 2000, p_range: tuple = (0, np.inf)) -> dict:
    """Hand success on injections, reweighted to the real rotators' period x flux-range cells, minus success on the real ones."""
    med = a.flux_amp.median()  # of all real rotators, also for a period split
    d, a = (x[x.true_period.between(*p_range, inclusive="left")] for x in (d, a))
    cell = {k: pd.cut(x.true_period, CELLS, labels=False) * 2 + (x.flux_amp > med) for k, x in (("i", d), ("r", a))}
    ni, nr = cell["i"].value_counts(), cell["r"].value_counts()
    use = [k for k in nr.index if nr[k] >= 5 and ni.get(k, 0) >= 5]
    I, R = d.assign(cell=cell["i"], ok=d.hand_outcome.isin(GOOD)), a.assign(cell=cell["r"], ok=a.hand_outcome.isin(GOOD))
    I, R = I[I.cell.isin(use)], R[R.cell.isin(use)]
    if not use:
        return dict(n_real=0, n_real_dropped=len(a))

    # per-star counts in each cell, so a bootstrap draw is a weighted sum (injections resampled by star)
    G = I.groupby(["noise_tic", "cell"]).ok.agg(["sum", "count"]).unstack("cell", fill_value=0)
    S, N = G["sum"][use].to_numpy(float), G["count"][use].to_numpy(float)
    rc, ro = R.cell.map({k: n for n, k in enumerate(use)}).to_numpy(int), R.ok.to_numpy(float)

    def diff(wi, ir):
        n = np.bincount(rc[ir], minlength=len(use))
        m = np.divide(wi @ S, wi @ N, out=np.zeros(len(use)), where=wi @ N > 0)
        return float(m @ n / n.sum()), float(ro[ir].mean())
    fi, fr = diff(np.ones(len(S)), np.arange(len(R)))
    rng, b = np.random.default_rng(0), []
    for _ in range(n_boot):
        x = diff(np.bincount(rng.integers(0, len(S), len(S)), minlength=len(S)).astype(float), rng.integers(0, len(R), len(R)))
        b.append(x[0] - x[1])
    return dict(injected=fi, real=fr, diff=fi - fr, ci=[float(v) for v in np.percentile(b, [2.5, 97.5])], n_injected=len(I), n_real=len(R),
                n_real_dropped=len(a) - len(R), cells={int(k): [int(ni[k]), int(nr[k])] for k in use})


def run(tables: dict, out: Path) -> dict:
    """tables: {flux: ((cands, stars), (cands, stars) of set A)}."""
    parts, rules = [], {}
    for flux, ((c, s), (cA, sA)) in tables.items():
        res = {"current": (current(c, s), current(cA, sA))}
        for k in SEEDS:
            res[f"pilot{k}"] = pilot(c, s, cA, sA, k)
        for n, (name, st) in enumerate((("pilot", s), ("real", sA))):
            d = st.rename(columns=dict(final_period="hand_period", final_outcome="hand_outcome")).copy()
            for who, r in res.items():
                d[f"{who}_period"], d[f"{who}_outcome"] = (r[n][q].reindex(d.star_id).to_numpy() for q in ("period", "outcome"))
                d[f"{who}_outcome"] = d[f"{who}_outcome"].fillna(ev.NONE)
                d[f"{who}_first_outcome"] = r[n]["first"].reindex(d.star_id).fillna(ev.NONE).to_numpy()  # before declining; diagnosis only
            parts.append(d.assign(flux=flux, set=name))
        P, A = parts[-2], parts[-1]
        q, i = P[~P.is_rotator.astype(bool)], P[P.is_rotator.astype(bool)]
        good = {w: int(A[f"{w}_outcome"].isin(GOOD).sum()) for w in ["hand", *res]}
        bad = {w: int((~A[f"{w}_outcome"].isin([*GOOD, ev.NONE])).sum()) for w in ["hand", *res]}
        pg, pb = np.mean([good[f"pilot{k}"] for k in SEEDS]), np.mean([bad[f"pilot{k}"] for k in SEEDS])
        rules[flux] = dict(n_quiet=len(q), near_orbit={w: int(near_orbit(q[f"{w}_period"]).sum()) for w in ["hand", *res]},
                           false_any={w: int(q[f"{w}_period"].notna().sum()) for w in ["hand", *res]}, easy=too_easy(i, A), n_real=len(A), right=good, wrong=bad,
                           rule2=None, rule3=bool(good["current"] - pg > 8 or pb - bad["current"] > 5))
        rules[flux]["easy_below_5d"], rules[flux]["easy_above_5d"] = too_easy(i, A, p_range=(0, 5)), too_easy(i, A, p_range=(5, np.inf))  # reporting only
        far = q["p_max"] >= 13.7 if "p_max" in q else pd.Series(False, q.index)
        rules[flux].update(n_searchable=int(far.sum()), near_orbit_searchable={w: int(near_orbit(q.loc[far, f"{w}_period"]).sum()) for w in ["hand", *res]})
        e = rules[flux]["easy"]
        rules[flux]["rule2"] = bool(e["diff"] > 0.20 and e["ci"][0] > 0)
    rules["rule1"] = all(rules[f]["near_orbit"][w] <= 2 for f in tables for w in ("hand", "current"))
    out.mkdir(parents=True, exist_ok=True)
    d = pd.concat(parts, ignore_index=True)
    # validation stars: no identifiers in the repository
    d.loc[d.set.eq("real"), ["star_id", "noise_tic"]] = None
    d["noise_tic"] = pd.to_numeric(d["noise_tic"]).astype("Int64")  # float_format would round it
    keep = [k for k in ("flux", "set", "star_id", "noise_tic", "group", "signal", "p_max", "is_rotator", "true_period", "period_lo", "period_hi", "flux_amp", "inj_p_eq", "inj_inside", "inj_rvar_pct",
                        "inj_shear", "inj_decay_d", "max_relevance", "error") if k in d]
    d[keep + [k for k in d if k.endswith(("_period", "_outcome")) and k.split("_")[0] in ("hand", "current", "pilot0", "pilot1", "pilot2")]].to_csv(
        out / "per_star.csv.gz", index=False, float_format="%.5g")
    (out / "stop_rules.json").write_text(json.dumps(rules, indent=1))
    return rules


def main():
    blocks = pd.read_csv(HERE / "pilot_stars.csv").set_index("tic")["block"]
    t = {}
    for flux in ("sap", "pdcsap"):
        c, s = rm.load_table(str(RUNS / f"p139_{flux}"))
        s["block"] = s["noise_tic"].map(blocks)
        cA, sA = rm.load_table(str(RUNS / f"p139_seta_{flux}"))
        sA = sA[sA["product"].eq("spoc")].reset_index(drop=True)
        t[flux] = ((c, s), (cA[cA.star_id.isin(set(sA.star_id))].reset_index(drop=True), sA))
        print(flux, "pilot", len(s), "real", len(sA), "errors", int(s.error.notna().sum()), int(sA.error.notna().sum()))
    print(json.dumps(run(t, Path(sys.argv[1])), indent=1))


if __name__ == "__main__":
    main()
