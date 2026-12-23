"""One ranking from SAP and PDCSAP together, the simple rules and the flags (P151, P144; plan in PROTOCOL_TWO_FLUX.md).

Usage: python tools/own_ranker/two_flux.py train         -> runs/two_flux_v0/{A,B}/ (main checkout); uses fake signals and quiet stars only
       python tools/own_ranker/two_flux.py score dev     -> runs/p151/scored_dev.pkl
       python tools/own_ranker/two_flux.py score judge   -> once, after two_flux_frozen.json is committed
"""
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import two_flux_measure as tm  # noqa: E402  pins BLAS threads before numpy
import train as tr  # noqa: E402
import judge as j  # noqa: E402
import judge2 as j2  # noqa: E402
import kepler_test as kt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import xgboost as xgb  # noqa: E402

import determinism  # noqa: E402
import evaluation as ev  # noqa: E402
import ranking_model as rm  # noqa: E402

OUT = tr.j.RUNS / "two_flux_v0"
FL = ("sap", "pdcsap")
TOL = 0.1
LIMITS = dict(main=21, strict=14, loose=59)  # quiet stars that may get a period, of 1,493
FACTOR_2_FROM_D = 7.0
RULES = ["SAP", "PDCSAP", "both agree", "either one", "agree or strong"]
MATCHED = ["rank", "strength", "log_redchi", "passed_gates", "n_failed_gates", "mean_height_snr", "combined_method_strength", "n_methods_recognize_as_peak"]
STAR = ["r_var", "flicker_std", "von_neumann_eta", "flux_std"]
BASICS = ["log_period", "P_over_reach", "P_over_longest_segment", "n_cycles_observed_total", "tess_timescale_rel_dist", "n_sectors_observed", "longest_contiguous_days", "duty_cycle"]


# ---------------------------------------------------------------- candidates of both fluxes with their measurements in both
def near(a, b, tol: float = TOL) -> np.ndarray:
    return np.abs(np.asarray(a, float) / np.asarray(b, float) - 1) <= tol


def pool(tables: dict, measured: dict, own: dict) -> tuple:
    """(rows, inputs of design A, inputs of design B). `own`: the saved ranker's score of every row of each flux's table."""
    parts = []
    for k, fl in enumerate(FL):
        c = tables[fl][0].copy()
        X = rm.feature_matrix(c, j.COLS)[0]
        c["flux"], c["own"], c["cand_index"] = fl, own[fl], c.cand_index + 1000 * k
        parts.append(pd.concat([c[["star_id", "flux", "cand_index", "P_eval", "outcome", "relevance", "is_rotator", "own"]], X.add_prefix("x_")], axis=1))
    d = pd.concat(parts, ignore_index=True).sort_values(["star_id", "cand_index"], kind="mergesort").reset_index(drop=True)
    P, sap, own_score = d.P_eval.to_numpy(float), d.flux.eq("sap").to_numpy(), d.own.to_numpy(float)
    M = {fl: np.full((len(d), len(tm.NAMES)), np.nan) for fl in FL}
    best = {fl: np.full(len(d), np.nan) for fl in FL}  # best saved-ranker score at this period in each flux
    gap = {fl: np.full(len(d), np.nan) for fl in FL}  # the same minus that flux's best score at any period
    partner = np.full(len(d), -1)
    for sid, ix in d.groupby("star_id", sort=False).indices.items():
        per, val = measured[sid]
        at = np.searchsorted(per, P[ix])
        assert (per[at] == P[ix]).all(), sid
        same = np.abs(P[ix][None, :] / P[ix][:, None] - 1)  # row i, candidate k
        for fl in FL:
            M[fl][ix] = val[fl][at]
            o = np.flatnonzero(sap[ix] == (fl == "sap"))
            if len(o):
                s = np.where(same[:, o] <= TOL, own_score[ix][o], -np.inf).max(1)
                best[fl][ix] = np.where(np.isfinite(s), s, np.nan)
                gap[fl][ix] = best[fl][ix] - own_score[ix][o].max()
        other = np.where(sap[ix][None, :] != sap[ix][:, None], same, np.inf)
        n = other.argmin(1)
        ok = other[np.arange(len(ix)), n] <= TOL
        partner[ix[ok]] = ix[n[ok]]
    X = {"from_sap": sap.astype(float), "both_propose": (partner >= 0).astype(float)}
    for fl in FL:
        X.update({f"{fl}_{n}": M[fl][:, i] for i, n in enumerate(tm.NAMES)})
    iB, iC, i2, ih = (tm.NAMES.index(n) for n in ("B", "C", "C_2P", "C_half"))
    lg = lambda a: np.log(np.maximum(a, 1e-9))  # noqa: E731
    X.update(ratio_B=lg(M["pdcsap"][:, iB]) - lg(M["sap"][:, iB]), ratio_C=lg(M["pdcsap"][:, iC]) - lg(M["sap"][:, iC]))
    for fl in FL:
        X[f"{fl}_2P_over_P"], X[f"{fl}_half_over_P"] = lg(M[fl][:, i2]) - lg(M[fl][:, iC]), lg(M[fl][:, ih]) - lg(M[fl][:, iC])
    both = pd.DataFrame(X)
    full, has = d.filter(like="x_"), partner >= 0
    extra = {f"other_{n}": np.where(has, full[f"x_{n}"].to_numpy(float)[partner], np.nan) for n in MATCHED}
    star = d[["star_id", "flux"]].join(full[[f"x_{n}" for n in STAR]]).drop_duplicates(["star_id", "flux"]).set_index(["star_id", "flux"])
    o = star.reindex(pd.MultiIndex.from_arrays([d.star_id, np.where(sap, "pdcsap", "sap")]))
    extra.update({f"other_{n}": o[f"x_{n}"].to_numpy(float) for n in STAR})
    A = pd.concat([full.rename(columns=lambda c: c[2:]), both, pd.DataFrame(extra)], axis=1).astype(np.float32)
    s = {f"{fl}_{k}": v[fl] for fl in FL for k, v in (("score", best), ("score_gap", gap))}
    B = pd.concat([both, pd.DataFrame(s), full[[f"x_{n}" for n in BASICS]].rename(columns=lambda c: c[2:])], axis=1).astype(np.float32)
    return d.drop(columns=list(full)), A, B


# ---------------------------------------------------------------- the ranker
def first_choice(d: pd.DataFrame, X: pd.DataFrame, score: np.ndarray) -> tuple:
    """(first choice per star, decline-model inputs): the margin is to the best candidate at a different period."""
    o = d[["star_id", "cand_index", "flux", "P_eval", "outcome"]].assign(score=score, row=np.arange(len(d))).sort_values(["star_id", "score", "cand_index"], ascending=[True, False, True], kind="mergesort")
    top = o.drop_duplicates("star_id").set_index("star_id")
    P1 = o.star_id.map(top.P_eval).to_numpy()
    second = o[~near(o.P_eval, P1)].groupby("star_id").score.max().reindex(top.index)
    g = o.groupby("star_id").score
    H = X.iloc[top.row.to_numpy()].reset_index(drop=True)
    H.insert(0, "star_id", top.index.to_numpy())
    H["h_top_score"], H["h_margin"] = top.score.to_numpy(), (top.score - second).fillna(0).to_numpy()
    H["h_score_std"], H["h_n_rows"] = g.std().reindex(top.index).fillna(0).to_numpy(), g.size().reindex(top.index).to_numpy()
    return top, H


def _rank(a):
    (X, y, sid, w, fold, k, seed) = a
    m = fold != k
    b = rm.train_ranker(X[m & np.isfinite(y)], y[m & np.isfinite(y)], sid[m & np.isfinite(y)], w, dict(j.RANK, seed=seed), j.ROUNDS)
    return b.save_raw("json"), rm.predict(b, X[fold == k])


def _head(a):
    H, lab, w, fold, k, seed = a
    b = rm.train_head(H[fold != k], lab[fold != k], params=dict(nthread=2, seed=seed), weight=w[fold != k])
    return b.save_raw("json"), rm.predict_head(b, H[fold == k])


def fit(d: pd.DataFrame, X: pd.DataFrame, s: pd.DataFrame, seeds=j.SEEDS) -> dict:
    """train.fit for a pooled table: out-of-fold scores averaged over seeds, one decline model per seed and fold. Three processes with two threads each."""
    w, w_quiet = tr.weights(s)
    y = np.where(d.is_rotator.astype(bool), d.relevance.astype(float), np.nan)  # the ranker sees fake signals only
    folds = {q: s.set_index("star_id").block.map(rm.grouped_folds_by_tic(s.block, tr.N_FOLDS, q)) for q in seeds}
    keys = [(q, k) for q in seeds for k in range(tr.N_FOLDS)]
    with ProcessPoolExecutor(3, initializer=determinism.init_worker) as ex:
        cf = {q: d.star_id.map(folds[q]).to_numpy() for q in seeds}
        r = list(ex.map(_rank, [(X, y, d.star_id.to_numpy(), w, cf[q], k, q) for q, k in keys]))
        sc = {q: np.full(len(d), np.nan) for q in seeds}
        for (q, k), (_, p) in zip(keys, r):
            sc[q][cf[q] == k] = p
        score = np.mean(list(sc.values()), axis=0)
        top, H = first_choice(d, X, score)
        lab, wh = top.outcome.isin(j.GOOD).to_numpy(float) * top.index.isin(set(s.star_id[s.is_rotator.astype(bool)])), H.star_id.map(w).fillna(w_quiet).to_numpy()
        hf = {q: H.star_id.map(folds[q]).to_numpy() for q in seeds}
        h = list(ex.map(_head, [(H, lab, wh, hf[q], k, q) for q, k in keys]))
    conf = {q: np.full(len(H), np.nan) for q in seeds}
    for (q, k), (_, p) in zip(keys, h):
        conf[q][hf[q] == k] = p
    return dict(ranker=[x[0] for x in r], head=[x[0] for x in h], columns=list(X), top=answers(top, np.mean(list(conf.values()), axis=0), s.star_id))


def answers(top: pd.DataFrame, conf: np.ndarray, stars) -> pd.DataFrame:
    return top.assign(conf=conf)[["P_eval", "outcome", "flux", "conf"]].rename(columns=dict(P_eval="period")).reindex(stars)


def boosters(raw: list) -> list:
    out = []
    for r in raw:
        b = xgb.Booster()
        b.load_model(bytearray(r))
        out.append(b)
    return out


def apply(m: dict, d: pd.DataFrame, X: pd.DataFrame, stars) -> pd.DataFrame:
    """First choice and confidence of stars that were not used in training."""
    top, H = first_choice(d, X[m["columns"]], rm.predict(boosters(m["ranker"]), X[m["columns"]]))
    return answers(top, rm.predict_head(boosters(m["head"]), H), stars)


# ---------------------------------------------------------------- simple rules, on the quiet rank of each flux's confidence
def quiet_rank(conf, quiet_conf) -> np.ndarray:
    """Number of quiet stars with this confidence or a higher one, so a quiet star counts itself and a limit on the rank equals a limit on the confidence (no candidate: infinite)."""
    q, c = np.sort(np.nan_to_num(np.asarray(quiet_conf, float), nan=-np.inf)), np.asarray(conf, float)
    return np.where(np.isfinite(c), len(q) - np.searchsorted(q, np.nan_to_num(c, nan=0), side="left"), np.inf)


def merits(w: pd.DataFrame) -> dict:
    """Per rule, a number per star; a period is reported when it is below that rule's limit."""
    agree = near(w.sap_period, w.pdcsap_period)
    return {"SAP": w.sap_q.to_numpy(), "PDCSAP": w.pdcsap_q.to_numpy(), "either one": np.minimum(w.sap_q, w.pdcsap_q).to_numpy(), "both agree": np.where(agree, np.maximum(w.sap_q, w.pdcsap_q), np.inf)}


def cut(m: np.ndarray, n: int, already=None) -> float:
    """Largest limit at which at most n quiet stars get a period; `already`: quiet stars that get one anyway."""
    free = m if already is None else np.where(already, np.inf, m)
    n = n if already is None else n - int(already.sum())
    s = np.sort(free)
    return float(s[n]) if n < len(s) else np.inf  # reported when m < limit, so ties stay out


def rule_limits(q: pd.DataFrame, n: int) -> dict:
    """Limits of every rule from quiet stars (q: their wide table) so that at most n of them get a period."""
    m = merits(q)
    L = {k: cut(m[k], n) for k in ("SAP", "PDCSAP", "both agree", "either one")}
    a = cut(m["both agree"], n // 2)
    L["agree or strong"] = (a, cut(m["either one"], n, m["both agree"] < a))
    return L


def rule_answers(w: pd.DataFrame, L: dict) -> dict:
    """{rule: DataFrame(period, outcome)}; NaN / none when nothing is reported."""
    m, out = merits(w), {}
    use_sap = (w.sap_q < w.pdcsap_q).to_numpy()  # ties: PDCSAP
    for k in RULES:
        yes = (m["both agree"] < L[k][0]) | (m["either one"] < L[k][1]) if k == "agree or strong" else m[k] < L[k]
        pick = np.full(len(w), k == "SAP") if k in ("SAP", "PDCSAP") else use_sap
        P, o = np.where(pick, w.sap_period, w.pdcsap_period).astype(float), np.where(pick, w.sap_outcome, w.pdcsap_outcome)
        out[k] = pd.DataFrame(dict(period=np.where(yes, P, np.nan), outcome=np.where(yes, o, ev.NONE)), index=w.index)
    return out


def new_answers(t: pd.DataFrame, limit: float) -> pd.DataFrame:
    yes = (t.conf > limit).to_numpy()
    return pd.DataFrame(dict(period=np.where(yes, t.period, np.nan), outcome=np.where(yes, t.outcome, ev.NONE)), index=t.index)


def group(w: pd.DataFrame) -> np.ndarray:
    """P144's flag from the two saved rankers at their saved limits."""
    s, p = w.sap_reported.to_numpy(bool), w.pdcsap_reported.to_numpy(bool)
    return np.select([s & p & near(w.sap_period, w.pdcsap_period), s & p, s, p], ["both agree", "disagree", "SAP only", "PDCSAP only"], "none")


def report(w: pd.DataFrame, limits: dict) -> pd.DataFrame:
    """The working TESS method (Rae, 2026-12-22): the simple rule "agree or strong" with its flags; `limits` is two_flux_frozen.json's rule_limits["main"].

    period, outcome, flux (whose period is given), agreement (`group`, at the saved single-flux limits; "none" becomes "weak": only the rule's own limits report it),
    maybe_factor_2 (PDCSAP period of 7 d or longer that SAP does not confirm) and below_1d. All but the period are blank when nothing is reported."""
    a = rule_answers(w, limits)["agree or strong"]
    yes, g, sap = a.period.notna().to_numpy(), group(w), (w.sap_q < w.pdcsap_q).to_numpy()
    a["flux"] = np.where(yes, np.where(sap, "SAP", "PDCSAP"), "")
    a["agreement"] = np.where(yes, np.where(g == "none", "weak", g), "")
    a["maybe_factor_2"] = yes & ~sap & (a.period >= FACTOR_2_FROM_D).to_numpy() & (g != "both agree")
    a["below_1d"] = yes & (a.period < 1).to_numpy()
    return a


def group_of(P, w: pd.DataFrame) -> np.ndarray:
    """The same for a period P given by another method: which saved rankers report it."""
    s, p = (w[f"{f}_reported"].to_numpy(bool) & near(w[f"{f}_period"], P) for f in FL)
    return np.select([~np.isfinite(np.asarray(P, float)), s & p, s, p], ["none", "both agree", "SAP only", "PDCSAP only"], "new")


# ---------------------------------------------------------------- data
def tables(what: str) -> dict:
    return {fl: tr.table(fl) for fl in FL} if what == "train" else kt.tables(f"p151_{what}")


def wide(stars, one: dict, quiet_conf: dict, limit: dict) -> pd.DataFrame:
    """Both saved rankers' first choices side by side. one[flux]: first_period, first, conf by star."""
    w = pd.DataFrame(index=pd.Index(stars, name="star_id"))
    for fl in FL:
        t = one[fl].reindex(stars)
        w[f"{fl}_period"], w[f"{fl}_outcome"], w[f"{fl}_conf"] = t.first_period.to_numpy(float), t["first"].fillna(ev.NONE).to_numpy(), t.conf.to_numpy(float)
        w[f"{fl}_q"] = quiet_rank(w[f"{fl}_conf"], quiet_conf[fl])
        w[f"{fl}_reported"] = w[f"{fl}_conf"] > limit[fl]
    return w


def load(what: str) -> tuple:
    """(tables, pooled rows, inputs, wide table of the saved rankers)."""
    T, saved = tables(what), {fl: tr.load(fl) for fl in FL}
    meas = pickle.load(open(tm.RUN / f"measured_{what}.pkl", "rb"))
    oof = {fl: pd.read_csv(tr.OUT / fl / "oof_stars.csv.gz").set_index("star_id") for fl in FL}
    quiet = T["sap"][1] if what == "train" else tr.table("sap")[1]
    quiet = quiet.star_id[~quiet.is_rotator.astype(bool)]
    if what == "train":
        own, one = {fl: pd.read_csv(tr.OUT / fl / "oof_scores.csv.gz").score.to_numpy() for fl in FL}, oof
    else:
        own, one = {fl: tr.score(saved[fl], T[fl][0]) for fl in FL}, {fl: tr.apply(saved[fl], *T[fl]) for fl in FL}
    d, A, B = pool(T, meas, own)
    w = wide(T["sap"][1].star_id, one, {fl: oof[fl].conf[quiet] for fl in FL}, {fl: saved[fl]["limits"]["hand_rate"] for fl in FL})
    return T, d, dict(A=A, B=B), w


def save(m: dict, folder: Path) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    pickle.dump(dict(ranker=[bytes(x) for x in m["ranker"]], head=[bytes(x) for x in m["head"]], columns=m["columns"]), open(folder / "models.pkl", "wb"))


def saved_model(name: str) -> dict:
    return pickle.load(open(OUT / name / "models.pkl", "rb"))


def train() -> None:
    T, d, X, w = load("train")
    s, res = T["sap"][1], dict(wide=w)
    quiet = ~s.is_rotator.astype(bool).to_numpy()
    s0 = {fl: d.flux.eq(fl).to_numpy() for fl in FL}
    jobs = [(n, X[n], d, j.SEEDS) for n in "AB"]
    jobs += [(f"{n}_seed{q}", X[n], d, (q,)) for q in j.SEEDS for n in "AB"]
    jobs += [(f"{fl}_seed{q}", X["A"].loc[s0[fl], j.COLS].reset_index(drop=True), d[s0[fl]].reset_index(drop=True), (q,)) for q in j.SEEDS for fl in FL]
    for name, x, rows, seeds in jobs:
        t0 = time.time()
        m = fit(rows, x, s, seeds)
        save(m, OUT / name)
        res[name] = m["top"]
        L = j2.limit(m["top"].conf[quiet], LIMITS["main"])
        o = new_answers(m["top"], L).outcome[~quiet]
        print(name, x.shape, f"{time.time() - t0:.0f} s; at {LIMITS['main']} quiet stars: fake signals right {j2.count(o, True)}, wrong {j2.count(o, False)} of {len(o)}", flush=True)
    pickle.dump(res, open(tm.RUN / "scored_train.pkl", "wb"))


def score(which: str) -> None:
    out = tm.RUN / f"scored_{which}.pkl"
    s = tm.fresh(which)  # stops for the judging set unless the frozen choices are committed
    if which == "judge" and out.exists():
        sys.exit("the judging stars have been scored already")
    T, d, X, w = load(which)
    res, st = dict(wide=w, stars=s), T["sap"][1].star_id
    for n in "AB":
        for k in (n, *(f"{n}_seed{q}" for q in j.SEEDS)):
            res[k] = apply(saved_model(k), d, X[n], st)
    for fl in FL:
        m = d.flux.eq(fl).to_numpy()
        for q in j.SEEDS:
            res[f"{fl}_seed{q}"] = apply(saved_model(f"{fl}_seed{q}"), d[m].reset_index(drop=True), X["A"].loc[m, j.COLS].reset_index(drop=True), st)
        c, t = T[fl]
        res[f"smarts_{fl}"] = j2.decide(j2.current_conf(c, t), kt.LIMIT[fl])
        res[f"smarts_own_{fl}"] = j.current(c, t).reindex(t.star_id)
        res[f"stars_{fl}"] = t
    res["measured"], res["rows"] = pd.concat([d, X["B"]], axis=1), len(d)
    pickle.dump(res, open(out, "wb"))
    print(which, "scored:", len(st), "stars,", len(d), "candidates; errors", {fl: int(T[fl][1].error.notna().sum()) for fl in FL})


if __name__ == "__main__":
    train() if sys.argv[1] == "train" else score(sys.argv[2])
