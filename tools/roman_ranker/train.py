"""Roman ranker, step 2: label rule, models and decline limits, all fixed on the training and validation stars (PLAN.md).

    python tools/roman_ranker/train.py fit       # every label rule x seed, 6 single-thread workers; resumable
    python tools/roman_ranker/train.py choose    # label rule by the plan's measure -> choice.json
    python tools/roman_ranker/train.py sizes     # chosen rule on 500 / 1,000 / 2,000 training stars
    python tools/roman_ranker/train.py freeze    # limits, columns and model checksums -> tools/roman_ranker/frozen.json (commit it before judging)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import build as bd  # noqa: E402  pins BLAS threads before numpy
import noise as nz  # noqa: E402
import determinism  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import xgboost as xgb  # noqa: E402

import evaluation as ev  # noqa: E402
import ranking_model as rm  # noqa: E402

RULES = {"as_now": (None, 0.0), "none_right_0.1": ("none_right", 0.1), "none_right_0.2": ("none_right", 0.2),
         "left_out_0.1": ("left_out", 0.1), "left_out_0.2": ("left_out", 0.2)}   # in the plan's order of preference
SEEDS, N_FOLDS, ROUNDS = (0, 1, 2, 3, 4), 5, 150
RANK = dict(rm.DEFAULT_PARAMS, objective="rank:ndcg", max_depth=3, eta=0.1, min_child_weight=1.0, nthread=1)
NO_SIGNAL, P_MAX, SIZES = 0.1, 0.5 * 49.69403, (500, 1000, 2000)
RIGHT = ev.SUCCESS_OUTCOMES
OUT, FROZEN = bd.OUT, HERE / ("frozen.json" if bd.NAME == "roman_ranker_v0" else f"frozen_{bd.NAME}.json")


# --- tables ---------------------------------------------------------------------------------------------------------
def load(names: list, rows: pd.DataFrame, noise: str = "white_v0") -> tuple:
    """Candidates and light curves of several table folders ``<name>_m<mag>``. star_id becomes ``<star>-m<mag>``; the star keeps ``base``."""
    C, S = [], []
    for name in names:
        for m in bd.MAGS:
            c, s = rm.load_table(str(OUT / "tables" / f"{name}_m{m}"))
            assert s.error.isna().all()
            r = rows.set_index("star_id").loc[s.star_id].reset_index()
            s["snr"], s["mag"], s["base"] = nz.amplitude_over_noise(r, m, noise), m, s.star_id
            for k in ("decay_rot", "decay_days", "rvar_season_mmag"):
                s[k] = r[k].to_numpy()
            c["star_id"] += f"-m{m}"
            s["star_id"] += f"-m{m}"
            C.append(c)
            S.append(s)
    c, s = pd.concat(C, ignore_index=True), pd.concat(S, ignore_index=True)
    return c.sort_values(["star_id", "cand_index"], kind="mergesort").reset_index(drop=True), s.sort_values("star_id").reset_index(drop=True)


def training_tables() -> dict:
    """Both splits, cached as one pickle (the workers read it)."""
    p = OUT / "train_tables.pkl"
    if not p.exists():
        rows = bd.load_stars()
        d = {k: load([k], rows[rows.eval_set == k], nz.TRAINING) for k in bd.N_STARS}
        d["columns"] = rm.feature_matrix(d["train"][0])[1]
        pd.to_pickle(d, p)
    return pd.read_pickle(p)


# --- labels, bad answers, limits ------------------------------------------------------------------------------------
def apply_rule(c: pd.DataFrame, s: pd.DataFrame, rule: str) -> tuple:
    """Training candidates and light curves under a label rule; ``s.no_right`` marks light curves where no candidate counts as right."""
    kind, lim = RULES[rule]
    c, s = c.copy(), s.copy()
    low = s.snr < lim
    s["no_right"] = low if kind == "none_right" else False
    if kind == "left_out":
        s = s[~low].reset_index(drop=True)
        c = c[c.star_id.isin(set(s.star_id))].reset_index(drop=True)
    c.loc[c.star_id.isin(set(s.star_id[s.no_right])), "relevance"] = 0
    return c, s


def bad(outcome, snr) -> np.ndarray:
    """A reported period that is not right, or any reported period without a visible signal."""
    o = np.asarray(outcome)
    return (o != ev.NONE) & (~np.isin(o, RIGHT) | (np.asarray(snr) < NO_SIGNAL))


def limit_for_bad(conf, is_bad, n: int) -> float:
    """Lowest limit with at most ``n`` bad answers when periods with confidence > limit are reported."""
    b = np.sort(np.asarray(conf, float)[np.asarray(is_bad, bool) & np.isfinite(conf)])[::-1]
    return float(b[n]) if len(b) > n else -np.inf


def limit_for_purity(conf, is_bad, purity: float) -> float:
    """Lowest limit at which at least ``purity`` of the reported periods are not bad."""
    ok = np.isfinite(conf)
    o = np.argsort(-conf[ok], kind="mergesort")
    x, good = conf[ok][o], ~np.asarray(is_bad, bool)[ok][o]
    p = np.cumsum(good) / np.arange(1, len(x) + 1)
    end = np.r_[x[1:] != x[:-1], True]            # ties are reported together
    k = np.flatnonzero((p >= purity) & end)
    return float(np.nextafter(x[k[-1]], -np.inf)) if len(k) else np.inf


# --- fitting and applying -------------------------------------------------------------------------------------------
def fit_models(c: pd.DataFrame, s: pd.DataFrame, columns: list, seed: int) -> dict:
    """Five fold rankers, then five fold confidence models on the out-of-fold first choices. Folds group by star."""
    X = rm.feature_matrix(c, columns)[0]
    y, fold = c.relevance.astype(float).to_numpy(), s.set_index("star_id").noise_tic.map(rm.grouped_folds_by_tic(s.noise_tic, N_FOLDS, seed))
    cf, sc, rankers, heads = c.star_id.map(fold).to_numpy(), np.full(len(c), np.nan), [], []
    for k in range(N_FOLDS):
        tr = cf != k
        rankers.append(rm.train_ranker(X[tr], y[tr], c.star_id.values[tr], None, dict(RANK, seed=seed), ROUNDS))
        sc[~tr] = rm.predict(rankers[-1], X[~tr])
    H = rm.head_features(c, sc, X)
    top = rm.top1_any(c, sc, s).set_index("star_id").loc[H.star_id]
    lab = np.isin(top.top_outcome, RIGHT) & ~s.set_index("star_id").no_right.loc[H.star_id].to_numpy(bool)
    hf = H.star_id.map(fold).to_numpy()
    for k in range(N_FOLDS):
        heads.append(rm.train_head(H[hf != k], lab[hf != k].astype(float), params=dict(nthread=1, seed=seed)))
    return dict(ranker=rankers, head=heads)


def answers(models: list, c: pd.DataFrame, s: pd.DataFrame, columns: list) -> pd.DataFrame:
    """First choice and confidence per light curve, scores averaged over ``models`` (one per seed)."""
    X = rm.feature_matrix(c, columns)[0]
    sc = np.mean([rm.predict(m["ranker"], X) for m in models], axis=0)
    H = rm.head_features(c, sc, X)
    conf = pd.Series(np.mean([rm.predict_head(m["head"], H) for m in models], axis=0), index=H.star_id)
    top = rm.top1_any(c, sc, s).set_index("star_id")
    t = s.set_index("star_id")[["base", "mag", "snr", "true_period", "period_lo", "period_hi", "decay_rot", "final_period", "final_outcome"]].copy()
    t["choice"], t["choice_outcome"], t["conf"] = top.top_period, top.top_outcome, conf
    t["top_cand"] = c.assign(sc=sc).sort_values(["star_id", "sc", "cand_index"], ascending=[True, False, True]).groupby("star_id").cand_index.first()
    t["bad_if_told"], t["hand_bad"] = bad(t.choice_outcome, t.snr), bad(t.final_outcome, t.snr)
    return t.reset_index()


def folder(rule: str, size: int, seed: int) -> Path:
    return OUT / "models" / f"{rule}_n{size}_s{seed}"


def load_models(rule: str, size: int, seed: int) -> dict:
    out = {}
    for kind in ("ranker", "head"):
        out[kind] = []
        for k in range(N_FOLDS):
            b = xgb.Booster(params=dict(nthread=1))
            b.load_model(str(folder(rule, size, seed) / f"{kind}_f{k}.json"))
            out[kind].append(b)
    return out


def _job(job: tuple) -> str:
    rule, size, seed = job
    d = folder(*job)
    if not (d / "validation.csv.gz").exists():
        T = training_tables()
        c, s = T["train"]
        step = bd.N_STARS["train"] // size                           # nested, and evenly spread in period
        s = s[(s.noise_tic - bd.v2a.SEED["train"]) % step == 0].reset_index(drop=True)
        c = c[c.star_id.isin(set(s.star_id))].reset_index(drop=True)
        m = fit_models(*apply_rule(c, s, rule), T["columns"], seed)
        d.mkdir(parents=True, exist_ok=True)
        for kind in m:
            for k, b in enumerate(m[kind]):
                b.save_model(str(d / f"{kind}_f{k}.json"))
        tmp = d / "tmp.csv.gz"
        answers([m], *T["validation"], T["columns"]).to_csv(tmp, index=False)
        tmp.replace(d / "validation.csv.gz")
    return d.name


def fit_all(jobs: list, n_workers: int) -> None:
    from concurrent.futures import ProcessPoolExecutor
    training_tables()
    with ProcessPoolExecutor(n_workers, initializer=determinism.init_worker) as ex:
        print(len(list(ex.map(_job, jobs))), "models ready", flush=True)


# --- the plan's choices ---------------------------------------------------------------------------------------------
def validation(rule: str, size: int, seed: int) -> pd.DataFrame:
    return pd.read_csv(folder(rule, size, seed) / "validation.csv.gz")


def measure(t: pd.DataFrame) -> dict:
    """The plan's measure on one validation table: right answers with a visible signal at the baseline's number of bad answers."""
    n_bad = int(t.hand_bad.sum())
    find, right = (t.true_period <= P_MAX) & (t.snr >= NO_SIGNAL), t.choice_outcome.isin(RIGHT)
    told, loose = t.conf > limit_for_bad(t.conf, t.bad_if_told, n_bad), t.conf > limit_for_purity(t.conf.to_numpy(), t.bad_if_told, 0.9)
    return dict(n_bad=n_bad, right=int((find & right & told).sum()), right_loose=int((find & right & loose).sum()), n_find=int(find.sum()),
                n_searchable=int((t.true_period <= P_MAX).sum()), hand_right=int((find & t.final_outcome.isin(RIGHT)).sum()),
                told_no_signal=int((told & (t.snr < NO_SIGNAL)).sum()), told_no_signal_loose=int((loose & (t.snr < NO_SIGNAL)).sum()),
                bad_loose=int((loose & t.bad_if_told).sum()))


def choose() -> dict:
    d = pd.DataFrame([dict(rule=r, seed=k, **measure(validation(r, 2000, k))) for r in RULES for k in SEEDS])
    piv = d.pivot(index="seed", columns="rule", values="right")[list(RULES)]
    best = piv.mean().idxmax()
    diff = piv.rsub(piv[best], axis=0)
    se = diff.std(ddof=1) / np.sqrt(len(SEEDS))
    tied = [r for r in RULES if r == best or diff[r].mean() <= 2 * se[r]]
    out = dict(best=best, tied=tied, chosen=tied[0], mean_right=piv.mean().to_dict(), behind_best=diff.mean().to_dict(), se=se.to_dict())
    d.to_csv(OUT / "label_rules.csv", index=False)
    (OUT / "choice.json").write_text(json.dumps(out, indent=1))
    print(d.groupby("rule", sort=False).mean().drop(columns="seed").round(1).to_string())
    print(json.dumps(out, indent=1))
    return out


def sizes(n_workers: int) -> None:
    rule = json.loads((OUT / "choice.json").read_text())["chosen"]
    fit_all([(rule, n, k) for n in SIZES for k in SEEDS], n_workers)
    d = pd.DataFrame([dict(size=n, seed=k, **measure(validation(rule, n, k))) for n in SIZES for k in SEEDS])
    d.to_csv(OUT / "sizes.csv", index=False)
    print(d.groupby("size").mean().drop(columns="seed").round(1).to_string())
    a = d.pivot(index="seed", columns="size", values="right")
    g = a[2000] - a[1000]
    print(f"1,000 -> 2,000 stars: {g.mean():+.1f} right ({100 * g.mean() / d.n_searchable.iloc[0]:+.2f} points), standard error {g.std(ddof=1) / np.sqrt(len(g)):.1f}")


def freeze() -> None:
    rule, T = json.loads((OUT / "choice.json").read_text())["chosen"], training_tables()
    models = [load_models(rule, 2000, k) for k in SEEDS]
    tabs = {"working": answers(models, *T["validation"], T["columns"]), **{f"seed{k}": validation(rule, 2000, k) for k in SEEDS}}
    tabs["working"].to_csv(OUT / "validation_working.csv.gz", index=False)
    lim = {n: dict(main=limit_for_bad(t.conf, t.bad_if_told, int(t.hand_bad.sum())),
                   loose=limit_for_purity(t.conf.to_numpy(), t.bad_if_told, 0.9)) for n, t in tabs.items()}
    files = sorted(f for k in SEEDS for f in folder(rule, 2000, k).glob("*_f*.json"))
    FROZEN.write_text(json.dumps(dict(rule=rule, noise=nz.TRAINING, seeds=SEEDS, limits=lim, validation={n: measure(t) for n, t in tabs.items()},
                                      models_sha256=hashlib.sha256(b"".join(f.read_bytes() for f in files)).hexdigest(), n_model_files=len(files),
                                      rank_params=RANK, rounds=ROUNDS, xgboost=xgb.__version__, columns=T["columns"]), indent=1))
    print(json.dumps(dict(limits=lim, working=measure(tabs["working"])), indent=1))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=["fit", "choose", "sizes", "freeze"])
    ap.add_argument("--n-workers", type=int, default=6)
    a = ap.parse_args(argv)
    if a.what == "fit":
        fit_all([(r, 2000, k) for k in SEEDS for r in RULES], a.n_workers)
    elif a.what == "sizes":
        sizes(a.n_workers)
    else:
        dict(choose=choose, freeze=freeze)[a.what]()
    return 0


if __name__ == "__main__":
    sys.exit(main())
