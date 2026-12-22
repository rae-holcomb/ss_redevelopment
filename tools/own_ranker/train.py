"""Train, save and reload our own TESS rankers (P141; rules in PROTOCOL.md). One working model per flux, averaged over seeds 0-2.

Usage: python tools/own_ranker/train.py train [sap pdcsap]   -> runs/own_ranker_v0/<flux>/ (main checkout); prints quiet-star and fake-signal results only
       python tools/own_ranker/train.py check [sap pdcsap]   -> reloads the saved files and compares them with the saved out-of-fold table
"""
import hashlib
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for p in (ROOT / "tools" / "spoc_training", ROOT / "claude_files"):
    sys.path.insert(0, str(p))
import judge2 as j2  # noqa: E402  pins BLAS threads before numpy
import judge as j  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import xgboost as xgb  # noqa: E402

import evaluation as ev  # noqa: E402
import ranking_model as rm  # noqa: E402

TABLE = dict(sap="p139b_sap", pdcsap="p139c_pdcsap")
OUT = j.RUNS / "own_ranker_v0"
N_FOLDS, STRICT_SHARE = 5, 0.01


def table(flux: str) -> tuple:
    """Training candidates and stars of one flux, with sky blocks, without the eclipsing binary."""
    c, s = rm.load_table(str(j.RUNS / TABLE[flux]))
    s["block"] = s.noise_tic.map(pd.read_csv(ROOT / "tools/spoc_training/step2_stars.csv").set_index("tic").block)
    assert s.block.notna().all() and s.error.isna().all()
    return j2.without(c, s, j2.EB)


def weights(s: pd.DataFrame) -> tuple:
    """(log-flat weight per fake signal, weight of every quiet star)."""
    r = s.is_rotator.astype(bool)
    w = pd.Series(rm.log_flat_weights(s.true_period[r], 0.125, 100.0), index=s.star_id[r].to_numpy())
    return w, float(w.sum() / (~r).sum())


def fit(c, s) -> dict:
    """Out-of-fold scores and confidences, averaged over seeds, and all models."""
    X = rm.feature_matrix(c, j.COLS)[0]
    y, rot = c.relevance.astype(float).to_numpy(), c.is_rotator.astype(bool).to_numpy()
    w, w_quiet = weights(s)
    out = dict(ranker={}, head={}, scores={}, folds={})
    for seed in j.SEEDS:
        fold = s.set_index("star_id").block.map(rm.grouped_folds_by_tic(s.block, N_FOLDS, seed))
        cf, sc = c.star_id.map(fold).to_numpy(), np.full(len(c), np.nan)
        for k in range(N_FOLDS):
            tr = rot & (cf != k)
            m = rm.train_ranker(X[tr], y[tr], c.star_id.values[tr], w, dict(j.RANK, seed=seed), j.ROUNDS)
            out["ranker"][seed, k], sc[cf == k] = m, rm.predict(m, X[cf == k])
        out["scores"][seed], out["folds"][seed] = sc, fold
    out["mean_score"] = sc = np.mean(list(out["scores"].values()), axis=0)
    top, H = rm.top1_any(c, sc, s), rm.head_features(c, sc, X)
    lab = pd.Series(np.isin(top.top_outcome, j.GOOD) & top.is_rotator.to_numpy(bool), index=top.star_id).loc[H.star_id].to_numpy(float)
    wh, P = H.star_id.map(w).fillna(w_quiet).to_numpy(), []
    for seed in j.SEEDS:
        hf, p = H.star_id.map(out["folds"][seed]).to_numpy(), np.full(len(H), np.nan)
        for k in range(N_FOLDS):
            m = rm.train_head(H[hf != k], lab[hf != k], params=dict(nthread=2, seed=seed), weight=wh[hf != k])
            out["head"][seed, k], p[hf == k] = m, rm.predict_head(m, H[hf == k])
        P.append(p)
    out["tops"] = j2.tops(c, s, sc, lambda _: np.mean(P, axis=0))
    return out


def limits(conf_quiet: pd.Series, n_hand: int) -> dict:
    """The decline limits of PROTOCOL.md: a period is reported only when its confidence is above the limit."""
    return dict(hand_rate=j2.limit(conf_quiet, n_hand), strict_1pct=j2.limit(conf_quiet, int(STRICT_SHARE * len(conf_quiet))))


def load(flux: str, folder: Path = OUT) -> dict:
    d = dict(json.loads((folder / flux / "model.json").read_text()), flux=flux)
    for kind in ("ranker", "head"):
        d[kind] = []
        for f in sorted((folder / flux).glob(f"{kind}_s*_f*.json")):
            b = xgb.Booster()
            b.load_model(str(f))
            d[kind].append(b)
        assert len(d[kind]) == len(j.SEEDS) * N_FOLDS
    return d


def score(model: dict, c: pd.DataFrame) -> np.ndarray:
    """Working-model score of every candidate row."""
    return rm.predict(model["ranker"], rm.feature_matrix(c, model["columns"])[0])


def apply(model: dict, c: pd.DataFrame, s: pd.DataFrame, limit: str = "hand_rate") -> pd.DataFrame:
    """Per star: first choice, confidence, reported period (NaN = declined) and outcome. For stars that were not used in training."""
    return j2.decide(j2.tops(c, s, score(model, c), lambda H: rm.predict_head(model["head"], H)), model["limits"][limit])


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def train(flux: str) -> None:
    c, s = table(flux)
    r, out = fit(c, s), OUT / flux
    out.mkdir(parents=True, exist_ok=True)
    quiet = ~s.is_rotator.astype(bool).to_numpy()
    n_hand = int(s.final_outcome[quiet].ne(ev.NONE).sum())
    lim = limits(r["tops"].conf[quiet], n_hand)
    for kind in ("ranker", "head"):
        for (seed, k), m in r[kind].items():
            m.save_model(str(out / f"{kind}_s{seed}_f{k}.json"))
    git = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True, cwd=ROOT).stdout.strip()
    meta = dict(name="own_ranker_v0", flux=flux, table=TABLE[flux], table_sha256={f: sha(j.RUNS / TABLE[flux] / f) for f in ("candidates.csv.gz", "stars.csv.gz")}, git_commit=git, xgboost=xgb.__version__, seeds=list(j.SEEDS), n_folds=N_FOLDS,
                rounds=j.ROUNDS, rank_params=j.RANK, columns=j.COLS, n_quiet=int(quiet.sum()), n_signals=int((~quiet).sum()), n_quiet_hand=n_hand, limits=lim)
    (out / "model.json").write_text(json.dumps(meta, indent=1))
    t = r["tops"].assign(mean_top=r["tops"].conf)
    pd.DataFrame(dict(star_id=c.star_id, cand_index=c.cand_index, score=r["mean_score"])).to_csv(out / "oof_scores.csv.gz", index=False)
    t.drop(columns="mean_top").to_csv(out / "oof_stars.csv.gz")
    print(flux, "quiet", int(quiet.sum()), "hand rules report", n_hand, "limits", lim)
    for name in lim:
        d = j2.decide(r["tops"], lim[name])
        f = d.outcome[~quiet]
        print(f"  {name}: quiet stars given a period {int(d.period[quiet].notna().sum())}; fake signals right {j2.count(f, True)}, wrong {j2.count(f, False)} of {len(f)}")


def check(flux: str) -> None:
    """The saved files are complete and give the same out-of-fold scores when loaded again."""
    m, (c, s) = load(flux), table(flux)
    assert m["table_sha256"] == {f: sha(j.RUNS / TABLE[flux] / f) for f in m["table_sha256"]}, "the training table has changed"
    X, sc = rm.feature_matrix(c, m["columns"])[0], []
    for n, seed in enumerate(m["seeds"]):
        cf = c.star_id.map(s.set_index("star_id").block.map(rm.grouped_folds_by_tic(s.block, N_FOLDS, seed))).to_numpy()
        x = np.full(len(c), np.nan)
        for k in range(N_FOLDS):
            x[cf == k] = rm.predict(m["ranker"][n * N_FOLDS + k], X[cf == k])
        sc.append(x)
    old = pd.read_csv(OUT / flux / "oof_scores.csv.gz")
    d = float(np.abs(np.mean(sc, axis=0) - old.score.to_numpy()).max())
    assert (old.star_id.to_numpy() == c.star_id.to_numpy()).all() and d < 1e-6, d
    print(flux, "reloaded; largest score difference", d, "| files sha256", hashlib.sha256("".join(sha(p) for p in sorted((OUT / flux).glob("*_s*_f*.json"))).encode()).hexdigest()[:16])


if __name__ == "__main__":
    for fl in sys.argv[2:] or ("sap", "pdcsap"):
        dict(train=train, check=check)[sys.argv[1]](fl)
