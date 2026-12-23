"""A second look for a longer period in stars whose reported period is below 1 d (P164; PROTOCOL.md). Proposed, not adopted.

Usage: python tools/short_periods/second_look.py [--n-workers 6]    -> runs/p164/second_look.csv
Two versions, both with the frozen rankers and the frozen limits of the adopted rule:
  drop    the candidates below 1 d are left out
  clean   the short wave is taken out of the light curves and the whole pipeline runs again; candidates below 1 d are left out as well
"""
import argparse
import pickle
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sp_measure as me  # noqa: E402  pins BLAS threads before numpy
import sp_stars as S  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import determinism  # noqa: E402

tf, tr, kt, rm = S.tf, S.tf.tr, S.tf.kt, S.tf.rm
FLOOR = 1.0  # d
TABLES = me.RUN / "clean_tables"
LC = dict(known=me.MAIN / "data/p147/lc", quiet=me.MAIN / "data/p139/lc_set_aside", training=me.MAIN / "data/p139/lc")


def without_wave(pieces: list, P: float) -> list:
    """Every sector without the wave at P: up to 8 harmonics of 2P, fitted together with the slower variation, which stays."""
    out = []
    for s in pieces:
        t, m = s["t"], np.median(s["f"])
        y = s["f"] / m - 1
        A, X = me.slow(t), me.waves(t, 0.5 / P, 8)
        c = np.linalg.lstsq(np.c_[A, X], y, rcond=1e-8)[0]
        out.append(dict(s, f=m * (1 + y - X @ c[A.shape[1]:])))
    return out


def build(job) -> dict:
    """Candidates of the cleaned light curve in one flux, built as in own_ranker/two_flux_quiet.one."""
    tic, sample, P, true, flux, shards = job
    import build_feature_tables as bft
    import evaluation as ev
    import inject as inj
    import scorecard as sc
    sc._load = tf.tm.pl._load
    d = pickle.load(open(LC[sample] / f"{tic}.pkl", "rb"))
    t0 = min(s["t"][0] for k in tf.FL for s in d[k])
    p = sorted((dict(x, t=x["t"] - t0) for x in without_wave(d[flux], P)), key=lambda x: x["t"][0])
    t, f = inj.light_curve(p)
    sid, rot = f"TIC{tic}", np.isfinite(true)
    task = dict(star_id=sid, context=dict(noise_tic=tic, is_rotator=bool(rot), label_source=sample, product="spoc"), loaded=(sid, t, f, true if rot else None, None, dict(mission="TESS"), sorted({int(x["sector"]) for x in p})))
    return bft.build_one_star(task, shards, sc.DEFAULT_PIPELINE_METHODS, ev.REL_TOL)


def answer(T: dict, quiet_conf: dict, fold=None) -> pd.DataFrame:
    """The adopted rule on the candidates of 1 d and longer. T[flux] = (candidates, stars). `fold`: for training stars, only the models that did not see them."""
    one, limit = {}, {}
    for fl in tf.FL:
        c, s = T[fl]
        c = c[c.P_eval >= FLOOR].reset_index(drop=True)
        m = tr.load(fl)
        limit[fl] = m["limits"]["hand_rate"]
        if fold is None:
            one[fl] = tr.apply(m, c, s)
        else:
            out = []
            for sid in s.star_id:
                use = [q * tr.N_FOLDS + int(fold[seed][sid]) for q, seed in enumerate(m["seeds"])]
                k = dict(m, ranker=[m["ranker"][i] for i in use], head=[m["head"][i] for i in use])
                out.append(tr.apply(k, c[c.star_id == sid].reset_index(drop=True), s[s.star_id == sid].reset_index(drop=True)))
            one[fl] = pd.concat(out)
    w = tf.wide(T["sap"][1].star_id, one, quiet_conf, limit)
    a = tf.report(w, S.LIMITS)
    return a[["period", "outcome", "agreement"]]


def subset(T: dict, ids) -> dict:
    return {fl: (c[c.star_id.isin(ids)].reset_index(drop=True), s[s.star_id.isin(ids)].reset_index(drop=True)) for fl, (c, s) in T.items()}


def main(n_workers: int) -> None:
    t0 = time.time()
    s = S.table()
    s["P_fit"] = pd.read_csv(me.RUN / "measures.csv").set_index("star_id").P_fit
    train = tr.table("sap")[1]
    quiet = train.star_id[~train.is_rotator.astype(bool)]
    oof = {fl: pd.read_csv(tr.OUT / fl / "oof_stars.csv.gz").set_index("star_id") for fl in tf.FL}
    qc = {fl: oof[fl].conf[quiet] for fl in tf.FL}
    # the training quiet stars that the rule gives a period below 1 d
    wq = S.scored("train")["wide"].loc[quiet]
    aq = tf.report(wq, S.LIMITS)
    print("training quiet stars: any period", int(aq.period.notna().sum()), "below 1 d", int(aq.below_1d.sum()))
    q = aq[aq.below_1d]
    q = pd.DataFrame(dict(P=q.period, P_fit=q.period, tic=train.set_index("star_id").noise_tic.reindex(q.index).astype(int), sample="training", set="training", P_known=np.nan))
    s = pd.concat([s, q])
    folds = {seed: train.set_index("star_id").block.map(rm.grouped_folds_by_tic(train.block, tr.N_FOLDS, seed)) for seed in tr.j.SEEDS}

    out = []
    for w in ("dev", "judge", "quiet"):
        ids = s.index[s["set"].eq(w)]
        out.append(answer(subset(kt.tables(f"p151_{w}"), ids), qc).assign(version="drop"))
    ids = s.index[s["set"].eq("training")]
    out.append(answer(subset({fl: tr.table(fl) for fl in tf.FL}, ids), qc, folds).assign(version="drop"))

    shutil.rmtree(TABLES, ignore_errors=True)
    jobs, dirs = [], {}
    for name, g in (("fresh", s[~s["set"].eq("training")]), ("training", s[s["set"].eq("training")])):
        for fl in tf.FL:
            d = TABLES / f"{name}_{fl}"
            (d / "shards").mkdir(parents=True)
            dirs[name, fl] = d
            jobs += [(int(t), a, float(p), float(k), fl, str(d / "shards")) for t, a, p, k in zip(g.tic, g["sample"], g.P_fit, g.P_known)]
    with ProcessPoolExecutor(n_workers, initializer=determinism.init_worker) as ex:
        r = list(ex.map(build, jobs))
    print("rebuilt", len(r), "light curves, errors", [x["error"] for x in r if x["error"]][:3], f"{time.time() - t0:.0f} s")
    import build_feature_tables as bft
    T = {}
    for (name, fl), d in dirs.items():
        bft.combine(d)
        T.setdefault(name, {})[fl] = rm.load_table(str(d))
    out.append(answer(T["fresh"], qc).assign(version="clean"))
    g = s[s["set"].eq("training")]
    names = {f"TIC{t}": i for i, t in g.tic.items()}  # the tables call them TIC..., the folds q..._s0
    if len(g):
        out.append(answer(T["training"], qc, {k: pd.Series({t: v[i] for t, i in names.items()}) for k, v in folds.items()}).rename(index=names).assign(version="clean"))
    o = pd.concat(out).rename_axis("star_id").rename(columns=dict(period="P_second", outcome="outcome_second", agreement="agreement_second"))
    o = o.join(s[["tic", "sample", "set", "field", "right", "P", "P_known"]])
    o.to_csv(me.RUN / "second_look.csv")
    print(o[o.P_second.notna()].sort_values(["version", "set"]).to_string())
    print(o.groupby(["version", "set", "right", "outcome_second"], dropna=False).size().to_string(), f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-workers", type=int, default=6)
    main(ap.parse_args().n_workers)
