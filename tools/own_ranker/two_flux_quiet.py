"""False periods on the quiet stars that were never used in training: the tune and judge sides of the P139 sky split (P151, P165). Frozen models and limits, scored once.

Usage: python tools/own_ranker/two_flux_quiet.py read      Data_Vault -> data/p139/lc_set_aside/ (main checkout), one process, resumable, read-only on the drive
       python tools/own_ranker/two_flux_quiet.py build     -> runs/p151_quiet_{sap,pdcsap}/ and runs/p151/measured_quiet.pkl
       python tools/own_ranker/two_flux_quiet.py score <output csv>
"""
import functools
import json
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import two_flux_measure as tm  # noqa: E402  pins BLAS threads before numpy
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import determinism  # noqa: E402
import split as sp  # noqa: E402

pl = tm.pl
LC, RUN = pl.MAIN / "data" / "p139" / "lc_set_aside", "p151_quiet"


def stars() -> pd.DataFrame:
    """Passing quiet stars of the final list on the tune and judge sides; the split is rebuilt as in step2.select."""
    q = pd.read_csv(pl.ROOT / "datasets/proposed/p113_spoc_quiet_stars.csv.gz", low_memory=False)
    q = q[q.passed].reset_index(drop=True)
    pos = pd.read_csv(pl.MAIN / "data/p102/candidates.csv.gz", usecols=["tic", "ecl_lon", "ecl_lat"]).drop_duplicates("tic").set_index("tic")
    old = pd.read_csv(pl.DESIGN / "pool_snapshot_9c63225.csv.gz", low_memory=False)
    old = old[old.passed].reset_index(drop=True)
    cv = pd.read_csv(pl.DESIGN / "coverage.csv.gz")
    cv = cv[cv.set.eq("pool")].reset_index(drop=True)
    side = sp.assign(pd.Series(sp.block(pos.ecl_lon.reindex(old.tic), pos.ecl_lat.reindex(old.tic))), cv.p_max >= pl.P_MANY)
    used = pd.read_csv(pl.HERE / "step2_stars.csv")
    assert used.block.map(side).eq("train").all()
    x = pos.reindex(q.tic)
    q["side"] = pd.Series(sp.block(x.ecl_lon, x.ecl_lat)).map(side)
    q = q[q.side.isin(["tune", "judge"])]
    assert not q.tic.isin(set(used.tic)).any()
    return q[["tic", "side", "Tmag", "n_sectors_used"]].reset_index(drop=True)


def read() -> None:
    import step2
    idx = []
    for r in step2.ROOTS:
        if not r.exists():
            sys.exit("plug in the Data_Vault drive")
        i = pd.read_csv(r / "files_index.csv")
        i = i[i["product"].eq("spoc") & i.relpath.str.endswith("lc.fits") & i.status.isin(["done", "skipped"])]
        idx.append(i.assign(path=[str(r / p) for p in i.relpath]))
    paths = pd.concat(idx).drop_duplicates(["tic", "sector"]).groupby("tic").path.apply(list)
    pl.LC, t0 = LC, time.time()
    todo = [int(t) for t in stars().tic if not (LC / f"{t}.pkl").exists()]
    for t in todo:
        pl.read_star(t, paths[t])
    print("read", len(todo), "stars in", round(time.time() - t0), "s")


def one(job) -> dict:
    """The untouched light curve of one star in one flux, as pilot.one builds signal 0."""
    tic, flux = job
    import build_feature_tables as bft
    import evaluation as ev
    import inject as inj
    import scorecard as sc
    sc._load = pl._load
    d = pickle.load(open(LC / f"{tic}.pkl", "rb"))
    if not d["sap"] or not d["pdcsap"]:
        return dict(star_id=f"TIC{tic}", error="no usable cadences")
    t0 = min(s["t"][0] for k in pl.FLUXES for s in d[k])
    s = sorted((dict(x, t=x["t"] - t0) for x in d[flux]), key=lambda x: x["t"][0])
    t, f = inj.light_curve(s)
    sid = f"TIC{tic}"
    task = dict(star_id=sid, context=dict(noise_tic=tic, is_rotator=False, label_source="quiet_star", product="spoc"), loaded=(sid, t, f, None, None, dict(mission="TESS"), sorted({int(x["sector"]) for x in s})))
    return bft.build_one_star(task, str(pl.MAIN / "runs" / f"{RUN}_{flux}" / "shards"), sc.DEFAULT_PIPELINE_METHODS, ev.REL_TOL)


def build(n_workers: int = 6) -> None:
    import build_feature_tables as bft
    s = stars().sort_values("n_sectors_used", ascending=False)
    for flux in pl.FLUXES:
        out = pl.MAIN / "runs" / f"{RUN}_{flux}"
        (out / "shards").mkdir(parents=True, exist_ok=True)
        todo = [(int(t), flux) for t in s.tic if not (out / "shards" / f"TIC{t}.pkl").exists()]
        with ProcessPoolExecutor(n_workers, initializer=determinism.init_worker) as ex:
            r = list(ex.map(one, todo, chunksize=2))
        print(flux, "built", len(r), "errors", sum(x["error"] is not None for x in r), "combined (stars, rows)", bft.combine(out), flush=True)
    import kepler_test as kt
    P = tm.periods_of(kt.tables(RUN))
    with ProcessPoolExecutor(n_workers, initializer=determinism.init_worker) as ex:
        m = [y for x in ex.map(functools.partial(tm.real_star), [(i, LC / f"{i[3:]}.pkl", P[i]) for i in P.index], chunksize=2) for y in x]
    pickle.dump({i: (p, a) for i, p, a in m}, open(tm.RUN / "measured_quiet.pkl", "wb"))
    print("measured", len(m))


def score(out: Path) -> None:
    import two_flux as tf
    import two_flux_compare as tc
    fz, (tr, _) = json.loads(tm.FROZEN.read_text()), tc.load("dev")
    T, d, X, w = tf.load("quiet")
    q = tr["wide"][tc.quiet_of(tr)]
    for fl in tf.FL:
        w[f"{fl}_q"] = tf.quiet_rank(w[f"{fl}_conf"], q[f"{fl}_conf"])
    st, rows, keep = stars().assign(star_id=lambda x: "TIC" + x.tic.astype(str)).set_index("star_id").loc[w.index], [], {}
    new = {name: tf.apply(tf.saved_model(k), d, X[k], w.index) for name, k in tc.NEW.items()}
    for lim, n in tf.LIMITS.items():
        A = tf.rule_answers(w, fz["rule_limits"][lim])
        A.update({name: tf.new_answers(new[name], fz["confidence_limits"][lim][k]) for name, k in tc.NEW.items()})
        for name, a in A.items():
            k = a.period.notna()
            lo, hi = tc.wilson(int(k.sum()), len(k))
            rows.append(dict(limit=n, method=name, n=len(k), given_a_period=int(k.sum()), expected=round(n / len(q) * len(k), 1), lo=round(lo * len(k), 1), hi=round(hi * len(k), 1), tune=int(k[st.side.eq("tune")].sum()), judge=int(k[st.side.eq("judge")].sum()), below_1d=int((a.period < 1).sum())))
            if lim == "main":
                keep[name] = a.period
    for g, k in pd.Series(tf.group(w)).value_counts().items():
        rows.append(dict(limit="own", method=f"flag: {g}", n=len(w), given_a_period=int(k)))
    r = pd.DataFrame(rows)
    r.to_csv(out, index=False)
    pd.DataFrame(keep).assign(side=st.side, flag=tf.group(w)).to_csv(tm.RUN / "quiet_set_aside_periods.csv")
    print(r.to_string())


if __name__ == "__main__":
    dict(read=read, build=build, score=lambda: score(Path(sys.argv[2])))[sys.argv[1]]()
