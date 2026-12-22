"""Test 1 of PROTOCOL_STEP3.md: the frozen ranker on 195 Kepler rotators, SAP and PDCSAP. No training.

Usage: python tools/spoc_training/kepler_test.py overlap | build | score <output folder> [seta]    (`seta`: rehearsal on the 130 real rotators)
"""
import functools
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import judge2 as j2  # pins BLAS threads before numpy
import judge as j
import numpy as np
import pandas as pd

import determinism
import evaluation as ev
import pilot as pl
import ranking_model as rm

LIMIT = dict(sap=0.3755066990852356, pdcsap=0.29249125719070435)  # step 2's 1,493 quiet stars (PROTOCOL_STEP3.md)
WHO = ("hand", "own", "quiet")


def overlap() -> None:
    k = pd.read_csv(pl.HERE / "kepler_stars.csv")
    K = set(k.tic)
    t = j.RUNS / "p31_l0x_train_tables"
    files = [*t.glob("*/stars.csv.gz"), t / "neg_source_flags.csv", *j.RUNS.glob("p31_l0x_dev_medium*/stars.csv.gz"), j.RUNS / "p139_seta_sap/stars.csv.gz", j.RUNS / "p139b_sap/stars.csv.gz",
             pl.ROOT / "datasets/tess_validation_v1.csv", pl.ROOT / "datasets/tess_validation_v0.csv"]
    bad = 0
    for f in files:
        x = pd.read_csv(f, low_memory=False)
        c = [c for c in ("noise_tic", "tic") if c in x]
        n = len(K & set(pd.to_numeric(x[c[0]], errors="coerce").dropna().astype("int64"))) if c else None
        print(f"{f.parent.name}/{f.name}: {len(x)} rows, Kepler stars among them: {n if c else 'NO TIC COLUMN'}")
        bad += n if c else 1
    if bad:
        sys.exit("overlap, or a table that could not be checked")


def build() -> None:
    import build_feature_tables as bft
    import scorecard as sc
    k = pd.read_csv(pl.HERE / "kepler_stars.csv")
    root = pl.MAIN / "data" / "p140"
    i = pd.read_csv(root / "files_index.csv")
    p = i[i.status.isin(["done", "skipped"])].groupby("tic").relpath.apply(lambda x: [str(root / y) for y in x])
    for flux, col in pl.FLUXES.items():
        out = j.RUNS / f"p140k_{flux}"
        (out / "shards").mkdir(parents=True, exist_ok=True)
        tasks = [dict(kind="tessval", path=p[r.tic][0], paths=p[r.tic], flux_column=col, star_id=f"TIC{r.tic}", true_period=float(r.Prot), load_kwargs={}, meta=dict(tic=int(r.tic)),
                      context=dict(noise_tic=int(r.tic), is_rotator=True, label_source="kepler_mcquillan2014", product="spoc", flagged=bool(r.flagged), abin=int(r.abin), n_files=len(p[r.tic]))) for r in k.itertuples()]
        with ProcessPoolExecutor(5, initializer=determinism.init_worker) as ex:
            r = list(ex.map(functools.partial(bft.build_one_star, shard_dir=str(out / "shards"), pipeline_methods=sc.DEFAULT_PIPELINE_METHODS, rel_tol=ev.REL_TOL), tasks, chunksize=4))
        print(flux, "built", len(r), "errors", sum(x["error"] is not None for x in r), "combined (stars, rows)", bft.combine(out), flush=True)


def tables(run: str) -> dict:
    t = {}
    for flux in pl.FLUXES:
        c, s = rm.load_table(str(j.RUNS / f"{run}_{flux}"))
        s = s[s["product"].eq("spoc")].reset_index(drop=True)
        t[flux] = (c[c.star_id.isin(set(s.star_id))].reset_index(drop=True), s)
    return t


def per_star(run: str) -> pd.DataFrame:
    """One row per star with each flux's answers and confidence."""
    out = None
    for flux, (c, s) in tables(run).items():
        own, tc = j.current(c, s).reindex(s.star_id), j2.current_conf(c, s)
        q = j2.decide(tc, LIMIT[flux])
        d = pd.DataFrame({"star_id": s.star_id, f"{flux}_hand_period": s.final_period, f"{flux}_hand_outcome": s.final_outcome.fillna(ev.NONE), f"{flux}_own_period": own.period.to_numpy(), f"{flux}_own_outcome": own.outcome.fillna(ev.NONE).to_numpy(),
                          f"{flux}_quiet_period": q.period.to_numpy(), f"{flux}_quiet_outcome": q.outcome.fillna(ev.NONE).to_numpy(), f"{flux}_first_period": tc.first_period.to_numpy(), f"{flux}_first_outcome": tc["first"].fillna(ev.NONE).to_numpy(),
                          f"{flux}_conf": tc.conf.to_numpy(), f"{flux}_searchable": s.searchable.astype(bool)})
        out = s[["star_id", "true_period", "n_sectors"] + (["flagged", "abin"] if "flagged" in s else [])].merge(d) if out is None else out.merge(d, on="star_id", validate="1:1")
    out["searchable"] = out.sap_searchable & out.pdcsap_searchable
    return out


def good(o):
    return o.isin(j.GOOD).to_numpy(int)


def bad(o):
    return (~o.isin([*j.GOOD, ev.NONE])).to_numpy(int)


def difference(d: pd.DataFrame, who: str, n: int = 10000) -> dict:
    """PDCSAP minus SAP, paired bootstrap over stars: right, wrong, right minus wrong."""
    r, w = (f(d[f"pdcsap_{who}_outcome"]) - f(d[f"sap_{who}_outcome"]) for f in (good, bad))
    ix = np.random.default_rng(0).integers(0, len(d), (n, len(d)))
    return dict(n=len(d), **{k: [int(x.sum()), *np.percentile(x[ix].sum(1), [2.5, 97.5]).tolist()] for k, x in (("right", r), ("wrong", w), ("net", r - w))})


def counts(g: pd.DataFrame, **key) -> list:
    rows = []
    for flux in pl.FLUXES:
        for w in WHO:
            o = g[f"{flux}_{w}_outcome"]
            rows.append(dict(**key, n=len(g), flux=flux, who=w, right=int(good(o).sum()), wrong=int(bad(o).sum()), half=int(o.eq(ev.HALF).sum()), double=int(o.eq(ev.DOUBLE).sum()), none=int(o.eq(ev.NONE).sum())))
    return rows


def score(out: Path, run: str) -> None:
    d = per_star(run)
    S = d[d.searchable]
    rows = []
    for name, col, edges, labels in (("period", "true_period", [0, 5, 10, 24, 1e3], ["<5", "5-10", "10-24", ">24"]), ("sectors", "n_sectors", [0, 3, 6, 99], ["1-3", "4-6", "7+"])):
        for lab, g in S.groupby(pd.cut(S[col], edges, labels=labels, right=name == "sectors"), observed=True):
            rows += counts(g, split=name, cell=lab)
    rows += counts(S, split="all", cell="searchable") + counts(d[~d.searchable], split="all", cell="too short to test") + counts(d, split="all", cell="all stars")
    v = dict(n=len(d), n_searchable=int(d.searchable.sum()), searchable_differs=int((d.sap_searchable != d.pdcsap_searchable).sum()), primary=difference(S, "quiet"), all_stars=difference(d, "quiet"), own_limit=difference(S, "own"),
             hand=difference(S, "hand"), below10=difference(S[S.true_period < 10], "quiet"), above10=difference(S[S.true_period >= 10], "quiet"))
    if "flagged" in d:
        v["unflagged"] = difference(S[~S.flagged.astype(bool)], "quiet")
    lo, hi = v["primary"]["net"][1:]
    v["verdict"] = "PDCSAP" if lo > 0 else "SAP" if hi < 0 else "no clear preference"
    for flux in pl.FLUXES:
        r = d[f"{flux}_quiet_period"] / d.true_period
        v[f"{flux}_wrong_within_10_20pct"] = int((d[f"{flux}_quiet_outcome"].eq(ev.WRONG) & r.between(0.8, 1.2)).sum())
    tr = []
    for flux in pl.FLUXES:
        o = S.sort_values(f"{flux}_conf", ascending=False)
        k = np.cumsum(good(o[f"{flux}_first_outcome"]))
        tr += [dict(flux=flux, answered=i + 1, right=int(k[i]), conf=c) for i, c in enumerate(o[f"{flux}_conf"])]
    out.mkdir(parents=True, exist_ok=True)
    if run == "p139_seta":
        d = d.drop(columns="star_id")  # validation stars: no identifiers
    d.to_csv(out / "per_star.csv.gz", index=False, float_format="%.6g")
    pd.DataFrame(rows).to_csv(out / "counts.csv", index=False)
    pd.DataFrame(tr).to_csv(out / "tradeoff.csv", index=False)
    (out / "verdict.json").write_text(json.dumps(v, indent=1))
    print(pd.DataFrame(rows).query("who != 'own'").to_string()), print(json.dumps(v))


if __name__ == "__main__":
    dict(overlap=overlap, build=build, score=lambda: score(Path(sys.argv[2]), "p139_seta" if "seta" in sys.argv else "p140k"))[sys.argv[1]]()
