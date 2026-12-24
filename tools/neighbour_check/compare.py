"""Part C on real stars: for which cases does a neighbour have its own TESS-SPOC light curve on disk, and what does the comparison say? (P180)

Usage: nice -n 15 python tools/neighbour_check/compare.py <report data folder>    -> compare.csv. Reads Data_Vault (read only) if it is plugged in. The validation set is left out.
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import cases as c
import measure as me
import numpy as np
import pandas as pd

import determinism
import neighbour_check as nc

ROOTS = [c.MAIN / p for p in ("data/p147", "data/p140", "data/p142", "data/p174/k2", "data/p114")] + [Path("/Volumes/Data_Vault") / p for p in ("p102_quiet_noise", "p102_quiet_pilot", "p113_spoc_topup")]


def on_disk() -> pd.DataFrame:
    out = []
    for root in ROOTS:
        f = root / "files_index.csv"
        if f.exists():
            d = pd.read_csv(f)
            d = d[d["product"].str.lower().str.contains("spoc") & d.relpath.str.endswith("lc.fits")]
            out.append(d.assign(path=str(root) + "/" + d.relpath)[["tic", "sector", "path"]])
        else:
            print("not available:", root)
    return pd.concat(out).drop_duplicates(["tic", "sector"])


def positions(tics) -> pd.DataFrame:
    p = [pd.read_csv(c.RUN / "cases.csv")[["tic", "ra", "dec"]], pd.read_csv(c.MAIN / "data/p102/candidates.csv.gz", low_memory=False)[["tic", "ra", "dec"]]]
    for f in ("tools/own_ranker/fresh_stars.csv", "tools/two_signals/k2_stars.csv", "datasets/proposed/p142_training_vars.csv"):
        p.append(pd.read_csv(c.HERE.parents[1] / f)[["tic", "ra", "dec"]])
    d = pd.concat(p).dropna().drop_duplicates("tic")
    return d[d.tic.isin(tics)]


def one(a) -> dict:
    r, near = a
    T = [nc.read_sector(f, me.SPOC) for f in c.files(r["tic"])]
    N = {n: [nc.read_sector(p, me.SPOC) for p in ps] for n, ps in near.items()}
    v = nc.compare_stars(T, N, r["period"])
    t = v["table"]
    d = dict(tic=r["tic"], period=r["period"], group=r["group"], set=r["set"], signal=r["signal"], field=r["field"], compared=len(t), comparison=v["outcome"], source=v["source"])
    return dict(d, **({k: t[k][0] for k in ("name", "sectors", "line", "ratio", "phase", "steady", "sigma")} if len(t) else {}))


if __name__ == "__main__":
    d, I = pd.read_csv(c.RUN / "cases.csv"), on_disk()
    P = positions(set(I.tic))
    jobs = []
    for r in d.to_dict("records"):
        s = 3600 * np.hypot((P.ra - r["ra"]) * np.cos(np.radians(r["dec"])), P.dec - r["dec"])
        near = P[(s < c.REACH) & (P.tic != r["tic"])]
        if len(near):
            jobs.append((r, {int(t): I[I.tic == t].path.to_list() for t in near.tic}))
    with ProcessPoolExecutor(6, initializer=determinism.init_worker) as ex:
        t = pd.DataFrame(list(ex.map(one, jobs)))
    t.to_csv(Path(sys.argv[1]) / "compare.csv", index=False, float_format="%.5g")
    print(len(I.tic.unique()), "stars on disk;", len(t), "signals with a neighbour on disk;", int((t.compared > 0).sum()), "with shared sectors, of", len(d))
    print(t[t.compared > 0].groupby(["group", "comparison"]).size().to_string())
    print(t[(t.compared > 0) & ((t.group != "right") | (t.comparison != nc.NONE_STRONGER))].round(3).to_string())
