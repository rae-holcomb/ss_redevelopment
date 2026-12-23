#!/usr/bin/env python3
"""P142: exact download plan for datasets/proposed/p142_training_vars.csv. Reads file sizes from MAST's headers; downloads no light curve.

Sectors per star: at most CAP (8), or CAP_LONG (13) when the label period is above 10 d. The longest run of consecutive sectors is taken first, because
long periods need it; the rest are drawn at random so all three cadences appear. Sizes are asked for file by file and cached, so a rerun is offline.
Output: <main>/data/p142/files_plan.csv (main and spare stars, column `role`) and datasets/proposed/p142_files_plan.csv.gz (the same, for the repo).
"""
from __future__ import annotations

import glob
import threading
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

import bulk
import price as pr  # tools/eb_second_look: true_size

CAP, CAP_LONG = 8, 13
MAIN = bulk.DATA.parent
STARS = bulk.REPO / "datasets/proposed/p142_training_vars.csv"
SIZES = bulk.DATA / "sizes.csv"


def pick(sec: np.ndarray, cap: int, rng) -> list:
    sec = np.sort(sec)
    runs = np.split(sec, np.flatnonzero(np.diff(sec) > 1) + 1)
    run = max(runs, key=len)[:cap]
    rest = np.setdiff1d(sec, run)
    return sorted([*run, *rng.permutation(rest)[:cap - len(run)]])


def measure(uris: list) -> dict:
    got = dict(pd.read_csv(SIZES).values) if SIZES.exists() else {}
    todo, lock = [u for u in uris if u not in got], threading.Lock()
    if todo:
        with open(SIZES, "a") as h:
            if not got:
                h.write("uri,bytes\n")

            def one(u):
                n = pr.true_size(u)
                with lock:
                    got[u] = n
                    h.write(f"{u},{n}\n")
                    if len(got) % 500 == 0:
                        print(len(got), "sizes", flush=True)
            with ThreadPoolExecutor(6) as ex:
                list(ex.map(one, todo))
    return got


def main() -> None:
    s = pd.read_csv(STARS)
    f = pd.read_csv(bulk.DATA / "sectors.csv")
    f, rows = f[f.tic.isin(s.tic)], []
    for r in s.itertuples():
        g = f[f.tic == r.tic]
        cap = CAP_LONG if r.label_period > 10 else CAP
        rows.append(g[g.sector.isin(pick(g.sector.to_numpy(), cap, np.random.default_rng(r.tic)))].assign(role=r.role, cls=r.cls))
    p = pd.concat(rows, ignore_index=True)
    size = measure(p.data_uri.tolist() + f.data_uri[~f.data_uri.isin(p.data_uri)].sample(100, random_state=0).tolist())
    p["size_bytes"] = p.data_uri.map(size)
    print("listed but missing at MAST:", int((p.size_bytes == 0).sum()))
    p = p[p.size_bytes > 0]
    n = p.groupby("tic").size()
    print("stars left with fewer than 2 files:", s.tic[~s.tic.isin(n[n >= 2].index)].tolist())
    have, stars_have = set(), set()
    for x in glob.glob(str(MAIN / "*/files_index.csv")) + glob.glob(str(MAIN / "tess_validation*/files_index.csv")):
        d = pd.read_csv(x)
        if {"tic", "product", "sector"} <= set(d):
            have |= set(zip(d.tic, d["product"], d.sector))
    for x in (MAIN / "p102/draw.csv", *(MAIN / "p113/topup").glob("*.csv")):  # what the two quiet-star sets on Data_Vault hold (read from laptop lists)
        if "tic" in pd.read_csv(x, nrows=0):
            stars_have |= set(pd.read_csv(x, usecols=["tic"]).tic)
    print("files already on the laptop:", len(have & set(zip(p.tic, p["product"], p.sector))), "| stars whose files may be on Data_Vault:", int(s.tic.isin(stars_have).sum()))
    p = p[["star_id", "tic", "product", "sector", "role", "cls", "filename", "relpath", "size_bytes", "data_uri"]].sort_values(["role", "tic", "sector"])
    p.to_csv(bulk.DATA / "files_plan.csv", index=False)
    p.to_csv(bulk.REPO / "datasets/proposed/p142_files_plan.csv.gz", index=False)
    t = p.groupby("role").agg(stars=("tic", "nunique"), files=("tic", "size"), GB=("size_bytes", lambda x: x.sum() / 1e9))
    t.loc["all"] = t.sum()
    print(t.round(3).to_string(), "\nexact bytes", p.groupby("role").size_bytes.sum().to_dict())
    print("sectors per star", p.groupby("tic").size().describe().round(1).to_dict())
    ref = p.groupby(pd.cut(p.sector, [0, 26, 55, 200], labels=["30 min", "10 min", "200 s"]), observed=True).size_bytes.agg(["size", "median"])
    print(ref.to_string())
    allf = f.assign(era=pd.cut(f.sector, [0, 26, 55, 200], labels=ref.index))
    print("without a cap (estimate from the median per cadence):", len(f), "files,", round(float(allf.era.astype(str).map(ref["median"]).sum() / 1e9), 2), "GB")


if __name__ == "__main__":
    main()
