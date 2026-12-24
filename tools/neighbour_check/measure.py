"""Run parts A and B of the neighbour check on one half of the cases (P180; PROTOCOL.md).

Usage: nice -n 15 python tools/neighbour_check/measure.py dev|judge [--n-workers 6] [--first N]
    -> runs/p180/{dev,judge}.pkl: per signal the sector measurements, the cheap numbers and the table of stars. `judge` runs once, after limits.json is committed.
"""
import argparse
import pickle
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import cases as c  # pins BLAS threads before numpy
import numpy as np
import pandas as pd

import determinism
import neighbour_check as nc
import neighbour_settings as ns

SPOC = ns.SOURCES["TESS-SPOC"]
LIMITS = c.HERE / "limits.json"
PRF = c.MAIN / "data" / "tess_prf"


def one(r: dict) -> dict:
    out = dict(case=r, flags=dict(flag=nc.NOT_CHECKED, why="no light curve"), table=pd.DataFrame(), measured=[], complete=False)
    S = [nc.read_sector(f, SPOC) for f in c.files(r["tic"])]
    S = [dict(s, prf_root=PRF) for s in S if nc.usable(s, r["period"])] if S else []
    out["n_files"] = len(c.files(r["tic"]))
    if not S:
        return dict(out, flags=dict(flag=nc.NOT_CHECKED, why="no sector holds 2 cycles"))
    M = [nc.measure_sector(s, r["period"]) for s in S]
    out.update(measured=M, flags=nc.cheap_flags(S, r["period"], SPOC, measured=M), share_own=[c.fits.getheader(s["path"], 1)["CROWDSAP"] for s in S])
    size = float(np.sqrt(np.mean([m["size"] ** 2 for m in M])))
    stars, out["complete"] = c.star_list(r["tic"], r["ra"], r["dec"], size)
    out.update(size=size, table=nc.could_produce(S, r["period"], stars, SPOC, measured=M))
    g = nc.geometry(S[0], stars, ns.MISSIONS["TESS"])
    out["check"] = dict(model_centre=(g.model_centre_col[0], g.model_centre_row[0]), seen_centre=M[0]["centre"], own_share=float(g.share[0]))
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("which", choices=("dev", "judge"))
    ap.add_argument("--n-workers", type=int, default=6)
    ap.add_argument("--first", type=int)
    a = ap.parse_args()
    f = c.RUN / f"{a.which}.pkl"
    if a.which == "judge":
        if f.exists():
            sys.exit("the judging half has been measured already")
        if not LIMITS.exists() or subprocess.run(["git", "status", "--porcelain", "--", str(LIMITS)], capture_output=True, text=True, cwd=c.HERE).stdout.strip():
            sys.exit("commit limits.json first")
    d = pd.read_csv(c.RUN / "cases.csv")
    d = d[(d.set == "dev") if a.which == "dev" else (d.set != "dev")][: a.first]
    t0 = time.time()
    with ProcessPoolExecutor(a.n_workers, initializer=determinism.init_worker) as ex:
        r = list(ex.map(one, d.to_dict("records"), chunksize=2))
    if not a.first:
        pickle.dump(r, open(f, "wb"))
    print(len(r), "signals in", round(time.time() - t0), "s")
