"""Run the neighbour check, unchanged and with the frozen limits, on real fast rotators in the Kepler field (P181; FAST_PROTOCOL.md).

Usage: nice -n 15 python tools/neighbour_check/fast_measure.py <report data folder>   -> runs/p181/fast.pkl, fast_outcomes.csv, fast_stress.csv, fast_summary.json
"""
import json
import pickle
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import cases as c  # pins BLAS threads before numpy
import measure as me
import numpy as np
import outcomes as oc
import pandas as pd
import stress as st
from fast_refine import refine

import determinism
import neighbour_check as nc

DATA, RUN = c.MAIN / "data/p181", c.MAIN / "runs/p181"
WEAK, OWN = 0.005, -9.0


def files(tic: int) -> list:
    i = pd.read_csv(DATA / "files_index.csv")
    return [DATA / p for p in i[i.tic == tic].sort_values("sector").relpath if (DATA / p).exists()]


c.files = files  # measure.one and stress.one read the light curves through this


def one(r: dict) -> tuple:
    r = dict(r, n_files=len(files(r["tic"])))
    S = [s for s in (nc.read_sector(f, me.SPOC) for f in files(r["tic"])) if nc.usable(s, 1.05 * r["P_known"])]
    if not S:
        return dict(r, seen=False, beats=0, period=np.nan), None, []
    q = dict(r, **refine(S, r["P_known"]))
    return q, (me.one(q) if q["seen"] else None), (st.one(q) if q["seen"] else [])


def count(d: pd.DataFrame) -> dict:
    off, cheap, geo = d.check.isin([nc.NEIGHBOUR, nc.NO_SOURCE]), d.flag.isin(["off the star", "background light"]), d.score > oc.LIMITS["score"]
    n = int(d.check.ne(nc.NOT_CHECKED).sum())
    u = d[d.check == nc.UNDECIDED]
    return dict(signals=len(d), checked=n, flagged=int(off.sum()), flagged_range=oc.wilson(int(off.sum()), n), cheap_flags=int(cheap.sum()), geometry=int(geo.sum()), outcomes=d.check.value_counts().to_dict(), undecided=len(u), own_fits_best=int((u.score < OWN).sum()))


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    d = pd.read_csv(c.HERE / "fast_stars.csv")
    d = d.rename(columns=dict(n_used="n_files_planned", n_sectors="n_sectors_available"))  # n_files: on disk; n_sectors: measured
    d = d.assign(star_id="TIC" + d.tic.astype(str), P_known=d.Prot, outcome="Kepler period", signal="Kepler rotation", group="right", set="fast rotators", field="Kepler", source="Kepler")
    with ProcessPoolExecutor(6, initializer=determinism.init_worker) as ex:
        r = list(ex.map(one, d.to_dict("records")))
    RUN.mkdir(parents=True, exist_ok=True)
    pickle.dump(r, open(RUN / "fast.pkl", "wb"))
    q = pd.DataFrame([x[0] for x in r]).drop(columns=["star_id", "outcome", "signal", "group", "set", "field", "source"])
    o = pd.DataFrame([oc.outcome(x[1]) for x in r if x[1]])
    q = q.merge(o[["tic", *[k for k in o if k not in q]]], on="tic", how="left")
    q.to_csv(folder / "fast_outcomes.csv", index=False, float_format="%.6g")
    t = pd.DataFrame([y for x in r for y in x[2]])
    t.to_csv(folder / "fast_stress.csv", index=False, float_format="%.6g")
    s = q[q.seen]
    S = dict(stars=len(q), no_files_yet=int((q.n_files == 0).sum()), not_seen=int((~q.seen & (q.n_files > 0)).sum()), all=count(s), weak=count(s[s["size"] < WEAK]), brighter_than_13p5=count(s[s.Tmag < 13.5]), fainter_than_13p5=count(s[s.Tmag >= 13.5]), confirmed=count(s[s.confirmed]), weak_confirmed=count(s[s.confirmed & (s["size"] < WEAK)]))
    for n, k in (("all sectors", t.used == "all sectors"), ("one sector", t.used != "all sectors")):
        S["stress, " + n] = dict(tests=int(k.sum()), above_limit=int((t.score[k] > oc.LIMITS["score"]).sum()), largest=t.score[k].nlargest(3).round(2).tolist(), median_neighbours=float(t.n_neighbours[k].median()))
    json.dump(S, open(folder / "fast_summary.json", "w"), indent=1)
    print(json.dumps(S, indent=1))
