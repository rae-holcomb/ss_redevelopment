"""Added after the judging half was counted: is the geometry test helped by right answers having few able neighbours? (P180, report section "Stress test")

Every Gaia star within 4 arcmin (G < 20.5) of a right answer competes, whether bright enough or not; once with all sectors, once with each sector alone, which makes the measurement much noisier.
Usage: nice -n 15 python tools/neighbour_check/stress.py <report data folder>    -> stress.csv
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


def one(r: dict) -> list:
    S = [dict(s, prf_root=me.PRF) for s in (nc.read_sector(f, me.SPOC) for f in c.files(r["tic"])) if nc.usable(s, r["period"])]
    if not S:
        return []
    M = [nc.measure_sector(s, r["period"]) for s in S]
    stars, _ = c.star_list(r["tic"], r["ra"], r["dec"], 1e-9)
    size = float(np.sqrt(np.mean([m["size"] ** 2 for m in M])))
    out, keep = [], nc.MAX_CHANGE
    nc.MAX_CHANGE = np.inf
    for name, k in [("all sectors", range(len(S)))] + [(f"sector {S[i]['sector']}", [i]) for i in range(len(S))]:
        t = nc.could_produce([S[i] for i in k], r["period"], stars, me.SPOC, measured=[M[i] for i in k])
        out.append(dict(tic=r["tic"], period=r["period"], set=r["set"], field=r["field"], signal=r["signal"], size=size, used=name, n_neighbours=len(t) - 1, score=nc.off_star_score(t), own_misfit=t.misfit[0] / t.n_numbers[0]))
    nc.MAX_CHANGE = keep
    return out


if __name__ == "__main__":
    d = pd.read_csv(c.RUN / "cases.csv").query("group == 'right'")
    with ProcessPoolExecutor(6, initializer=determinism.init_worker) as ex:
        t = pd.DataFrame([y for x in ex.map(one, d.to_dict("records")) for y in x])
    t.to_csv(Path(sys.argv[1]) / "stress.csv", index=False, float_format="%.6g")
    L = 3.47
    for n, g in (("all sectors", t[t.used == "all sectors"]), ("one sector", t[t.used != "all sectors"])):
        for f, h in g.groupby("field"):
            print(n, f, len(h), "tests; median neighbours", h.n_neighbours.median(), "; above the limit", int((h.score > L).sum()), "; largest", np.round(h.score.nlargest(5).to_numpy(), 1))
    print(t[t.score > L].round(4).to_string())
