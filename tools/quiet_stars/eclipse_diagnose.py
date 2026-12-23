#!/usr/bin/env python3
"""P138 step 1: why does the quiet-star screen's box search miss known eclipsing binaries?

Runs the screen's own search (``noise_pool.box_dip_search``, PDCSAP, P <= 13 d) on every TESS-SPOC sector of the known EBs of P135,
then its star-level choice (``lc_checks.best_bls``). Writes one row per star x sector to ``data/p138/diagnose_sectors.csv``
(main checkout). Resumable per star. Reads only local files.

Usage: nice -n 15 python tools/quiet_stars/eclipse_diagnose.py [--n-workers 1]
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(REPO / "claude_files"), str(HERE)]
import determinism  # noqa: E402

determinism.pin_blas_threads()
import argparse  # noqa: E402
import os  # noqa: E402
from concurrent.futures import ProcessPoolExecutor  # noqa: E402

import pandas as pd  # noqa: E402

import catalogs as cat  # noqa: E402
import noise_pool as npl  # noqa: E402
from tess_lc import load_tess_sector  # noqa: E402

DATA = cat.main_checkout() / "data"
OUT = DATA / "p138" / "diagnose"


def one(job) -> int:
    tic, paths = job
    f = OUT / f"{tic}.csv"
    if f.exists():
        return 0
    rows = []
    for p in paths:
        d = load_tess_sector(p, flux_column="PDCSAP_FLUX")
        if d["time"].size >= 3:
            rows.append(dict(tic=tic, sector=d["sector"], n_points=d["time"].size, **npl.box_dip_search(d["time"], d["flux"], pmax=13.0)))
    pd.DataFrame(rows).to_csv(f.with_suffix(".tmp"), index=False)
    os.replace(f.with_suffix(".tmp"), f)
    return 1


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--n-workers", type=int, default=1)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    v = pd.read_csv(REPO / "datasets/proposed/p135_periodic_vars.csv")
    i = pd.read_csv(DATA / "p114" / "files_index.csv")
    i = i[i["product"].eq("spoc") & i.status.eq("done") & i.tic.isin(v.tic[v.cls.str.startswith("EB")])].drop_duplicates(["tic", "sector"])
    jobs = [(int(t), [str(DATA / "p114" / "lc" / r) for r in g.relpath]) for t, g in i.groupby("tic")]
    with ProcessPoolExecutor(a.n_workers, initializer=determinism.init_worker) as ex:
        print("stars", len(jobs), "new", sum(ex.map(one, jobs)))
    d = pd.concat([pd.read_csv(OUT / f"{t}.csv") for t, _ in jobs if (OUT / f"{t}.csv").stat().st_size > 5], ignore_index=True)
    d.to_csv(DATA / "p138" / "diagnose_sectors.csv", index=False)


if __name__ == "__main__":
    main()
