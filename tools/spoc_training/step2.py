"""Step 2 of the SPOC training-set pilot: 1,500 stars (rules in PROTOCOL_STEP2.md).

Usage: python tools/spoc_training/step2.py select <final list csv.gz> | read | build [--n-workers 5]
Writes step2_stars.csv, data/p139/lc/ and runs/p139b_{sap,pdcsap}/ (main checkout). `build` prints counts and errors, never outcomes.
"""
import argparse
import re
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import pilot as pl  # pins BLAS threads before numpy
import numpy as np
import pandas as pd

import determinism
import split as sp

STARS2 = pl.HERE / "step2_stars.csv"
N_MANY, N_FEW, SEED2, RUN = 420, 1080, 1392, "p139b"
ROOTS = [pl.DRIVE, pl.DRIVE.parent / "p113_spoc_topup"]
_cache = {}


def p_max_ideal(sectors) -> float:
    """Longest searchable period for ideal sectors (as in the design's summaries.py)."""
    import coverage as cov
    sec = sorted({int(x) for x in re.findall(r"\d+", str(sectors)) if int(x) < 1000})
    key = tuple(s - sec[0] for s in sec)
    if key not in _cache:
        t = np.arange(0, (key[-1] + 1) * 27.4, 1 / 24)
        ok = np.isin(np.floor(t / 27.4).astype(int), key) & ((t % 27.4) % 13.7 < 12.3)
        _cache[key] = cov.searchable_range(t, np.where(ok, 0.0, np.nan))["p_max"]
    return _cache[key]


def select(final: str) -> None:
    q = pd.read_csv(final, low_memory=False)
    q = q[q.passed].reset_index(drop=True)
    pos = pd.read_csv(pl.MAIN / "data/p102/candidates.csv.gz", usecols=["tic", "ra", "dec", "ecl_lon", "ecl_lat"]).drop_duplicates("tic").set_index("tic")
    # the pilot's split, rebuilt from the same inputs, so every block keeps its side
    old = pd.read_csv(pl.DESIGN / "pool_snapshot_9c63225.csv.gz", low_memory=False)
    old = old[old.passed].reset_index(drop=True)
    cv = pd.read_csv(pl.DESIGN / "coverage.csv.gz")
    cv = cv[cv.set.eq("pool")].reset_index(drop=True)
    ob = pd.Series(sp.block(pos.ecl_lon.reindex(old.tic), pos.ecl_lat.reindex(old.tic)))
    side = sp.assign(ob, cv.p_max >= pl.P_MANY)
    first = pd.read_csv(pl.STARS)
    assert first.block.map(side).eq("train").all()
    x = pos.reindex(q.tic)
    q["block"] = sp.block(x.ecl_lon, x.ecl_lat)
    q["side"] = q.block.map(side)
    assert q.side.notna().all()
    q["p_max_ideal"] = q.sectors.map(p_max_ideal)
    v = pd.read_csv(pl.ROOT / "datasets/tess_validation_v1.csv", usecols=["tic", "ra", "dec"])  # positions only
    # the frozen step2_stars.csv was drawn before Rae dropped qlp_test == "found"; its six such stars were then removed (PROTOCOL_STEP2.md)
    ok = q.side.eq("train") & (pl._min_sep(x.ra, x.dec, v.ra, v.dec) >= pl.MIN_SEP_DEG) & ~q.tic.isin(set(v.tic))
    q["group"] = np.where(q.p_max_ideal >= pl.P_MANY, "many", "few")
    e = q[ok].sample(frac=1, random_state=SEED2)
    e["pilot"] = e.tic.isin(first.tic)
    assert e.pilot.sum() == len(first)
    e = e.sort_values("pilot", ascending=False, kind="stable")
    print("eligible train stars", e.groupby("group").size().to_dict(), "| top-up among them", int(e.source.eq("topup").sum()))
    s = pd.concat([e[e.group == "many"].head(N_MANY), e[e.group == "few"].head(N_FEW)])
    # nested learning-curve sizes with the same share of many-sector stars as far as the pilot allows
    s["order"] = s.groupby("group").cumcount()
    s["size"] = np.where(s.pilot, 300, np.where(s.order < np.where(s.group == "many", 210, 540), 750, 1500))
    s = s[["tic", "Tmag", "source", "n_sectors_used", "p_max_ideal", "block", "side", "group", "size"]].sort_values("tic")
    s.to_csv(STARS2, index=False, float_format="%.5g")
    print(s.groupby(["size", "group"]).size().unstack().to_string(), "\nsectors", int(s.n_sectors_used.sum()), "blocks", s.block.nunique())


def read() -> None:
    idx = []
    for r in ROOTS:
        if not r.exists():
            sys.exit("plug in the Data_Vault drive")
        i = pd.read_csv(r / "files_index.csv")
        i = i[i["product"].eq("spoc") & i.relpath.str.endswith("lc.fits") & i.status.isin(["done", "skipped"])]
        idx.append(i.assign(path=[str(r / p) for p in i.relpath]))
    i = pd.concat(idx).drop_duplicates(["tic", "sector"])
    paths = i.groupby("tic").path.apply(list)
    todo = [int(t) for t in pd.read_csv(STARS2).tic if not (pl.LC / f"{t}.pkl").exists()]
    t0 = time.time()
    for n, t in enumerate(todo, 1):
        pl.read_star(t, paths[t])
        if n % 100 == 0 or n == len(todo):
            print(f"read {n}/{len(todo)}, {time.time() - t0:.0f} s", flush=True)


def build(n_workers: int) -> None:
    import build_feature_tables as bft
    s = pd.read_csv(STARS2).sort_values("n_sectors_used", ascending=False)
    for flux in pl.FLUXES:
        out = pl.MAIN / "runs" / f"{RUN}_{flux}"
        (out / "shards").mkdir(parents=True, exist_ok=True)
        for f in (pl.MAIN / "runs" / f"p139_{flux}" / "shards").glob("*.pkl"):  # same star, seed and signal: reuse
            if not (out / "shards" / f.name).exists():
                shutil.copy2(f, out / "shards" / f.name)
        errs, n, t0 = [], 0, time.time()
        jobs = [(int(a), b, flux, 6 if b == "many" else 2, RUN) for a, b in zip(s.tic, s.group)]
        with ProcessPoolExecutor(n_workers, initializer=determinism.init_worker) as ex:
            for k, r in enumerate(ex.map(pl.one, jobs, chunksize=2), 1):
                n += len(r)
                errs += [x["error"] for x in r if x["error"]]
                if k % 250 == 0:
                    print(f"{flux} {k}/{len(jobs)} stars, {time.time() - t0:.0f} s", flush=True)
        print(flux, "built", n, "errors", len(errs), set(errs), "combined (stars, rows)", bft.combine(out), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("step", choices=["select", "read", "build"])
    ap.add_argument("final", nargs="?")
    ap.add_argument("--n-workers", type=int, default=5)
    a = ap.parse_args()
    select(a.final) if a.step == "select" else read() if a.step == "read" else build(a.n_workers)
