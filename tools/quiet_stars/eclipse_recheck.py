#!/usr/bin/env python3
"""P138 step 4: the eclipse check on every passing star of the quiet-star pool (rules: ``ECLIPSE_CHECK.md``).

  run [--limit N]  -> data/p138/stars/<tic>.pkl in the main checkout. Reads Data_Vault from this process only; workers get arrays.
                      Resumable (finished stars are skipped), atomic writes, never writes to the drive. A star that fails is logged and retried next time.
  collect          -> data/p138/pool_stars.csv.gz (one row per star, with the routes that flag it) and pool_events.csv.gz (every recorded dip)

Usage: caffeinate -i nice -n 15 python tools/quiet_stars/eclipse_recheck.py run --n-workers 6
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
import pickle  # noqa: E402
import time  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import eclipse_screen as es  # noqa: E402
from eclipse_calibrate import DATA, load_files, save  # noqa: E402

ROOTS = [Path("/Volumes/Data_Vault/p102_quiet_noise"), Path("/Volumes/Data_Vault/p113_spoc_topup")]
OUT = DATA / "p138" / "stars"
CONTROL = 233738966  # the binary removed by hand: must be flagged
SHARE_DAYS = 0.15


def pool() -> pd.DataFrame:
    s = pd.read_csv(REPO / "datasets/proposed/p113_spoc_quiet_stars.csv.gz", low_memory=False)
    s = s[s.passed | s.tic.eq(CONTROL)]
    v = set(pd.read_csv(REPO / "datasets/tess_validation_v1.csv", usecols=["tic"]).tic)
    assert not v & set(s.tic), "validation star in the pool"
    return s


def paths() -> pd.Series:
    """tic -> list of TESS-SPOC files on the drive (first root wins for a repeated sector)."""
    idx = []
    for r in ROOTS:
        if not r.exists():
            sys.exit("plug in the Data_Vault drive")
        i = pd.read_csv(r / "files_index.csv")
        i = i[i["product"].eq("spoc") & i.relpath.str.endswith("lc.fits") & i.status.isin(["done", "skipped"])]
        idx.append(i.assign(path=[str(r / p) for p in i.relpath]))
    i = pd.concat(idx).drop_duplicates(["tic", "sector"]).sort_values(["tic", "sector"])
    return i.groupby("tic").path.apply(list)


def read(files) -> tuple:
    """({flux: sectors}, {sector: (camera, ccd)})."""
    from astropy.io import fits
    cam = {}
    for f in files:
        h = fits.getheader(f)
        cam[int(h["SECTOR"])] = (h.get("CAMERA"), h.get("CCD"))
    return load_files(files), cam


def measure(tic: int, fl: dict, cam: dict) -> int:
    save(dict(tic=tic, cam=cam, sectors={k: [s for s, *_ in v] for k, v in fl.items()}, m=es.measure_star(fl)), OUT / f"{tic}.pkl")
    return tic


def run(n_workers: int, limit: int | None, max_waiting: int = 24) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    s, p = pool(), paths()
    todo = [int(t) for t in s.sample(frac=1, random_state=1).tic if not (OUT / f"{t}.pkl").exists()]
    print(f"{len(s)} stars, {len(s) - len(todo)} done before, {len(todo)} to do, {int(s.n_sectors_used.sum())} star-sectors in all", flush=True)
    todo = todo[:limit]
    t0, n, bad, nsec, t_read = time.time(), 0, [], 0, 0.0

    def finish(done, tics):
        nonlocal n
        for f in done:
            t = tics.pop(f)
            if f.exception() is not None:
                bad.append(t)
                print("FAILED", t, repr(f.exception()), flush=True)
            n += 1
            if n % 100 == 0:
                print(f"{n}/{len(todo)} stars, {time.time() - t0:.0f} s", flush=True)

    with ProcessPoolExecutor(n_workers, initializer=determinism.init_worker) as ex:
        tics = {}
        for t in todo:
            t1 = time.time()
            try:
                fl, cam = read(p[t])
            except Exception as e:  # noqa: BLE001 - one bad file must not stop the night
                if not ROOTS[0].exists():
                    sys.exit("plug in the Data_Vault drive (it went away; rerun to continue)")
                bad.append(t)
                print("FAILED to read", t, repr(e), flush=True)
                continue
            t_read += time.time() - t1
            nsec += len(cam)
            tics[ex.submit(measure, t, fl, cam)] = t
            if len(tics) >= max_waiting:
                finish(wait(tics, return_when=FIRST_COMPLETED)[0], tics)
        finish(wait(tics)[0], tics)
    dt = time.time() - t0
    print(f"finished: {n} stars, {nsec} star-sectors, {dt:.0f} s ({t_read:.0f} s reading), {len(bad)} failed {bad}", flush=True)
    return 1 if bad else 0


def share_counts(ev: pd.DataFrame) -> tuple:
    """For every dip: how many other pool stars on the same sector, camera and CCD have a recorded dip within SHARE_DAYS in the same flux, and how
    many such stars were looked at."""
    n_same, n_near = np.zeros(len(ev), int), np.zeros(len(ev), int)
    ev = ev.reset_index(drop=True)
    for _, g in ev.groupby(["flux", "sector", "camera", "ccd"]):
        t, tic = g.t.values, g.tic.values
        for i, k in enumerate(g.index):
            n_same[k] = len(set(tic[np.abs(t - t[i]) < SHARE_DAYS]) - {tic[i]})
        n_near[g.index] = g.n_on_ccd.values - 1
    return n_same, n_near


def collect(lim=es.Limits()) -> pd.DataFrame:
    s = pool().set_index("tic")
    rows, evs, looked = [], [], []
    for t in s.index:
        f = OUT / f"{t}.pkl"
        if not f.exists():
            continue
        r = pickle.load(open(f, "rb"))
        sc = es.scores(r["m"])
        row = dict(tic=t, Tmag=s.Tmag[t], n_sectors=len(r["cam"]), routes=";".join(es.decide(sc, lim)), routes_flip=";".join(es.decide(es.scores(r["m"], flip=True), lim)))
        for k, x in sc.items():
            b = max(r["m"][k]["folds"], key=lambda z: z["snr"], default={})
            row.update({f"{k}_pair": x["pair_snr"], f"{k}_pair_ratio": x["pair_ratio"], f"{k}_single": x["single_snr"], f"{k}_single_ratio": x["single_ratio"],
                        f"{k}_both": x["single_both"], f"{k}_fold": b.get("snr"), f"{k}_fold_ratio": b.get("ratio"), f"{k}_fold_period": b.get("period"),
                        f"{k}_fold_depth": b.get("depth"), f"{k}_fold_present": b.get("present")})
            evs += [dict(tic=t, flux=k, camera=r["cam"][e["sector"]][0], ccd=r["cam"][e["sector"]][1], **e) for e in r["m"][k]["dips"]]
        looked += [dict(tic=t, sector=a, camera=c[0], ccd=c[1]) for a, c in r["cam"].items()]
        rows.append(row)
    d, ev, lk = pd.DataFrame(rows), pd.DataFrame(evs), pd.DataFrame(looked)
    ev = ev.merge(lk.groupby(["sector", "camera", "ccd"]).tic.nunique().rename("n_on_ccd").reset_index(), on=["sector", "camera", "ccd"])
    ev["n_sharing"], ev["n_neighbours"] = share_counts(ev)
    d["flag"], d["flag_flip"] = d.routes.ne(""), d.routes_flip.ne("")
    d.to_csv(DATA / "p138" / "pool_stars.csv.gz", index=False, float_format="%.5g")
    ev.drop(columns="n_on_ccd").to_csv(DATA / "p138" / "pool_events.csv.gz", index=False, float_format="%.7g")
    print(f"{len(d)} of {len(s)} stars; flagged {d.flag.sum()}, upside down {d.flag_flip.sum()}; control flagged: {bool(d.flag[d.tic.eq(CONTROL)].any())}")
    print(d.routes[d.flag].str.split(";").explode().value_counts().to_string())
    return d


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("step", choices=["run", "collect"])
    ap.add_argument("--n-workers", type=int, default=6)
    ap.add_argument("--limit", type=int, default=None)
    a = ap.parse_args()
    if a.step == "run":
        sys.exit(run(a.n_workers, a.limit))
    collect()
