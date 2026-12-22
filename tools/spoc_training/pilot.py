"""Pilot of the SPOC training set (P139): choose stars, copy their sectors off the drive, build SAP and PDCSAP feature tables.

Steps (rules in PROTOCOL.md):
  select  -> pilot_stars.csv (committed; TICs of quiet stars, sky block, side)
  read    -> data/p139/lc/<tic>.pkl in the main checkout (drive, one process, resumable)
  build   -> runs/p139_{sap,pdcsap}/ in the main checkout (resumable; prints counts and errors only, never outcomes)
Usage: python tools/spoc_training/pilot.py select | read | build [--n-workers 2]
"""
import argparse
import os
import pickle
import sys

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for p in (HERE, ROOT / "benchmarks", ROOT / "tools", ROOT / "claude_files"):
    sys.path.insert(0, str(p))
import determinism  # noqa: E402

determinism.pin_blas_threads()
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import split as sp  # noqa: E402

MAIN = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment")
DRIVE = Path("/Volumes/Data_Vault/p102_quiet_noise")
DESIGN = ROOT / "reports" / "2026-12-22_p99-spoc-training-design" / "data"
LC = MAIN / "data" / "p139" / "lc"
STARS = HERE / "pilot_stars.csv"
FLUXES = {"sap": "SAP_FLUX", "pdcsap": "PDCSAP_FLUX"}
N_MANY, N_FEW, P_MANY, N_SIGNALS, SEED = 100, 200, 13.7, 2, 139
MIN_SEP_DEG = 1.0  # no pilot star this close to a validation star


def _min_sep(ra, dec, ra2, dec2) -> np.ndarray:
    """Distance (deg) from each position to the nearest of a second list."""
    def xyz(a, d):
        a, d = np.radians(np.asarray(a, float)), np.radians(np.asarray(d, float))
        return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]
    return np.degrees(np.arccos(np.clip((xyz(ra, dec) @ xyz(ra2, dec2).T).max(1), -1, 1)))


def select() -> pd.DataFrame:
    """Freeze the sky split over the whole quiet-star list and draw the pilot stars from its train side."""
    q = pd.read_csv(DESIGN / "pool_snapshot_9c63225.csv.gz", low_memory=False)
    q = q[q.passed].reset_index(drop=True)
    cv = pd.read_csv(DESIGN / "coverage.csv.gz")
    cv = cv[cv.set.eq("pool")].reset_index(drop=True)  # same rows, same order (summaries.py)
    assert len(cv) == len(q) and np.allclose(cv.Tmag, q.Tmag, rtol=1e-3) and (cv.n_sec == q.n_sectors_used).all()
    q["p_max_ideal"] = cv.p_max
    pos = pd.read_csv(MAIN / "data/p102/candidates.csv.gz", usecols=["tic", "ra", "dec", "ecl_lon", "ecl_lat"]).drop_duplicates("tic")
    q = q.merge(pos, on="tic", how="left", validate="1:1")
    assert q.ecl_lon.notna().all()
    q["block"] = sp.block(q.ecl_lon, q.ecl_lat)
    q["side"] = q.block.map(sp.assign(q.block, q.p_max_ideal >= P_MANY))
    o = pd.read_csv(MAIN / "data/p102/bulk_checks/classes_all_v3_1.csv", low_memory=False)
    qlp = set(o.tic[o.pipeline.eq("qlp") & o.persistent.eq(True) & ~o.common_mode.eq(True)])
    v = pd.read_csv(ROOT / "datasets/tess_validation_v1.csv", usecols=["tic", "ra", "dec"])  # positions only, to keep away from them
    far = _min_sep(q.ra, q.dec, v.ra, v.dec) >= MIN_SEP_DEG
    ok = q.side.eq("train") & ~q.tic.isin(qlp) & far & ~q.tic.isin(set(v.tic))
    many = q.p_max_ideal >= P_MANY
    print("side shares", q.side.value_counts(normalize=True).round(3).to_dict(), "| eligible train stars", int(ok.sum()), "many-sector", int((ok & many).sum()))
    s = pd.concat([q[ok & many].sample(N_MANY, random_state=SEED).assign(group="many"), q[ok & ~many].sample(N_FEW, random_state=SEED).assign(group="few")])
    s = s[["tic", "Tmag", "n_sectors_used", "p_max_ideal", "block", "side", "group"]].sort_values("tic")
    s.to_csv(STARS, index=False, float_format="%.5g")
    return s


def read_star(tic: int, paths: list) -> None:
    """Both fluxes of one star, native cadence, loaded by tess_lc so masks match the pipeline's."""
    from astropy.io import fits
    from tess_lc import load_tess_sector
    out = {k: [] for k in FLUXES}
    for p in sorted(paths):
        with fits.open(p) as h:
            share = float(h[1].header.get("CROWDSAP") or 1.0)
        for k, col in FLUXES.items():
            s = load_tess_sector(p, flux_column=col)
            if s["time"].size:
                out[k].append(dict(t=np.asarray(s["time"], float), f=np.asarray(s["flux"], float) + 1.0, share=share, sector=s["sector"]))
    LC.mkdir(parents=True, exist_ok=True)
    tmp = LC / f"{tic}.tmp"
    with open(tmp, "wb") as fh:
        pickle.dump(out, fh, protocol=5)
    os.replace(tmp, LC / f"{tic}.pkl")


def read() -> None:
    if not DRIVE.exists():
        sys.exit("plug in the Data_Vault drive")
    i = pd.read_csv(DRIVE / "files_index.csv")
    i = i[i["product"].eq("spoc") & i.relpath.str.endswith("lc.fits") & i.status.isin(["done", "skipped"])].drop_duplicates(["tic", "sector"])
    todo = [t for t in pd.read_csv(STARS).tic if not (LC / f"{t}.pkl").exists()]
    for n, t in enumerate(todo, 1):
        read_star(int(t), [DRIVE / p for p in i[i.tic == t].relpath])
        if n % 50 == 0 or n == len(todo):
            print(f"read {n}/{len(todo)}", flush=True)


def _load(task):
    """Stand-in for scorecard._load: one injected (or untouched) light curve."""
    return task["loaded"]


def one(job) -> list:
    """All versions of one star in one flux: k = 0 untouched, k = 1.. injected with the same signals in both fluxes."""
    tic, group, flux, n_signals, run = job
    import build_feature_tables as bft
    import coverage as cov
    import evaluation as ev
    import inject as inj
    import scorecard as sc
    sc._load = _load
    d = pickle.load(open(LC / f"{tic}.pkl", "rb"))
    if not d["sap"] or not d["pdcsap"]:
        return [dict(star_id=f"q{tic}", error="no usable cadences")]
    t0 = min(s["t"][0] for k in FLUXES for s in d[k])
    for k in FLUXES:
        d[k] = sorted((dict(s, t=s["t"] - t0) for s in d[k]), key=lambda s: s["t"][0])
    tobs = np.unique(np.concatenate([s["t"] for k in FLUXES for s in d[k]]))
    p_max = float(cov.searchable_range(*inj.light_curve(d["sap"]))["p_max"])
    out = []
    shards = MAIN / "runs" / f"{run}_{flux}" / "shards"
    for k in range(n_signals + 1):
        sid = f"q{tic}_s{k}"
        if (shards / f"{sid}.pkl").exists():
            continue
        ctx = dict(noise_tic=tic, group=group, signal=k, p_max=p_max, is_rotator=k > 0, label_source="spoc_injection")
        P, pr, args = None, None, (None, None)
        if k:
            par, g, s = inj.make_signal(np.random.default_rng([SEED, tic, k]), p_max, tobs)
            ctx.update({f"inj_{a}": b for a, b in par.items()})
            P, pr, args = par["label_period"], (par["label_lo"], par["label_hi"]), (g, s)
        t, f = inj.light_curve(d[flux], *args, dilute=flux == "sap")
        secs = sorted({int(s["sector"]) for s in d[flux]})
        task = dict(star_id=sid, context=ctx, loaded=(sid, t, f, P, pr, dict(mission="TESS"), secs))
        out.append(bft.build_one_star(task, str(shards), sc.DEFAULT_PIPELINE_METHODS, ev.REL_TOL))
    return out


def build(n_workers: int) -> None:
    import build_feature_tables as bft
    s = pd.read_csv(STARS)
    for flux in FLUXES:
        out = MAIN / "runs" / f"p139_{flux}"
        (out / "shards").mkdir(parents=True, exist_ok=True)
        errs, n = [], 0
        with ProcessPoolExecutor(n_workers, initializer=determinism.init_worker) as ex:
            for r in ex.map(one, [(int(a), b, flux, N_SIGNALS, "p139") for a, b in zip(s.tic, s.group)], chunksize=4):
                n += len(r)
                errs += [x["error"] for x in r if x["error"]]
        print(flux, "built", n, "errors", len(errs), set(errs), "combined (stars, rows)", bft.combine(out), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("step", choices=["select", "read", "build"])
    ap.add_argument("--n-workers", type=int, default=2)
    a = ap.parse_args()
    if a.step == "build":
        build(a.n_workers)
    else:
        {"select": select, "read": read}[a.step]()
