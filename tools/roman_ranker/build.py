"""Roman ranker, step 1: training stars and their feature tables (PLAN.md).

    python tools/roman_ranker/build.py stars            # datasets/romrot_ranker_v0.csv (2,000 train + 1,000 validation stars) and the overlap check
    python tools/roman_ranker/build.py overlap          # only the overlap check
    python tools/roman_ranker/build.py tables train     # runs/roman_ranker_v0/tables/{train,validation}_m{17,19,21}/
    python tools/roman_ranker/build.py tables dev       # the same for the romrot_v2a dev stars; only after the frozen models are committed

Resumable: finished stars are skipped. Outputs go to the main checkout's runs/ ($ROMAN_RUNS overrides it).
$ROMAN_NOISE picks the noise source (noise.py) and $ROMAN_RANKER_NAME the output folder; run_all.sh sets both.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from functools import partial
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(HERE), str(ROOT / "claude_files"), str(ROOT / "tools"), str(ROOT / "benchmarks")]
import noise as nz  # noqa: E402  pins BLAS threads before numpy
import build_feature_tables as bft  # noqa: E402
import determinism  # noqa: E402
import make_romrot_v2a as v2a  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from preprocessing import clip_outliers  # noqa: E402

MANIFEST = ROOT / "datasets" / "romrot_ranker_v0.csv"
RUNS = Path(os.environ.get("ROMAN_RUNS", "/Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs"))
NAME = os.environ.get("ROMAN_RANKER_NAME", "roman_ranker_v0")   # another name keeps a rebuilt ranker apart from this one
OUT = RUNS / NAME
N_STARS = {"train": 2000, "validation": 1000}
MAGS = v2a.MAGS
DRAWN = ["P_eq", "shear", "minlat", "maxlat", "incl_deg", "decay_days", "spots_at_once", "rvar_u", "sigma_scatter"]


def star_args() -> list:
    return [(split, j, n) for split, n in N_STARS.items() for j in range(n)]


def overlap(new: pd.DataFrame, old: pd.DataFrame) -> dict:
    """How many new stars share an id, a seed or any drawn parameter value with the old ones, and with each other across splits."""
    a, b = new[new.eval_set == "train"], new[new.eval_set == "validation"]
    pairs = {"new vs romrot_v2a": (new, old), "train vs validation": (a, b)}
    return {k: dict(star_id=int(x.star_id.isin(y.star_id).sum()), seed=int(x.seed.isin(y.seed).sum()),
                    **{c: int(x[c].isin(y[c]).sum()) for c in DRAWN}) for k, (x, y) in pairs.items()}


def load_stars() -> pd.DataFrame:
    return pd.read_csv(MANIFEST, float_precision="round_trip")


def check_overlap(df: pd.DataFrame) -> dict:
    out = overlap(df, v2a.load())
    out["seed_ranges"] = {k: [int(g.seed.min()), int(g.seed.max()), len(g)] for k, g in pd.concat([df, v2a.load()]).groupby("eval_set")}
    print(json.dumps(out, indent=1))
    if any(v for k in ("new vs romrot_v2a", "train vs validation") for v in out[k].values()):
        raise SystemExit("OVERLAP: training stars share an id, seed or drawn value with another set")
    return out


# Optional steps before and in the period search (P161, P157; FIXES_PLAN.md). "none" is the pipeline as it is.
CLIPS = {"w5k5": dict(window=5, n_sigma=5.0), "w5k5iso": dict(window=5, n_sigma=5.0, isolated=True),
         "w5k4iso": dict(window=5, n_sigma=4.0, isolated=True), "w11k5": dict(window=11, n_sigma=5.0),
         **{f"near{k}": dict(method="neighbours", n_sigma=float(k)) for k in (3, 4, 5)}}
# The working setting for new Roman light curves: outlier removal on (Rae, 2026-12-22, accepting 13 more bad answers where the plan allowed 12).
# RE-EVALUATE ON REAL ROMAN DATA: the share and size of the outliers are guesses, and the gain depends on them. TESS and the pipeline defaults are unchanged.
WORKING_FIXES = "near5"
LONG = {"refine": dict(long_mode="refine"), "fine": dict(long_mode="fine"), "fineref": dict(long_mode="fine+refine")}


def parse_fixes(name: str) -> tuple:
    """(clip_outliers arguments or None, method_kwargs or None) of a name like "none", "w5k5iso", "refine" or "w5k5iso+refine"."""
    parts = [] if name == "none" else name.split("+")
    unknown = [p for p in parts if p not in CLIPS and p not in LONG]
    clip, long = [CLIPS[p] for p in parts if p in CLIPS], [LONG[p] for p in parts if p in LONG]
    if unknown or len(clip) > 1 or len(long) > 1:
        raise ValueError(f"cannot read the fixes {name!r}")
    return (clip[0] if clip else None), (dict(lombscargle=long[0]) if long else None)


def one_star(job: tuple, outdir: str, noise: str, fixes: str = WORKING_FIXES) -> dict:
    """Feature shard of one training light curve; the light curve is made here, in the worker. ``fixes="none"`` rebuilds the tables made before 2026-12-22."""
    row, f146 = job
    clip, method_kwargs = parse_fixes(fixes)
    lc = nz.light_curve(row, f146, noise)
    context = dict(noise_tic=int(row["seed"]), label_source="romrot_ranker")
    if clip is not None:
        lc.flux, removed = clip_outliers(lc.flux, **clip)
        context["n_clipped"] = int(removed.sum())
    lc.params["mission"] = bft.sc.ROMAN.name
    task = dict(kind="synthetic", lc=lc, star_id=lc.star_id, context=context)
    return bft.build_one_star(task, outdir, bft.sc.DEFAULT_PIPELINE_METHODS, bft.ev.REL_TOL, method_kwargs=method_kwargs)


def dev_star(task: dict, outdir: str) -> dict:
    """Feature shard of one romrot_v2a dev light curve, made by the scorecard's own loader."""
    task = dict(task, context=dict(noise_tic=int(task["row"]["seed"]), label_source="romrot_v2a"))
    return bft.build_one_star(task, outdir, bft.sc.DEFAULT_PIPELINE_METHODS, bft.ev.REL_TOL)


def run(jobs: list, sid, fn, outdir: Path, n_workers: int) -> None:
    from concurrent.futures import ProcessPoolExecutor
    (outdir / "shards").mkdir(parents=True, exist_ok=True)
    done = {p.stem for p in (outdir / "shards").glob("*.pkl")}
    todo, t0 = [j for j in jobs if sid(j) not in done], time.time()
    fn = partial(fn, outdir=str(outdir / "shards"))
    if n_workers <= 1:
        res = [fn(j) for j in todo]
    else:
        with ProcessPoolExecutor(n_workers, initializer=determinism.init_worker) as ex:
            res = list(ex.map(fn, todo, chunksize=4))
    bad = [r for r in res if r["error"]]
    n = bft.combine(outdir)
    print(f"{outdir.name}: {len(todo)} new light curves, {len(bad)} errors, {n[0]} stars, {n[1]} candidates, {(time.time() - t0) / 60:.1f} min", flush=True)
    if bad or n[0] != len(jobs):
        raise SystemExit(f"{outdir}: errors {bad[:3]}, or {n[0]} stars where {len(jobs)} were expected")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=["stars", "overlap", "tables"])
    ap.add_argument("which", nargs="?", choices=["train", "dev"])
    ap.add_argument("--n-workers", type=int, default=6)
    a = ap.parse_args(argv)
    if a.what == "stars":
        df = v2a.build(star_args(), a.n_workers, OUT / "stars_build.jsonl")
        tmp = Path(str(MANIFEST) + ".tmp")
        df.to_csv(tmp, index=False)
        tmp.replace(MANIFEST)
        print(f"wrote {len(df)} stars -> {MANIFEST}")
    if a.what in ("stars", "overlap"):
        OUT.mkdir(parents=True, exist_ok=True)
        (OUT / "overlap.json").write_text(json.dumps(check_overlap(load_stars()), indent=1))
        return 0
    if a.which == "dev":
        for name in ("romrot_v2a", "romrot_beyond_v2a"):
            for m in MAGS:
                run(bft.sc.build_romrot_tasks(f"{name}_m{m}"), lambda t: t["star_id"], dev_star, OUT / "tables" / f"{name}_m{m}", a.n_workers)
        return 0
    stars = load_stars()
    for split in N_STARS:
        rows = stars[stars.eval_set == split].to_dict("records")
        for m in MAGS:
            run([(r, m) for r in rows], lambda j: j[0]["star_id"], partial(one_star, noise=nz.TRAINING, fixes="none"), OUT / "tables" / f"{split}_m{m}", a.n_workers)
    return 0


if __name__ == "__main__":
    sys.exit(main())
