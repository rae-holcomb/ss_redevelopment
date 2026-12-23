"""Outlier removal and better long periods for the Roman ranker (P161, P157; FIXES_PLAN.md): tables, retraining, limits, one judging run.

    python tools/roman_ranker/fixes.py tables --arms near4 refine --conditions white_v0 outliers_mid     # validation stars
    python tools/roman_ranker/fixes.py train --arms near4+refine       # mixed-noise tables, 5 seeds, limits -> frozen_fixes_v0_<arm>.json
    python tools/roman_ranker/fixes.py answers                           # every ranker on every validation table there is
    python tools/roman_ranker/fixes.py stars                             # datasets/romrot_ranker_test_v1.csv: 3,000 new stars, overlap check
    python tools/roman_ranker/fixes.py unseen --arms none near4+refine   # pulsators, binaries and very fast rotators, white noise
    python tools/roman_ranker/fixes.py seconds --arms none refine        # time per light curve, on a quiet machine
    python tools/roman_ranker/fixes.py judge --arms none near4 refine near4+refine    # once, after the models are committed

An arm is the name of its fixes ("none", "near4", "refine", "near4+refine"; build.py lists them). Resumable: finished light curves are
skipped. All output is in runs/roman_ranker_fixes_v0/<arm>/; the two earlier rankers' folders are only read. Shards are deleted once combined.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
os.environ.setdefault("ROMAN_NOISE", "mixed_v0")
import train as tr  # noqa: E402  pins BLAS threads before numpy
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

bd, nz, ev = tr.bd, tr.nz, tr.ev
WHITE, WORKING, OUT = bd.RUNS / "roman_ranker_v0", bd.RUNS / "roman_ranker_noise_v0", bd.RUNS / "roman_ranker_fixes_v0"
WORKING_FROZEN = HERE / "frozen_roman_ranker_noise_v0.json"
TEST_STARS, N_TEST = bd.ROOT / "datasets" / "romrot_ranker_test_v1.csv", 3000
STRICT_BAD, RULE, MIXED = 36, "as_now", "mixed_v0"
KEEP = dict(index=False, float_format="%.9g", compression=dict(method="gzip", mtime=0))


def stars(split: str) -> pd.DataFrame:
    if split == "ranker_test":
        return pd.read_csv(TEST_STARS, float_precision="round_trip")
    d = bd.load_stars()
    return d[d.eval_set == split]


# --- tables ---------------------------------------------------------------------------------------------------------
def where(arm: str, condition: str, split: str) -> Path:
    """Folder prefix of one table (without ``_m<mag>``). Tables without fixes on validation stars exist already and are read in place."""
    if arm == "none" and split != "ranker_test":
        return WHITE / "tables" / split if condition == "white_v0" else WORKING / "tables" / ("" if condition == MIXED else condition) / split
    return OUT / arm / "tables" / ("" if condition == MIXED else condition) / split      # mixed_v0 where train.py looks for it


def folder(arm, condition, split, m) -> Path:
    p = where(arm, condition, split)
    return p.with_name(f"{p.name}_m{m}")


def _shard(job: tuple) -> dict:
    row, m, condition, arm, d = job
    return bd.one_star((row, m), d, condition, arm)


def _combine(d: str) -> tuple:
    n = bd.bft.combine(Path(d))
    e = pd.read_csv(Path(d) / "stars.csv.gz", usecols=["error"]).error.notna().sum()
    return d, n[0], int(e)


def tables(todo: list, n_workers: int) -> None:
    """``todo``: (arm, condition, split) triples. One pool for all of them; finished folders and light curves are skipped."""
    t0, jobs, dirs = time.time(), [], {}
    for arm, condition, split in todo:
        bd.parse_fixes(arm)
        rows = stars(split).to_dict("records")
        for m in bd.MAGS:
            d = folder(arm, condition, split, m)
            if (d / "stars.csv.gz").exists() and not (d / "shards").exists():
                continue
            assert OUT in d.parents, f"{d} would be written outside {OUT}"
            (d / "shards").mkdir(parents=True, exist_ok=True)
            done = {p.stem for p in (d / "shards").glob("*.pkl")}
            jobs += [(r, m, condition, arm, str(d / "shards")) for r in rows if r["star_id"] not in done]
            dirs[str(d)] = len(rows)
    print(f"{len(jobs)} light curves in {len(dirs)} tables", flush=True)
    if not dirs:
        return
    with ProcessPoolExecutor(n_workers, initializer=tr.determinism.init_worker) as ex:
        bad = [r for r in ex.map(_shard, jobs, chunksize=8) if r["error"]]
        if bad:
            raise SystemExit(f"{len(bad)} errors, e.g. {bad[:3]}")
        print(f"measured, {(time.time() - t0) / 60:.1f} min", flush=True)
        for d, n, e in ex.map(_combine, dirs):
            if n != dirs[d] or e:
                raise SystemExit(f"{d}: {n} stars where {dirs[d]} were expected, {e} errors")
            shutil.rmtree(Path(d) / "shards")
    print(f"done, {(time.time() - t0) / 60:.1f} min", flush=True)


def load(arm: str, condition: str, split: str) -> tuple:
    return tr.load([str(where(arm, condition, split))], stars(split))


# --- rankers --------------------------------------------------------------------------------------------------------
def frozen_file(arm: str) -> Path:
    return HERE / f"frozen_fixes_v0_{arm}.json"


def rankers() -> dict:
    """name -> (models per seed, columns, {average or seed: strict limit}). "frozen" is the working ranker; "retrained" ones are named by their arm."""
    out = {}
    for name, root, f in [("frozen", WORKING, WORKING_FROZEN)] + [(p.stem[len("frozen_fixes_v0_"):], None, p) for p in sorted(HERE.glob("frozen_fixes_v0_*.json"))]:
        fz = json.loads(f.read_text())
        tr.OUT = root or OUT / name
        files = sorted(p for k in fz["seeds"] for p in tr.folder(fz["rule"], 2000, k).glob("*_f*.json"))
        assert hashlib.sha256(b"".join(p.read_bytes() for p in files)).hexdigest() == fz["models_sha256"], f"{name}: models differ from the frozen ones"
        out[name] = ([tr.load_models(fz["rule"], 2000, k) for k in fz["seeds"]], fz["columns"], {w: x["strict"] for w, x in fz["limits"].items()})
    return out


def _fit_job(job: tuple) -> str:
    arm, k = job
    tr.OUT = OUT / arm
    return tr._job((RULE, 2000, k))


def _pickle_tables(arm: str) -> None:
    tr.OUT = OUT / arm
    tr.training_tables()


def train(arms: list, n_workers: int) -> None:
    """Five seeds per arm on its own mixed-noise tables, then the strict limit (at most 36 bad answers on its validation light curves)."""
    assert nz.TRAINING == MIXED
    tables([(a, MIXED, s) for a in arms for s in bd.N_STARS], n_workers)
    with ProcessPoolExecutor(min(n_workers, max(len(arms), 1)), initializer=tr.determinism.init_worker) as ex:
        list(ex.map(_pickle_tables, arms))
    with ProcessPoolExecutor(n_workers, initializer=tr.determinism.init_worker) as ex:
        print(list(ex.map(_fit_job, [(a, k) for a in arms for k in tr.SEEDS])), flush=True)
    for a in arms:
        tr.OUT, tr.FROZEN = OUT / a, frozen_file(a)
        (tr.OUT / "choice.json").write_text(json.dumps(dict(chosen=RULE, why="fixed in FIXES_PLAN.md, not chosen again")))
        tr.freeze()
        fz = json.loads(tr.FROZEN.read_text())
        for w in fz["limits"]:
            t = pd.read_csv(tr.OUT / "validation_working.csv.gz") if w == "working" else tr.validation(RULE, 2000, int(w[4:]))
            fz["limits"][w]["strict"] = tr.limit_for_bad(t.conf, t.bad_if_told, STRICT_BAD)
        fz["fixes"] = a
        tr.FROZEN.write_text(json.dumps(fz, indent=1))
        (tr.OUT / "train_tables.pkl").unlink()      # about 190 MB, rebuilt from the tables if needed


# --- answers --------------------------------------------------------------------------------------------------------
def apply_all(arm: str, condition: str, split: str, R: dict) -> pd.DataFrame:
    """One row per light curve x ranker x (average or seed). The working ranker sees every arm, a retrained one its own."""
    c, s = load(arm, condition, split)
    have = set(c.star_id[c.relevance >= 1])
    out = []
    for name, (models, cols, lim) in R.items():
        if name not in ("frozen", arm):
            continue
        for who, ms in [("working", models)] + [(f"seed{k}", [m]) for k, m in enumerate(models)]:
            t = tr.answers(ms, c, s, cols)
            out.append(t.assign(arm=arm, ranker="frozen" if name == "frozen" else "retrained", who=who, condition=condition,
                                right_in_list=t.star_id.isin(have), told=t.conf > lim[who]))
    return pd.concat(out, ignore_index=True)


def _answers(job: tuple) -> pd.DataFrame:
    return apply_all(*job, rankers())


def ready(split: str, conditions=("white_v0", MIXED, *(c for c in nz.SOURCES if c not in ("white_v0", MIXED)))) -> list:
    arms = ["none"] + sorted(p.parent.name for p in OUT.glob("*/tables"))
    return [(a, c, split) for a in dict.fromkeys(arms) for c in conditions
            if all((folder(a, c, split, m) / "stars.csv.gz").exists() and not (a != "none" and (folder(a, c, split, m) / "shards").exists()) for m in bd.MAGS)]


def answers(split: str, n_workers: int) -> None:
    jobs = ready(split)
    with ProcessPoolExecutor(n_workers, initializer=tr.determinism.init_worker) as ex:
        d = pd.concat(ex.map(_answers, jobs), ignore_index=True)
    d.to_csv(OUT / f"answers_{split}.csv.gz", **KEEP)
    print(f"{split}: {len(jobs)} tables, {len(d)} rows")


# --- new test stars -------------------------------------------------------------------------------------------------
def overlap() -> dict:
    """Shared ids, seeds and drawn values between the new test stars and every star used before with this recipe."""
    import unseen as un
    new, sm = stars("ranker_test"), pd.DataFrame(dict(seed=[un.SEED_SIM + 1000 * k + j for k in range(len(un.SIM)) for j in range(un.N_SIM)]))
    keep = dict(bd.v2a.SEED), bd.v2a.P_RANGE
    bd.v2a.P_RANGE, bd.v2a.SEED = (0.03, 0.1), dict(keep[0], fast=un.SEED_FAST)
    fast = pd.DataFrame([bd.v2a.draw_row("fast", j, un.N_FAST) for j in range(un.N_FAST)])
    bd.v2a.SEED, bd.v2a.P_RANGE = keep
    old = {"romrot_v2a (dev and holdout)": bd.v2a.load(), "ranker training and validation": bd.load_stars(), "fast rotators of P158": fast}
    out = {k: dict(n=len(o), star_id=int(new.star_id.isin(o.star_id).sum()), seed=int(new.seed.isin(o.seed).sum()),
                   **{c: int(new[c].isin(o[c]).sum()) for c in bd.DRAWN}) for k, o in old.items()}
    out["simulated shapes of P158"] = dict(n=len(sm), seed=int(new.seed.isin(sm.seed).sum()))
    out["new stars"] = dict(n=len(new), unique_ids=int(new.star_id.nunique()), seeds=[int(new.seed.min()), int(new.seed.max())])
    if any(v for k, d in out.items() if k != "new stars" for c, v in d.items() if c != "n"):
        raise SystemExit(f"OVERLAP: {json.dumps(out, indent=1)}")
    return out


def build_stars(n_workers: int) -> None:
    df = bd.v2a.build([("ranker_test", j, N_TEST) for j in range(N_TEST)], n_workers, OUT / "test_stars_build.jsonl")
    tmp = Path(str(TEST_STARS) + ".tmp")
    df.to_csv(tmp, index=False)
    tmp.replace(TEST_STARS)
    o = overlap()
    (OUT / "overlap.json").write_text(json.dumps(o, indent=1))
    print(json.dumps(o, indent=1))


# --- star types the ranker has never seen, and time per star --------------------------------------------------------
def _unseen_shard(job: tuple) -> dict:
    """One simulated pulsator, binary or very fast rotator of unseen.py, white noise, through one arm's search."""
    import unseen as un
    kind, x, m, arm, d = job
    if kind == "fast rotator":
        lc = nz.light_curve(x, m, "white_v0")
        lc.star_id += f"-m{m}"
        lc.params["mission"] = bd.bft.sc.ROMAN.name
        task = dict(kind="synthetic", lc=lc, star_id=lc.star_id, context=dict(noise_tic=int(x["seed"]), label_source="unseen", kind=kind, mag=m))
    else:
        task = un.sim_task(kind, x, m)
    clip, kw = bd.parse_fixes(arm)
    if clip:
        task["lc"].flux, gone = bd.clip_outliers(task["lc"].flux, **clip)
        task["context"]["n_clipped"] = int(gone.sum())
    return bd.bft.build_one_star(task, d, bd.bft.sc.DEFAULT_PIPELINE_METHODS, ev.REL_TOL, method_kwargs=kw)


def unseen_types(arms: list, n_workers: int) -> None:
    import unseen as un
    out, R = [], rankers()
    with ProcessPoolExecutor(n_workers, initializer=tr.determinism.init_worker) as ex:
        fast = list(ex.map(un.fast_row, range(un.N_FAST)))
        for arm in arms:
            d = OUT / arm / "tables" / "unseen_types"
            (d / "shards").mkdir(parents=True, exist_ok=True)
            jobs = [(k, j, m, arm, str(d / "shards")) for k in un.SIM for j in range(un.N_SIM) for m in bd.MAGS]
            jobs += [("fast rotator", r, m, arm, str(d / "shards")) for r in fast for m in bd.MAGS]
            assert not [r for r in ex.map(_unseen_shard, jobs, chunksize=8) if r["error"]]
            bd.bft.combine(d)
            c, s = tr.rm.load_table(str(d))
            shutil.rmtree(d)
            c, s = c.sort_values(["star_id", "cand_index"], kind="mergesort").reset_index(drop=True), s.sort_values("star_id").reset_index(drop=True)
            s["base"], s["snr"], s["decay_rot"] = s.star_id, np.inf, np.nan
            for name in ("frozen", arm):
                if name in R:
                    models, cols, lim = R[name]
                    t = tr.answers(models, c, s, cols).assign(arm=arm, ranker="frozen" if name == "frozen" else "retrained", kind=s.set_index("star_id").kind.loc[s.star_id].to_numpy())
                    t["told"] = t.conf > lim["working"]
                    t["n_clipped"] = s.set_index("star_id").reindex(t.star_id).get("n_clipped", pd.Series(0, index=t.star_id)).to_numpy()
                    out.append(t)
    pd.concat(out, ignore_index=True).to_csv(OUT / "answers_unseen.csv.gz", **KEEP)


def seconds(arms: list, n: int = 40, repeats: int = 3) -> None:
    """Time per light curve, one process, arms interleaved; the fastest of ``repeats`` runs. For a quiet machine."""
    import tempfile
    rows, out = stars("validation").sample(n, random_state=1).to_dict("records"), []
    with tempfile.TemporaryDirectory() as d:
        for r in rows:
            lc_time = []
            for _ in range(repeats):
                for a in arms:
                    t0 = time.perf_counter()
                    bd.one_star((r, 19), d, "outliers_mid", a)
                    lc_time.append((a, time.perf_counter() - t0))
            out += [dict(star_id=r["star_id"], arm=a, seconds=min(x for b, x in lc_time if b == a)) for a in arms]
    pd.DataFrame(out).to_csv(OUT / "seconds.csv", index=False)
    print(pd.DataFrame(out).groupby("arm").seconds.agg(["mean", "median"]))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=["tables", "train", "answers", "stars", "judge", "unseen", "seconds"])
    ap.add_argument("--arms", nargs="+", default=[])
    ap.add_argument("--conditions", nargs="+", default=["white_v0"])
    ap.add_argument("--n-workers", type=int, default=6)
    a = ap.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    if a.what == "tables":
        tables([(x, c, "validation") for x in a.arms for c in a.conditions], a.n_workers)
    elif a.what == "train":
        train(a.arms, a.n_workers)
    elif a.what == "answers":
        answers("validation", a.n_workers)
    elif a.what == "unseen":
        unseen_types(a.arms, a.n_workers)
    elif a.what == "seconds":
        seconds(a.arms)
    elif a.what == "stars":
        build_stars(a.n_workers)
    else:
        assert not (OUT / "answers_ranker_test.csv.gz").exists(), "the test stars were judged already"
        tables([(x, c, "ranker_test") for x in a.arms for c in a.conditions], a.n_workers)
        answers("ranker_test", a.n_workers)
    return 0


if __name__ == "__main__":
    sys.exit(main())
