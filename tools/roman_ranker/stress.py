"""Roman ranker on less ideal noise (P158, NOISE_PLAN.md): tables, retraining, limits, and one judging run.

    python tools/roman_ranker/stress.py validate            # validation stars with every noise condition (18 x 3,000 light curves)
    python tools/roman_ranker/stress.py train               # mixed-noise tables for the training and validation stars
    python tools/roman_ranker/stress.py fit                 # 5 seeds, then limits -> frozen_roman_ranker_noise_v0.json (commit before judging)
    python tools/roman_ranker/stress.py judge               # romrot_v2a and beyond with combined_mid, once
    python tools/roman_ranker/stress.py answers             # both rankers on every validation condition -> answers_validation.csv.gz

Resumable: finished light curves are skipped. Everything is written to runs/roman_ranker_noise_v0; runs/roman_ranker_v0 is only read.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from functools import partial
from pathlib import Path

os.environ["ROMAN_RANKER_NAME"], os.environ["ROMAN_NOISE"] = "roman_ranker_noise_v0", "mixed_v0"
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import train as tr  # noqa: E402  pins BLAS threads before numpy
import judge as jd  # noqa: E402
import noise as nz  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

bd = tr.bd
OLD, NEW = bd.RUNS / "roman_ranker_v0", bd.OUT
CONDITIONS = [f"{k}_{lev}" for k in (*nz.TYPES, "combined") for lev in nz.LEVEL_NAMES]
JUDGE_NOISE, STRICT_BAD, RULE = "combined_mid", 36, "as_now"
KEEP = dict(index=False, float_format="%.9g", compression=dict(method="gzip", mtime=0))


def tables(condition: str, rows: pd.DataFrame, name: str, n_workers: int) -> None:
    for m in bd.MAGS:
        bd.run([(r, m) for r in rows.to_dict("records")], lambda j: j[0]["star_id"], partial(bd.one_star, noise=condition, fixes="none"),
               NEW / "tables" / condition / f"{name}_m{m}", n_workers)


def stars(split: str) -> pd.DataFrame:
    d = bd.v2a.load() if split == "dev" else bd.load_stars()
    return d[d.eval_set == split]


def load(condition: str, split: str) -> tuple:
    """Candidates and light curves of one condition; the white validation tables are the ones the frozen ranker was fixed on."""
    where = {"white_v0": str(OLD / "tables" / split), "mixed_v0": split}.get(condition, f"{condition}/{split}")
    return tr.load([where], stars(split))


def rankers() -> dict:
    """name -> (models per seed, columns, {limit name: value} of the average, {seed: limits})."""
    out = {}
    for name, root, f in (("frozen", OLD, HERE / "frozen.json"), ("retrained", NEW, tr.FROZEN)):
        if not f.exists():
            continue
        fz = json.loads(f.read_text())
        tr.OUT = root
        files = sorted(p for k in fz["seeds"] for p in tr.folder(fz["rule"], 2000, k).glob("*_f*.json"))
        assert hashlib.sha256(b"".join(p.read_bytes() for p in files)).hexdigest() == fz["models_sha256"], f"{name}: models differ from the frozen ones"
        out[name] = ([tr.load_models(fz["rule"], 2000, k) for k in fz["seeds"]], fz["columns"], fz["limits"])
    tr.OUT = NEW
    return out


def apply_all(condition: str, split: str, R: dict) -> pd.DataFrame:
    """One row per light curve x ranker x (average or seed): choice, confidence, and whether each limit reports it."""
    c, s = load(condition, split)
    have = c[c.relevance >= 1].groupby("star_id").size()
    out = []
    for name, (models, cols, lim) in R.items():
        for who, ms in [("working", models)] + [(f"seed{k}", [m]) for k, m in enumerate(models)]:
            t = tr.answers(ms, c, s, cols)
            t["ranker"], t["who"], t["condition"], t["right_in_list"] = name, who, condition, t.star_id.isin(have.index)
            for k in ("main", "strict"):
                t[f"told_{k}"] = t.conf > lim[who].get(k, lim[who]["main"])
            out.append(t)
    return pd.concat(out, ignore_index=True)


def fit(n_workers: int) -> None:
    tr.fit_all([(RULE, 2000, k) for k in tr.SEEDS], n_workers)
    (NEW / "choice.json").write_text(json.dumps(dict(chosen=RULE, why="fixed in NOISE_PLAN.md, not chosen again")))
    tr.freeze()
    fz = json.loads(tr.FROZEN.read_text())
    for who in fz["limits"]:
        t = pd.read_csv(NEW / "validation_working.csv.gz") if who == "working" else tr.validation(RULE, 2000, int(who[4:]))
        fz["limits"][who]["strict"] = tr.limit_for_bad(t.conf, t.bad_if_told, STRICT_BAD)
    tr.FROZEN.write_text(json.dumps(fz, indent=1))
    print(json.dumps(fz["limits"], indent=1))


def _validation(condition: str) -> pd.DataFrame:
    return apply_all(condition, "validation", rankers())


def answers_validation(n_workers: int) -> None:
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(n_workers, initializer=tr.determinism.init_worker) as ex:
        d = pd.concat(ex.map(_validation, ["white_v0", "mixed_v0", *CONDITIONS]), ignore_index=True)
    d.to_csv(NEW / "answers_validation.csv.gz", **KEEP)
    print(len(d), "rows")


def judge(n_workers: int) -> None:
    R = rankers()
    assert set(R) == {"frozen", "retrained"}
    tables(JUDGE_NOISE, stars("dev"), "dev", n_workers)
    d = apply_all(JUDGE_NOISE, "dev", R)
    assert d.star_id.nunique() == 9000
    d.to_csv(NEW / "answers_dev.csv.gz", **KEEP)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=["validate", "train", "fit", "answers", "judge"])
    ap.add_argument("--only", nargs="*", default=CONDITIONS)
    ap.add_argument("--n-workers", type=int, default=6)
    a = ap.parse_args(argv)
    if a.what == "validate":
        for c in a.only:
            print(c, flush=True)
            tables(c, stars("validation"), "validation", a.n_workers)
    elif a.what == "train":
        return bd.main(["tables", "train", "--n-workers", str(a.n_workers)])
    elif a.what == "fit":
        fit(a.n_workers)
    elif a.what == "answers":
        answers_validation(a.n_workers)
    else:
        judge(a.n_workers)
    return 0


if __name__ == "__main__":
    sys.exit(main())
