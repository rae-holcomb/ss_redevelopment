"""P96 rehearsal: the first 5 slow (P > 10 d, reachable) quick-dev stars of each of the 11 cells, at F146 17, 19, 21, scored in three
versions on the same seeds: romrot_v1c rotations mode, romrot_v1c days mode, and romrot_v1b (reference). 55 stars x 3 magnitudes =
165 star-seasons per version. Writes data/rehearsal.csv (one row per star-season per version)."""
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "claude_files"), str(ROOT / "benchmarks"), str(ROOT / "tools")]
import determinism  # noqa: E402

determinism.pin_blas_threads()
import argparse  # noqa: E402

import pandas as pd  # noqa: E402

import scorecard as sc  # noqa: E402

K = 5


def tasks_for(name):
    return sc.build_tasks(argparse.Namespace(synthetic=None, manifest=name))


if __name__ == "__main__":
    tasks, versions = [], {}
    for m in (17, 19, 21):
        days = tasks_for(f"romrot_quick_v1c_days_m{m}")
        seen, seeds = {}, []
        for t in days:
            c = (t["meta"]["stype"], t["meta"]["p_bin"])
            if seen.setdefault(c, 0) < K:
                seen[c] += 1
                seeds.append(t["star_id"][len("romrot1c-"):-1])
        keep = set(seeds)
        for ver, name, sfx in (("v1c_days", f"romrot_quick_v1c_days_m{m}", "d"), ("v1c_rotations", f"romrot_quick_v1c_m{m}", ""),
                               ("v1b", f"romrot_quick_v1b_m{m}", "")):
            for t in tasks_for(name):
                seed = t["star_id"].split("-")[1].rstrip("d")
                if seed in keep:
                    t["_version"] = ver
                    tasks.append(t)
    t0 = time.time()
    with ProcessPoolExecutor(3, initializer=determinism.init_worker) as ex:
        rows = list(ex.map(partial(sc.score_one_star, pipeline_methods=sc.DEFAULT_PIPELINE_METHODS, rel_tol=0.1), tasks))
    ps, _ = sc.flatten(rows)
    ps["version"] = [t["_version"] for t in tasks][: len(ps)] if len(ps) == len(tasks) else None
    ps.to_csv(HERE / "data" / "rehearsal.csv", index=False)
    w = time.time() - t0
    print(f"{len(ps)} star-seasons in {w:.0f} s at 3 workers; errors {ps.error.notna().sum()}; mean {ps.seconds.mean():.2f} s")
    print(ps.groupby(["version", "meta_f146"]).final_outcome.value_counts().unstack(fill_value=0))
