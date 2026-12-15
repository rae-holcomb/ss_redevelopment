"""Rehearsal for the romrot_v1b build (P85): the first 2 reachable dev stars of each cell plus 1 beyond-reach star per such cell, at
F146 17, 19 and 21, through the standard scorecard path. ~150 star-seasons. Writes data/rehearsal.csv. A plumbing check. Same stars (same seeds) as the v0 and v1 rehearsals, so the two compare star by star."""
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
import pandas as pd  # noqa: E402

import scorecard as sc  # noqa: E402

if __name__ == "__main__":
    tasks = []
    for m in (17, 19, 21):
        for name, k in ((f"romrot_quick_v1b_m{m}", 2), (f"romrot_beyond_v1b_m{m}", 1)):
            seen = {}
            for t in sc.build_tasks(__import__("argparse").Namespace(synthetic=None, manifest=name)):
                c = (t["meta"]["stype"], t["meta"]["p_bin"])
                if seen.setdefault(c, 0) < k:
                    seen[c] += 1
                    tasks.append(t)
    t0 = time.time()
    with ProcessPoolExecutor(3, initializer=determinism.init_worker) as ex:
        rows = list(ex.map(partial(sc.score_one_star, pipeline_methods=sc.DEFAULT_PIPELINE_METHODS, rel_tol=0.1), tasks))
    ps, _ = sc.flatten(rows)
    ps.to_csv(HERE / "data" / "rehearsal.csv", index=False)
    w = time.time() - t0
    print(f"{len(ps)} star-seasons in {w:.0f} s wall at 3 workers; errors {ps.error.notna().sum()}; "
          f"mean {ps.seconds.mean():.2f} s/star-season, max {ps.seconds.max():.2f}")
    print(ps.groupby("meta_f146").final_outcome.value_counts().unstack(fill_value=0))
    print(f"full reachable set, 3 magnitudes: {2300 * 3} runs ~ {2300 * 3 * w / len(ps) / 60:.0f} min; beyond: {400 * 3 * w / len(ps) / 60:.0f} min")
