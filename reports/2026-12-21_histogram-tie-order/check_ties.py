#!/usr/bin/env python3
"""Do ties at the top-10 cutoff explain the old-laptop vs new-machine candidate differences?

Reruns only the histogram method on dev_medium_clean_v2 (full year), flags stars whose 10th and 11th
candidates have equal support, and crosses that with the stars whose candidate pool changed.
"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "claude_files"), str(ROOT / "benchmarks")]
import determinism  # noqa: E402
determinism.pin_blas_threads()
import json  # noqa: E402
from concurrent.futures import ProcessPoolExecutor  # noqa: E402
import pandas as pd  # noqa: E402
import scorecard as sc  # noqa: E402
from guesses import guess_pairwise_histogram  # noqa: E402

TOP = 10


def cutoff_tie(path):
    """True if, in either ACF view, the 10th and 11th histogram candidates have equal support."""
    _, t, f, *_ = sc._load(dict(kind="fits", path=path, star_id=None, true_period=None, load_kwargs={}))
    for kw in ({}, {"max_lag_frac": sc.STAGE1_MAX_LAG_FRAC}):
        lags, acf = sc.compute_acf(t, f, **kw)[:2]
        c = [g.info["support_count"] for g in guess_pairwise_histogram(t, f, lags, acf, n_guesses=10**6)]
        if len(c) > TOP and c[TOP - 1] == c[TOP]:
            return True
    return False


def main():
    """Cross-tabulate cutoff ties against changed candidate pools; write data/tie_check.csv."""
    man = pd.read_csv(ROOT / "datasets/dev_medium_clean_v2.csv")
    rows = {n: {r["star_id"]: r for r in map(json.loads, open(ROOT / "runs" / n / "rows.jsonl"))}
            for n in ("v9_dmfy", "v9_arm64_dmfy")}
    with ProcessPoolExecutor(3, initializer=determinism.init_worker) as ex:
        ties = list(ex.map(cutoff_tie, [str(ROOT / "data/smarts_dev" / p) for p in man.path], chunksize=8))
    ids = [Path(p).name.removesuffix(".fits") for p in man.path]
    a, b = rows["v9_dmfy"], rows["v9_arm64_dmfy"]
    h = lambda r: r["methods"]["pairwise_histogram"]
    df = pd.DataFrame(dict(star_id=ids, cutoff_tie=ties,
                           pool_changed=[a[i]["n_pooled"] != b[i]["n_pooled"] for i in ids],
                           outcome_changed=[h(a[i])["outcome"] != h(b[i])["outcome"] for i in ids]))
    df.to_csv(Path(__file__).parent / "data/tie_check.csv", index=False)
    print(pd.crosstab(df.cutoff_tie, df.pool_changed)); print(pd.crosstab(df.cutoff_tie, df.outcome_changed))


if __name__ == "__main__":
    main()
