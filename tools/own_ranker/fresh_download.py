"""Download the light curves of data/p147/files_plan.csv (P154; Rae approved 1.4 GB on 2026-12-22, then the last 49 judging stars, 0.14 GB).

Whole stars are taken up to MAX_BYTES, development set first, then judging stars in random order; the full list is 1.54 GB.
Two streams, `.part` then rename, present files skipped: rerun to resume. Usage: python tools/own_ranker/fresh_download.py
"""
import sys
from concurrent.futures import ProcessPoolExecutor

import fresh_select as fs  # sets the import paths
import pandas as pd

import download_tess_validation as dtv

MAX_BYTES = 1.55e9


def part(job) -> pd.DataFrame:
    n, p = job
    return dtv.download(p, fs.OUT, dtv.Log(fs.OUT / f"download_{n}.log"), fetch=dtv.astroquery_fetch)


if __name__ == "__main__":
    plan = pd.read_csv(fs.OUT / "files_plan.csv")
    stars = pd.read_csv(fs.HERE / "fresh_stars.csv")
    if set(plan.tic) != set(stars.tic) or (plan.size_bytes <= 0).any():
        sys.exit("the file list does not match the stars, or a size is missing")
    order = stars.sample(frac=1, random_state=fs.SEED).sort_values("set", kind="stable").tic  # "dev" sorts before "judge"
    total = plan.groupby("tic").size_bytes.sum().loc[order].cumsum()
    keep = total.index[total <= MAX_BYTES]
    print(f"{len(keep)} of {len(stars)} stars fit in {MAX_BYTES / 1e9} GB; waiting: {stars.loc[~stars.tic.isin(keep), "set"].value_counts().to_dict()}", flush=True)
    plan = plan[plan.tic.isin(keep)]
    (fs.OUT / "spoc").mkdir(exist_ok=True)
    tics = sorted(set(plan.tic))
    with ProcessPoolExecutor(2) as ex:
        r = pd.concat(list(ex.map(part, [(n, plan[plan.tic.isin(tics[n::2])].reset_index(drop=True)) for n in range(2)])))
    r = r.sort_values(["tic", "sector"])
    dtv.write_index(r, fs.OUT)
    print(r.status.value_counts().to_dict(), f"{sum((fs.OUT / p).stat().st_size for p in r.relpath if (fs.OUT / p).exists()) / 1e9:.2f} GB")
