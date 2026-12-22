"""Download the Kepler-star light curves of data/p140/files_plan.csv (P140b; 1,087 files, 0.49 GB, approved by Rae 2026-12-22).

Two streams, `.part` then rename, present files skipped: rerun to resume. Stops above 1.5 GB in total. Usage: python tools/spoc_training/kepler_download.py
"""
import sys
from concurrent.futures import ProcessPoolExecutor

import kepler_stars as ks  # sets the import paths
import pandas as pd

import download_tess_validation as dtv

MAX_BYTES = 1.5e9


def part(job) -> pd.DataFrame:
    n, p = job

    def fetch(uri, dest):
        if sum(f.stat().st_size for f in (ks.OUT / "spoc").rglob("*") if f.is_file()) > MAX_BYTES:
            raise SystemExit("above the approved 1.5 GB: ask Rae before going on")
        dtv.astroquery_fetch(uri, dest)
    return dtv.download(p, ks.OUT, dtv.Log(ks.OUT / f"download_{n}.log"), fetch=fetch)


if __name__ == "__main__":
    plan = pd.read_csv(ks.OUT / "files_plan.csv")
    stars = pd.read_csv(ks.HERE / "kepler_stars.csv")
    if len(plan) != 1087 or set(plan.tic) != set(stars.tic) or plan.size_bytes.sum() > 0.6e9:
        sys.exit("the file list is not the one Rae approved")
    (ks.OUT / "spoc").mkdir(exist_ok=True)
    tics = sorted(set(plan.tic))
    with ProcessPoolExecutor(2) as ex:
        r = pd.concat(list(ex.map(part, [(n, plan[plan.tic.isin(tics[n::2])].reset_index(drop=True)) for n in range(2)])))
    r = r.sort_values(["tic", "sector"])
    dtv.write_index(r, ks.OUT)
    print(r.status.value_counts().to_dict(), f"{sum((ks.OUT / p).stat().st_size for p in r.relpath if (ks.OUT / p).exists()) / 1e9:.2f} GB")
