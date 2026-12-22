"""P112: star-sectors, cutout volume and download time of the pilot, from P107's measured per-sector figures.

Measured (P107 phase 1, Sec. 3; one stream, 50x50 pixels): 61 / 197 / 541 MB and 7.5 / 13.4 / 27.0 s per sector at 30 min / 10 min / 200 s.
Volume is proportional to the pixel count (5 float arrays per pixel and cadence), so 90x90 is 3.24 times 50x50. The 90x90 *time* is scaled the
same way and has not been measured: the server's fixed cost per request makes it an upper estimate.

CPU time per star-sector is left as NaN on purpose: P109 (coordinator) is measuring it. Fill ``CPU_S`` and rerun.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
MEASURED = pd.DataFrame(dict(mb=[61.0, 197.0, 541.0], s=[7.5, 13.4, 27.0]), index=["30min", "10min", "200s"])
NAN = float("nan")
CPU_S = {  # TODO(P109): real seconds per star-sector, one core, same three cutouts
    "unpopular": {"30min": NAN, "10min": NAN, "200s": NAN},
    "tglc": {"30min": NAN, "10min": NAN, "200s": NAN},
}


def price(manifest: pd.DataFrame) -> pd.DataFrame:
    """One row per era and cutout size, and totals (``era`` = all)."""
    n = manifest.groupby("era").n_sectors.sum().reindex(MEASURED.index).fillna(0)
    rows = []
    for size in (50, 90):
        k = size ** 2 / 50 ** 2
        for era in MEASURED.index:
            rows.append(dict(cutout=f"{size}x{size}", era=era, star_sectors=int(n[era]), gb=n[era] * MEASURED.mb[era] * k / 1e3,
                             minutes_1_stream=n[era] * MEASURED.s[era] * k / 60))
    d = pd.DataFrame(rows)
    tot = d.groupby("cutout", as_index=False)[["star_sectors", "gb", "minutes_1_stream"]].sum().assign(era="all")
    d = pd.concat([d, tot], ignore_index=True)
    d["minutes_5_streams"] = d.minutes_1_stream / 5
    return d


if __name__ == "__main__":
    t = price(pd.read_csv(ROOT / "datasets" / "proposed" / "p112_pilot_stars.csv"))
    if len(sys.argv) > 1:
        t.to_csv(sys.argv[1], index=False)
    print(t.round(1).to_string(index=False))
