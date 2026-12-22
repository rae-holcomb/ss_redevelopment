"""P112: star-sectors, cutout volume and download time of the pilot, from P107's measured per-sector figures.

Measured (P107 phase 1, Sec. 3; one stream, 50x50 pixels): 61 / 197 / 541 MB and 7.5 / 13.4 / 27.0 s per sector at 30 min / 10 min / 200 s.
Volume is proportional to the pixel count (5 float arrays per pixel and cadence), so 90x90 is 3.24 times 50x50. The 90x90 *time* is scaled the
same way and has not been measured: the server's fixed cost per request makes it an upper estimate.

CPU time per star-sector (P109, one star, one core, 50x50 cutouts; ``reports/2026-12-21_p109-lc-timings/data/timings.csv``). ``unpopular`` is one run per
star; its polynomial term was not timed. TGLC models the whole field, so its cost is per field and is the same for one star or many: "alone" uses the rate
of the run that had the machine to itself (S24, 79 ms per image) in every era, "6 workers" the CPU measured when six ran at once (about twice as
much per image; S24 was not run that way, so its rate is the mean of the other two). TGLC at 90x90 has not been timed and stays out of the table.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
MEASURED = pd.DataFrame(dict(mb=[61.0, 197.0, 541.0], s=[7.5, 13.4, 27.0]), index=["30min", "10min", "200s"])
TIMINGS = ROOT / "reports" / "2026-12-21_p109-lc-timings" / "data" / "timings.csv"


def cpu_seconds() -> pd.DataFrame:
    """CPU seconds per star-sector: one row per tool, one column per era."""
    t = pd.read_csv(TIMINGS).set_index(pd.Index(["30min", "10min", "200s"]))  # sectors 24, 40, 57
    ms = t.tglc_ms_per_cadence
    return pd.DataFrame({"unpopular, 1 pixel (TARS settings)": t.unpopular_1px, "unpopular, 3x3 pixels": t.unpopular_3x3,
                         "TGLC 50x50, alone": t.n_fits * ms["30min"] / 1e3,
                         "TGLC 50x50, 6 workers": t.n_fits * ms.where(ms.index != "30min", ms[["10min", "200s"]].mean()) / 1e3}).T


def cpu_price(manifest: pd.DataFrame) -> pd.DataFrame:
    """CPU hours of the whole pilot per tool, one field per star; ``hours_6_workers`` assumes perfect sharing over six workers."""
    n = manifest.groupby("era").n_sectors.sum().reindex(MEASURED.index).fillna(0)
    c = cpu_seconds()
    h = (c * n).sum(axis=1) / 3600
    return c.add_prefix("s_").assign(cpu_hours=h, hours_6_workers=h / 6).rename_axis("tool").reset_index()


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
    m = pd.read_csv(ROOT / "datasets" / "proposed" / "p112_pilot_stars.csv")
    t, c = price(m), cpu_price(m)
    if len(sys.argv) > 1:
        t.to_csv(sys.argv[1], index=False)
        c.to_csv(Path(sys.argv[1]).with_name("price_cpu.csv"), index=False)
    print(t.round(1).to_string(index=False))
    print(c.round(2).to_string(index=False))
