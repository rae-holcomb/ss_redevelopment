#!/usr/bin/env python3
"""P117: download the multi-sector SPOC top-up stars (``spoc_list.py topup``) and prepare them for ``bulk_checks.py --topup``.

``pairs``: their catalogued variable neighbours (``nb_variables.pairs`` on the cached cones; Gaia archive for new ids) ->
``data/p113/topup/pairs.csv``. ``download``: their TESS-SPOC full-frame light-curve files (``*_lc.fits`` only; MAST also lists a
few multi-sector data-validation files under a sector number) -> ``/Volumes/Data_Vault/p113_spoc_topup``. One file at a time,
``.part`` then rename, present files skipped: rerun the same command to resume. Stops above ``--max-gb`` in total (Rae
approved about 6.4 GB on 2026-12-21).

Usage: python tools/quiet_stars/spoc_topup.py pairs
       python tools/quiet_stars/spoc_topup.py download [--max-gb 8]
"""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(REPO / "claude_files"), str(HERE), str(REPO / "tools")]
import spoc_list as sl  # noqa: E402

ROOT = Path("/Volumes/Data_Vault/p113_spoc_topup")
WORK = sl.DATA / "p113" / "topup"


def plan(products: pd.DataFrame, tics) -> tuple:
    """``(plan, n_not_lc)``: one row per light-curve file of ``tics``; files that are not light curves are left out."""
    o = products[products.provenance.eq("TESS-SPOC") & products.tic.isin(set(tics))].drop_duplicates("dataURL")
    lc = o.dataURL.str.endswith("_lc.fits")
    o, n_bad = o[lc], int((~lc).sum())
    fn = o.dataURL.str.split("/").str[-1]
    tic = o.tic.astype(int).astype(str)
    p = pd.DataFrame(dict(star_id="TIC" + tic, tic=o.tic.astype(int), product="spoc", sector=o.sector.astype(int), filename=fn,
                          relpath="spoc/TIC" + tic + "/" + fn, size_bytes=0, data_uri=o.dataURL))
    return p.sort_values(["tic", "sector"]).reset_index(drop=True), n_bad


def capped(fetch, max_bytes: float, start: float = 0.0):
    """``fetch`` that stops the whole run (``SystemExit``) once more than ``max_bytes`` are on disk."""
    total = start

    def f(uri, dest):
        nonlocal total
        if total > max_bytes:
            raise SystemExit(f"{total / 1e9:.1f} GB downloaded, above the approved limit: ask Rae before going on")
        fetch(uri, dest)
        total += dest.stat().st_size
    return f


def download(max_gb: float) -> int:
    import download_tess_validation as dtv
    dtv.check_mount(ROOT)
    t = pd.read_csv(sl.TOPUP_OUT)
    sl.check_not_validation(t.tic)
    p, n_bad = plan(pd.read_csv(sl.DATA / "p102" / "products_long.csv.gz"), t.tic)
    if shutil.disk_usage(ROOT.parent).free < 3 * max_gb * 1e9:
        sys.exit("not enough free space on the drive")
    ROOT.mkdir(exist_ok=True)
    log = dtv.Log(ROOT / "download.log")
    log(f"{len(p)} light-curve files for {p.tic.nunique()} stars ({n_bad} files that are not light curves left out); "
        f"expected {sum(sl.sector_mb([s]) for s in p.sector) / 1000:.2f} GB")
    have = sum(f.stat().st_size for f in (ROOT / r for r in p.relpath) if f.exists())
    res = dtv.download(p, ROOT, log, fetch=capped(dtv.astroquery_fetch, max_gb * 1e9, have))
    res["size_bytes"] = [(ROOT / r).stat().st_size if (ROOT / r).exists() else 0 for r in res.relpath]
    dtv.write_index(res, ROOT)
    log(f"done: {res.status.value_counts().to_dict()}, {res.size_bytes.sum() / 1e9:.2f} GB")
    return int(res.status.eq("failed").any())


def drop_self_pairs(p: pd.DataFrame, stars: pd.DataFrame) -> pd.DataFrame:
    """Drop Gaia pairs whose neighbour is the star itself (compared as floats: the tables store Gaia ids that way)."""
    own = p.tic.map(stars.set_index("tic").gaia_dr3)
    nb = pd.to_numeric(p.nb_id.where(p.source.eq("gaia")), errors="coerce").astype(float)
    return p[~nb.eq(own.astype(float))]


def pairs() -> int:
    import nb_variables as nb
    cand = pd.read_csv(sl.DATA / "p102" / "candidates.csv.gz", low_memory=False)
    WORK.mkdir(parents=True, exist_ok=True)
    cand = cand[cand.tic.isin(pd.read_csv(sl.TOPUP_OUT).tic)].copy()
    # the corrected Gaia matching (rematch_gaia.py), so that no star is counted as its own neighbour
    g = pd.read_csv(sl.DATA / "p102" / "gaia_rematch.csv.gz", low_memory=False).drop_duplicates("tic").set_index("tic")
    cand["gaia_dr3"] = cand.tic.map(g.gaia_dr3).values
    cand.to_csv(WORK / "stars.csv", index=False)
    nb.BULK_ROOT = nb.WORK = WORK
    p = drop_self_pairs(nb.pairs(), cand)
    p.to_csv(WORK / "pairs.csv", index=False)
    print(f"{len(p)} pairs kept for {p.tic.nunique()} stars")
    return 0


def load() -> tuple:
    """``(stars, index, pairs)`` in the shape ``bulk_checks.main`` uses; file paths are absolute, ``restore_weight`` is NaN
    (``spoc_list.py`` gives every star a ``sky_weight``)."""
    s = pd.read_csv(WORK / "stars.csv", low_memory=False).assign(restore_weight=float("nan"), cov_stratum="")
    i = pd.read_csv(ROOT / "files_index.csv")
    i = i[i.status.isin(["done", "skipped"])]
    i["relpath"] = [str(ROOT / r) for r in i.relpath]
    return s, i, pd.read_csv(WORK / "pairs.csv", dtype={"nb_id": str})


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=["pairs", "download"])
    ap.add_argument("--max-gb", type=float, default=8.0)
    a = ap.parse_args(argv)
    return pairs() if a.cmd == "pairs" else download(a.max_gb)


if __name__ == "__main__":
    raise SystemExit(main())
