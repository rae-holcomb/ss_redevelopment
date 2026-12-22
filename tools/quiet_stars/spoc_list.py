#!/usr/bin/env python3
"""P113: the SPOC-only quiet-star list, and candidates to top it up with multi-sector stars.

``list``: ``bulk_checks.py --all --pipeline spoc`` output -> ``datasets/proposed/p113_spoc_quiet_stars.csv.gz``, one row per
star with a TESS-SPOC full-frame light curve (summary statistics only). ``passed`` = ``quiet`` or
``systematic_common_mode`` (P102's kept classes). ``in_pool`` applies P102's common-mode cap (at most 1/3 of a coverage
stratum, 1/2 in ``cvz_multiyear`` and ``single_year_multi_200s``; same seed) to the strata of the **SPOC** sectors, and
``pool_weight`` rescales ``restore_weight`` per stratum as in P102.

``topup``: stars of the P102 catalogue sample (``data/p102/candidates.csv.gz``) that were never downloaded, are not
catalogue variables and have at least ``--min-sectors`` SPOC sectors -> ``datasets/proposed/p113_spoc_topup_candidates.csv``,
with the expected download size and time for several cuts (``--sizes``). Metadata only: downloads nothing.

Both refuse to write a star of ``datasets/tess_validation_v1.csv``.

Usage: python tools/quiet_stars/spoc_list.py list
       python tools/quiet_stars/spoc_list.py topup [--min-sectors 4] [--sizes CSV]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "claude_files"))
sys.path.insert(0, str(HERE))
import catalogs as cat  # noqa: E402
import noise_pool as npl  # noqa: E402

DATA = cat.main_checkout() / "data"
PROPOSED = REPO / "datasets" / "proposed"
LIST_OUT = PROPOSED / "p113_spoc_quiet_stars.csv.gz"
TOPUP_OUT = PROPOSED / "p113_spoc_topup_candidates.csv"
KEEP = ["quiet", "systematic_common_mode"]
#: P102's common-mode cap (reports/2026-12-16_p102-quiet-stars/make_figures.py)
CM_MAX_SHARE = {"default": 1 / 3, "cvz_multiyear": 0.5, "single_year_multi_200s": 0.5}
CM_SEED = 102
LIST_COLS = ["tic", "cone", "cell", "Tmag", "cov_stratum", "cov_stratum_any", "restore_weight", "catalog_class",
             "catalog_reasons", "primary", "n_sectors_used", "sectors", "cadences", "lc_class", "lc_reasons",
             "persistent", "P_persist", "snr_persist", "amp_persist", "n_segments", "n_seg_above", "common_mode",
             "frac_sharing", "cm_nb_source", "n_nb_spoc", "n_nb", "noise_common_mode", "n_sectors_noise_shared",
             "excess_rms", "nb_leak", "nb_leak_id", "nb_leak_period", "nb_leak_frac", "sap_persistent", "sap_P_persist",
             "bls_depth_snr", "bls_dip_to_bump", "bls_period", "flare_rate_per_day", "class_v3_1", "pipeline_v3_1",
             "in_pool_v3_1", "passed", "in_pool", "pool_weight"]
#: mean TESS-SPOC file size (MB) by FFI cadence, over the 11,507 files on the drive, and the P102 pilot's download speed
FILE_MB = {1800: 0.155, 600: 0.404, 200: 1.168}
MB_PER_S, S_PER_FILE = 1.7, 0.27


def check_not_validation(tics) -> None:
    v = pd.read_csv(REPO / "datasets" / "tess_validation_v1.csv", usecols=["tic"]).tic
    n = len(set(pd.to_numeric(v, errors="coerce").dropna().astype(int)) & {int(t) for t in tics})
    if n:
        raise ValueError(f"{n} stars of tess_validation_v1 in the list")


def add_pool(f: pd.DataFrame) -> pd.DataFrame:
    """``passed``, ``in_pool`` and ``pool_weight`` (P102's rule on the SPOC coverage strata)."""
    f = f.copy()
    f["passed"] = f.lc_class.isin(KEEP)
    f["in_pool"] = npl.cap_class_share(f.cov_stratum, f.lc_class, "systematic_common_mode", KEEP, CM_MAX_SHARE, 0, CM_SEED)
    wk = f.restore_weight.where(f.passed, 0).groupby(f.cov_stratum).transform("sum")
    wp = f.restore_weight.where(f.in_pool, 0).groupby(f.cov_stratum).transform("sum")
    f["pool_weight"] = np.where(f.in_pool, f.restore_weight * wk / wp.replace(0, np.nan), 0.0)
    return f


def build_list() -> pd.DataFrame:
    f = pd.read_csv(DATA / "p113" / "bulk_checks" / "classes_all_spoc_v1.csv", low_memory=False)
    old = pd.read_csv(PROPOSED / "p102_noise_pool_v3_1.csv.gz", low_memory=False).set_index("tic")
    f["class_v3_1"] = f.tic.map(old.lc_class)
    f["pipeline_v3_1"] = f.tic.map(old.pipeline)
    f["in_pool_v3_1"] = f.tic.map(old.in_pool)
    allst = pd.read_csv(DATA / "p102" / "candidates.csv.gz", usecols=["tic", "sectors_spoc", "sectors_qlp"]).set_index("tic")
    f["cov_stratum_any"] = [npl.coverage_stratum(npl.coverage_signature(
        sorted(set(json.loads(allst.sectors_spoc[t])) | set(json.loads(allst.sectors_qlp[t]))))) for t in f.tic]
    # from the sectors that gave data (4 stars have a multi-sector data-validation file in place of their S56 light curve)
    f["cov_stratum"] = [npl.coverage_stratum(npl.coverage_signature(json.loads(s))) for s in f.sectors]
    f = add_pool(f)
    check_not_validation(f.tic)
    f = f[LIST_COLS].sort_values("tic")
    f.to_csv(LIST_OUT, index=False)
    print(f"{len(f)} stars, passed {f.passed.sum()} ({f.passed.mean():.1%}), in pool {f.in_pool.sum()} -> {LIST_OUT.name}")
    return f


def sector_mb(sectors) -> float:
    return float(sum(FILE_MB[npl.tess_ffi_cadence_s(s)] for s in sectors))


def topup_candidates(cand: pd.DataFrame, drawn, min_sectors: int) -> pd.DataFrame:
    """Undrawn, non-variable catalogue stars with at least ``min_sectors`` SPOC sectors, most sectors first."""
    t = cand[~cand.tic.isin(set(drawn)) & cand.catalog_class.ne("variable") & (cand.n_spoc >= min_sectors)].copy()
    secs = t.sectors_spoc.map(json.loads)
    t["cov_stratum"] = [npl.coverage_stratum(npl.coverage_signature(s)) for s in secs]
    t["mb"] = [round(sector_mb(s), 2) for s in secs]
    cols = ["tic", "ra", "dec", "Tmag", "Teff", "cone", "cell", "catalog_class", "catalog_reasons", "cov_stratum", "n_spoc",
            "sectors_spoc", "mb"]
    return t.sort_values(["n_spoc", "tic"], ascending=[False, True])[cols]


def size_table(t: pd.DataFrame, cuts=(4, 7, 13, 26)) -> pd.DataFrame:
    rows = []
    for c in cuts:
        g = t[t.n_spoc >= c]
        gb, n = g.mb.sum() / 1000, int(g.n_spoc.sum())
        rows.append(dict(min_spoc_sectors=c, stars=len(g), files=n, GB=round(gb, 2),
                         hours=round(max(gb * 1000 / MB_PER_S, n * S_PER_FILE) / 3600, 2)))
    return pd.DataFrame(rows)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("list")
    p = sub.add_parser("topup")
    p.add_argument("--min-sectors", type=int, default=4)
    p.add_argument("--sizes", default=None, help="also write the size table to this CSV")
    a = ap.parse_args(argv)
    if a.cmd == "list":
        build_list()
        return 0
    cand = pd.read_csv(DATA / "p102" / "candidates.csv.gz", low_memory=False)
    drawn = pd.read_csv(PROPOSED / "p102_noise_pool_v3_1.csv.gz", usecols=["tic"]).tic
    t = topup_candidates(cand, drawn, a.min_sectors)
    check_not_validation(t.tic)
    t.to_csv(TOPUP_OUT, index=False)
    s = size_table(t)
    if a.sizes:
        s.to_csv(a.sizes, index=False)
    print(s.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
