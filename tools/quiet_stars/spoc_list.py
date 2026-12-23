#!/usr/bin/env python3
"""P113: the SPOC-only quiet-star list, and candidates to top it up with multi-sector stars.

``list``: ``bulk_checks.py --all --pipeline spoc --persist-min-frac 0.3 --topup`` output ->
``datasets/proposed/p113_spoc_quiet_stars.csv.gz``, one row per star with a TESS-SPOC full-frame light curve (summary statistics
only; ``source`` = ``p102`` or ``topup``). ``passed`` = ``quiet`` or ``systematic_common_mode`` (P102's kept classes) and no
``drop_reason``. ``in_pool`` applies P102's common-mode cap (at most 1/3 of a coverage stratum, 1/2 in ``cvz_multiyear`` and
``single_year_multi_200s``; same seed) to the strata of the **SPOC** sectors. ``sky_weight`` = how many eligible stars on the sky
a row stands for (``sky_weights``); ``pool_weight`` is the weight to use with ``in_pool`` (mean 1).

``qlptest`` (run between ``bulk_checks`` and the final ``list``; drive, one process): for stars that pass on SPOC but have a
persistent, unshared period on QLP, is the QLP period in the SPOC data (S/N >= 8 in >= 30% of sectors, PDCSAP or SAP)? ->
``data/p113/qlp_period_test.csv``. Rae (2026-12-21): such stars are dropped from the list when QLP had them as
``periodic_low_amplitude``; Rae (2026-12-22): also when QLP had them as ``variable``. Their rows stay, with ``drop_reason``
(``DROP_QLP``; ``DROP_BY_HAND`` for a missed eclipsing binary). Top-up stars without QLP files (``qlp_test`` = ``no_qlp_on_disk``) are kept (Rae, 2026-12-22).

``topup``: stars of the P102 catalogue sample (``data/p102/candidates.csv.gz``) that were never downloaded, are not
catalogue variables and have at least ``--min-sectors`` SPOC sectors -> ``datasets/proposed/p113_spoc_topup_candidates.csv``,
with the expected download size and time for several cuts (``--sizes``). Metadata only: downloads nothing.

Both refuse to write a star of ``datasets/tess_validation_v1.csv``.

Usage: python tools/quiet_stars/spoc_list.py list | qlptest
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
QLP_TEST = DATA / "p113" / "qlp_period_test.csv"
#: drop reason by QLP class
DROP_QLP = {"periodic_low_amplitude": "qlp_period_in_spoc", "variable": "qlp_variable_period_in_spoc"}
#: stars dropped by hand: the screen missed them. 233738966: 6% eclipses every 9.27 d, found by P136 (Rae, 2026-12-22).
#: The other six: found by the eclipse recheck P138 (reports/2026-12-22_p138-quiet-star-eclipses/; Rae, 2026-12-22): four with repeating dips, two with one clean dip each.
DROP_BY_HAND = {233738966: "eclipsing_binary", 85790810: "eclipsing_binary", 185014825: "repeating_dips", 33831432: "repeating_dips",
                349373467: "repeating_dips", 292516922: "single_dip_doubtful", 266658981: "single_dip_doubtful"}
KEEP = ["quiet", "systematic_common_mode"]
#: P102's common-mode cap (reports/2026-12-16_p102-quiet-stars/make_figures.py)
CM_MAX_SHARE = {"default": 1 / 3, "cvz_multiyear": 0.5, "single_year_multi_200s": 0.5}
CM_SEED = 102
LIST_COLS = ["tic", "source", "cone", "cell", "Tmag", "cov_stratum", "cov_stratum_any", "restore_weight",
             "catalog_class", "catalog_reasons", "primary", "n_sectors_used", "sectors", "cadences", "lc_class",
             "lc_reasons", "persistent", "P_persist", "snr_persist", "amp_persist", "n_segments", "n_seg_above",
             "common_mode", "frac_sharing", "cm_nb_source", "n_nb_spoc", "n_nb", "noise_common_mode",
             "n_sectors_noise_shared", "excess_rms", "nb_leak", "nb_leak_id", "nb_leak_period", "nb_leak_frac",
             "sap_persistent", "sap_P_persist", "sap_amp_persist", "sap_common_mode", "sap_frac_sharing", "sap_n_neighbours",
             "bls_depth_snr", "bls_dip_to_bump", "bls_period", "flare_rate_per_day", "class_v3_1", "pipeline_v3_1",
             "in_pool_v3_1", "class_any_two_rule", "qlp_period", "qlp_test", "drop_reason", "sky_weight", "passed",
             "in_pool", "pool_weight"]
#: mean TESS-SPOC file size (MB) by FFI cadence, over the 11,507 files on the drive, and the P102 pilot's download speed
FILE_MB = {1800: 0.155, 600: 0.404, 200: 1.168}
MB_PER_S, S_PER_FILE = 1.7, 0.27


def check_not_validation(tics) -> None:
    v = pd.read_csv(REPO / "datasets" / "tess_validation_v1.csv", usecols=["tic"]).tic
    n = len(set(pd.to_numeric(v, errors="coerce").dropna().astype(int)) & {int(t) for t in tics})
    if n:
        raise ValueError(f"{n} stars of tess_validation_v1 in the list")


def add_pool(f: pd.DataFrame, weight: str = "sky_weight") -> pd.DataFrame:
    """``passed``, ``in_pool`` (P102's cap on the SPOC coverage strata) and ``pool_weight`` (``weight`` rescaled so each
    stratum's pool carries the weight of its passing stars, then to mean 1). A star with a ``drop_reason`` never passes."""
    f = f.copy()
    ok = f.drop_reason.isna() if "drop_reason" in f else pd.Series(True, f.index)
    f["passed"] = f.lc_class.isin(KEEP) & ok
    f["in_pool"] = npl.cap_class_share(f.cov_stratum, f.lc_class.where(ok, "dropped"), "systematic_common_mode", KEEP,
                                       CM_MAX_SHARE, 0, CM_SEED)
    wk = f[weight].where(f.passed, 0).groupby(f.cov_stratum).transform("sum")
    wp = f[weight].where(f.in_pool, 0).groupby(f.cov_stratum).transform("sum")
    w = np.where(f.in_pool, f[weight] * wk / wp.replace(0, np.nan), 0.0)
    f["pool_weight"] = w / w[f.in_pool].mean()
    return f


def sky_weights(tics, restore, cand: pd.DataFrame, min_sectors: int = 4) -> np.ndarray:
    """Eligible stars on the sky per listed star. With ``min_sectors``+ SPOC sectors every eligible star of the sampled cones is
    listed (P102 draw + top-up), so the weight is the cone's area weight. With fewer, only the P102 draw: ``restore`` (mean 1
    over the draw) scaled to the sky total of all eligible candidates."""
    c = cand.set_index("tic")
    k = c.weight[c.catalog_class.ne("variable")].sum() / restore[1]
    many = c.n_spoc.reindex(tics).values >= min_sectors
    return np.where(many, c.weight.reindex(tics).values, np.asarray(restore[0], float) * k)


def qlp_periods() -> pd.DataFrame:
    """Stars with a persistent, unshared QLP period: pool v3.1's class run, and top-up stars with QLP files in P102's pilot
    (read here). Columns ``tic``, ``period``, ``snr``, ``qlp_class``, ``n_qlp``."""
    from bulk_checks import QLP_KEY, segments
    from lc_checks import load_star
    from pilot import DRIVE_ROOT
    o = pd.read_csv(DATA / "p102" / "bulk_checks" / "classes_all_v3_1.csv", low_memory=False)
    o = o[o.pipeline.eq("qlp") & o.persistent.eq(True) & ~o.common_mode.eq(True)]
    out = [o.rename(columns=dict(P_persist="period", snr_persist="snr", lc_class="qlp_class", n_sectors_used="n_qlp"))]
    idx = pd.read_csv(DRIVE_ROOT / "files_index.csv")
    idx = idx[idx["product"].eq("qlp") & idx.status.isin(["done", "skipped"]) & idx.tic.isin(pd.read_csv(TOPUP_OUT).tic)]
    rows = []
    for tic, g in idx.groupby("tic"):
        secs = load_star(g, DRIVE_ROOT).get(QLP_KEY, [])
        p = npl.persistent_periodicity(segments(secs), snr_min=12.0) if secs else dict(persistent=False)
        rows.append(dict(tic=tic, period=p.get("P_persist"), snr=p.get("snr_persist"), n_qlp=len(secs), persistent=p["persistent"],
                         qlp_class="periodic_low_amplitude" if p["persistent"] else "not_periodic"))
    out.append(pd.DataFrame(rows))
    return pd.concat(out, ignore_index=True)[["tic", "period", "snr", "qlp_class", "n_qlp"]]


def qlp_test() -> pd.DataFrame:
    from bulk_checks import SPOC_KEY, SPOC_SAP
    from lc_checks import load_star
    from pilot import BULK_ROOT
    import spoc_topup as st
    if not BULK_ROOT.exists():
        sys.exit("plug in the Data_Vault drive")
    f = checked_classes()
    q = qlp_periods()
    idx = pd.read_csv(BULK_ROOT / "files_index.csv")
    idx = pd.concat([idx[idx["product"].eq("spoc")], st.load()[1]], ignore_index=True)
    q = q[q.tic.isin(f.tic[f.lc_class.isin(KEEP)])]
    out = []
    for r in q.itertuples():
        rec = dict(tic=r.tic, qlp_period=r.period, qlp_snr=r.snr, qlp_class=r.qlp_class, n_qlp=r.n_qlp)
        if r.qlp_class != "not_periodic":
            L = load_star(idx[idx.tic.eq(r.tic)], BULK_ROOT)
            for k, key in (("pdcsap", SPOC_KEY), ("sap", SPOC_SAP)):
                v = np.array([npl.snr_at(t, y, r.period) for _, t, y, _ in L.get(key, [])])
                v = v[np.isfinite(v)]
                rec.update({"n_spoc": len(L.get(SPOC_KEY, [])), f"{k}_snr_max": v.max() if v.size else np.nan,
                            f"{k}_frac": (v >= 8).mean() if v.size else np.nan})
        out.append(rec)
    d = pd.DataFrame(out)
    d["found"] = d.pdcsap_frac.ge(0.3) | d.sap_frac.ge(0.3)
    d.to_csv(QLP_TEST, index=False, float_format="%.5g")
    print(d.groupby("qlp_class").found.agg(["size", "sum"]))
    return d


def checked_classes() -> pd.DataFrame:
    return pd.read_csv(DATA / "p113" / "bulk_checks" / "classes_all_spoc_v2.csv", low_memory=False)


def qlp_drop_reason(qlp_test: pd.Series, qlp_class: pd.Series) -> pd.Series:
    """``DROP_QLP`` of the QLP class where the QLP period was found in the SPOC data, else None."""
    return qlp_class.map(DROP_QLP).where(qlp_test.eq("found")).astype(object).where(lambda x: x.notna(), None)


def build_list() -> pd.DataFrame:
    f = checked_classes()
    old = pd.read_csv(PROPOSED / "p102_noise_pool_v3_1.csv.gz", low_memory=False).set_index("tic")
    v1 = pd.read_csv(DATA / "p113" / "bulk_checks" / "classes_all_spoc_v1.csv", low_memory=False).set_index("tic")
    f["source"] = np.where(f.tic.isin(old.index), "p102", "topup")
    for new, col in (("class_v3_1", "lc_class"), ("pipeline_v3_1", "pipeline"), ("in_pool_v3_1", "in_pool")):
        f[new] = f.tic.map(old[col])
    f["class_any_two_rule"] = f.tic.map(v1.lc_class)
    cand = pd.read_csv(DATA / "p102" / "candidates.csv.gz", low_memory=False)
    c = cand.set_index("tic")
    f["cov_stratum_any"] = [npl.coverage_stratum(npl.coverage_signature(json.loads(c.sectors[t]))) for t in f.tic]
    # from the sectors that gave data (4 stars have a multi-sector data-validation file in place of one light curve)
    f = f[f.primary.notna()].copy()
    f["cov_stratum"] = [npl.coverage_stratum(npl.coverage_signature(json.loads(s))) for s in f.sectors]
    f["sky_weight"] = sky_weights(f.tic, (f.restore_weight, old.restore_weight.sum()), cand)
    q = pd.read_csv(QLP_TEST).set_index("tic")
    f["qlp_period"] = f.tic.map(q.qlp_period)
    f["qlp_test"] = f.tic.map(q.found.map({True: "found", False: "not_found"}).where(q.qlp_class.ne("not_periodic"),
                                                                                     "not_periodic"))
    f.loc[f.source.eq("topup") & f.qlp_test.isna() & f.lc_class.isin(KEEP), "qlp_test"] = "no_qlp_on_disk"
    f["drop_reason"] = qlp_drop_reason(f.qlp_test, f.tic.map(q.qlp_class))
    f["drop_reason"] = f.tic.map(DROP_BY_HAND).astype(object).where(f.tic.isin(DROP_BY_HAND), f.drop_reason)
    f = add_pool(f)
    check_not_validation(f.tic)
    f = f[LIST_COLS].sort_values("tic")
    f.to_csv(LIST_OUT, index=False)
    print(f"{len(f)} stars, class passes {f.lc_class.isin(KEEP).sum()}, dropped {f.drop_reason.value_counts().to_dict()}, passed {f.passed.sum()} "
          f"({f.passed.mean():.1%}), in pool {f.in_pool.sum()} -> {LIST_OUT.name}")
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
    sub.add_parser("qlptest")
    p = sub.add_parser("topup")
    p.add_argument("--min-sectors", type=int, default=4)
    p.add_argument("--sizes", default=None, help="also write the size table to this CSV")
    a = ap.parse_args(argv)
    if a.cmd == "list":
        build_list()
        return 0
    if a.cmd == "qlptest":
        qlp_test()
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
