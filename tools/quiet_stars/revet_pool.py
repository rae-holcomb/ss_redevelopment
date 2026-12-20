#!/usr/bin/env python3
"""P102 pool v3.1: re-vet the stars of the cones whose catalogue queries cached a VizieR error page (2026-12-20).

During the 2026-12-16 parent build, 38 cone queries (TIC, Gaia, VSX) cached the CfA VizieR mirror's outage page as an
empty table. 14 of the affected cones hold drawn (light-curve checked) stars: 345 stars. This script, catalogue only:

1. replaces their ``catalog_class`` / ``catalog_reasons`` with the re-vetted ones (``faint_extension.py --tmin 8
   --tmax 15 --cones ...`` -> ``data/p102/revet_8_15.csv.gz``) and recomputes ``lc_class`` with the v3 rule
   (``bulk_checks.finish``: catalogue ``variable`` first, then the light-curve neighbour leak, then quiet);
2. lists the variable neighbours (``nb_variables.pairs`` logic on the refreshed Gaia/VSX cones) that the v3 leak test
   never saw. Their test needs the light curves on the Data_Vault drive, so such stars get ``nb_leak_pending`` = True
   and are kept out of the pool (``in_pool``) until ``nb_variables.py test`` / ``bulk_checks.py`` are rerun for them.

The 10 cones whose TIC query failed never had stars drawn; they stay out of the pool (adding them needs downloads).

Reads ``data/p102/bulk_checks/classes_all_v3.csv``; writes ``classes_all_v3_1.csv`` and ``new_nb_pairs_v3_1.csv`` next to
it. ``--leak`` (Data_Vault mounted; 1 worker): runs the v3 leak test (``noise_pool.neighbour_leak`` on the star's
primary light curves, all its testable neighbours old and new) for the pending stars, updates their ``nb_leak*``
fields and class, and clears ``nb_leak_pending``; it reads ``classes_all_v3_1.csv`` and rewrites it.
Usage: python tools/quiet_stars/revet_pool.py [--leak]
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "claude_files"))
sys.path.insert(0, str(HERE))
import catalogs as cat  # noqa: E402
import nb_variables as nb  # noqa: E402
import noise_pool as npl  # noqa: E402

D = cat.main_checkout() / "data" / "p102"
SRC = D / "bulk_checks" / "classes_all_v3.csv"
OUT = D / "bulk_checks" / "classes_all_v3_1.csv"
NEW_PAIRS = D / "bulk_checks" / "new_nb_pairs_v3_1.csv"
P_MIN, P_MAX = 0.04, 13.0  # the leak test's testable period range (nb_variables.test)


def reclass(rec: dict) -> tuple:
    """``bulk_checks.finish``'s v3 class rule on one star record."""
    if rec.get("primary") is None or (isinstance(rec.get("primary"), float) and np.isnan(rec["primary"])):
        return "no_data", ""
    leak = bool(rec.get("nb_leak")) and rec.get("nb_leak") == rec.get("nb_leak")
    cat_cls = "variable" if rec["catalog_class"] == "variable" else ("contaminated_neighbour" if leak else "quiet")
    reasons = str(rec["catalog_reasons"] if pd.notna(rec["catalog_reasons"]) else "")
    reasons += f";lc_nb_leak:{rec['nb_leak_id']}" if leak else ""
    return npl.lc_class(cat_cls, reasons.strip(";"), rec)


def leak(n_check: int = 3000) -> int:
    """The v3 leak test for the ``nb_leak_pending`` stars, from their light curves on the drive."""
    from bulk_checks import neighbour_periods, pipeline_keys
    from lc_checks import load_star
    from pilot import BULK_ROOT
    if not BULK_ROOT.exists():
        print("plug in the Data_Vault drive")
        return 1
    f = pd.read_csv(OUT, low_memory=False)
    pairs = pd.concat([pd.read_csv(D / "nb_variables" / "pairs_v3_before_revet.csv", dtype={"nb_id": str}),
                       pd.read_csv(NEW_PAIRS, dtype={"nb_id": str})], ignore_index=True)
    index = pd.read_csv(BULK_ROOT / "files_index.csv")
    index = index[index.status.isin(["done", "skipped"])]
    todo = f.index[f.nb_leak_pending.astype(bool)]
    print(f"leak test for {len(todo)} stars", flush=True)
    for i in todo:
        tic = int(f.at[i, "tic"])
        L = load_star(index[index.tic.eq(tic)], BULK_ROOT)
        _, key, _, _ = pipeline_keys(L)
        if key is None:
            continue
        before = f.at[i, "lc_class"]
        res = npl.neighbour_leak([(t, y) for _, t, y, _ in L[key]], neighbour_periods(pairs, tic), snr_min=8.0,
                                 min_frac=0.3)
        for k, v in res.items():
            f.at[i, k] = v
        f.at[i, "nb_leak_pending"] = False
        f.at[i, "lc_class"], f.at[i, "lc_reasons"] = reclass(f.loc[i].to_dict())
        print(f"  TIC {tic}: nb_leak={res['nb_leak']} frac={res['nb_leak_frac']:.2f} "
              f"({res['n_nb_var_tested']} neighbours); {before} -> {f.at[i, 'lc_class']}", flush=True)
    f.to_csv(OUT, index=False)
    return 0


def main() -> int:
    if "--leak" in sys.argv:
        return leak()
    f = pd.read_csv(SRC, low_memory=False)
    r = pd.read_csv(D / "revet_8_15.csv.gz", low_memory=False)
    aff = f.cone.isin(set(r.cone))
    new = r.set_index("tic")[["catalog_class", "catalog_reasons"]]
    idx = f.index[aff]
    f["revetted"] = aff
    before = f.loc[idx, ["catalog_class", "catalog_reasons", "lc_class"]].copy()
    f.loc[idx, "catalog_class"] = f.loc[idx, "tic"].map(new.catalog_class).values
    f.loc[idx, "catalog_reasons"] = f.loc[idx, "tic"].map(new.catalog_reasons).fillna("").values
    for i in idx:
        f.at[i, "lc_class"], f.at[i, "lc_reasons"] = reclass(f.loc[i].to_dict())

    # variable neighbours the v3 leak test never saw (nb_variables.pairs on the refreshed cones)
    cand = pd.read_csv(REPO / "datasets" / "proposed" / "p102_noise_candidates.csv.gz",
                       usecols=["tic", "ra", "dec", "gaia_dr3", "Gmag"])
    st = f.loc[idx, ["tic", "cone", "catalog_class", "Tmag"]].merge(cand, on="tic")
    work = D / "bulk_checks" / "revet_tmp"
    work.mkdir(exist_ok=True)
    st.to_csv(work / "stars.csv", index=False)
    nb.BULK_ROOT, nb.WORK = work, work
    p = nb.pairs()
    old = pd.read_csv(D / "nb_variables" / "pairs_v3_before_revet.csv")
    key = lambda d: d[["tic", "source", "nb_id"]].astype(str).agg("|".join, axis=1)  # noqa: E731
    newp = p[~key(p).isin(set(key(old)))].copy()
    newp["testable"] = newp.nb_period.between(P_MIN, P_MAX)
    newp.to_csv(NEW_PAIRS, index=False)
    f["nb_leak_pending"] = f.tic.isin(set(newp.loc[newp.testable, "tic"]))

    f.to_csv(OUT, index=False)
    a = f.loc[idx]
    print(f"{len(idx)} stars re-vetted in {a.cone.nunique()} cones")
    print("catalogue class before -> after:\n", pd.crosstab(before.catalog_class, a.catalog_class))
    print("lc class before -> after:\n", pd.crosstab(before.lc_class, a.lc_class))
    print(f"new neighbour pairs: {len(newp)} ({int(newp.testable.sum())} testable) on {newp.tic.nunique()} stars; "
          f"leak test pending for {int(f.nb_leak_pending.sum())} stars, of them kept-class: "
          f"{int((f.nb_leak_pending & f.lc_class.isin(['quiet', 'systematic_common_mode'])).sum())}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
