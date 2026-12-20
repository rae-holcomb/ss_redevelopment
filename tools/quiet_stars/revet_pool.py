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
it. Usage: python tools/quiet_stars/revet_pool.py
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


def main() -> int:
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
