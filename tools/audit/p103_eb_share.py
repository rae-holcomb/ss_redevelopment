#!/usr/bin/env python3
"""P103: what share of eclipsing binaries are detached-with-unequal-eclipses vs ambiguous near-sinusoidal?

Rae's EB label rule (2026-12-16): detached EBs with unequal eclipses are labelled P_orb; ambiguous near-sinusoidal EBs
(contact, ellipsoidal) are labelled with the light curve's repeat period P_orb/2. This script measures how many EBs fall on
each side, in two catalogs:

  * OGLE OCVS bulge EBs + ellipsoidals (Soszynski+2016): subtype C / NC / ELL from ident.dat, primary and secondary eclipse
    depths from ecl.dat (local copy on the Data_Vault drive, fetched by tools/fetch_ogle_truth.py);
  * Prsa+2022 TESS EBs (J/ApJS/258/16/tess-ebs, VizieR; cached via tools/validation_set/vo.py): morphology parameter
    `Morph` (Matijevic+2012: < 0.5 detached, 0.5-0.7 semi-detached, > 0.7 overcontact / ellipsoidal) and polyfit eclipse
    depths `Dp-pf`, `Ds-pf`.

A detached EB whose eclipses are nearly equal also repeats at ~P_orb/2, so it is counted separately ("detached, near-equal").
Depth-ratio thresholds 0.8 and 0.9 are both reported.

Writes reports/2026-12-16_p103-periodic-vars-scope/data/eb_share.csv (aggregate shares, committed). Per-star tables stay out of
the repo, in the main checkout's gitignored data/p103/: eb_catalog_props.csv.gz (OGLE + Prsa rows with class, depth ratio,
period) and tessval_eb_props.csv (the unlocked P27 EBs; per-star TESS validation values never go in the repo).
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(REPO, "reports", "2026-12-16_p103-periodic-vars-scope", "data")
PRIVATE = "/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p103"  # gitignored; per-star tables
TRUTH = os.environ.get("WG6_TRUTH", "/Volumes/Data_Vault/wg6_roman_data_raw/extracted/_truth/ecl")
MAIN_DATA = "/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data"
os.environ.setdefault("P27_CACHE", os.path.join(MAIN_DATA, "p103", "vizier_cache"))
sys.path.insert(0, os.path.join(REPO, "tools", "validation_set"))
import vo  # noqa: E402

THRESHOLDS = (0.8, 0.9)


def read_ogle() -> pd.DataFrame:
    if not os.path.isdir(TRUTH):
        sys.exit("plug in the Data_Vault drive (OGLE truth tables live there)")
    ident = pd.read_fwf(os.path.join(TRUTH, "ident.dat"), colspecs=[(0, 19), (21, 24)], names=["id", "subtype"], header=None)
    cols = [(0, 19), (21, 27), (35, 47), (60, 65), (66, 71)]
    names = ["id", "I", "P", "d1", "d2"]
    ecl = pd.read_fwf(os.path.join(TRUTH, "ecl.dat"), colspecs=cols, names=names, header=None, na_values=["-"])
    ell = pd.read_fwf(os.path.join(TRUTH, "ell.dat"), colspecs=cols, names=names, header=None, na_values=["-"])
    d = pd.concat([ecl, ell], ignore_index=True).merge(ident, on="id", how="left")
    d["subtype"] = d["subtype"].str.strip()
    d.loc[d["id"].str.contains("-ELL-"), "subtype"] = "ELL"
    d = d[d["subtype"].isin(["C", "NC", "ELL"])].copy()
    for c in ("P", "d1", "d2"):
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d["ratio"] = d[["d1", "d2"]].min(axis=1) / d[["d1", "d2"]].max(axis=1)
    d.loc[d["d2"].isna() & d["d1"].notna(), "ratio"] = 0.0  # no secondary detected: clearly unequal
    d["catalog"] = "OGLE bulge (Soszynski+2016)"
    d["geom"] = d["subtype"].map({"C": "contact", "NC": "detached", "ELL": "ellipsoidal"})
    return d[["catalog", "id", "P", "geom", "ratio"]]


def read_prsa() -> pd.DataFrame:
    e = vo.vizier_table("J/ApJS/258/16/tess-ebs")
    e = e.rename(columns={"TIC": "id", "Per": "P"})
    dp, ds = pd.to_numeric(e["Dp-pf"], errors="coerce"), pd.to_numeric(e["Ds-pf"], errors="coerce")
    e["ratio"] = np.minimum(dp, ds) / np.maximum(dp, ds)
    e.loc[ds.isna() & dp.notna(), "ratio"] = 0.0
    m = pd.to_numeric(e["Morph"], errors="coerce")
    e["geom"] = np.where(m > 0.7, "contact/ellipsoidal", np.where(m >= 0.5, "semi-detached", "detached"))
    e.loc[m.isna(), "geom"] = "unknown"
    e["Morph"] = m
    e["catalog"] = "TESS (Prsa+2022)"
    return e[["catalog", "id", "P", "geom", "ratio", "Morph"]]


def label_class(d: pd.DataFrame, thr: float) -> pd.Series:
    """Rae's rule: 'P_orb' (detached/semi-detached with unequal eclipses) vs 'P_orb/2' (contact, ellipsoidal, near-equal)."""
    near_sin = d["geom"].isin(["contact", "ellipsoidal", "contact/ellipsoidal"])
    near_equal = ~near_sin & (d["ratio"] >= thr)
    out = pd.Series("detached, unequal (label P_orb)", index=d.index)
    out[near_equal] = "detached, near-equal (repeats at P_orb/2)"
    out[near_sin] = "contact / ellipsoidal (label P_orb/2)"
    out[d["ratio"].isna() & ~near_sin] = "no depth info"
    return out


def main() -> None:
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(PRIVATE, exist_ok=True)
    ogle, prsa = read_ogle(), read_prsa()
    rows = []
    for d in (ogle, prsa):
        for thr in THRESHOLDS:
            for pr_lo, pr_hi, prange in ((0.1, 100, "0.1-100 d"), (0.1, 1, "0.1-1 d"), (1, 10, "1-10 d"), (10, 100, "10-100 d")):
                sub = d[d["P"].between(pr_lo, pr_hi)]
                vc = label_class(sub, thr).value_counts()
                for k, v in vc.items():
                    rows.append(dict(catalog=d["catalog"].iloc[0], ratio_threshold=thr, p_range=prange, cls=k, n=int(v),
                                     frac=float(v / len(sub))))
    share = pd.DataFrame(rows)
    share.to_csv(os.path.join(OUT, "eb_share.csv"), index=False)
    both = pd.concat([ogle.assign(Morph=np.nan), prsa], ignore_index=True)
    both["cls_0.8"] = label_class(both, 0.8)
    both.to_csv(os.path.join(PRIVATE, "eb_catalog_props.csv.gz"), index=False)
    tv = pd.read_csv(os.path.join(REPO, "datasets", "tess_validation_v1.csv"))
    tv = tv[(tv["label"] == "contaminant_eb") & (tv["split"] == "validation")][["star_id", "tic", "truth_period"]]
    tv = tv.merge(prsa.rename(columns={"id": "tic"}), on="tic", how="left")
    tv["cls_0.8"] = label_class(tv, 0.8)
    tv.to_csv(os.path.join(PRIVATE, "tessval_eb_props.csv"), index=False)
    print(share[(share.p_range == "0.1-100 d")].to_string(index=False))


if __name__ == "__main__":
    main()
