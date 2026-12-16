#!/usr/bin/env python3
"""P102 step 3a: light-curve products and coverage signatures for the parent sample.

* **Per candidate star (exact):** MAST HLSP observations with provenance TESS-SPOC or QLP for every parent star that survived
  the removals (batched ``astroquery.mast.Observations.query_criteria`` on ``target_name``). A star with at least one SPOC or
  QLP sector is a candidate. Its coverage signature (``noise_pool.coverage_signature``) is computed from the sectors that
  actually have a product (the union of SPOC and QLP), so sectors after S96 count whenever products exist.
* **Per cone (geometric, for the whole catalogue parent):** the TESScut sector list at each cone centre (FFI sectors on
  silicon through the latest sector MAST serves). Stars of a 0.2 deg cone share it except near CCD edges; this is the parent
  population's coverage (every TIC star with 8 <= Tmag <= 15, product or not).

Reads/writes (main checkout, gitignored): ``data/p102/parent_catalog.csv.gz`` -> ``data/p102/candidates.csv.gz``,
``data/p102/cone_coverage.csv``, ``data/p102/products_long.csv.gz`` (one row per star x product x sector: provenance,
sector, cadence, the flux columns a download will hold). Network, metadata only; cached; resumable.

Usage: python tools/quiet_stars/products.py [--batch 400]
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
sys.path.insert(0, str(REPO / "tools" / "validation_set"))
import catalogs as cat  # noqa: E402
import noise_pool as npl  # noqa: E402

OUT = cat.main_checkout() / "data" / "p102"
MAX_SECTOR = 150
#: flux columns each product carries: (column, flux_kind). QLP's PDC-like column is SYS_RM_FLUX where present (newer
#: sectors); KSPSAP_FLUX is short-window detrended and refused by tess_lc, so it isn't listed.
PRODUCT_FLUXES = {"TESS-SPOC": [("SAP_FLUX", "sap_like"), ("PDCSAP_FLUX", "pdc_like")],
                  "QLP": [("SAP_FLUX", "sap_like"), ("SYS_RM_FLUX", "pdc_like")]}


def mast_hlsp(tics, batch: int) -> pd.DataFrame:
    """One row per (tic, provenance, sector) for TESS-SPOC and QLP observations (cached per batch)."""
    from astroquery.mast import Observations
    tics = [int(t) for t in tics]
    frames = []
    for k in range(0, len(tics), batch):
        sub = tics[k:k + batch]

        def fetch(sub=sub):
            o = Observations.query_criteria(provenance_name=["TESS-SPOC", "QLP"], target_name=[str(x) for x in sub])
            if len(o) == 0:
                return pd.DataFrame(columns=["tic", "provenance", "sector", "cadence_s", "obsid", "dataURL"])
            d = o["target_name", "provenance_name", "sequence_number", "t_exptime", "obsid", "dataURL"].to_pandas()
            return d.rename(columns={"target_name": "tic", "provenance_name": "provenance", "sequence_number": "sector",
                                     "t_exptime": "cadence_s"})
        frames.append(cat._cached("mastobs:" + ",".join(map(str, sub)), fetch))
        if (k // batch) % 20 == 0:
            print(f"  MAST batch {k // batch + 1}/{-(-len(tics) // batch)}", flush=True)
    d = pd.concat(frames, ignore_index=True)
    d["tic"] = pd.to_numeric(d.tic, errors="coerce").astype("Int64")
    d = d.dropna(subset=["tic", "sector"]).drop_duplicates(["tic", "provenance", "sector"])
    # TESS-SPOC also serves a few multi-sector products with sequence numbers like 1751 (s1751): not one sector, dropped
    bad = d.sector > MAX_SECTOR
    if bad.any():
        print(f"  dropped {int(bad.sum())} observations with sequence_number > {MAX_SECTOR} (multi-sector products)")
    return d[~bad]


def cone_coverage(cones: pd.DataFrame) -> pd.DataFrame:
    """TESScut sectors and coverage signature at every cone centre."""
    import vo  # noqa: E402  (tools/validation_set; cached JSON)
    rows = []
    for c in cones.itertuples():
        secs = vo.tesscut_sectors(round(c.ra, 5), round(c.dec, 5))
        sig = npl.coverage_signature(secs)
        rows.append(dict(cone=c.cone, sectors_geom=json.dumps(secs), **{f"geom_{k}": v for k, v in sig.items()},
                         geom_coverage_class=npl.coverage_class(sig)))
    return pd.DataFrame(rows)


def star_products(obs: pd.DataFrame) -> pd.DataFrame:
    """Per-star product summary and coverage signature from the long product table."""
    rows = []
    for tic, g in obs.groupby("tic"):
        spoc = sorted(g.loc[g.provenance.eq("TESS-SPOC"), "sector"].astype(int))
        qlp = sorted(g.loc[g.provenance.eq("QLP"), "sector"].astype(int))
        union = sorted(set(spoc) | set(qlp))
        sig = npl.coverage_signature(union)
        rows.append(dict(tic=int(tic), n_spoc=len(spoc), n_qlp=len(qlp), sectors_spoc=json.dumps(spoc),
                         sectors_qlp=json.dumps(qlp), sectors=json.dumps(union), **sig,
                         coverage_class=npl.coverage_class(sig), n_after_s96=sum(s > 96 for s in union)))
    return pd.DataFrame(rows)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--batch", type=int, default=400)
    a = ap.parse_args(argv)
    parent = pd.read_csv(OUT / "parent_catalog.csv.gz", low_memory=False)
    cones = pd.read_csv(OUT / "cones.csv")
    print("TESScut coverage at cone centres ...", flush=True)
    cc = cone_coverage(cones)
    cc.to_csv(OUT / "cone_coverage.csv", index=False)
    keep = parent[parent.removed.fillna("").eq("")]
    print(f"MAST products for {len(keep)} stars ...", flush=True)
    obs = mast_hlsp(keep.tic, a.batch)
    obs.to_csv(OUT / "products_long.csv.gz", index=False)
    sp = star_products(obs)
    cand = keep.merge(sp, on="tic", how="inner").merge(cc, on="cone", how="left")
    cand.to_csv(OUT / "candidates.csv.gz", index=False)
    print(f"{len(cand)} candidates with a SPOC or QLP light curve (of {len(keep)} kept parent stars)")
    print(cand.catalog_class.value_counts().to_dict())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
