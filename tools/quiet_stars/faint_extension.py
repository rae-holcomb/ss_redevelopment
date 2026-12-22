#!/usr/bin/env python3
"""P110: catalogue-vetted TIC stars at 15 < Tmag <= 16 in P102's existing sky cones (Rae, 2026-12-17).

Same catalogue vetting as ``build_parent.py`` (TIC stars only, no duplicates/artifacts, no ``tess_validation_v1`` star, no
TOI or planet host; flags for TARS Table 2 rotators, Gaia DR3 variability, VSX, Prsa+2022 EBs, variable and bright Gaia
neighbours within 42", RUWE, giants, LMC/SMC) and the same ``noise_pool.catalog_class``. Coverage comes from the cone's
geometric TESScut sectors (``cone_coverage.csv``), since these stars have no product list. Catalogue queries only (cached in
the main checkout's ``data/p102_cache``); nothing reads the drive.

Output (gitignored): ``<main checkout>/data/p102/faint_15_16.csv.gz``.
Also re-vets P102 cones whose original Gaia/VSX/TIC query cached a VizieR error page as "empty" (2026-12-16):
``--tmin 8 --tmax 15 --cones 59,64,... --out revet_8_15.csv.gz`` (then ``Tmag >= tmin`` is kept, not ``> tmin``).
Usage: python tools/quiet_stars/faint_extension.py [--tmin 15 --tmax 16] [--cones IDS --out NAME]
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
import build_parent as bp  # noqa: E402
import catalogs as cat  # noqa: E402
import noise_pool as npl  # noqa: E402

OUT = bp.OUT / "faint_15_16.csv.gz"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tmin", type=float, default=15.0)
    ap.add_argument("--tmax", type=float, default=16.0)
    ap.add_argument("--nb-radius", type=float, default=42.0)
    ap.add_argument("--cones", default="", help="comma-separated cone ids (default: all)")
    ap.add_argument("--out", default=OUT.name)
    ap.add_argument("--tic-source", choices=("auto", "mast", "vizier"), default="auto",
                    help="TIC from VizieR, falling back to MAST when the CfA mirror is down (auto; 2026-12-17), or one of them")
    a = ap.parse_args(argv)
    cones = pd.read_csv(bp.OUT / "cones.csv")
    if a.cones:
        cones = cones[cones.cone.isin([int(x) for x in a.cones.split(",")])]
    strict = a.tmin >= 15.0
    pad = a.nb_radius / 3600
    frames = []
    for c in cones.itertuples():
        tic_q = {"mast": cat.mast_tic_cone, "vizier": cat.tic_cone, "auto": cat.tic_cone_auto}[a.tic_source]
        t = tic_q(c.ra, c.dec, c.radius, tmin=a.tmin, tmax=a.tmax)
        if t.empty:
            continue
        t = t[t.Tmag > a.tmin] if strict else t  # 15.0 itself belongs to the parent sample
        if t.empty:
            continue
        g = cat.gaia_cone(c.ra, c.dec, c.radius + pad)
        v = cat.vsx_cone(c.ra, c.dec, c.radius + pad)
        t = t.assign(cone=c.cone, cell=c.cell, weight=c.weight)
        frames.append(pd.concat([t, bp.cone_flags(t, g, v, a.nb_radius)], axis=1))
        if c.cone % 50 == 0:
            print(f"cone {c.cone}: {sum(len(x) for x in frames)} stars so far", flush=True)
    df = pd.concat(frames, ignore_index=True)
    # cones from VizieR and MAST mix blank strings and floats in sparse columns (e.g. contratio): make them numeric
    for c in ("Tmag", "Gmag", "BPmag", "RPmag", "Teff", "logg", "Rad", "contratio", "numcont", "Plx", "Dist", "ruwe"):
        if c in df:
            df[c] = pd.to_numeric(df[c], errors="coerce")

    val = pd.read_csv(REPO / "datasets" / "tess_validation_v1.csv", usecols=["tic"])
    toi = cat.toi_and_host_tics()
    df["removed"] = ""
    df.loc[df.objType.astype(str).str.upper().ne("STAR"), "removed"] = "not_star"
    df.loc[df.disposition.fillna("").astype(str).ne("") & df.removed.eq(""), "removed"] = "tic_disposition"
    df.loc[df.tic.isin(set(val.tic.astype(np.int64))) & df.removed.eq(""), "removed"] = "tess_validation_v1"
    df.loc[df.tic.isin(toi) & df.removed.eq(""), "removed"] = "toi_or_host"
    df = df.drop_duplicates("tic", keep="first")

    ids = df.loc[df.gaia_varflag.astype(bool), "gaia_dr3"].dropna().astype("int64")
    gcls = cat.gaia_vari_by_id("vari_classifier_result", "source_id, best_class_name, best_class_score", ids)
    grot = cat.gaia_vari_by_id("vari_rotation_modulation", "source_id, best_rotation_period", ids)
    tars = bp.load_tars()
    if tars is None:
        raise SystemExit("TARS Table 2 not in the cache: run build_parent.py first")
    df = df.merge(tars, on="tic", how="left")
    df = bp.flags_and_class(df, tars, gcls, set(grot.source_id.astype("int64")), cat.prsa_eb_tics())

    cov = pd.read_csv(bp.OUT / "cone_coverage.csv")
    sec = {int(r.cone): json.loads(r.sectors_geom) for r in cov.itertuples()}
    df["sectors"] = df.cone.map(lambda k: json.dumps(sec.get(int(k), [])))
    df["cov_stratum"] = [npl.coverage_stratum(npl.coverage_signature(json.loads(s))) if json.loads(s) else "none"
                         for s in df.sectors]
    df.to_csv(bp.OUT / a.out, index=False)
    print(f"{len(df)} unique stars; removed: {df.removed.value_counts().to_dict()}")
    print(df[df.removed.eq("")].catalog_class.value_counts().to_dict())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
