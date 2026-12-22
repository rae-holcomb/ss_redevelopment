#!/usr/bin/env python3
"""P102 step 1-2: the catalogue parent sample of quiet-star candidates, with catalogue flags and provisional classes.

Design: a **stratified cone sample** of the sky. The sky is cut into cells (ecliptic-latitude band x ecliptic hemisphere x
galactic-latitude band, ``noise_pool.sky_cell``); each cell gets cones of radius ``--radius`` (half that in the Galactic-plane cells) placed uniformly at random
inside it, roughly in proportion to its area with a floor per cell (rare cells such as the CVZs are oversampled). Every TIC
v8.2 star with 8 <= Tmag <= 15 in a cone is a parent star, and carries the weight ``cell_area / (n_cones x cone_area)`` that
turns cone counts into all-sky counts (cell area / total cone area in the cell). Stars of one cone share a camera/CCD in each sector, which the light-curve checks use
(detector neighbours).

Removed outright: non-stars (TIC objType != STAR, including the SMARTS galaxies), TIC duplicates/artifacts/splits, every star
in ``datasets/tess_validation_v1.csv`` (TIC list only; no light curve is opened), TOIs and confirmed-planet hosts.
Flags (catalogue only): TARS rotators (Table 2, the default catalogue, with its period and quality flags), Gaia DR3 variability class / rotation modulation /
unclassified variable flag, VSX, Prsa+2022 TESS EBs, TIC contamination ratio, Gaia neighbours within ``--nb-radius``
(brightness and variability), RUWE, LMC/SMC proximity.

Output (main checkout, gitignored): ``data/p102/parent_catalog.csv.gz`` and ``data/p102/cones.csv``.
Network only (no light curves). Resumable: every query is cached.

Usage: python tools/quiet_stars/build_parent.py [--n-cones 500] [--floor 12] [--radius 0.2] [--seed 102]
"""
from __future__ import annotations

import argparse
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

OUT = cat.main_checkout() / "data" / "p102"
LMC = (80.894, -69.756)
SMC = (13.187, -72.829)
TARS_PATH = cat.CACHE / "tars_table_2.csv.zip"


def sky_points(n: int, rng) -> pd.DataFrame:
    """Uniform points on the sphere with ecliptic and galactic latitudes and their cell."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    ra = rng.uniform(0, 360, n)
    dec = np.degrees(np.arcsin(rng.uniform(-1, 1, n)))
    c = SkyCoord(ra * u.deg, dec * u.deg)
    beta = c.barycentrictrueecliptic.lat.deg
    b = c.galactic.b.deg
    return pd.DataFrame(dict(ra=ra, dec=dec, ecl_lat=beta, gal_lat=b, cell=npl.sky_cell(beta, b)))


def place_cones(n_cones: int, floor: int, radius: float, seed: int) -> tuple:
    """Cone centres per cell and each cell's area (deg^2)."""
    rng = np.random.default_rng(seed)
    pts = sky_points(2_000_000, rng)
    area = (pts.cell.value_counts() / len(pts) * 41252.96).to_dict()
    alloc = npl.allocate(area, n_cones, floor)
    cones = []
    for cell, k in sorted(alloc.items()):
        sub = pts[pts.cell == cell]
        pick = sub.iloc[rng.choice(len(sub), size=k, replace=False)]
        for r in pick.itertuples():
            cones.append(dict(cone=len(cones), cell=cell, ra=r.ra, dec=r.dec, ecl_lat=r.ecl_lat, gal_lat=r.gal_lat))
    cones = pd.DataFrame(cones)
    # dense Galactic-plane cells get half-radius cones (a 0.2 deg plane cone holds ~2,000 TIC stars and takes ~20 s)
    cones["radius"] = np.where(cones.cell.str.endswith("_plane"), radius / 2, radius)
    n_per = cones.cell.value_counts()
    cones["cell_area_deg2"] = cones.cell.map(area)
    cones["weight"] = [area[c] / (n_per[c] * np.pi * r ** 2) for c, r in zip(cones.cell, cones.radius)]
    return cones, area


def gaia_tmag(g, bp_rp) -> np.ndarray:
    """TESS magnitude from Gaia G and BP-RP (Stassun et al. 2019, eq. 1); G - 0.430 where BP-RP is missing."""
    g, c = np.asarray(g, float), np.asarray(pd.to_numeric(pd.Series(bp_rp), errors="coerce"), float)
    return np.where(np.isfinite(c), g - 0.00522555 * c ** 3 + 0.0891337 * c ** 2 - 0.633923 * c + 0.0324473, g - 0.430)


def target_gaia(stars: pd.DataFrame, gaia: pd.DataFrame, max_sep: float = 15.0, max_dmag: float = 1.0) -> pd.Series:
    """Index into ``gaia`` of each star's own Gaia DR3 source, or -1.

    A source qualifies only within ``max_sep`` arcsec (room for proper motion since J2000) and with a brightness that fits
    the TIC: T from Gaia within ``max_dmag`` of ``Tmag``, or G within ``max_dmag`` / 2 of the TIC's ``Gmag``. Among those,
    the one with the TIC's DR2 id wins, else the best mix of separation and brightness. The id alone is not enough: some
    DR2 ids belong to another source in DR3 (2026-12-21: TIC 459548412, Tmag 9.5, was matched to a G = 19 star).
    """
    idx = pd.Series(-1, index=stars.index)
    if gaia.empty:
        return idx
    ids = gaia.source_id.astype("int64").values
    ra, dec, g = gaia.ra.values.astype(float), gaia.dec.values.astype(float), gaia.phot_g_mean_mag.values.astype(float)
    t = gaia_tmag(g, gaia.bp_rp.values)
    for k, r in stars.iterrows():
        near = np.flatnonzero(np.abs(dec - r.dec) < max_sep / 3600)
        sep = cat.angsep_deg(r.ra, r.dec, ra[near], dec[near]) * 3600
        dt, dg = np.abs(t[near] - r.Tmag), np.abs(g[near] - r.Gmag)
        ok = (sep < max_sep) & ((dt < max_dmag) | (dg < max_dmag / 2))
        if not ok.any():
            continue
        dr2 = r.get("gaia_dr2")
        hit = ok & (ids[near] == int(dr2)) if pd.notna(dr2) else np.zeros(len(near), bool)
        score = np.where(ok, sep / 2 + np.fmin(dt, dg), np.inf)
        idx[k] = near[np.flatnonzero(hit)[0] if hit.any() else int(np.argmin(score))]
    return idx


def cone_flags(stars: pd.DataFrame, gaia: pd.DataFrame, vsx: pd.DataFrame, nb_radius_arcsec: float,
               nb_dmag_bright: float = 2.5, nb_dmag_var: float = 4.0) -> pd.DataFrame:
    """Per-star Gaia/VSX quantities for the stars of one cone."""
    j = target_gaia(stars, gaia)
    g_tess = gaia_tmag(gaia.phot_g_mean_mag.values, gaia.bp_rp.values) if len(gaia) else np.array([])
    rows = []
    for (k, r), jj in zip(stars.iterrows(), j.values):
        g_t = gaia.phot_g_mean_mag.values[jj] if jj >= 0 else (r.Gmag if np.isfinite(r.Gmag) else r.Tmag + 0.5)
        rec = dict(gaia_dr3=int(gaia.source_id.values[jj]) if jj >= 0 else pd.NA,
                   ruwe=float(gaia.ruwe.values[jj]) if jj >= 0 else np.nan,
                   gaia_varflag=(str(gaia.phot_variable_flag.values[jj]) == "VARIABLE") if jj >= 0 else False,
                   # the TIC Tmag disagrees with Gaia by > 1 mag (e.g. TIC 276204127: Tmag 9.0, G 13.2): don't trust it
                   tmag_mismatch=bool(jj >= 0 and abs(g_tess[jj] - r.Tmag) > 1))
        if not gaia.empty:
            sep = cat.angsep_deg(r.ra, r.dec, gaia.ra.values, gaia.dec.values) * 3600
            nb = (sep < nb_radius_arcsec) & (np.arange(len(gaia)) != jj) & (sep > 0.5)
            dg = gaia.phot_g_mean_mag.values[nb] - g_t
            rec["nb_n"] = int(nb.sum())
            rec["nb_flux_ratio"] = float(np.sum(10 ** (-0.4 * dg))) if nb.any() else 0.0
            rec["nb_brightest_dG"] = float(dg.min()) if nb.any() else np.nan
            isvar = gaia.phot_variable_flag.values[nb] == "VARIABLE"
            rec["nb_var_gaia_ids"] = ";".join(str(int(s)) for s in gaia.source_id.values[nb][isvar & (dg < nb_dmag_var)])
        vt, vn = "", ""
        if not vsx.empty and "ra" in vsx:
            sv = cat.angsep_deg(r.ra, r.dec, vsx.ra.values, vsx.dec.values) * 3600
            if (sv < 3).any():
                vt = str(vsx.Type.values[int(np.argmin(sv))])
            near = (sv >= 3) & (sv < nb_radius_arcsec)
            mx = pd.to_numeric(vsx["max"], errors="coerce").values
            near &= ~(mx > r.Tmag + nb_dmag_var + 1)  # VSX max is in various bands: be generous
            vn = ";".join(str(x) for x in vsx.Type.values[near])
        rec["vsx_type"], rec["nb_vsx_types"] = vt, vn
        rows.append(rec)
    return pd.DataFrame(rows, index=stars.index)


TARS_COLS = ["TICID", "adopted_period", "flag_multiple_periods", "flag_possible_binary", "final_n_contams",
             "flag_one_cvz_sector", "flag_doubled_period", "n_secs"]


def load_tars() -> pd.DataFrame | None:
    """TARS Table 2 (the default catalogue, Boyle, Bouma & Mann 2026; Rae 2026-12-16: Table 2 only, not the looser
    per-sector Table 4): TIC, adopted period and quality columns, or None when the file hasn't been downloaded."""
    if not TARS_PATH.exists():
        return None
    d = pd.read_csv(TARS_PATH, usecols=TARS_COLS)
    d = d.rename(columns={"TICID": "tic", **{c: "tars_" + c for c in TARS_COLS[1:]}})
    d["tic"] = d.tic.astype(np.int64)
    return d.drop_duplicates("tic")


def flags_and_class(df: pd.DataFrame, tars: pd.DataFrame | None, gaia_cls: pd.DataFrame, gaia_rot: set, ebs: set) -> pd.DataFrame:
    """Boolean catalogue flags, provisional class and reasons."""
    cls = gaia_cls.set_index("source_id")["best_class_name"].to_dict() if len(gaia_cls) else {}
    df["gaia_class"] = df.gaia_dr3.map(lambda s: cls.get(int(s), "") if pd.notna(s) else "")
    var_nb_ids = df.nb_var_gaia_ids.fillna("").astype(str)
    d_lmc = cat.angsep_deg(df.ra, df.dec, *LMC)
    d_smc = cat.angsep_deg(df.ra, df.dec, *SMC)
    f = pd.DataFrame(index=df.index)
    f["known_rotator"] = df.tic.isin(set(tars.tic)) if tars is not None else False
    f["gaia_variable_class"] = df.gaia_class.ne("")
    f["gaia_rotation_modulation"] = df.gaia_dr3.map(lambda s: pd.notna(s) and int(s) in gaia_rot)
    f["gaia_varflag_unclassified"] = df.gaia_varflag.astype(bool) & ~f.gaia_variable_class
    f["vsx_variable"] = df.vsx_type.fillna("").astype(str).ne("")
    f["eb_catalog"] = df.tic.isin(ebs)
    f["variable_neighbour"] = var_nb_ids.ne("") | df.nb_vsx_types.fillna("").astype(str).ne("")
    f["blend_contratio"] = df.contratio > 0.2
    f["bright_neighbour"] = df.nb_brightest_dG < 2.5
    f["high_ruwe"] = df.ruwe > 1.4
    f["near_lmc"] = d_lmc < 8
    f["near_smc"] = d_smc < 4
    out = [npl.catalog_class(r) for r in f.to_dict("records")]
    df = pd.concat([df, f.add_prefix("f_")], axis=1)
    df["catalog_class"] = [c for c, _ in out]
    df["catalog_reasons"] = [r for _, r in out]
    df["tars_checked"] = tars is not None
    return df


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n-cones", type=int, default=500)
    ap.add_argument("--floor", type=int, default=12)
    ap.add_argument("--radius", type=float, default=0.2, help="cone radius (deg)")
    ap.add_argument("--nb-radius", type=float, default=42.0, help="neighbour radius (arcsec; 2 TESS pixels)")
    ap.add_argument("--seed", type=int, default=102)
    a = ap.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    cones, area = place_cones(a.n_cones, a.floor, a.radius, a.seed)
    cones.to_csv(OUT / "cones.csv", index=False)
    print(f"{len(cones)} cones in {cones.cell.nunique()} cells", flush=True)

    frames = []
    pad = a.nb_radius / 3600
    for c in cones.itertuples():
        t = cat.tic_cone(c.ra, c.dec, c.radius)
        if t.empty:
            continue
        g = cat.gaia_cone(c.ra, c.dec, c.radius + pad)
        v = cat.vsx_cone(c.ra, c.dec, c.radius + pad)
        t = t.assign(cone=c.cone, cell=c.cell, weight=c.weight)
        t = pd.concat([t, cone_flags(t, g, v, a.nb_radius)], axis=1)
        frames.append(t)
        if c.cone % 25 == 0:
            print(f"cone {c.cone}: {sum(len(x) for x in frames)} stars so far", flush=True)
    df = pd.concat(frames, ignore_index=True)
    n0 = len(df)

    # removals (recorded, then dropped)
    val = pd.read_csv(REPO / "datasets" / "tess_validation_v1.csv", usecols=["tic"])
    toi = cat.toi_and_host_tics()
    df["removed"] = ""
    df.loc[df.objType.astype(str).str.upper().ne("STAR"), "removed"] = "not_star"
    df.loc[df.disposition.fillna("").astype(str).ne("") & df.removed.eq(""), "removed"] = "tic_disposition"
    df.loc[df.tic.isin(set(val.tic.astype(np.int64))) & df.removed.eq(""), "removed"] = "tess_validation_v1"
    df.loc[df.tic.isin(toi) & df.removed.eq(""), "removed"] = "toi_or_host"
    df = df.drop_duplicates("tic", keep="first")  # overlapping cones (rare)

    # Gaia variability tables for flagged targets
    ids = df.loc[df.gaia_varflag.astype(bool), "gaia_dr3"].dropna().astype("int64")
    gcls = cat.gaia_vari_by_id("vari_classifier_result", "source_id, best_class_name, best_class_score", ids)
    grot = cat.gaia_vari_by_id("vari_rotation_modulation", "source_id, best_rotation_period", ids)
    tars = load_tars()
    if tars is not None:
        df = df.merge(tars, on="tic", how="left")
    if tars is None:
        print("WARNING: TARS table not present; known_rotator flag not applied", flush=True)
    df = flags_and_class(df, tars, gcls, set(grot.source_id.astype("int64")), cat.prsa_eb_tics())
    df.to_csv(OUT / "parent_catalog.csv.gz", index=False)
    print(f"{n0} TIC rows; {len(df)} unique; removed: {df.removed.value_counts().to_dict()}")
    print(df[df.removed.eq("")].catalog_class.value_counts().to_dict())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
