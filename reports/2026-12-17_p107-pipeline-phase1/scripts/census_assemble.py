"""Assemble the P107 coverage census from the cone sample (TARS target population) and the TARS-catalog sample.

Inputs (main checkout, gitignored): data/p107/census/cones/*.json (census_cones.py), obs_targets/ and obs_catalog/
(census_obs.py), catalog_sample.csv. Output: report data/census_*.csv (per-star coverage of public TIC stars, with any
tess_validation_v1 star dropped, and the aggregate tables).

Counting rules: one star-sector = one (provenance, TIC, sector) record, sectors 1-96 only (TARS's range), SPOC = 2-min/20-s
target-pixel light curves. Cone sample: every cone weighs the same (area-uniform), so star counts scale to the population
by 7,481,412 / n_sample. Uncertainties: bootstrap over cones.
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

M = "/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p107/census"
REP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
VAL = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "datasets", "tess_validation_v1.csv")
PROVS = ["TARS", "TESS-SPOC", "SPOC", "QLP", "TGLC", "GSFC-ELEANOR-LITE", "TASOC", "CDIPS", "T16"]
N_TARGETS = 7_481_412
N_CATALOG = 1_046_317
SMAX = 96


def cone_stars():
    rows = []
    for f in sorted(glob.glob(os.path.join(M, "cones", "cone_*.json"))):
        r = json.load(open(f))
        s = pd.DataFrame(r["stars"])
        if len(s):
            s["cone"] = r["i"]
            rows.append(s)
    s = pd.concat(rows, ignore_index=True)
    s["tic"] = s.ID.astype(np.int64)
    s = s.drop_duplicates("tic")
    n_cones = len(glob.glob(os.path.join(M, "cones", "cone_*.json")))
    return s, n_cones


def obs_table(d):
    o = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(M, d, "b*.csv")))], ignore_index=True)
    o = o[o.target_name.astype(str).str.fullmatch(r"\d+")]
    o["tic"] = o.target_name.astype(np.int64)
    o["sector"] = o.sequence_number.astype(int)
    o = o[o.sector <= SMAX]
    return o.drop_duplicates(["provenance_name", "tic", "sector"])


def coverage(stars, o):
    n = o.groupby(["tic", "provenance_name"]).size().unstack(fill_value=0).reindex(columns=PROVS, fill_value=0)
    n.columns = [f"n_{c}" for c in n.columns]
    out = stars.merge(n, left_on="tic", right_index=True, how="left").fillna({c: 0 for c in n.columns})
    # union of FFI products other than TARS (any non-TARS FFI light curve)
    return out


def frac_table(cov, label, weight_col=None):
    rows = []
    for p in PROVS:
        c = cov[f"n_{p}"]
        for k in (1, 4, 13):
            rows.append(dict(sample=label, product=p, min_sectors=k, frac=float((c >= k).mean()), n=len(c)))
    return pd.DataFrame(rows)


def boot_frac(cov, n_boot=300, seed=0):
    rng = np.random.default_rng(seed)
    cones = cov.cone.unique()
    g = {c: cov.index[cov.cone == c].values for c in cones}
    res = []
    for _ in range(n_boot):
        pick = rng.choice(cones, cones.size)
        idx = np.concatenate([g[c] for c in pick])
        sub = cov.loc[idx]
        res.append({(p, k): (sub[f"n_{p}"] >= k).mean() for p in PROVS for k in (1, 4, 13)})
    b = pd.DataFrame(res)
    return b.quantile(0.16), b.quantile(0.84)


def main():
    val = set(pd.read_csv(VAL).tic)
    stars, n_cones = cone_stars()
    print("cones", n_cones, "stars", len(stars), "validation stars in sample (dropped):", stars.tic.isin(val).sum())
    stars = stars[~stars.tic.isin(val)].reset_index(drop=True)
    o = obs_table("obs_targets")
    cov = coverage(stars, o)
    cov["dist_pc"] = 1000.0 / cov.plx
    cat = pd.read_csv(os.path.join(M, "catalog_sample.csv"))
    cat = cat[~cat.tic.isin(val)].reset_index(drop=True)
    oc = obs_table("obs_catalog")
    covc = coverage(cat, oc)
    covc["dist_pc"] = 1000.0 / covc.parallax
    keep = ["tic", "cone", "Tmag", "plx", "dist_pc", "Teff", "contratio"] + [f"n_{p}" for p in PROVS]
    cov[keep].to_csv(os.path.join(REP, "census_targets_sample.csv"), index=False)
    covc[["tic", "Tmag", "parallax", "dist_pc", "teff", "adopted_period", "n_obs_tars"] + [f"n_{p}" for p in PROVS]].to_csv(
        os.path.join(REP, "census_catalog_sample.csv"), index=False)
    lo, hi = boot_frac(cov)
    ft = frac_table(cov, "TARS targets (cone sample)")
    ft["lo68"] = [lo[(r.product, r.min_sectors)] for r in ft.itertuples()]
    ft["hi68"] = [hi[(r.product, r.min_sectors)] for r in ft.itertuples()]
    fc = frac_table(covc, "TARS catalog (random 20k)")
    p = np.array([fc.frac]).ravel()
    fc["lo68"] = p - np.sqrt(p * (1 - p) / fc.n)
    fc["hi68"] = p + np.sqrt(p * (1 - p) / fc.n)
    f = pd.concat([ft, fc])
    f.to_csv(os.path.join(REP, "census_coverage_fractions.csv"), index=False)
    print(f.pivot_table(index="product", columns=["sample", "min_sectors"], values="frac").round(3).to_string())
    # star-sectors within the TARS target population, scaled up from the cone sample
    scale = N_TARGETS / len(cov)
    ss = pd.DataFrame(dict(product=PROVS,
                           stars_est=[float((cov[f"n_{p}"] >= 1).sum() * scale) for p in PROVS],
                           star_sectors_est=[float(cov[f"n_{p}"].sum() * scale) for p in PROVS],
                           mean_sectors_if_covered=[float(cov.loc[cov[f"n_{p}"] > 0, f"n_{p}"].mean()) for p in PROVS]))
    ss.to_csv(os.path.join(REP, "census_totals_in_tars_population.csv"), index=False)
    print(ss.round(0).to_string())
    # Tmag and distance bins
    tb = np.arange(4, 16.5, 1.0)
    db = np.array([0, 50, 100, 200, 300, 400, 500])
    rows = []
    for name, col, bins in [("Tmag", "Tmag", tb), ("dist_pc", "dist_pc", db)]:
        cov["bin"] = pd.cut(cov[col], bins)
        for b, g in cov.groupby("bin", observed=True):
            for p in PROVS:
                c = g[f"n_{p}"]
                rows.append(dict(axis=name, lo=b.left, hi=b.right, product=p, n_stars=len(g),
                                 frac_ge1=(c >= 1).mean(), frac_ge4=(c >= 4).mean(), frac_ge13=(c >= 13).mean(),
                                 stars_est=(c >= 1).sum() * scale, star_sectors_est=c.sum() * scale))
    pd.DataFrame(rows).to_csv(os.path.join(REP, "census_by_bin.csv"), index=False)
    # cadence per product (from t_exptime in the records)
    cad = o.groupby(["provenance_name", "t_exptime"]).size().rename("n_records").reset_index()
    cad.to_csv(os.path.join(REP, "census_cadences.csv"), index=False)
    o2 = o[o.tic.isin(cov.tic)].copy()
    o2["era"] = np.select([o2.sector <= 26, o2.sector <= 55], ["S1-26 (30 min)", "S27-55 (10 min)"], "S56+ (200 s)")
    era = (o2.groupby(["provenance_name", "era"]).size() * scale).rename("star_sectors_est").reset_index()
    era.to_csv(os.path.join(REP, "census_star_sectors_by_era.csv"), index=False)
    sec = o.groupby("provenance_name").sector.agg(["min", "max", "nunique"]).reset_index()
    sec.to_csv(os.path.join(REP, "census_sector_range.csv"), index=False)
    print(sec.to_string())


if __name__ == "__main__":
    main()
