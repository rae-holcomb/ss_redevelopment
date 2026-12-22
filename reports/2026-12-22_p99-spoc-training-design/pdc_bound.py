#!/usr/bin/env python3
"""How much of a slow signal could SPOC's PDC correction remove at most? (P99 design)

PDC subtracts from each star a combination of trends shared by its CCD (co-trending basis vectors, CBVs). Every star's
correction (SAP minus PDCSAP, after undoing the crowding term) therefore lies in the space of those vectors, so the
vectors can be recovered from stars that share a CCD and sector, without downloading them. Fitting them to a pure sinusoid by plain
least squares gives the largest loss; no loss at all is the other limit. The real PDC weighs a prior (Smith+2012,
Stumpe+2014) and falls in between. Reads ~200 small files from Data_Vault with one process. Writes data/pdc_bound*.csv.
"""
import os, sys, warnings
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "claude_files"))
import determinism
determinism.pin_blas_threads()
import numpy as np, pandas as pd
from astropy.io import fits
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = "/Volumes/Data_Vault/p102_quiet_noise/"
POOL = sys.argv[1]  # the P113 list (csv.gz)
PERIODS = np.array([1, 2, 3, 5, 7, 8.5, 10, 12, 13.7, 16, 20, 25, 30, 40.]); N_PHASE = 12; KS = (4, 8)

idx = pd.read_csv(ROOT + "files_index.csv"); idx = idx[(idx["product"] == "spoc") & idx.relpath.str.endswith("lc.fits")]
idx = idx.merge(pd.read_csv(POOL, low_memory=False)[["tic", "cone", "Tmag"]], on="tic")
n = idx.groupby(["cone", "sector"]).size(); n = n[n >= 12].reset_index(name="n")
n["era"] = np.where(n.sector < 27, "30 min", np.where(n.sector < 56, "10 min", "200 s"))
pick = (n.sample(frac=1, random_state=99).sort_values("n", ascending=False, kind="stable").drop_duplicates(["cone", "era"])
        .groupby("era", group_keys=False).head(5))
print(pick.to_string(), flush=True)
rows, comp = [], []
for _, g in pick.iterrows():
    ff = idx[(idx.cone == g.cone) & (idx.sector == g.sector)]
    stars, ccd = [], []
    for rp in ff.relpath:
        with fits.open(ROOT + rp) as h:
            d, hd = h[1].data, h[1].header
            q = (d["QUALITY"] & 175) == 0
            t, s, p, c = d["TIME"].astype(float), d["SAP_FLUX"].astype(float), d["PDCSAP_FLUX"].astype(float), hd.get("CROWDSAP") or 1.0
            ccd.append((h[0].header.get("CAMERA"), h[0].header.get("CCD"))); stars.append((d["CADENCENO"], t, np.where(q, s, np.nan), np.where(q, p, np.nan), c))
    top = pd.Series(ccd).value_counts().index[0]
    stars = [x for x, y in zip(stars, ccd) if y == top]
    cad = sorted(set.intersection(*[set(x[0]) for x in stars])); C = []
    for cn, t, s, p, c in stars:
        k = np.isin(cn, cad); s, p, tt = s[k], p[k], t[k]
        C.append((s / np.nanmedian(s) - 1) - c * (p / np.nanmedian(p) - 1))
    C = np.array(C); good = np.isfinite(C).all(0) & np.isfinite(tt); C, tt = C[:, good], tt[good]
    C -= C.mean(1, keepdims=True); U = C / np.std(C, axis=1, keepdims=True)
    sv = np.linalg.svd(U, compute_uv=True, full_matrices=False)
    var = np.cumsum(sv[1] ** 2) / np.sum(sv[1] ** 2)
    loo = []  # is a star's correction predicted by its neighbours' ones?
    for i in range(len(U)):
        V = np.linalg.svd(np.delete(U, i, 0), full_matrices=False)[2][:min(8, len(U) - 1)]
        loo.append(1 - np.sum((U[i] - V.T @ (V @ U[i])) ** 2) / np.sum(U[i] ** 2))
    comp.append(dict(cone=g.cone, sector=g.sector, era=g.era, n_stars=len(U), camera=top[0], ccd=top[1], n_cad=good.sum(), var4=var[3], var8=var[min(7, len(var) - 1)],
                     loo_median=np.median(loo), loo_p10=np.quantile(loo, .1)))
    print(comp[-1], flush=True)
    for K in KS:
        V = sv[2][:K]
        for P in PERIODS:
            for ph in np.arange(N_PHASE) / N_PHASE:
                y = np.sin(2 * np.pi * (tt / P + ph)); y -= y.mean()
                r = y - V.T @ (V @ y)
                rows.append(dict(cone=g.cone, sector=g.sector, era=g.era, K=K, P=P, phase=ph, kept=float(r @ y / (y @ y)), rms_kept=float(np.sqrt((r @ r) / (y @ y)))))
pd.DataFrame(comp).to_csv(HERE + "/data/pdc_basis.csv", index=False, float_format="%.4f")
d = pd.DataFrame(rows); d.to_csv(HERE + "/data/pdc_bound.csv", index=False, float_format="%.4f")
print(d.groupby(["K", "P"]).rms_kept.quantile([.16, .5, .84]).unstack().round(2))
