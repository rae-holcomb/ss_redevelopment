#!/usr/bin/env python3
"""P102 step 4b: light-curve checks on the pilot and the final classes (``noise_pool.lc_class``).

Per pilot star, on its downloaded sectors (native cadence, no regridding; ``tess_lc.load_tess_sector``):

* **Primary flux** (decides the class): TESS-SPOC ``PDCSAP_FLUX`` when the star has SPOC files, else QLP ``SAP_FLUX`` with a
  quadratic removed per orbit. The SAP-like flux is analysed too (``sap_*`` columns) but only recorded: it keeps the orbit
  systematics the training set needs.
* **Persistent periodicity** (``noise_pool.persistent_periodicity``, S/N >= ``--persist-snr``): independent sectors, or the
  two orbits of a single sector. Calibrated on the T20 noise stacks (``reports/2026-12-16_p102-quiet-stars``).
* **Common mode:** the S/N at the star's persistent (else strongest) period in each of its cone neighbours, same sector and
  flux (``noise_pool.snr_at`` / ``common_mode_from_snr``; a neighbour without SPOC is compared on its QLP flux): shared by
  >= ``--cm-frac`` of the neighbour star-sectors -> ``systematic_common_mode`` (kept).
* **Excess RMS:** robust 1-h RMS vs Tmag, fitted per (product, cadence) over all pilot stars (``noise_pool.excess_rms``).
* **Box dips** (BLS, per sector, P <= 13 d) and **flares** (upward outlier runs), per sector.

Writes ``data/p102/pilot_lc_sectors.csv`` (one row per star x sector x flux) and ``data/p102/pilot_classes.csv``
(one row per star). Reads the pilot light curves (drive; 1 process, resumable by re-running: it only reads).

Usage: python tools/quiet_stars/lc_checks.py [--root DIR] [--persist-snr 12]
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
import tess_lc  # noqa: E402
from pilot import resolve_root  # noqa: E402

OUT = cat.main_checkout() / "data" / "p102"
FLUX_KIND = {("spoc", "PDCSAP_FLUX"): "pdc_like", ("spoc", "SAP_FLUX"): "sap_like", ("qlp", "SAP_FLUX"): "sap_like"}


def rms_1h(t, y) -> float:
    """Robust RMS of the flux averaged in 1-h bins (a CDPP-like noise level)."""
    if t.size < 10:
        return np.nan
    b = np.floor((t - t[0]) * 24).astype(int)
    s = np.bincount(b, y)
    c = np.bincount(b)
    m = c > 0
    return npl.robust_std(s[m] / c[m])


def load_star(idx: pd.DataFrame, root: Path) -> dict:
    """{(product, column): [(sector, t, y, cadence_s), ...]} for one star; flagged cadences removed; 5-sigma clipped."""
    out: dict = {}
    for r in idx.itertuples():
        cols = ["SAP_FLUX", "PDCSAP_FLUX"] if r.product == "spoc" else ["SAP_FLUX"]
        for col in cols:
            try:
                d = tess_lc.load_tess_sector(root / r.relpath, flux_column=col)
            except Exception as e:  # noqa: BLE001
                print(f"  skip {r.relpath} {col}: {e}")
                continue
            t, y = d["time"], d["flux"]
            if t.size < 3:  # an (almost) empty sector file: no cadence, nothing to test (bulk batch 1, 2026-12-16)
                print(f"  skip {r.relpath} {col}: {t.size} points")
                continue
            if col == "SAP_FLUX" or r.product == "qlp":
                y = npl.detrend_segments(t, y, gap_days=0.5, deg=2) if r.product == "qlp" else y
            ok = npl.sigma_clip_mask(y, 5.0) if r.product == "qlp" else np.isfinite(y)
            cad = float(np.median(np.diff(t)) * 86400) if t.size > 2 else np.nan
            out.setdefault((r.product, col), []).append((int(d["sector"] or r.sector), t[ok], y[ok], cad))
    return out


def best_bls(m: pd.DataFrame) -> dict:
    """The sector whose dip is most significant relative to its bumps (needs depth S/N >= 7 to count)."""
    if not m.bls_depth_snr.notna().any():
        return dict(bls_depth_snr=np.nan, bls_n_events=0, bls_period=np.nan, bls_dip_to_bump=np.nan)
    score = np.where(m.bls_depth_snr >= 7, m.bls_dip_to_bump.fillna(0), 0) + 1e-6 * m.bls_depth_snr.fillna(0)
    r = m.iloc[int(np.argmax(score))]
    return dict(bls_depth_snr=float(r.bls_depth_snr), bls_n_events=int(r.bls_n_events), bls_period=float(r.bls_period),
                bls_dip_to_bump=float(r.bls_dip_to_bump))


def primary_key(lcs: dict):
    if ("spoc", "PDCSAP_FLUX") in lcs:
        return ("spoc", "PDCSAP_FLUX")
    if ("qlp", "SAP_FLUX") in lcs:
        return ("qlp", "SAP_FLUX")
    return None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--root", default=None)
    ap.add_argument("--persist-snr", type=float, default=12.0)
    ap.add_argument("--cm-snr", type=float, default=8.0, help="neighbour S/N at the star's period that counts as shared")
    ap.add_argument("--cm-frac", type=float, default=0.3,
                    help="fraction of neighbour star-sectors sharing it for common mode (fainter neighbours reach lower "
                         "S/N, so 0.5 missed signals shared by 3-4 of 8-10; pilot, 2026-12-16)")
    a = ap.parse_args(argv)
    root = resolve_root(a.root)
    if str(root).startswith("/Volumes/") and not Path("/Volumes/Data_Vault").exists():
        sys.exit("plug in the Data_Vault drive")
    stars = pd.read_csv(OUT / "pilot_stars.csv")
    index = pd.read_csv(root / "files_index.csv")
    index = index[index.status.isin(["done", "skipped"])]

    lcs = {}
    for tic in stars.tic:
        lcs[int(tic)] = load_star(index[index.tic.eq(tic)], root)
    print(f"loaded {sum(1 for v in lcs.values() if v)} stars with light curves", flush=True)

    # --- per star x sector x flux: noise, peaks, dips, flares ---
    rows = []
    for s in stars.itertuples():
        for (prod, col), secs in lcs[int(s.tic)].items():
            for sec, t, y, cad in secs:
                pk = npl.ls_peak(t, y)
                bls = npl.box_dip_search(t, y, pmax=13.0)
                fl = npl.flare_search(t, y)
                rows.append(dict(tic=int(s.tic), cone=s.cone, Tmag=s.Tmag, product=prod, flux_column=col,
                                 flux_kind=FLUX_KIND[(prod, col)], sector=sec, cadence_s=round(cad),
                                 n_points=int(t.size), rms_1h=rms_1h(t, y), rms_pt=npl.robust_std(y),
                                 top_P=pk.period if pk else np.nan, top_snr=pk.snr if pk else np.nan,
                                 top_amp=pk.amp if pk else np.nan, **bls, **fl))
    sec_df = pd.DataFrame(rows)
    grp = sec_df["product"] + "_" + sec_df.flux_column + "_" + sec_df.cadence_s.astype(str)
    sec_df["excess_rms"] = npl.excess_rms(sec_df.rms_1h.values, sec_df.Tmag.values, grp.values)
    sec_df.to_csv(OUT / "pilot_lc_sectors.csv", index=False)

    # --- per star: persistence on primary and SAP-like flux, common mode, class ---
    out = []
    for s in stars.itertuples():
        L = lcs[int(s.tic)]
        key = primary_key(L)
        rec = dict(tic=int(s.tic), cone=s.cone, cell=s.cell, Tmag=s.Tmag, catalog_class=s.catalog_class,
                   catalog_reasons=s.catalog_reasons if isinstance(s.catalog_reasons, str) else "",
                   primary=None if key is None else f"{key[0]}:{key[1]}")
        if key is None:
            rec["lc_class"] = "no_data"
            out.append(rec)
            continue
        secs = L[key]
        segs = [(t, y) for _, t, y, _ in secs] if len(secs) >= 2 else npl.star_segments(secs[0][1], secs[0][2])
        pp = npl.persistent_periodicity(segs, snr_min=a.persist_snr)
        rec.update({k: pp[k] for k in ("n_segments", "persistent", "P_persist", "snr_persist", "amp_persist",
                                       "P_ref", "snr_ref", "amp_ref")})
        # common mode: neighbours (same cone) at the star's period, same sectors and flux
        P = pp["P_persist"] if pp["persistent"] else pp["P_ref"]
        nb_snr = []
        for nb in stars[(stars.cone == s.cone) & (stars.tic != s.tic)].tic:
            Ln = lcs[int(nb)]
            nkey = key if key in Ln else ("qlp", "SAP_FLUX")  # neighbour without SPOC: its QLP flux
            for sec, t, y, _ in Ln.get(nkey, []):
                if sec in {x[0] for x in secs}:
                    nb_snr.append(npl.snr_at(t, y, P))
        cm = npl.common_mode_from_snr(nb_snr, snr_min=a.cm_snr, min_frac=a.cm_frac)
        rec.update(cm)
        sap_key = ("spoc", "SAP_FLUX") if ("spoc", "SAP_FLUX") in L else ("qlp", "SAP_FLUX")
        if sap_key in L:
            ss = L[sap_key]
            sg = [(t, y) for _, t, y, _ in ss] if len(ss) >= 2 else npl.star_segments(ss[0][1], ss[0][2])
            sp = npl.persistent_periodicity(sg, snr_min=a.persist_snr)
            rec.update(sap_flux=f"{sap_key[0]}:SAP_FLUX", sap_persistent=sp["persistent"], sap_P_persist=sp["P_persist"],
                       sap_snr_persist=sp["snr_persist"], sap_P_ref=sp["P_ref"], sap_snr_ref=sp["snr_ref"])
        m = sec_df[(sec_df.tic == s.tic) & (sec_df["product"] == key[0]) & (sec_df.flux_column == key[1])]
        rec.update(excess_rms=float(m.excess_rms.median()), rms_1h=float(m.rms_1h.median()),
                   **best_bls(m),
                   flare_rate_per_day=float(m.n_flares.sum() / max(1e-9, m.n_points.sum() * m.cadence_s.median() / 86400)),
                   sectors=json.dumps(sorted(x[0] for x in secs)), cadences=json.dumps(sorted({round(x[3]) for x in secs})))
        rec["lc_class"], rec["lc_reasons"] = npl.lc_class(s.catalog_class, rec["catalog_reasons"], rec)
        out.append(rec)
    res = pd.DataFrame(out)
    res.to_csv(OUT / "pilot_classes.csv", index=False)
    print(res.lc_class.value_counts().to_dict())
    print(pd.crosstab(res.catalog_class, res.lc_class))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
