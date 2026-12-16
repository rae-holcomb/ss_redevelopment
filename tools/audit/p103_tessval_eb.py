#!/usr/bin/env python3
"""P103: stage-by-stage outcomes of the existing pipeline run on the 33 unlocked P27 TESS EBs (no new pipeline run).

Inputs (read-only):
  * <main>/runs/tessval_v1_l0x_sap_eb/  (scorecard run `tessval_v1_sap_eb`, current comb variant; per_star, per_method,
    per_candidate) -- the validation (unlocked 70%) split only, by construction of the dataset string;
  * the SAP light curves of those stars (<main>/data/tess_validation/spoc/...), to measure how much of the eclipse depth the
    30-min regrid keeps (depth_retained = binned folded eclipse depth on the 30-min grid / native cadence in 10-min bins, at P_orb);
  * <main>/data/p103/tessval_eb_props.csv from p103_eb_share.py (Prsa+2022 morphology and depth ratio -> label class).

Per-star TESS validation values never go in the repo (project rule). The per-star table goes to the main checkout's gitignored
<main>/data/p103/tessval_eb_stages.csv; the report gets aggregates only:
  * data/tessval_eb_summary.csv: counts by stage x value x period bin x label class;
  * data/tessval_eb_gates.csv: how often each gate fails on the label-period candidate of declined stars;
  * data/tessval_eb_depth.csv: distribution summary of the eclipse depth kept by the 30-min regrid.
"""
from __future__ import annotations

import glob
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "claude_files"))
sys.path.insert(0, HERE)
from tess_lc import load_tess_sector, load_tess_star  # noqa: E402

MAIN = "/Users/raeholcomb/Documents/GitHub/ss_redevelopment"
RUN = os.path.join(MAIN, "runs", "tessval_v1_l0x_sap_eb")
LC_ROOT = os.path.join(MAIN, "data", "tess_validation", "spoc")
OUT = os.path.join(REPO, "reports", "2026-12-16_p103-periodic-vars-scope", "data")
PRIVATE = os.path.join(MAIN, "data", "p103")  # gitignored
PBINS = [0, 1, 3, 10, 30, np.inf]
PBIN_LABELS = ["<1d", "1-3d", "3-10d", "10-30d", ">30d"]
TOL = 0.10


def _fold_depth(t, f, p, bin_days):
    """Eclipse depth of the phase-folded light curve: median minus minimum of the binned fold (bins of bin_days)."""
    ok = np.isfinite(f)
    nb = max(10, int(round(p / bin_days)))
    idx = np.minimum(((t[ok] / p) % 1.0 * nb).astype(int), nb - 1)
    s = np.bincount(idx, weights=f[ok], minlength=nb)
    n = np.bincount(idx, minlength=nb)
    b = np.where(n > 0, s / np.maximum(n, 1), np.nan)
    return float(np.nanmedian(b) - np.nanmin(b))


def depth_retained(raw, t, f, p) -> float:
    """Primary-eclipse depth on the 30-min pipeline grid / on native cadence folded in 10-min bins."""
    return _fold_depth(t, f, p, 30 / 1440) / _fold_depth(raw[0], raw[1], p, 10 / 1440)


def main() -> None:
    ps = pd.read_csv(os.path.join(RUN, "per_star.csv"))
    pm = pd.read_csv(os.path.join(RUN, "per_method.csv"))
    pc = pd.read_csv(os.path.join(RUN, "per_candidate.csv"))
    props = pd.read_csv(os.path.join(PRIVATE, "tessval_eb_props.csv"))
    rows = []
    for r in ps.itertuples():
        P = float(r.true_period)
        m = pm[pm.star_id == r.star_id]
        c = pc[pc.star_id == r.star_id]
        rec = dict(star_id=r.star_id, P_orb=P, final_period=r.final_period, final_outcome=r.final_outcome,
                   final_ratio=(r.final_period / P) if pd.notna(r.final_period) else np.nan,
                   decline_gates=r.decline_gates, n_sectors=r.n_sectors)
        for key, tgt in (("Porb", P), ("Porb2", P / 2)):
            near = c[((c.P_fit.fillna(c.P0) - tgt).abs() / tgt <= TOL)]
            rec[f"pooled_{key}"] = bool(len(near))
            rec[f"passed_{key}"] = bool(near.passed_gates.astype(bool).any()) if len(near) else False
            if len(near):
                best = near.sort_values("redchi").iloc[0]
                rec[f"failed_gates_{key}"] = best.failed_gates
        # Stage 1 (all 7 methods): per_method outcome is the best over each method's list vs P_orb
        rec["any_method_Porb"] = bool((m.outcome == "correct").any())
        rec["any_method_Porb2"] = bool((m.outcome == "half").any())
        paths = sorted(glob.glob(os.path.join(LC_ROOT, r.star_id, "*_lc.fits")))
        try:
            lc = load_tess_star(paths, flux_column="SAP_FLUX")
            raws = [load_tess_sector(p, flux_column="SAP_FLUX") for p in paths]
            t0 = lc.meta["t0_btjd"]
            raw = (np.concatenate([x["time"] for x in raws]) - t0, np.concatenate([x["flux"] for x in raws]))
            rec["depth_retained_Porb"] = depth_retained(raw, lc.time, lc.flux, P)
            rec["native_cadence_min"] = float(np.median(np.diff(np.sort(raw[0]))) * 1440)
        except Exception as exc:  # noqa: BLE001
            rec["amp_error"] = f"{type(exc).__name__}: {exc}"
        rows.append(rec)
    d = pd.DataFrame(rows).merge(props.drop_duplicates("star_id")[["star_id", "Morph", "ratio", "geom", "cls_0.8"]], on="star_id", how="left")
    d = d.drop_duplicates("star_id").sort_values("P_orb")
    d.to_csv(os.path.join(PRIVATE, "tessval_eb_stages.csv"), index=False)
    aggregate(d)


def stages(d: pd.DataFrame) -> pd.DataFrame:
    """Per-star stage values under Rae's label rule: 'P' (label period), 'x2' (the other factor of 2 only), '-' (neither)."""
    half = d["cls_0.8"].astype(str).str.contains("P_orb/2")
    pO = d.any_method_Porb | d.pooled_Porb
    pH = d.any_method_Porb2 | d.pooled_Porb2

    def st(lab, oth):
        return np.where(lab, "P", np.where(oth, "x2", "-"))
    out = pd.DataFrame(index=d.index)
    out["label_class"] = np.where(half, "P_orb/2 rule", "P_orb rule")
    out["pbin"] = pd.cut(d.P_orb, PBINS, labels=PBIN_LABELS, right=False).astype(str)
    out["proposed"] = st(np.where(half, pH, pO), np.where(half, pO, pH))
    out["passes_gates"] = st(np.where(half, d.passed_Porb2, d.passed_Porb), np.where(half, d.passed_Porb, d.passed_Porb2))
    fo = d.final_outcome
    at_label = (fo == "half") == half
    out["final"] = np.where(fo == "none", "declined", np.where(fo.isin(["correct", "half"]) & at_label, "P",
                            np.where(fo.isin(["correct", "half", "double"]), "x2", "wrong")))
    out["geom"] = d.geom.fillna("unknown")
    return out


def aggregate(d: pd.DataFrame) -> None:
    s = stages(d)
    long = s.melt(id_vars=["label_class", "pbin", "geom"], value_vars=["proposed", "passes_gates", "final"],
                  var_name="stage", value_name="value")
    agg = long.groupby(["stage", "value", "pbin", "label_class"]).size().rename("n").reset_index()
    agg.to_csv(os.path.join(OUT, "tessval_eb_summary.csv"), index=False)
    dec = d[d.final_outcome == "none"]
    g = pd.concat([dec.failed_gates_Porb, dec.failed_gates_Porb2]).dropna().str.split(";").explode()
    gates = g.value_counts().rename_axis("gate").rename("n_fails").reset_index()
    gates["n_candidates"] = int(dec.failed_gates_Porb.notna().sum() + dec.failed_gates_Porb2.notna().sum())
    gates.to_csv(os.path.join(OUT, "tessval_eb_gates.csv"), index=False)
    dr = d.depth_retained_Porb
    pd.DataFrame([dict(n=int(dr.notna().sum()), median=dr.median(), q25=dr.quantile(.25), q75=dr.quantile(.75),
                       frac_ge_0p5=float((dr >= 0.5).mean()))]).to_csv(os.path.join(OUT, "tessval_eb_depth.csv"), index=False)
    print(pd.crosstab([s.stage if False else s.pbin], s.final))
    print(gates.to_string(index=False))

if __name__ == "__main__":
    main()
