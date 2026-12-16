#!/usr/bin/env python3
"""P103: choose the probe stars (TESS pulsators from Gaia DR3 variability tables; WG6 Roman-cadence objects).

TESS pulsators (truth = Gaia DR3 period, via the VizieR copy I/358, CfA mirror; cached by tools/validation_set/vo.py):
  * RRab:  I/358/vrrlyr  `PF` (Clementini+2023), G 10-11, PF 0.45-0.7 d;
  * Cepheid: I/358/vcep `PF` and `Class` (Ripepi+2023), G 8-10.5, PF 3-10 d;
  * gamma Dor / delta Sct: I/358/vmsosc `Freq1` (Gaia DR3 main-sequence oscillators, De Ridder+2023), gamma Dor
    Freq1 0.4-2.5 /d, delta Sct Freq1 5-9 /d (P 0.11-0.2 d, inside the in-scope P >= 0.1 d), large amplitude.
Each is matched to a TIC (TIC v8 `GAIA` = DR2 source id, equal to DR3 for these bright stars) with Tmag <= 11, and stars in
datasets/tess_validation_v1.csv are excluded (never the locked 30%; we skip the whole set to be safe). The TESS-SPOC FFI file
list comes from MAST metadata (tools/download_tess_validation.query_plan).

WG6 (Roman resampled, improved noise, `datasets/wg6_roman_v0.csv`, eval_set == dev only): one object per class, season 1,
the one closest to the class median log period.

Writes reports/2026-12-16_p103-periodic-vars-scope/data/probe_candidates.csv (all candidates seen) and
probe_round<k>.csv (the stars chosen for round k).

Usage: python tools/audit/p103_select_probe.py --round 1
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(REPO, "reports", "2026-12-16_p103-periodic-vars-scope", "data")
MAIN_DATA = "/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data"
os.environ.setdefault("P27_CACHE", os.path.join(MAIN_DATA, "p103", "vizier_cache"))
sys.path.insert(0, os.path.join(REPO, "tools", "validation_set"))
sys.path.insert(0, os.path.join(REPO, "tools"))
import vo  # noqa: E402

GAIA = {
    "RRab": ("I/358/vrrlyr", "Source,PF,Gmagavg,ptpG", "&Gmagavg=10..11&PF=0.45..0.7", "PF", None),
    "Cepheid": ("I/358/vcep", "Source,PF,Gmagavg,ptpG,Class", "&Gmagavg=8..10.5&PF=3..10", "PF", None),
    "gamma Dor": ("I/358/vmsosc", "Source,Freq1,AmpGFreq1,fapGFreq1", "&Freq1=0.4..2.5&AmpGFreq1=0.02..0.2", "Freq1", "freq"),
    "delta Sct": ("I/358/vmsosc", "Source,Freq1,AmpGFreq1,fapGFreq1", "&Freq1=5..9&AmpGFreq1=0.05..0.4", "Freq1", "freq"),
}
# round 2 (Rae's OK 2026-12-16, via the coordinator): extra Gaia pools
GAIA2 = {
    "RRc": ("I/358/vrrlyr", "Source,P1O,Gmagavg", "&Gmagavg=10..11&P1O=0.25..0.42", "P1O", None),
    "delta Sct": ("I/358/vmsosc", "Source,Freq1,AmpGFreq1,fapGFreq1", "&Freq1=5..10&AmpGFreq1=0.02..0.4", "Freq1", "freq"),
    "red-giant SR": ("I/358/vlpv", "Source,Freq,Amp,RA_ICRS,DE_ICRS",
                     "&Freq=0.0125..0.05&RA_ICRS=255..285&DE_ICRS=60..72", "Freq", "freq"),  # TESS northern CVZ
}
TMAG_MAX = 11.0
N_PER_CLASS = 25


def gaia_candidates(pools=None, n=N_PER_CLASS) -> pd.DataFrame:
    rows = []
    for cls, (tab, cols, flt, pcol, kind) in (pools or GAIA).items():
        d = vo.vizier_table(tab, cols, extra=flt + f"&-out.max={n}")
        d = d.head(n).copy()
        d["P_true"] = 1.0 / d[pcol] if kind == "freq" else d[pcol]
        d["cls"] = cls
        d["truth_ref"] = {"I/358/vrrlyr": "Gaia DR3 vari_rrlyrae PF (Clementini+2023)",
                          "I/358/vcep": "Gaia DR3 vari_cepheid PF (Ripepi+2023)",
                          "I/358/vmsosc": "Gaia DR3 vari_ms_oscillator Freq1 (Gaia Collab., De Ridder+2023)",
                          "I/358/vlpv": "Gaia DR3 vari_long_period_variable Freq (Lebzelter+2023)"}[tab]
        if "Class" in d:
            d["subtype"] = d["Class"].astype(str).str.strip()
        rows.append(d[["Source", "cls", "P_true", "truth_ref"] + (["subtype"] if "subtype" in d else [])])
    g = pd.concat(rows, ignore_index=True)
    t = vo.mast_invoke({"service": "Mast.Catalogs.Filtered.Tic", "format": "json",
                        "params": {"columns": "ID,GAIA,Tmag,Teff,logg,contratio",
                                   "filters": [{"paramName": "GAIA", "values": [str(int(x)) for x in g["Source"]]}]},
                        "pagesize": 5000, "page": 1})
    tt = pd.DataFrame(t["data"]).rename(columns={"ID": "tic", "GAIA": "Source"})
    tt["Source"] = tt["Source"].astype("int64")
    g["Source"] = g["Source"].astype("int64")
    g = g.merge(tt, on="Source", how="left")
    tv = set(pd.read_csv(os.path.join(REPO, "datasets", "tess_validation_v1.csv"))["tic"].astype(int))
    g["in_tessval"] = g["tic"].isin(tv)
    g["source"] = "TESS"
    return g


def wg6_candidates() -> pd.DataFrame:
    w = pd.read_csv(os.path.join(REPO, "datasets", "wg6_roman_v0.csv"))
    w = w[(w["eval_set"] == "dev") & (w["season"] == 1) & (w["cls"].isin(["ECL", "ELL", "T2CEP", "RRLYR", "CEP", "DSCT", "HB"]))]
    w = w.assign(source="WG6 Roman", truth_ref="OGLE OCVS")
    return w[["star_id", "obj_id", "cls", "subtype", "P_true", "P_phot_expected", "is_eb", "source", "truth_ref"]]


def _median_pick(d: pd.DataFrame) -> pd.Series:
    """The object whose log period is closest to its class median (a typical member, not the first in the file)."""
    lp = np.log10(d["P_true"])
    return d.iloc[int(np.argmin(np.abs(lp - lp.median()).to_numpy()))]


def _eb_label_rule(geom: str, ratio: float, thr: float = 0.8) -> str:
    """'half' (contact/ellipsoidal/near-equal: label P_orb/2) or 'orb' (detached, unequal: label P_orb)."""
    if geom in ("contact", "ellipsoidal", "contact/ellipsoidal") or (np.isfinite(ratio) and ratio >= thr):
        return "half"
    return "orb"


def round2(ok: pd.DataFrame, w: pd.DataFrame) -> tuple:
    """13 TESS + 12 WG6 stars, none from round 1 (see the module docstring)."""
    r1 = set(pd.read_csv(os.path.join(OUT, "probe_round1.csv"))["star_id"])
    ok = ok[~("TIC" + ok["tic"].astype(int).astype(str)).isin(r1)]
    g2 = gaia_candidates(GAIA2, n=60)
    g2[~g2["in_tessval"]].to_csv(os.path.join(OUT, "probe_candidates_tess_round2.csv"), index=False)
    ok2 = g2[(g2["tic"].notna()) & (g2["Tmag"] <= TMAG_MAX) & (~g2["in_tessval"]) & (g2["contratio"].fillna(0) < 0.2)]
    ok2 = ok2[~("TIC" + ok2["tic"].astype(int).astype(str)).isin(r1)]
    picks = []
    cep = ok[ok.cls == "Cepheid"]
    picks += [cep[cep.subtype == "DCEP"].iloc[0], cep[cep.subtype == "T2CEP"].iloc[0]]
    picks += [ok[ok.cls == "RRab"].iloc[1], ok2[ok2.cls == "RRc"].iloc[0]]
    picks += list(ok[ok.cls == "gamma Dor"].iloc[1:3].itertuples(index=False))
    ds = ok2[ok2.cls == "delta Sct"]
    picks += [ds[ds.P_true.between(0.1, 0.125)].iloc[0], ds[ds.P_true.between(0.15, 0.2)].iloc[0]]
    picks += list(ok2[ok2.cls == "red-giant SR"].iloc[:2].itertuples(index=False))
    picks = [pd.Series(p._asdict()) if not isinstance(p, pd.Series) else p for p in picks]
    # TESS EBs from Prsa+2022 outside tess_validation_v1, Tmag <= 11: contact, ellipsoidal-like, detached unequal 2-5 d
    import p103_eb_share as es
    e = es.read_prsa()
    tv = set(pd.read_csv(os.path.join(REPO, "datasets", "tess_validation_v1.csv"))["tic"].astype(int))
    tm = vo.vizier_table("J/ApJS/258/16/tess-ebs")[["TIC", "Tmag"]].rename(columns={"TIC": "id"})
    e = e.merge(tm.drop_duplicates("id"), on="id").drop_duplicates("id")
    e = e[(e.Tmag <= TMAG_MAX) & ~e["id"].isin(tv)]
    sel = [e[(e.Morph > 0.75) & e.P.between(0.3, 0.6)].iloc[0], e[(e.Morph > 0.9) & e.P.between(1, 3)].iloc[0],
           e[(e.Morph < 0.4) & (e.ratio < 0.5) & e.P.between(2, 5)].iloc[0]]
    for s_ in sel:
        picks.append(pd.Series(dict(tic=int(s_["id"]), cls="EB", subtype=s_["geom"], P_true=s_["P"], Morph=s_["Morph"],
                                    ratio=s_["ratio"], label_rule=_eb_label_rule(s_["geom"], s_["ratio"]),
                                    truth_ref="Prsa+2022 (P_orb)", source="TESS", Tmag=s_["Tmag"])))
    # WG6: OGLE depth ratios for the ECL label rule
    og = es.read_ogle().set_index("id")
    wp = []
    ecl = w[w.cls == "ECL"].copy()
    ecl["ratio"] = ecl["obj_id"].map(og["ratio"])
    c = ecl[ecl.subtype == "C"]
    nc = ecl[ecl.subtype == "NC"]
    wp += [_median_pick(c), c[c.P_true > c.P_true.median()].iloc[0]]
    for lo, hi in ((0.5, 2), (2, 6), (6, 40)):
        sub = nc[nc.P_true.between(lo, hi)]
        wp.append(sub.iloc[0])
    r1w = set(r1)
    for cls_, flt in (("ELL", None), ("RRLYR", "RRab"), ("RRLYR", "RRc"), ("CEP", None), ("DSCT", None), ("T2CEP", None)):
        sub = w[(w.cls == cls_) & ~w.star_id.isin(r1w)]
        if flt:
            sub = sub[sub.subtype == flt]
        if cls_ == "DSCT":
            sub = sub[sub.P_true >= 0.1]
        if cls_ == "T2CEP":
            sub = sub[sub.P_true.between(10, 25)]
        wp.append(_median_pick(sub) if cls_ not in ("DSCT", "T2CEP") else sub.iloc[0])
    ell = w[(w.cls == "ELL") & ~w.star_id.isin(r1w) & (w.P_true < 1.0)]
    wp.append(ell.iloc[0])  # a short-period ellipsoidal as well as the typical one
    for x in wp:
        if x["cls"] in ("ECL", "ELL"):
            x["label_rule"] = "half" if x["cls"] == "ELL" or x["subtype"] == "C" else _eb_label_rule("detached", x.get("ratio", np.nan))
    return picks, wp


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--round", type=int, default=1)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    g = gaia_candidates()
    g[~g["in_tessval"]].to_csv(os.path.join(OUT, "probe_candidates_tess.csv"), index=False)  # no validation-set stars in the repo
    ok = g[(g["tic"].notna()) & (g["Tmag"] <= TMAG_MAX) & (~g["in_tessval"]) & (g["contratio"].fillna(0) < 0.2)]
    print(ok.groupby("cls").size())
    w = wg6_candidates()
    if a.round == 1:
        picks_t = [ok[ok.cls == c].iloc[0] for c in ("RRab", "gamma Dor", "delta Sct")]
        picks_w = [_median_pick(w[w.cls == c]) for c in ("ELL", "T2CEP")]
    else:
        picks_t, picks_w = round2(ok, w)
    t = pd.DataFrame(picks_t).assign(star_id=lambda d: "TIC" + d["tic"].astype(int).astype(str))
    out = pd.concat([t, pd.DataFrame(picks_w)], ignore_index=True)
    prev = set()
    for k in range(1, a.round):
        prev |= set(pd.read_csv(os.path.join(OUT, f"probe_round{k}.csv"))["star_id"])
    assert not (set(out.star_id) & prev), "round overlaps an earlier round"
    out["round"] = a.round
    out.to_csv(os.path.join(OUT, f"probe_round{a.round}.csv"), index=False)
    print(out[["star_id", "cls", "subtype", "P_true", "Tmag", "Teff", "source"]].to_string())


if __name__ == "__main__":
    main()
