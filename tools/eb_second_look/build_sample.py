#!/usr/bin/env python3
"""P135 (P114): draw ~200 eclipsing binaries and ~100 pulsators with known periods, and split them into tuning / judging halves.

Sources (P103's truth-catalog table): Prsa+2022 TESS EBs; Gaia DR3 EBs (Mowlavi+2023) for fainter and longer-period detached systems;
Gaia DR3 RR Lyrae, Cepheids, LPVs; Hey & Aerts 2024 dominant TESS frequencies that agree with Gaia DR3 main-sequence-oscillator frequencies.

Draw: random within class x period strata (seed below). No cut on brightness, eclipse depth, contamination or number of sectors, except that
MAST must hold at least one TESS-SPOC or QLP light curve. Periods are cross-checked with VSX (and Gaia for the Prsa stars):
  * Prsa stars are never dropped for a disagreement: `period_check` records agree / factor2 / other / single_source;
  * Gaia-sourced stars are kept only if a second, non-Gaia source agrees (sparse Gaia sampling gives aliases), so they are cleaner than a random draw.
Stars in tess_validation_v1 (both splits) and the P103 probe stars are removed BEFORE the draw; their IDs are never written or logged.

Outputs: datasets/proposed/p135_periodic_vars.csv (with `split`), p135_build_summary.json. Cache (gitignored): <main>/data/p114/.
Network queries run in 6 threads and are cached, so a rebuild is offline and takes seconds.

Usage: python tools/eb_second_look/build_sample.py [--check]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
MAIN = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p114")
os.environ.setdefault("P27_CACHE", str(MAIN / "vizier_cache"))
os.environ.setdefault("P102_CACHE", str(MAIN / "cone_cache"))
sys.path[:0] = [str(REPO / "tools" / "validation_set"), str(REPO / "tools" / "quiet_stars"), str(REPO / "tools")]
import catalogs as qc  # noqa: E402
import vo  # noqa: E402

SEED = 20261222
P_FLOOR = 0.125      # shortest period searched on the 30-min grid (P106)
NEAR_EQUAL = 0.8     # depth ratio, as in P103
THREADS = 6
OUT = REPO / "datasets" / "proposed" / "p135_periodic_vars.csv"
SUMMARY = REPO / "datasets" / "proposed" / "p135_build_summary.json"
PLAN = MAIN / "files_plan_all.csv"
# (source, class, P_orb or P edges, quota per bin, oversampling: how far down the bin's fixed random order to look, one value or one per bin).
# The long-period Gaia EB bins need a deep draw: few have a second, non-Gaia period. Gaia lists no semi-regular below ~30 d here.
QUOTAS = [
    ("prsa", "EB_unequal", [0.125, 1, 3, 10, 100], [15, 22, 26, 22], 1.6),
    ("prsa", "EB_near_equal", [0.25, 1, 3, 10, 100], [5, 9, 10, 6], 2.0),
    ("prsa", "EB_contact", [0.25, 0.5, 1, 3, 100], [12, 10, 8, 5], 1.8),
    ("gaia", "EB_unequal", [1, 3, 10, 100], [10, 13, 12], [4, 6, 16]),
    ("gaia", "EB_near_equal", [1, 3, 10, 100], [4, 6, 5], [5, 5, 30]),
    ("gaia", "RRab", [0.3, 0.55, 1.0], [7, 7], 3.0),
    ("gaia", "RRc", [0.2, 0.32, 0.5], [3, 3], 4.0),
    ("gaia", "DCEP", [1, 4, 10, 60], [4, 4, 4], 3.0),
    ("gaia", "T2CEP", [1, 5, 15, 60], [3, 3, 2], 5.0),
    ("hey", "GDOR", [0.4, 0.8, 1.3, 3], [6, 7, 7], 1.6),
    ("hey", "DSCT", [0.125, 0.15, 0.2], [10, 10], 1.6),
    ("gaia", "SR", [30, 60, 100], [10, 10], 6.0),
]


def nonempty(d: pd.DataFrame, n_min: int, what: str) -> pd.DataFrame:
    """The CfA mirror can answer with a valid header and no rows (P120): refuse a suspiciously small table."""
    if len(d) < n_min:
        raise RuntimeError(f"{what}: only {len(d)} rows; delete the cached file and repeat the query")
    return d


def depth_ratio(e: pd.DataFrame, a: str, b: str) -> pd.Series:
    p, s = e[a].where(e[a] > 0), e[b].where(e[b] > 0)
    r = np.minimum(p, s) / np.maximum(p, s)
    return r.where(s.notna(), np.where(p.notna(), 0.0, np.nan))


def pool_prsa() -> pd.DataFrame:
    e = nonempty(vo.vizier_table("J/ApJS/258/16/tess-ebs"), 4000, "Prsa+2022")
    e = e[e["m_TIC"] == 1].drop_duplicates("TIC", keep=False).copy()  # systems with several ephemerides have no single period
    pf, g2 = depth_ratio(e, "Dp-pf", "Ds-pf"), depth_ratio(e, "Dp-2g", "Ds-2g")
    e["depth_ratio"], e["depth_source"] = pf.fillna(g2), np.where(pf.notna(), "polyfit", np.where(g2.notna(), "2gauss", ""))
    use_pf = pf.notna()
    e["depth1"] = e[["Dp-pf", "Ds-pf"]].max(axis=1).where(use_pf, e[["Dp-2g", "Ds-2g"]].max(axis=1))
    e["width1"] = e["Wp-pf"].where(use_pf, e["Wp-2g"])
    e["cls"] = np.where(e["Morph"] > 0.7, "EB_contact", np.where(e["depth_ratio"] >= NEAR_EQUAL, "EB_near_equal", "EB_unequal"))
    e = e[(e["cls"] == "EB_contact") | e["depth_ratio"].notna()]
    e["epoch_btjd"] = e["BJD0"]
    return e.rename(columns={"TIC": "tic", "Per": "P_cat", "Morph": "morph", "RAJ2000": "ra", "DEJ2000": "dec"})[
        ["tic", "cls", "P_cat", "morph", "depth1", "depth_ratio", "depth_source", "width1", "epoch_btjd", "ra", "dec"]].assign(
        source="prsa", truth_ref="Prsa+2022")


def pool_gaia_eb() -> pd.DataFrame:
    v = nonempty(vo.vizier_table("I/358/veb", "Source,Freq,Rank,magModRef,DurE1,DepthE1,DurE2,DepthE2,PhaseE1,PhaseE2,AmpCHP,ModelType,RA_ICRS,DE_ICRS",
                                 extra="&magModRef=10.5..14&DurE1=0..0.2"), 20000, "Gaia veb")
    v = v[~(v["AmpCHP"].fillna(0) > 0.1 * v["DepthE1"])].copy()  # leave out strongly ellipsoidal systems: detached top-up only
    v["depth_ratio"] = depth_ratio(v, "DepthE1", "DepthE2")
    v["cls"] = np.where(v["depth_ratio"] >= NEAR_EQUAL, "EB_near_equal", "EB_unequal")
    v["depth1"] = 1 - 10 ** (-0.4 * v["DepthE1"])
    return v.assign(P_cat=1 / v["Freq"], width1=v["DurE1"], depth_source="gaia", source="gaia", truth_ref="Mowlavi+2023", ra=v["RA_ICRS"], dec=v["DE_ICRS"])[
        ["Source", "cls", "P_cat", "depth1", "depth_ratio", "depth_source", "width1", "source", "truth_ref", "ra", "dec"]]


def pool_pulsators() -> pd.DataFrame:
    r = nonempty(vo.vizier_table("I/358/vrrlyr", "Source,PF,P1O,Gmagavg,ptpG,RA_ICRS,DE_ICRS", extra="&Gmagavg=8..14.5"), 5000, "RR Lyrae")
    r = r[r["PF"].isna() ^ r["P1O"].isna()]  # single-mode only
    rr = pd.DataFrame(dict(Source=r["Source"], cls=np.where(r["PF"].notna(), "RRab", "RRc"), P_cat=r["PF"].fillna(r["P1O"]),
                           amp_mag=r["ptpG"], ra=r["RA_ICRS"], dec=r["DE_ICRS"], truth_ref="Clementini+2023"))
    c = nonempty(vo.vizier_table("I/358/vcep", "Source,PF,P1O,Gmagavg,ptpG,Class,RA_ICRS,DE_ICRS", extra="&Gmagavg=6..14.5"), 2000, "Cepheids")
    c = c[(c["PF"].isna() ^ c["P1O"].isna()) & c["Class"].str.strip().isin(["DCEP", "T2CEP"])]
    cep = pd.DataFrame(dict(Source=c["Source"], cls=c["Class"].str.strip(), P_cat=c["PF"].fillna(c["P1O"]), amp_mag=c["ptpG"], ra=c["RA_ICRS"], dec=c["DE_ICRS"],
                            truth_ref="Ripepi+2023"))
    box = {"north": "&Freq=0.01..0.1&RA_ICRS=225..315&DE_ICRS=52..80", "south": "&Freq=0.01..0.1&RA_ICRS=95..135&DE_ICRS=-80..-52"}
    with ThreadPoolExecutor(2) as ex:  # near the ecliptic poles, where 10-100 d periods have enough sectors
        ls = list(ex.map(lambda x: vo.vizier_table("I/358/vlpv", "Source,Freq,Amp,RA_ICRS,DE_ICRS", extra=x), box.values()))
    s = nonempty(pd.concat(ls), 200, "LPVs")
    sr = pd.DataFrame(dict(Source=s["Source"], cls="SR", P_cat=1 / s["Freq"], amp_mag=s["Amp"], ra=s["RA_ICRS"], dec=s["DE_ICRS"], truth_ref="Lebzelter+2023"))
    g = pd.concat([rr, cep, sr]).assign(source="gaia")
    h = nonempty(vo.vizier_table("J/A+A/688/A93/table3", "GaiaDR3,TIC,Pred,Predproba,f1TESS,f2TESS,A1TESS,A2TESS,Sector"), 50000, "Hey+2024")
    m = nonempty(vo.vizier_table("I/358/vmsosc", "Source,Freq1,AmpGFreq1,fapGFreq1,RA_ICRS,DE_ICRS"), 50000, "Gaia vmsosc")
    h = h.merge(m, left_on="GaiaDR3", right_on="Source").drop_duplicates("TIC", keep=False)
    h = h[(h["f1TESS"] - h["Freq1"]).abs() < 0.02]  # the two independent data sets agree on the dominant mode
    f = h["f1TESS"]
    cls = np.where(f.between(1 / 3, 2.5) & h["Pred"].isin(["GDOR/SPB", "HYBRID"]), "GDOR",
                   np.where(f.between(5, 8) & h["Pred"].isin(["DSCT", "HYBRID"]), "DSCT", ""))
    hey = pd.DataFrame(dict(tic=h["TIC"], Source=h["Source"], cls=cls, P_cat=1 / h["Freq1"], amp_mag=1.0857e-3 * h["A1TESS"],
                            ra=h["RA_ICRS"], dec=h["DE_ICRS"], a2_over_a1=h["A2TESS"] / h["A1TESS"], source="hey", truth_ref="Hey+2024 + DeRidder+2023"))
    return pd.concat([g, hey[hey["cls"] != ""]])


def banned_tics() -> set:
    b = set(pd.read_csv(REPO / "datasets" / "tess_validation_v1.csv")["tic"].astype(int))
    d = REPO / "reports" / "2026-12-16_p103-periodic-vars-scope" / "data"
    for k in (1, 2):
        s = pd.read_csv(d / f"probe_round{k}.csv")["star_id"]
        b |= {int(x[3:]) for x in s if str(x).startswith("TIC")}
    return b


def cone(source: str, ra: float, dec: float, rad: float, cols: str) -> pd.DataFrame:
    """VizieR cone; an empty answer is asked again with a 1% wider cone, because the CfA mirror sometimes returns no rows by mistake (P120)."""
    d = qc.asu_cone(source, ra, dec, rad, cols)
    return d if len(d) else qc.asu_cone(source, ra, dec, 1.01 * rad, cols)


def tic_match(d: pd.DataFrame) -> pd.DataFrame:
    """TIC v8.2 properties of each star from a 15-arcsec VizieR cone, matched on TIC id (Prsa, Hey) or Gaia DR2 id (the other Gaia rows; DR2 and
    DR3 ids are equal for nearly all bright stars, the rest are dropped). MAST's TIC search by Gaia id took minutes per query on 2026-12-22."""
    def one(r):
        t = cone("IV/39/tic82", r.ra, r.dec, 15 / 3600, "TIC,GAIA,Tmag,Teff,logg,Rcont,ELAT")
        if len(t):
            t = t[t["TIC"] == int(r.tic)] if pd.notna(r.tic) else t[t["GAIA"] == int(r.Source)]
        if not len(t):
            return None
        b = t.sort_values("Tmag").iloc[0]
        num = {k: pd.to_numeric(b[c], errors="coerce") for k, c in dict(Tmag="Tmag", Teff="Teff", logg="logg", contratio="Rcont", eclat="ELAT").items()}
        return dict(key=r.key, tic=int(b["TIC"]), **num)
    with ThreadPoolExecutor(THREADS) as ex:
        return pd.DataFrame([x for x in ex.map(one, d.itertuples()) if x])


def cone_periods(d: pd.DataFrame) -> pd.DataFrame:
    """Nearest VSX entry (10 arcsec) and Gaia DR3 EB solution (5 arcsec) of each star: names, types, periods."""
    def one(r):
        v = cone("B/vsx/vsx", r.ra, r.dec, 10 / 3600, "OID,Name,RAJ2000,DEJ2000,Type,max,min,Period").rename(columns={"RAJ2000": "ra", "DEJ2000": "dec"})
        v = v[pd.to_numeric(v["Period"], errors="coerce") > 0] if len(v) else v
        out = dict(key=r.key, vsx_name="", vsx_type="", P_vsx=np.nan, P_gaia=np.nan)
        if len(v):
            sep = np.hypot((v["ra"].astype(float) - r.ra) * np.cos(np.radians(r.dec)), v["dec"].astype(float) - r.dec)
            b = v.iloc[int(np.argmin(sep))]
            out.update(vsx_name=str(b["Name"]), vsx_type=str(b["Type"]), P_vsx=float(b["Period"]))
        if r.source == "prsa":
            g = cone("I/358/veb", r.ra, r.dec, 5 / 3600, "Source,Freq")
            if len(g):
                out["P_gaia"] = 1 / float(g.iloc[0]["Freq"])
        return out
    with ThreadPoolExecutor(THREADS) as ex:
        return pd.DataFrame(list(ex.map(one, d.itertuples())))


def compare(p: float, q: float, tol: float) -> str:
    if not np.isfinite(q):
        return ""
    for k, name in ((1, "agree"), (2, "factor2"), (0.5, "factor2")):
        if abs(q / (p * k) - 1) < tol:
            return name
    return "other"


def period_check(r) -> str:
    """Best statement from the independent sources. VSX rows named after Gaia are not independent of a Gaia period."""
    tol = 0.15 if r.cls == "SR" else 0.01
    vsx = np.nan if (r.source == "gaia" and "gaia" in r.vsx_name.lower()) else r.P_vsx
    got = [x for x in (compare(r.P_cat, vsx, tol), compare(r.P_cat, r.P_gaia, tol)) if x]
    if not got:
        return "agree" if r.source == "hey" else "single_source"
    return next(k for k in ("agree", "factor2", "other") if k in got) if "agree" in got or len(set(got)) == 1 else "factor2"


def mast_observations(tics) -> pd.DataFrame:
    """One MAST request (60 s limit, 4 tries): every TESS-SPOC / QLP light-curve observation of ``tics``. Raises unless MAST says COMPLETE."""
    flt = [dict(paramName="obs_collection", values=["HLSP"]), dict(paramName="provenance_name", values=["TESS-SPOC", "QLP"]),
           dict(paramName="target_name", values=[str(t) for t in tics])]
    req = dict(service="Mast.Caom.Filtered", format="json", pagesize=50000, page=1, timeout=50,
               params=dict(columns="obsid,target_name,provenance_name,sequence_number,dataURL", filters=flt))
    body = urllib.parse.urlencode({"request": json.dumps(req)}).encode()
    for k in range(4):
        try:
            r = urllib.request.Request(vo.MAST_INVOKE, data=body, headers={"User-Agent": "ss-redevelopment/0.1"})
            with urllib.request.urlopen(r, timeout=60) as h:
                js = json.loads(h.read())
            if js.get("status") != "COMPLETE":
                raise RuntimeError(f"MAST status {js.get('status')}: {js.get('msg')}")
            return pd.DataFrame(js["data"], columns=["obsid", "target_name", "provenance_name", "sequence_number", "dataURL"])
        except Exception as e:  # noqa: BLE001 - slow or busy service
            err = e
            time.sleep(3 * (k + 1))
    raise RuntimeError(f"MAST failed for {len(tics)} stars: {err}")


def mast_files(tics) -> pd.DataFrame:
    """Per-sector TESS-SPOC and QLP light-curve files at MAST (metadata only). Each chunk is saved as it arrives, so a restart continues; a star whose
    query failed stops the build with its count, and is never treated as having no data. File sizes come later (price.py): MAST's product call takes
    ~36 s per 40 files and stalled the first build."""
    seen_path = PLAN.with_suffix(".seen.txt")
    have = [pd.read_csv(PLAN)] if PLAN.exists() else []
    seen = {int(x) for x in seen_path.read_text().split()} if seen_path.exists() else set()
    todo = [t for t in sorted({int(t) for t in tics}) if t not in seen]
    chunks, failed = [todo[i:i + 20] for i in range(0, len(todo), 20)], []
    with ThreadPoolExecutor(2) as ex:  # other sessions download from MAST too
        jobs = {ex.submit(mast_observations, ch): ch for ch in chunks}
        for k, j in enumerate(as_completed(jobs), 1):
            try:
                o = j.result()
            except RuntimeError as e:
                failed += jobs[j]
                print(e, flush=True)
                continue
            prod = o["provenance_name"].map({"TESS-SPOC": "spoc", "QLP": "qlp"})
            d = pd.DataFrame(dict(star_id="TIC" + o["target_name"].astype(str), tic=o["target_name"].astype(int), product=prod, sector=o["sequence_number"],
                                  filename=o["dataURL"].str.split("/").str[-1], data_uri=o["dataURL"]))
            d = d[~d.filename.str.endswith("_dvt.fits")].copy()  # multi-sector transit-search results, not light curves
            d["from_tp"] = d.filename.str.endswith("_tp.fits")  # some SPOC rows name the pixel file; its light curve sits beside it (checked in price.py)
            for col in ("filename", "data_uri"):
                d[col] = d[col].str.replace(r"_tp\.fits$", "_lc.fits", regex=True)
            bad = ~d.filename.str.endswith("lc.fits")
            if bad.any():
                raise RuntimeError(f"unexpected MAST file names: {d.filename[bad].head(3).tolist()}")
            d["relpath"] = d["product"] + "/" + d.star_id + "/" + d.filename
            have.append(d)
            pd.concat(have, ignore_index=True).drop_duplicates("relpath").to_csv(str(PLAN) + ".tmp", index=False)
            os.replace(str(PLAN) + ".tmp", PLAN)
            seen |= set(jobs[j])
            seen_path.write_text(" ".join(str(x) for x in sorted(seen)))
            print(f"MAST file lists: {k}/{len(chunks)} chunks", flush=True)
    if failed:
        raise SystemExit(f"{len(failed)} stars could not be queried at MAST; nothing written. Run again to retry only those.")
    f = pd.read_csv(PLAN)
    return f[f["tic"].isin(list(tics))].sort_values(["tic", "product", "sector"])


def build() -> tuple:
    rng = np.random.default_rng(SEED)
    pool = pd.concat([pool_prsa(), pool_gaia_eb(), pool_pulsators()], ignore_index=True)
    pool["pbin"] = ""
    cand, log = [], []
    for src, cls, edges, quota, over in QUOTAS:
        for lo, hi, n, ov in zip(edges[:-1], edges[1:], quota, over if isinstance(over, list) else [over] * len(quota)):
            sub = pool[(pool.source == src) & (pool.cls == cls) & (pool.P_cat >= lo) & (pool.P_cat < hi)]
            pick = sub.iloc[rng.permutation(len(sub))[:int(np.ceil(n * ov)) + 4]].copy()
            pick["stratum"], pick["pbin"], pick["quota"], pick["pool_n"] = f"{src}|{cls}|{lo:g}-{hi:g}", f"{lo:g}-{hi:g}", n, len(sub)
            pick["rank"] = np.arange(len(pick))
            cand.append(pick)
    c = pd.concat(cand, ignore_index=True)
    c["key"] = np.arange(len(c))
    n0 = c.groupby("stratum").size()
    c = c[~c["tic"].isin(banned_tics())]
    print(f"{len(c)} candidates: VSX and Gaia cones", flush=True)
    c = c.merge(cone_periods(c), on="key")
    c["period_check"] = [period_check(r) for r in c.itertuples()]
    keep = (c.source != "gaia") | (c.period_check == "agree")
    n1, c = c.groupby("stratum").period_check.value_counts().unstack(fill_value=0), c[keep]
    print(f"{len(c)} candidates: TIC cones", flush=True)
    c = c.drop(columns="tic").merge(tic_match(c), on="key")
    c = c[~c["tic"].isin(banned_tics())].drop_duplicates("tic")
    f = mast_files(c["tic"])
    ns = f.groupby(["tic", "product"])["sector"].nunique().unstack(fill_value=0).reindex(columns=["spoc", "qlp"], fill_value=0)
    c = c.merge(ns.rename(columns={"spoc": "n_spoc", "qlp": "n_qlp"}), left_on="tic", right_index=True, how="left").fillna({"n_spoc": 0, "n_qlp": 0})
    no_lc = c[(c.n_spoc + c.n_qlp) == 0].groupby("stratum").size()
    c = c[(c.n_spoc + c.n_qlp) > 0]
    s = pd.concat([g.sort_values("rank").head(int(g["quota"].iloc[0])) for _, g in c.groupby("stratum", sort=False)], ignore_index=True)
    s["product"] = np.where(s.n_spoc > 0, "spoc", "qlp")
    s["n_sectors"] = np.where(s.n_spoc > 0, s.n_spoc, s.n_qlp).astype(int)
    is_eb = s.cls.str.startswith("EB_")
    s["p_orb"] = s.P_cat.where(is_eb)
    s["label_period"] = np.where(s.cls.isin(["EB_contact", "EB_near_equal"]), s.P_cat / 2, s.P_cat)
    s["label_period_alt"] = np.where(s.cls == "EB_near_equal", s.P_cat, s.label_period)  # the other choice for near-equal eclipses
    s["stratum_weight"] = s.pool_n / s.groupby("stratum").tic.transform("size")
    # split: inside each stratum, neighbours in Tmag go to opposite halves; the coin for each pair and for the odd star is seeded
    s = s.sort_values(["stratum", "Tmag", "tic"]).reset_index(drop=True)
    s["split"] = ""
    big = {"tune": 0, "judge": 0}
    for _, ix in s.groupby("stratum", sort=False).groups.items():
        ix = list(ix)
        for a in range(0, len(ix) - 1, 2):
            o = ["tune", "judge"] if rng.random() < 0.5 else ["judge", "tune"]
            s.loc[ix[a], "split"], s.loc[ix[a + 1], "split"] = o
        if len(ix) % 2:  # odd star: the smaller half, so the totals stay equal
            k = "tune" if big["tune"] < big["judge"] else "judge" if big["judge"] < big["tune"] else ("tune", "judge")[int(rng.random() < 0.5)]
            s.loc[ix[-1], "split"] = k
            big[k] += 1
    s["star_id"] = "TIC" + s.tic.astype(str)
    cols = ["star_id", "tic", "split", "cls", "source", "truth_ref", "pbin", "stratum", "stratum_weight", "p_orb", "label_period", "label_period_alt",
            "period_check", "P_vsx", "vsx_type", "P_gaia", "morph", "depth1", "depth_ratio", "depth_source", "width1", "epoch_btjd", "amp_mag",
            "a2_over_a1", "ra", "dec", "eclat", "Tmag", "Teff", "logg", "contratio", "product", "n_sectors", "n_spoc", "n_qlp"]
    s = s[cols].round({"stratum_weight": 3, "depth_ratio": 4, "depth1": 5, "amp_mag": 5, "a2_over_a1": 3, "eclat": 3, "ra": 5, "dec": 5})
    got = s.groupby("stratum").size()
    summ = dict(seed=SEED, n=len(s), by_split=s.split.value_counts().to_dict(),
                strata={q: dict(quota=int(v), got=int(got.get(q, 0)), drawn=int(n0[q]), no_light_curve=int(no_lc.get(q, 0)),
                                period_checks={k: int(x) for k, x in n1.loc[q].items()} if q in n1.index else {})
                        for q, v in pd.concat(cand).groupby("stratum", sort=False).quota.first().items()})
    return s, summ, f


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="rebuild from the cache and compare with the committed file")
    a = ap.parse_args()
    s, summ, _ = build()
    assert not set(s.tic) & banned_tics()
    if a.check:
        pd.testing.assert_frame_equal(pd.read_csv(OUT), pd.read_csv(__import__("io").StringIO(s.to_csv(index=False))))
        print("identical")
        return 0
    s.to_csv(OUT, index=False)
    SUMMARY.write_text(json.dumps(summ, indent=1))
    print(json.dumps(summ["strata"], indent=0)[:6000])
    print(pd.crosstab([s.cls, s.source], s.split), s.period_check.value_counts(), sep="\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
