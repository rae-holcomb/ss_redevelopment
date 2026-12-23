#!/usr/bin/env python3
"""P142: draft list of real eclipsing binaries and pulsators for training the TESS ranker. Catalogue and file-list queries only; no light curve is read.

Steps (each cached under <main>/data/p142, so a rebuild is offline):
  1. candidates from the P135 pools (tools/eb_second_look/build_sample.py): Prsa+2022, Gaia DR3 (EBs, RR Lyrae, Cepheids, red giants), Hey & Aerts 2024;
  2. period checks against independent catalogues. VSX rows named after TESS (Prsa, Hey) or Gaia (Gaia rows), or with a period identical to the truth,
     do not count. At least one independent source must agree and none may disagree;
  3. label rule (Rae, 2026-12-16): detached unequal -> P_orb; near-equal and contact -> P_orb/2. Cases the rule can't settle go to the ambiguous list;
  4. stars used elsewhere are removed. TESS validation IDs are only counted, never printed or written;
  5. two or more TESS-SPOC sectors, at least MIN_CYCLES periods inside them, and no neighbour that could be the real source;
  6. a seeded draw that fills class x period bins while spreading depth/amplitude and matching the brightness of our quiet stars.

Outputs: datasets/proposed/p142_{training_vars,ambiguous}.csv, p142_build_summary.json; <main>/data/p142/sectors.csv.   Then: plan.py (exact files and sizes).
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

import bulk  # sets the import paths and caches
import build_sample as bs
import vo
from catalogs import toi_and_host_tics

SEED, SPARE = 142, 0.2
# variability types of VSX and ASAS-SN that fit each class; types that say nothing are ignored
VAGUE = {"NAN", "VAR", "MISC", "S", "L", "NSIN", "I", "X"}
ECLIPSING = {"E", "EA", "EB", "EW", "EC", "ED", "ESD", "ELL"}
_ms = {"GDOR", "DSCT", "SXPHE", "SPB", "HADS", "B", "DSCTC", "DSCTR", "BCEP", "ACV", "CP", "MCP", "SARV"}
SAME_TYPE = {"GDOR": _ms, "SPB": _ms, "DSCT": _ms - {"BCEP"}, "RRab": {"RRAB", "RR", "AHB"}, "RRc": {"RRC", "RR"}, "DCEP": {"DCEP", "DCEPS", "CEP", "FU"},
             "T2CEP": {"CWA", "CWB", "CW", "CEP", "RVA", "RV", "T", "BLHER"}, "SR": {"SR", "SRA", "SRB", "SRC", "SRD", "SRS", "LB", "LSP", "LPV", "M"}}
MAIN = bulk.DATA.parent
OUT = bulk.REPO / "datasets" / "proposed"
bs.PLAN = bulk.DATA / "mast_files_all.csv"
MIN_CYCLES = 2.0          # observed days (26 per sector) / catalogue period
SECTOR_DAYS = 26.0
BORDER = (0.75, 0.85)     # depth ratios too close to the 0.8 near-equal limit to settle
PHASE_TOL = 0.02          # near-equal eclipses must sit half an orbit apart for the light curve to repeat at P_orb/2
# class, period edges (P_orb for EBs), quota per bin
# (first set from the wanted mix, then moved between bins of a class where the sky has too few stars: contact > 3 d, near-equal > 10 d, slow gamma Dor, SPB, slow RRab)
QUOTAS = [("EB_unequal", [0.25, 1, 3, 10, 30], [30, 50, 55, 35]),
          ("EB_near_equal", [0.25, 1, 3, 10, 60], [8, 20, 26, 1]),
          ("EB_contact", [0.25, 0.5, 1, 3, 30], [30, 24, 17, 4]),
          ("GDOR", [0.4, 0.8, 1.3, 3], [25, 27, 8]), ("SPB", [0.4, 3], [4]), ("DSCT", [0.125, 0.15, 0.2], [24, 27]),
          ("RRab", [0.3, 0.55, 1], [18, 7]), ("RRc", [0.2, 0.5], [15]), ("DCEP", [1, 4, 10, 30], [7, 7, 6]), ("T2CEP", [1, 30], [5]),
          ("SR", [30, 60, 100], [12, 8])]
STRENGTH = {"EB": ([0, 0.01, 0.05, 0.2, 9], [0.25, 0.30, 0.25, 0.20]), "puls": ([0, 0.005, 0.01, 0.03, 9], [0.25, 0.35, 0.2, 0.2])}
TMAG = ([0, 10.5, 12, 20], [0.2, 0.35, 0.45])   # shares close to our quiet stars
t0 = time.time()


def say(*a) -> None:
    print(f"[{time.time() - t0:4.0f}s]", *a, flush=True)


def used_elsewhere() -> dict:
    """TICs that may not be used, by reason. Never print or write the validation ones."""
    d, r = bulk.REPO / "datasets", lambda p, c="tic": {int(x) for x in pd.read_csv(p, usecols=[c])[c].dropna()}
    p103 = bulk.REPO / "reports/2026-12-16_p103-periodic-vars-scope/data"
    probes = set()
    for k in (1, 2):
        probes |= {int(x[3:]) for x in pd.read_csv(p103 / f"probe_round{k}.csv").star_id.astype(str) if x.startswith("TIC")}
    probes |= {int(x.name[3:]) for x in (MAIN / "p103/tess").rglob("TIC*") if x.is_dir()}
    quiet = r(d / "proposed/p113_spoc_quiet_stars.csv.gz") | r(d / "proposed/p102_noise_pool_v3_1.csv.gz") | r(d / "proposed/p113_spoc_topup_candidates.csv")
    quiet |= r(bulk.REPO / "tools/spoc_training/step2_stars.csv") | r(bulk.REPO / "tools/spoc_training/pilot_stars.csv")
    return {"P135 sample": r(d / "proposed/p135_periodic_vars.csv"), "P103 test stars": probes,
            "TESS validation set": r(d / "tess_validation_v0.csv") | r(d / "tess_validation_v1.csv"), "quiet-star pool": quiet,
            "Kepler rotators": r(bulk.REPO / "tools/spoc_training/kepler_stars.csv"), "fresh rotators": r(bulk.REPO / "tools/own_ranker/fresh_stars.csv")}


def pool_gaia_contact() -> pd.DataFrame:
    """Contact and ellipsoidal systems for the longer and fainter bins, where Prsa+2022 has few: Gaia EB solutions with two minima of nearly equal depth
    half an orbit apart, called EW, EC or ELL by ASAS-SN or VSX (VSX rows named after Gaia do not count)."""
    v = bulk.load("gaia")
    v = v[v.magModRef.between(9, 13.5) & (v.DepthE1 > 0) & (v.DepthE2 > 0)].drop_duplicates("Source").reset_index(drop=True)
    v["depth_ratio"], v["phase_sep"] = bs.depth_ratio(v, "DepthE1", "DepthE2"), (v.PhaseE2 - v.PhaseE1) % 1
    v = v[(v.depth_ratio > BORDER[1]) & ((v.phase_sep - 0.5).abs() <= PHASE_TOL)].reset_index(drop=True)
    ok = np.zeros(len(v), bool)
    vsx = bulk.load("vsx")
    for t in (bulk.load("asassn"), vsx[~vsx.Name.str.startswith("Gaia")]):
        ty = t.Type.fillna("").str.split(r"[^A-Z]+").map(lambda w: bool({"EW", "EC", "ELL"} & set(w)) and not {"EB", "EA"} & set(w)).to_numpy()
        ok |= [len(ix) > 0 and ty[ix[0]] for ix, _ in bulk.within(v.ra, v.dec, t, 10)]
    v = v[ok]
    return pd.DataFrame(dict(Source=v.Source, cls="EB_contact", P_cat=1 / v.Freq, depth1=1 - 10 ** (-0.4 * v[["DepthE1", "DepthE2"]].max(axis=1)), depth_ratio=v.depth_ratio,
                             phase_sep=v.phase_sep, depth_source="gaia", source="gaia", truth_ref="Mowlavi+2023", ra=v.ra, dec=v.dec))


def candidates() -> pd.DataFrame:
    p = bs.pool_prsa()
    e = vo.vizier_table("J/ApJS/258/16/tess-ebs").drop_duplicates("TIC").set_index("TIC").reindex(p.tic)
    p["ratio_pf"], p["ratio_2g"] = bs.depth_ratio(e, "Dp-pf", "Ds-pf").to_numpy(), bs.depth_ratio(e, "Dp-2g", "Ds-2g").to_numpy()
    sep = (e["Phis-pf"] - e["Phip-pf"]).fillna(e["Phis-2g"] - e["Phip-2g"]) % 1
    p["phase_sep"] = sep.to_numpy()
    g = bs.pool_gaia_eb()
    v = bulk.load("gaia").drop_duplicates("Source").set_index("Source").reindex(g.Source)
    g["phase_sep"] = ((v.PhaseE2 - v.PhaseE1) % 1).to_numpy()
    c = pd.concat([p, g, pool_gaia_contact(), bs.pool_pulsators()], ignore_index=True)
    c["bin"] = ""
    for cls, edges, _ in QUOTAS:
        if cls == "SPB":  # split off from GDOR later, by temperature
            continue
        for lo, hi in zip(edges[:-1], edges[1:]):
            c.loc[(c.cls == cls) & c.P_cat.between(lo, hi, inclusive="left"), "bin"] = f"{lo:g}-{hi:g}"
    return c[c.bin != ""].drop_duplicates(["tic", "Source"]).reset_index(drop=True)


def period_checks(c: pd.DataFrame) -> pd.DataFrame:
    """Every independent period within 10 arcsec (Gaia EB solutions: 5), its verdict, and the source and value kept as the second one."""
    vsx, asn, gaia = bulk.load("vsx"), bulk.load("asassn"), bulk.load("gaia")
    gaia = gaia.assign(P=1 / gaia.Freq)
    near = {"VSX": bulk.within(c.ra, c.dec, vsx, 10), "ASAS-SN": bulk.within(c.ra, c.dec, asn, 10), "Gaia": bulk.within(c.ra, c.dec, gaia, 5)}
    tab = {"VSX": (vsx, "Period"), "ASAS-SN": (asn, "Per"), "Gaia": (gaia, "P")}
    h = vo.vizier_table("J/A+A/688/A93/table3", "GaiaDR3,TIC,Pred,Predproba,f1TESS,f2TESS,A1TESS,A2TESS,Sector").drop_duplicates("TIC")
    f1, rows = dict(zip(h.TIC.astype(int), 1 / h.f1TESS)), []
    for i, r in enumerate(c.itertuples()):
        got, types, sep, tol = {}, {}, {}, 0.15 if r.cls == "SR" else 0.01
        for s, (t, col) in tab.items():
            if s == "Gaia" and r.source != "prsa":
                continue
            ix, d = near[s][i]
            if not len(ix):
                continue
            row, P = t.iloc[ix[0]], float(t[col].iloc[ix[0]])
            if s != "Gaia":
                types[s] = str(row.Type)
            name = str(row.Name).lower() if s == "VSX" else ""
            same = abs(P / r.P_cat - 1) < 1e-7
            if same or name.startswith("gaia") and r.source in ("gaia", "hey") or name.startswith(("tic", "tess")) and r.source in ("prsa", "hey"):
                continue
            got[s], sep[s] = P, d[0]
        if r.source == "hey":  # P_cat is Gaia's period (34 months, so the more precise one); the second source is the TESS period
            got["TESS"] = f1.get(int(r.tic), np.nan)
        v = {s: bs.compare(r.P_cat, P, 0.03 if s == "TESS" else tol) for s, P in got.items()}
        ok = [s for s in got if v[s] == "agree"]
        check = "no second source" if not got else "agree" if len(ok) == len(got) else "factor of 2" if "other" not in v.values() else "disagree"
        s2 = next((s for s in ("TESS", "ASAS-SN", "VSX", "Gaia") if s in (ok or got)), "")
        rows.append(dict(check=check, source2=s2, P2=got.get(s2, np.nan), n_sources=len(ok), type_vsx=types.get("VSX", ""), type_asassn=types.get("ASAS-SN", ""),
                         all_periods="; ".join(f"{s} {P:.6g} ({v[s]})" for s, P in got.items())))
    return pd.concat([c, pd.DataFrame(rows, index=c.index)], axis=1)


def ambiguous(r) -> str:
    """Why the label rule cannot settle this star; empty if it can."""
    ty = f"{r.type_vsx} {r.type_asassn}"
    if r.check in ("factor of 2", "disagree"):
        return f"period sources: {r.check}"
    for t in (r.type_vsx, r.type_asassn):
        words = {w for w in re.split(r"[^A-Z]+", str(t).upper()) if w}
        if "EP" in words:
            return "a transiting planet in VSX, not a binary"
        if "HB" in words:
            return "heartbeat star (out of scope)"
        if words - VAGUE and not words & SAME_TYPE.get(r.cls, ECLIPSING):
            return "another catalogue gives another type"
    if not r.cls.startswith("EB_"):
        return ""
    if r.cls == "EB_unequal" and "EW" in ty and "EA" not in ty:
        return "another catalogue gives another type"
    words = {w for w in re.split(r"[^A-Z]+", ty.upper()) if w}
    if r.cls == "EB_contact":
        if BORDER[1] <= r.depth_ratio <= 1:
            return ""
        if r.depth_ratio > 0:
            return "contact, but clearly unequal minima" if r.depth_ratio < BORDER[0] else "depth ratio near the 0.8 limit"
        return "" if any(w in ("EW", "EC", "ELL") for w in words) and "EB" not in words else "contact, second minimum not measured"
    rs = [x for x in (r.depth_ratio, r.ratio_pf, r.ratio_2g) if pd.notna(x)]
    if any(BORDER[0] <= x <= BORDER[1] for x in rs):
        return "depth ratio near the 0.8 limit"
    if len({x > bs.NEAR_EQUAL for x in rs}) > 1:
        return "two fits disagree on equal or unequal eclipses"
    if r.cls == "EB_near_equal" and not abs(r.phase_sep - 0.5) <= PHASE_TOL:
        return "near-equal eclipses, not half an orbit apart"
    return ""


def tic_ids(c: pd.DataFrame) -> pd.Series:
    """TIC number of each Gaia row, from MAST's bulk position match (3 arcsec, 150 stars per request, cached), accepted only if the Gaia id is the same
    (DR2 and DR3 ids are equal for nearly all bright stars; the rest are dropped)."""
    folder = bulk.DATA / "crossmatch"
    folder.mkdir(exist_ok=True)

    def one(g):
        path = folder / (hashlib.sha1(",".join(map(str, g.Source)).encode()).hexdigest()[:16] + ".csv")
        if not path.exists():
            q = dict(service="Mast.Tic.Crossmatch", format="json", pagesize=5000, page=1, params=dict(raColumn="ra", decColumn="dec", radius=3 / 3600),
                     data=dict(fields=[dict(name=k, type="float") for k in ("ra", "dec")], data=[dict(ra=float(a), dec=float(d)) for a, d in zip(g.ra, g.dec)]))
            for k in range(4):
                try:
                    b = urllib.parse.urlencode({"request": json.dumps(q)}).encode()
                    with urllib.request.urlopen(urllib.request.Request(vo.MAST_INVOKE, data=b, headers={"User-Agent": "ss-redevelopment/0.1"}), timeout=60) as h:
                        j = json.loads(h.read())
                    if j["status"] != "COMPLETE":
                        raise OSError(j["status"])
                    break
                except OSError:
                    if k == 3:
                        raise
                    time.sleep(3 * (k + 1))
            d = pd.DataFrame([dict(tic=x["MatchID"], gaia=x["GAIA"]) for x in j["data"] if x["GAIA"]], columns=["tic", "gaia"])
            d.to_csv(path, index=False)
        return pd.read_csv(path, dtype={"gaia": "int64", "tic": "int64"})
    with ThreadPoolExecutor(3) as ex:
        t = pd.concat(list(ex.map(one, [c.iloc[i:i + 150] for i in range(0, len(c), 150)]))).drop_duplicates("gaia")
    return c.Source.astype("int64").map(dict(zip(t.gaia, t.tic)))


def cones(c: pd.DataFrame) -> pd.DataFrame:
    """TIC stars within 63 arcsec (3 TESS pixels): the star's own row, and how much light its neighbours have."""
    def one(r):
        t = bs.cone("IV/39/tic82", r.ra, r.dec, 63 / 3600, "TIC,GAIA,RAJ2000,DEJ2000,Tmag,Teff,logg,Rcont,ELAT,Disp")
        if not len(t):
            return None
        t = t[t.Disp.isna() | (t.Disp.astype(str).str.strip().isin(["", "nan"]))]
        me = t[t.TIC == int(r.tic)] if pd.notna(r.tic) else t[t.GAIA == int(r.Source)]
        if not len(me):
            return None
        me, o = me.sort_values("Tmag").iloc[0], t
        sep = np.hypot((o.RAJ2000.astype(float) - float(me.RAJ2000)) * np.cos(np.radians(r.dec)), o.DEJ2000.astype(float) - float(me.DEJ2000)) * 3600
        o = o.assign(sep=sep, d=pd.to_numeric(o.Tmag, errors="coerce") - float(me.Tmag))[o.TIC != me.TIC]
        n = {k: pd.to_numeric(me[v], errors="coerce") for k, v in dict(Tmag="Tmag", Teff="Teff", logg="logg", contratio="Rcont", eclat="ELAT").items()}
        return dict(key=r.key, tic2=int(me.TIC), **n, nb_flux_42=float((10 ** (-0.4 * o.d[o.sep < 42])).sum()), nb_brighter_63=int(((o.d < 0) & (o.sep < 63)).sum()))
    with ThreadPoolExecutor(bs.THREADS) as ex:
        return pd.DataFrame([x for x in ex.map(one, c.itertuples()) if x])


def variable_neighbours(c: pd.DataFrame) -> pd.DataFrame:
    """Catalogued variables 10-126 arcsec away (6 pixels; VSX brighter than 15 with a period, Gaia EBs). Same period (or half, or double): the
    star may not be the source. Another period within 42 arcsec: a second signal may leak in."""
    v, g = bulk.load("vsx"), bulk.load("gaia")
    cat = pd.concat([v[["ra", "dec", "max", "Period"]].rename(columns={"max": "mag", "Period": "P"}),
                     pd.DataFrame(dict(ra=g.ra, dec=g.dec, mag=g.magModRef, P=1 / g.Freq))], ignore_index=True)
    rows = []
    for r, (ix, d) in zip(c.itertuples(), bulk.within(c.ra, c.dec, cat, 126)):
        far = d > 10
        n, d = cat.iloc[ix[far]], d[far]
        same = [any(abs(p * k / r.P_cat - 1) < 2e-3 for k in (0.5, 1, 2)) for p in n.P]
        rows.append(dict(nb_same_period=bool(np.any(same)), nb_variable_42=int((d < 42).sum())))
    return pd.concat([c.reset_index(drop=True), pd.DataFrame(rows)], axis=1)


def draw(c: pd.DataFrame, rng) -> pd.DataFrame:
    """Fill each class x period bin one star at a time, each time taking from the strength and brightness groups furthest below their shares."""
    out = []
    for cls, edges, quota in QUOTAS:
        eb = cls.startswith("EB_")
        sb, sw = STRENGTH["EB" if eb else "puls"]
        for lo, hi, n in zip(edges[:-1], edges[1:], quota):
            g = c[(c.cls == cls) & (c.bin == f"{lo:g}-{hi:g}")]
            g = g.iloc[rng.permutation(len(g))].copy()
            g["pool_n"] = len(g)
            si, ti = np.digitize(g.strength.fillna(0.002), sb[1:-1]), np.digitize(g.Tmag, TMAG[0][1:-1])
            left, ns, nt, want = list(range(len(g))), np.zeros(4), np.zeros(3), n + int(np.ceil(SPARE * n))
            for k in range(min(want, len(g))):
                b = max(left, key=lambda i: ((k + 1) * sw[si[i]] - ns[si[i]]) + ((k + 1) * TMAG[1][ti[i]] - nt[ti[i]]) - i * 1e-9)
                left.remove(b)
                ns[si[b]] += 1
                nt[ti[b]] += 1
                out.append(g.iloc[b].to_dict() | dict(role="main" if k < n else "spare", spare_order=max(0, k - n + 1), quota=n))
    return pd.DataFrame(out)


def main() -> None:
    rng, log = np.random.default_rng(SEED), {}
    c = candidates()
    log["candidates"] = c.cls.value_counts().to_dict()
    c = period_checks(c)
    log["period_check"] = pd.crosstab(c.cls, c.check).to_dict("index")
    c["why"] = [ambiguous(r) for r in c.itertuples()]
    say("candidates", len(c), c.check.value_counts().to_dict(), c.why.value_counts().to_dict())
    c = c[c.check != "no second source"].reset_index(drop=True)
    # a random part of the large Gaia bins is enough; few of them have TESS-SPOC light curves
    c = c.iloc[rng.permutation(len(c))]
    deep = {"EB_unequal": 500, "EB_near_equal": 400, "EB_contact": 350, "RRab": 500, "RRc": 500, "DCEP": 150, "T2CEP": 300, "SR": 100}
    ga = c.source == "gaia"
    amb = ga & (c.why != "")
    c = pd.concat([c[~ga], c[amb].groupby(["cls", "bin"]).head(10), c[ga & ~amb & (c.source == "gaia")].pipe(
        lambda d: d[d.groupby(["cls", "bin"]).cumcount() < d.cls.map(deep)])])
    ga = c.source == "gaia"
    c.loc[ga, "tic"] = tic_ids(c[ga]).to_numpy()
    c = c[c.tic.notna()].drop_duplicates("tic")
    say("with a TIC number", len(c))
    used = used_elsewhere()
    log["checked_against_used_stars"] = len(c)
    log["excluded"] = {k: int(c.tic.isin(v).sum()) for k, v in used.items()}
    log["excluded_any"] = int(c.tic.isin(set().union(*used.values())).sum())
    c = c[~c.tic.isin(set().union(*used.values()))].reset_index(drop=True)
    c["key"] = np.arange(len(c))
    n = bs.mast_files(c.tic.astype(int))
    n = n[(n["product"] == "spoc") & (n.sector < 200)].groupby("tic").sector.nunique()
    log["two_or_more_sectors"] = {src: [int(g.tic.map(n).ge(2).sum()), len(g)] for src, g in c.groupby("source")}
    c = c[c.tic.map(n).ge(2)]
    say("with 2+ sectors", len(c), log["two_or_more_sectors"])
    c.loc[(c.why == "") & c.cls.str.startswith("EB_") & c.tic.isin(toi_and_host_tics()), "why"] = "TESS planet candidate or planet host"
    log["ambiguous_all"] = c.why[c.why != ""].value_counts().to_dict()
    good, lim = c.why == "", {(k, f"{a:g}-{b:g}"): int(1.8 * n) + 8 for k, e, q in QUOTAS for a, b, n in zip(e[:-1], e[1:], q)}
    g = c[good]
    weak = np.where(g.cls.str.startswith("EB_"), g.depth1 < 0.01, g.amp_mag < 0.005)
    g = pd.concat([g[weak], g[~weak]])  # weak signals with a confirmed period are rare: look at all of them
    g = g[g.groupby(["cls", "bin", "source"]).cumcount() < [lim[k] for k in zip(g.cls, g.bin)]]  # neighbours need one query per star
    c = pd.concat([g, c[~good].groupby(["cls", "bin"]).head(10)])
    say("neighbour queries", len(c))
    c = c.merge(cones(c), on="key")
    say("neighbour queries done", len(c))
    f = bs.mast_files(c.tic)
    f = f[(f["product"] == "spoc") & (f.sector < 200)].drop_duplicates(["tic", "sector"])
    f.to_csv(bulk.DATA / "sectors.csv", index=False)
    c["n_sectors"] = c.tic.map(f.groupby("tic").sector.nunique()).fillna(0).astype(int)
    c = variable_neighbours(c[c.n_sectors >= 2])
    c["cycles"] = c.n_sectors * SECTOR_DAYS / c.P_cat
    hot = (c.cls == "GDOR") & (c.Teff >= 10000)
    c.loc[hot, ["cls", "bin"]] = ["SPB", "0.4-3"]
    c = c[~((c.cls == "DSCT") & (c.Teff >= 10000))]
    eb = c.cls.str.startswith("EB_")
    c["p_orb"] = c.P_cat.where(eb)
    c["label_period"] = np.where(c.cls.isin(["EB_contact", "EB_near_equal"]), c.P_cat / 2, c.P_cat)
    c["strength"] = np.where(eb, c.depth1, 1 - 10 ** (-0.4 * c.amp_mag.astype(float)))
    ok = c.why == ""
    tests = {"fewer than 2 periods observed": c.cycles < MIN_CYCLES, "neighbour with the same period": c.nb_same_period,
             "brighter star within 63 arcsec": c.nb_brighter_63 > 0, "neighbours give over 30% of its light": (c.nb_flux_42 > 0.3) | (c.contratio > 0.3)}
    log["dropped_before_draw"] = {k: int((ok & v).sum()) for k, v in tests.items()} | {"any of these": int((ok & np.logical_or.reduce(list(tests.values()))).sum())}
    for name, v in tests.items():
        c.loc[(c.why == "") & v & (name != "fewer than 2 periods observed"), "why"] = name
    c = c[(c.why != "") | (c.cycles >= MIN_CYCLES)]
    pool = c[c.why == ""]
    log["eligible"] = pool.groupby(["cls", "bin"]).size().rename(lambda x: x).reset_index(name="n").to_dict("records")
    s = draw(pool, rng)
    s["star_id"], s["variable_neighbour_42"] = "TIC" + s.tic.astype(str), s.nb_variable_42 > 0
    cols = ["star_id", "tic", "role", "spare_order", "cls", "bin", "label_period", "p_orb", "P_cat", "truth_ref", "source2", "P2", "n_sources", "all_periods", "type_vsx",
            "type_asassn", "strength", "depth_ratio", "phase_sep", "morph", "width1", "a2_over_a1", "ra", "dec", "eclat", "Tmag", "Teff", "logg", "contratio", "nb_flux_42",
            "variable_neighbour_42", "n_sectors", "cycles", "pool_n", "quota"]
    r = dict(strength=5, depth_ratio=3, phase_sep=4, width1=4, a2_over_a1=3, ra=5, dec=5, eclat=2, contratio=4, nb_flux_42=4, cycles=1)
    assert not set(s.tic) & set().union(*used.values()) and s.tic.is_unique
    s[cols].round(r).to_csv(OUT / "p142_training_vars.csv", index=False)
    a = c[c.why != ""].rename(columns={"why": "reason"})
    log["ambiguous_listed"] = a.reason.value_counts().to_dict()
    a.assign(star_id="TIC" + a.tic.astype(str))[["star_id", "tic", "reason", "cls", "P_cat", "truth_ref", "all_periods", "type_vsx", "type_asassn", "depth_ratio", "phase_sep", "morph",
                                               "strength", "Tmag", "contratio", "n_sectors"]].sort_values(["reason", "cls", "tic"]).round(r).to_csv(OUT / "p142_ambiguous.csv", index=False)
    log["drawn"] = s.groupby(["cls", "bin", "role"]).size().unstack(fill_value=0).reset_index().to_dict("records")
    (OUT / "p142_build_summary.json").write_text(json.dumps(log, indent=1, default=int))
    say("done")
    print(json.dumps({k: v for k, v in log.items() if k not in ("eligible", "drawn")}, indent=0, default=int))
    e = pool.groupby(["cls", "bin"]).size()
    q = pd.Series({(k, f"{a:g}-{b:g}"): n for k, ed, qs in QUOTAS for a, b, n in zip(ed[:-1], ed[1:], qs)})
    print(pd.DataFrame(dict(quota=q, eligible=e, main=s[s.role == "main"].groupby(["cls", "bin"]).size(), spare=s[s.role == "spare"].groupby(["cls", "bin"]).size())).fillna(0).astype(int).to_string())


if __name__ == "__main__":
    sys.exit(main())
