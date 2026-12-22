"""P112 star selection, step 1: candidate stars and which light-curve files and cutouts exist for them (metadata only).

Writes to ``<main checkout>/data/p112/cat/`` (gitignored): ``candidates.csv`` (one row per star, three groups) and
``products.csv`` (tic, product, sector) from MAST records, ``footprint.csv`` (tic, sector, camera, ccd) from the TESScut sector
service. No light curves or images are downloaded. Every query is cached, so reruns are quick.

Groups and sources
------------------
* ``lpv``: ASAS-SN variable-star catalogue (VizieR II/366), type SR or M, dominant period 60-300 d, V amplitude >= 0.2 mag,
  class probability > 0.9, within 18 deg of an ecliptic pole (where 4+ consecutive sectors happen), outside 5 deg of the Magellanic Clouds' centres.
* ``rotator``: NGC 2516 members with a ground-based period from Fritzewski et al. (2020) that Bouma et al. (2021) confirm to 10 per cent.
* ``quiet``: catalogue-quiet P102 stars that passed its light-curve checks (``quiet`` or ``systematic_common_mode``).

Usage: python tools/lc_pilot/candidates.py
"""
from __future__ import annotations

import hashlib
import os
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "claude_files"))
sys.path.insert(0, str(ROOT / "tools" / "quiet_stars"))
from determinism import pin_blas_threads  # noqa: E402

pin_blas_threads()
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import catalogs as C  # noqa: E402

OUT = C.main_checkout() / "data" / "p112" / "cat"
C.CACHE = OUT / "cache"  # our own cache folder: P102's stays as it is
TMAG = (11.5, 13.5)      # shared by the three groups: the cluster rotators set the bright end, TESS-SPOC's limit the faint end
PROVENANCES = ("TESS-SPOC", "QLP", "TGLC", "TARS", "CDIPS")
POLES = {"N": (270.0, 66.56), "S": (90.0, -66.56)}
CLOUDS = (("LMC", 80.9, -69.76, 5.0), ("SMC", 13.2, -72.83, 5.0))
SEED = 112
POLE_RADIUS = 18.0         # deg; 4+ consecutive sectors are rare further from an ecliptic pole


def asu_table(source: str, columns: str, **constraints) -> pd.DataFrame:
    """A constrained VizieR table from the CfA mirror (CDS was down on 2026-12-21), cached; error pages raise."""
    import urllib.parse
    q = f"{C.CFA_ASU}?" + urllib.parse.urlencode({"-source": source, "-out": columns, "-out.max": "unlimited", **constraints})

    path = C.CACHE / (hashlib.sha1(q.encode()).hexdigest()[:16] + ".tsv")
    if not path.exists():
        # The mirror sometimes answers with a complete header and no rows, without an error line; asked again it returns the rows.
        # Every query made here should find something, so an empty answer is retried and never cached.
        for k in range(4):
            txt = C._get(q, timeout=55).decode("utf-8", "replace")
            C.check_asu(txt)
            if len([ln for ln in txt.splitlines() if ln and not ln.startswith("#")]) > 3:
                break
            time.sleep(2 + 3 * k)
        else:
            return pd.DataFrame()
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(f".{os.getpid()}.{threading.get_ident()}.tmp")
        tmp.write_text(txt)
        os.replace(tmp, path)
    # Gaia ids have 19 digits: a float keeps ~16, so a column with one blank must never go through to_numeric. parse_asu_tsv keeps
    # columns called GAIA as Int64; the raw text is cached (not a CSV, which would be read back as float).
    return C.parse_asu_tsv(path.read_text().replace("GaiaDR2", "GAIA")).rename(columns={"GAIA": "gaia_dr2"})


TIC_COLS = "TIC,RAJ2000,DEJ2000,GAIA,Disp,ELAT,ELON,Tmag,Teff,logg,Rad,LClass,Rcont,Hmag,Plx"
TIC_NAMES = {"TIC": "tic", "RAJ2000": "ra", "DEJ2000": "dec", "ELAT": "ecl_lat", "ELON": "ecl_lon", "Rcont": "contratio", "LClass": "lumclass", "Rad": "radius"}


def tic_by_position(stars: pd.DataFrame, workers: int = 4) -> pd.DataFrame:
    """TIC v8.2 row of each star: 10 arcsec cone, then the row with the star's own Gaia DR2 id (artefacts and duplicates dropped).

    Where ``src_rp`` is set (ASAS-SN stars) the id is only good to ~1000, because that catalogue stores ids rounded to a float; the
    row must then also agree with the RP magnitude to 1 mag, and exactly one row may qualify.

    The mirror answers no list query on this table and MAST's lookup by Gaia id takes a full scan (~95 s), so one small cone each.
    """
    def one(s):
        t = asu_table("IV/39/tic82", TIC_COLS, **{"-c": f"{s.src_ra:.5f} {s.src_dec:+.5f}", "-c.rs": "10"})
        if not len(t) or "gaia_dr2" not in t:
            return None
        if np.isfinite(s.src_rp):
            near = np.array([pd.notna(g) and abs(int(g) - int(s.gaia_dr2)) <= 1024 for g in t.gaia_dr2])
            ok = near & (pd.to_numeric(t.Tmag, errors="coerce") - s.src_rp).abs().lt(1.0).to_numpy(bool)
        else:
            ok = (t.gaia_dr2 == s.gaia_dr2).fillna(False).to_numpy(bool)
        if "Disp" in t:
            ok &= (t.Disp.isna() | (t.Disp.astype(str).str.strip() == "")).to_numpy(bool)
        t = t[ok]
        return t.assign(star=s.Index).head(1) if len(t) == 1 else None
    with ThreadPoolExecutor(workers) as ex:
        parts = [t for t in ex.map(one, stars.itertuples()) if t is not None]
    return pd.concat(parts, ignore_index=True).drop(columns="Disp", errors="ignore").rename(columns=TIC_NAMES)


def tic_by_id(tics) -> pd.DataFrame:
    """TIC rows by TIC id, from MAST (fast: the id is indexed)."""
    from astroquery.mast import Catalogs
    tics = sorted({int(t) for t in tics})
    names = {"ID": "tic", "ra": "ra", "dec": "dec", "GAIA": "gaia_dr2", "eclat": "ecl_lat", "eclong": "ecl_lon", "Tmag": "Tmag", "Teff": "Teff",
             "logg": "logg", "rad": "radius", "lumclass": "lumclass", "contratio": "contratio", "Hmag": "Hmag", "plx": "Plx"}
    return C._cached(f"tic-id:{tics}", lambda: Catalogs.query_criteria(catalog="Tic", ID=[str(t) for t in tics])[list(names)].to_pandas()
                     .rename(columns=names).astype({"gaia_dr2": str}))


def _num(d: pd.DataFrame, cols) -> pd.DataFrame:
    for c in cols:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    return d


def lpv_candidates(n_max: int = 500) -> pd.DataFrame:
    parts = []
    for name, (ra, dec) in POLES.items():
        for ty in ("SR", "M"):
            parts.append(asu_table("II/366/catv2021", "ASASSN-V,RAJ2000,DEJ2000,Vmag,Amp,Per,Type,Prob,GaiaDR2,RPmag,Plx,OName",
                                   **{"-c": f"{ra} {dec:+}", "-c.rd": str(POLE_RADIUS), "Type": f"=={ty}", "Vmag": "11..16.5"}))
    d = _num(pd.concat(parts, ignore_index=True), ["RAJ2000", "DEJ2000", "Vmag", "Amp", "Per", "Prob", "RPmag"])
    ok = d.Per.between(60, 300) & (d.Amp >= 0.2) & (d.Prob > 0.9) & d.gaia_dr2.notna() & d.RPmag.between(TMAG[0] - 0.4, TMAG[1] + 0.4)
    for _, ra, dec, r in CLOUDS:
        ok &= C.angsep_deg(d.RAJ2000.to_numpy(float), d.DEJ2000.to_numpy(float), ra, dec) > r
    d = d[ok].drop_duplicates("gaia_dr2").sort_values("ASASSN-V")
    if len(d) > n_max:
        d = d.sample(n_max, random_state=SEED)
    return pd.DataFrame(dict(group="lpv", gaia_dr2=d.gaia_dr2.astype("int64"), src_ra=d.RAJ2000, src_dec=d.DEJ2000, src_rp=d.RPmag,
                             source_name="ASASSN-V " + d["ASASSN-V"].astype(str).str.strip(),
                             var_type=d.Type.astype(str).str.strip(), truth_period=d.Per, amp_ground_mag=d.Amp, Vmag=d.Vmag, class_prob=d.Prob,
                             truth_ref="Jayasinghe+2018-2021 (VizieR II/366)"))


def rotator_candidates() -> pd.DataFrame:
    f = asu_table("J/A+A/641/A51/table4", "GaiaDR2,RA_ICRS,DE_ICRS,Vmag,Prot,e_Prot,P90,Class,PHmem,RVmem,PLXmem,PMmem")
    b = asu_table("J/AJ/162/197/table1", "GaiaDR2,Ncdips,Per,Nequal,Nclose,RUWE")
    f, b = (_num(x, [c for c in x.columns if c != "gaia_dr2"]) for x in (f, b))
    d = f[f.Prot.notna()].merge(b, on="gaia_dr2")
    d = d[((d.Per / d.Prot - 1).abs() < 0.10) & (d.Nequal == 0) & (d.PMmem == 1)]
    return pd.DataFrame(dict(group="rotator", gaia_dr2=d.gaia_dr2.astype("int64"), src_ra=d.RA_ICRS, src_dec=d.DE_ICRS, src_rp=np.nan,
                             source_name="NGC 2516", var_type="rotation",
                             truth_period=d.Prot, truth_period_2=d.Per, amp_ground_mag=d.P90, Vmag=d.Vmag, truth_ref="Fritzewski+2020; Bouma+2021"))


def quiet_candidates(n_max: int = 240) -> pd.DataFrame:
    """Catalogue-quiet stars that passed P102's light-curve checks: ``quiet`` and ``systematic_common_mode``. The second class is quiet too
    (its excess is shared by the whole cone); leaving it out would pick the stars that happen to have small systematics."""
    p = pd.read_csv(ROOT / "datasets" / "proposed" / "p102_noise_pool_v3_1.csv.gz")
    p = p[p.lc_class.isin(["quiet", "systematic_common_mode"]) & (p.catalog_class == "quiet") & p.Tmag.between(*TMAG)]
    n = p.sectors.astype(str).map(lambda s: longest_run([int(x) for x in s.strip("[]").split(",") if x.strip().isdigit()]))
    p = p[n >= 4]
    if len(p) > n_max:  # keep every star of the stricter class, then draw
        a = p[p.lc_class == "quiet"]
        p = pd.concat([a, p[p.lc_class != "quiet"].sample(n_max - len(a), random_state=SEED)])
    return pd.DataFrame(dict(group="quiet", tic=p.tic, source_name="P102 noise pool v3.1", var_type=p.lc_class, p102_pipeline=p.pipeline,
                             truth_ref="reports/2026-12-16_p102-quiet-stars"))


def longest_run(sectors) -> int:
    best = cur = 0
    prev = None
    for s in sorted(set(sectors)):
        cur = cur + 1 if prev is not None and s == prev + 1 else 1
        best, prev = max(best, cur), s
    return best


def forbidden_tics() -> set:
    """Every star of the real-TESS validation sets, holdout included: none may be selected."""
    out = set()
    for v in ("v0", "v1"):
        out |= set(pd.read_csv(ROOT / "datasets" / f"tess_validation_{v}.csv", usecols=["tic"]).tic.astype(int))
    return out


def mast_records(tics, batch: int = 60, workers: int = 5) -> pd.DataFrame:
    """(tic, product, sector, uri) of every published single-sector light curve; metadata query only."""
    from astroquery.mast import Observations
    tics = sorted({int(t) for t in tics})
    jobs = [(p, tics[k:k + batch]) for p in PROVENANCES for k in range(0, len(tics), batch)]

    def one(job):
        prov, ids = job

        def fetch():
            o = Observations.query_criteria(target_name=[str(i) for i in ids], provenance_name=prov, dataproduct_type="timeseries")
            rows = [dict(tic=int(r["target_name"]), product=prov, sector=int(r["sequence_number"]), uri=str(r["dataURL"])) for r in o
                    if str(r["target_name"]).isdigit() and int(r["sequence_number"]) < 200]
            return pd.DataFrame(rows, columns=["tic", "product", "sector", "uri"])
        return C._cached(f"mast:{prov}:{ids}", fetch)
    with ThreadPoolExecutor(workers) as ex:
        parts = [d for d in ex.map(one, jobs) if len(d)]
    return pd.concat(parts, ignore_index=True).drop_duplicates(["tic", "product", "sector"])


def footprint(stars: pd.DataFrame, workers: int = 4) -> pd.DataFrame:
    """(tic, sector, camera, ccd) for every sector TESScut can serve at the star's position."""
    import json

    def one(s):
        def fetch():
            j = json.loads(C._get(f"https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={s.ra:.6f}&dec={s.dec:.6f}", timeout=50))
            return pd.DataFrame([dict(sector=int(r["sector"]), camera=int(r["camera"]), ccd=int(r["ccd"])) for r in j["results"]])
        return C._cached(f"tesscut-sector:{s.ra:.6f}:{s.dec:.6f}", fetch).assign(tic=int(s.tic))
    with ThreadPoolExecutor(workers) as ex:
        return pd.concat(list(ex.map(one, stars.itertuples())), ignore_index=True)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    a = pd.concat([lpv_candidates(), rotator_candidates()], ignore_index=True)
    t = tic_by_position(a)
    a = a.drop(columns="gaia_dr2").merge(t, left_index=True, right_on="star").drop(columns=["star", "src_ra", "src_dec", "src_rp"])
    q = quiet_candidates()
    tq = tic_by_id(q.tic)
    q["tic"], tq["tic"] = q.tic.astype("int64"), tq.tic.astype("int64")
    tq["gaia_dr2"] = [int(g) if str(g).isdigit() else pd.NA for g in tq.gaia_dr2]
    d = pd.concat([a.astype({"gaia_dr2": object}), q.merge(tq, on="tic").astype({"gaia_dr2": object})], ignore_index=True)
    d["tic"] = d.tic.astype("int64")
    n0 = len(d)
    d = d[d.Tmag.between(*TMAG) & ~d.tic.isin(forbidden_tics())].drop_duplicates("tic")
    print(f"{n0} matched to the TIC, {len(d)} after Tmag {TMAG} and removing validation stars:", d.group.value_counts().to_dict(), flush=True)
    d.to_csv(OUT / "candidates.csv", index=False)
    p = pd.concat([mast_records(g.tic) for _, g in d.groupby("group")], ignore_index=True)
    p.to_csv(OUT / "products.csv", index=False)
    print(p.groupby("product").tic.nunique().to_dict(), flush=True)
    # quiet stars and rotators need QLP files in every sector of their window: skip the ones that can't have four in a row
    run = p[p["product"] == "QLP"].groupby("tic").sector.apply(longest_run)
    f = footprint(d[(d.group == "lpv") | (d.tic.map(run).fillna(0) >= 4)])
    f.to_csv(OUT / "footprint.csv", index=False)
    print("footprint", len(f), "star-sectors", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
