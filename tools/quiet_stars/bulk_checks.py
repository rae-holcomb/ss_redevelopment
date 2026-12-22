#!/usr/bin/env python3
"""P102 step 5: the light-curve checks of ``lc_checks.py`` on the bulk download (``pilot.py bulk``), cone by cone.

Same checks and classes as the pilot (``noise_pool.lc_class``), on **every** downloaded sector. Differences from the pilot:

* Stars are processed one cone at a time (a cone's stars share a CCD and are each other's common-mode neighbours), with
  one checkpoint per cone (``cones/cone_<id>.pkl``, written atomically): rerunning skips finished cones.
* Common mode compares each star with at most ``--max-nb`` same-cone neighbours (most shared sectors first, then the
  closest in Tmag); bulk cones hold up to ~180 drawn stars and the pilot used 4 per star.
* Excess RMS is fitted over all stars of the run (per product, flux, cadence), then the classes are assigned.
* **One pipeline per star** (``CHECK_VERSION`` v2, Rae 2026-12-16): SPOC (PDCSAP primary, SAP recorded) only when SPOC
  covers every sector the star has, else QLP for all sectors (``noise_pool.choose_pipeline``); ``pipeline``,
  ``has_spoc`` and ``sectors_dropped`` are recorded. Common-mode neighbours are still compared on their own flux in that
  sector (the same pipeline when they have it, else QLP).
* **v3** (Rae, 2026-12-16): ``contaminated_neighbour`` comes from the light curve: the star shows the period of a
  catalogued variable neighbour (Gaia DR3 ``VARIABLE`` within 42" and dG < 7, or VSX within 3-42"; ``nb_variables.py
  pairs`` must have run) at S/N >= 8 in >= 30% of its sectors. The catalogue dG < 4 flag is only recorded. Excess noise
  shared by the cone in a sector (``noise_pool.shared_noise``) does not count against the star; it makes it
  ``systematic_common_mode`` (``lc_shared_noise``).
* ``n_seg_above`` (segments reaching the persistence S/N at P_persist) is recorded, since 2 agreeing segments out of
  many is a lower bar than 2 out of 2-3.

``--batch N --seed S`` picks whole cones in a seeded random order until at least N stars (first batch: 1,000 stars,
Rae 2026-12-16); ``--all`` runs every cone. Reads the drive; writes under the main checkout's ``data/p102/bulk_checks``.

Usage: python tools/quiet_stars/bulk_checks.py --batch 1000 [--seed 1023] [--n-workers 3] [--tag batch1]
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "claude_files"))
import determinism  # noqa: E402

determinism.pin_blas_threads()

import argparse  # noqa: E402
import json  # noqa: E402
import os  # noqa: E402
import pickle  # noqa: E402
import time  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(HERE))
import noise_pool as npl  # noqa: E402
from lc_checks import FLUX_KIND, OUT, best_bls, load_star, rms_1h  # noqa: E402
from pilot import BULK_ROOT  # noqa: E402

WORK = OUT / "bulk_checks"
#: checkpoint version: v1 = pilot rule (SPOC PDCSAP whenever the star has any SPOC sector); v2 = one pipeline per star
#: (``noise_pool.choose_pipeline``: SPOC only when it covers every sector, else QLP for all sectors; Rae, 2026-12-16)
#: v3 = v2 + ``contaminated_neighbour`` from the light curve (``noise_pool.neighbour_leak`` on the variable neighbours of
#: ``nb_variables.py pairs``) instead of the catalogue dG < 4 cut, and excess noise shared by the cone counted as common
#: mode (``noise_pool.shared_noise``) (both Rae, 2026-12-16)
CHECK_VERSION = "v3"
NB_PAIRS = OUT / "nb_variables" / "pairs.csv"


def neighbour_periods(pairs: pd.DataFrame, tic: int) -> list:
    """``(id, period, is_eclipsing)`` of the star's catalogued variable neighbours with a testable period."""
    p = pairs[pairs.tic.eq(tic) & pairs.nb_period.between(0.04, 13.0)]
    return [(r.nb_id, float(r.nb_period), npl.is_eclipsing_class(r.nb_class)) for r in p.itertuples()]


def pipeline_keys(L: dict) -> tuple:
    """(pipeline, primary key, SAP-like key, sectors available in any pipeline) for one star's loaded light curves."""
    by = {"spoc": [x[0] for x in L.get(("spoc", "PDCSAP_FLUX"), [])], "qlp": [x[0] for x in L.get(("qlp", "SAP_FLUX"), [])]}
    pipe = npl.choose_pipeline(by)
    allsec = sorted(set(by["spoc"]) | set(by["qlp"]))
    if pipe == "spoc":
        return pipe, ("spoc", "PDCSAP_FLUX"), ("spoc", "SAP_FLUX"), allsec
    if pipe == "qlp":
        return pipe, ("qlp", "SAP_FLUX"), ("qlp", "SAP_FLUX"), allsec
    return pipe, None, None, allsec


def pick_cones(stars: pd.DataFrame, n_min: int | None, seed: int) -> list:
    """Whole cones in a seeded random order until at least ``n_min`` stars (``noise_pool.pick_groups``)."""
    return [int(c) for c in npl.pick_groups(stars.groupby("cone").size().to_dict(), n_min, seed)]


def segments(secs):
    return [(t, y) for _, t, y, _ in secs] if len(secs) >= 2 else npl.star_segments(secs[0][1], secs[0][2])


def neighbours(stars: pd.DataFrame, s, lcs: dict, key, my_secs: set, max_nb: int) -> list:
    """Up to ``max_nb`` same-cone neighbours: most shared sectors (in ``key``'s flux, else QLP) first, then closest Tmag."""
    cand = []
    for nb in stars[stars.tic != s.tic].itertuples():
        Ln = lcs[int(nb.tic)]
        nkey = key if key in Ln else ("qlp", "SAP_FLUX")
        shared = [x for x in Ln.get(nkey, []) if x[0] in my_secs]
        if shared:
            cand.append((-len(shared), abs(nb.Tmag - s.Tmag), int(nb.tic), shared))
    cand.sort(key=lambda c: c[:3])
    return cand[:max_nb]


def run_cone(cone: int, stars: pd.DataFrame, index: pd.DataFrame, root: Path, a: dict, pairs: pd.DataFrame) -> tuple:
    """Per-sector rows and per-star partial records (everything but excess RMS and the class) for one cone."""
    lcs = {int(t): load_star(index[index.tic.eq(t)], root) for t in stars.tic}
    rows = []
    for s in stars.itertuples():
        for (prod, col), secs in lcs[int(s.tic)].items():
            for sec, t, y, cad in secs:
                pk = npl.ls_peak(t, y)
                bls = npl.box_dip_search(t, y, pmax=13.0)
                fl = npl.flare_search(t, y)
                rows.append(dict(tic=int(s.tic), cone=cone, Tmag=s.Tmag, product=prod, flux_column=col,
                                 flux_kind=FLUX_KIND[(prod, col)], sector=sec, cadence_s=round(cad),
                                 n_points=int(t.size), rms_1h=rms_1h(t, y), rms_pt=npl.robust_std(y),
                                 top_P=pk.period if pk else np.nan, top_snr=pk.snr if pk else np.nan,
                                 top_amp=pk.amp if pk else np.nan, **bls, **fl))
    recs = []
    for s in stars.itertuples():
        L = lcs[int(s.tic)]
        pipe, key, sap_key, allsec = pipeline_keys(L)
        rec = dict(tic=int(s.tic), cone=cone, cell=s.cell, cov_stratum=s.cov_stratum, Tmag=s.Tmag,
                   restore_weight=s.restore_weight, catalog_class=s.catalog_class,
                   catalog_reasons=s.catalog_reasons if isinstance(s.catalog_reasons, str) else "",
                   primary=None if key is None else f"{key[0]}:{key[1]}", pipeline=pipe,
                   has_spoc=("spoc", "PDCSAP_FLUX") in L, n_sectors_available=len(allsec),
                   n_sectors_used=0 if key is None else len(L[key]),
                   sectors_dropped=json.dumps(sorted(set(allsec) - {x[0] for x in L.get(key, [])})))
        if key is None:
            recs.append(rec)
            continue
        secs = L[key]
        pp = npl.persistent_periodicity(segments(secs), snr_min=a["persist_snr"])
        rec.update({k: pp[k] for k in ("n_segments", "persistent", "P_persist", "snr_persist", "amp_persist",
                                       "P_ref", "snr_ref", "amp_ref", "n_seg_above")})
        P = pp["P_persist"] if pp["persistent"] else pp["P_ref"]
        nbs = neighbours(stars, s, lcs, key, {x[0] for x in secs}, a["max_nb"])
        nb_snr = [npl.snr_at(t, y, P) for *_, shared in nbs for _, t, y, _ in shared]
        rec.update(npl.common_mode_from_snr(nb_snr, snr_min=a["cm_snr"], min_frac=a["cm_frac"]), n_nb=len(nbs))
        if sap_key in L:
            sp = npl.persistent_periodicity(segments(L[sap_key]), snr_min=a["persist_snr"])
            rec.update(sap_flux=f"{sap_key[0]}:SAP_FLUX", sap_persistent=sp["persistent"], sap_P_persist=sp["P_persist"],
                       sap_snr_persist=sp["snr_persist"], sap_P_ref=sp["P_ref"], sap_snr_ref=sp["snr_ref"])
        rec.update(sectors=json.dumps(sorted(x[0] for x in secs)), cadences=json.dumps(sorted({round(x[3]) for x in secs})))
        rec.update(npl.neighbour_leak([(t, y) for _, t, y, _ in secs], neighbour_periods(pairs, int(s.tic)),
                                      snr_min=a["cm_snr"], min_frac=a["cm_frac"]))
        recs.append(rec)
    return rows, recs


def _job(cone, stars, index, root, a, path, pairs):
    t0 = time.time()
    rows, recs = run_cone(cone, stars, index, root, a, pairs)
    tmp = path.with_suffix(".tmp")
    with open(tmp, "wb") as fh:
        pickle.dump((rows, recs), fh)
    os.replace(tmp, path)
    return cone, len(stars), time.time() - t0


def finish(rows: list, recs: list) -> tuple:
    """Excess RMS over the whole run, then the per-star summaries and ``lc_class``."""
    sec_df = pd.DataFrame(rows)
    grp = sec_df["product"] + "_" + sec_df.flux_column + "_" + sec_df.cadence_s.astype(str)
    sec_df["excess_rms"] = npl.excess_rms(sec_df.rms_1h.values, sec_df.Tmag.values, grp.values)
    # shared excess noise: on each star's primary flux, compared with the cone's other stars in the same sector
    prim = {r["tic"]: tuple(r["primary"].split(":")) for r in recs if r.get("primary")}
    is_prim = np.array([prim.get(t) == (p, c) for t, p, c in zip(sec_df.tic, sec_df["product"], sec_df.flux_column)])
    sec_df["is_primary"] = is_prim
    sec_df["noise_shared"] = False
    sec_df.loc[is_prim, "noise_shared"] = npl.shared_noise(sec_df.excess_rms[is_prim].values, sec_df.cone[is_prim].values,
                                                           sec_df.sector[is_prim].values)
    by = {k: g for k, g in sec_df.groupby(["tic", "product", "flux_column"])}
    out = []
    for rec in recs:
        if rec.get("primary") is None:
            rec["lc_class"] = "no_data"
            out.append(rec)
            continue
        prod, col = rec["primary"].split(":")
        m = by[(rec["tic"], prod, col)]
        own = m[~m.noise_shared]
        rec.update(excess_rms=float(own.excess_rms.median()) if len(own) else np.nan,
                   excess_rms_all=float(m.excess_rms.median()), noise_common_mode=bool(m.noise_shared.any()),
                   n_sectors_noise_shared=int(m.noise_shared.sum()), rms_1h=float(m.rms_1h.median()), **best_bls(m),
                   flare_rate_per_day=float(m.n_flares.sum() / max(1e-9, m.n_points.sum() * m.cadence_s.median() / 86400)))
        # contaminated_neighbour from the light curve, not the catalogue dG cut (v3)
        cat_cls = "variable" if rec["catalog_class"] == "variable" else (
            "contaminated_neighbour" if rec.get("nb_leak") else "quiet")
        reasons = rec["catalog_reasons"] + (f";lc_nb_leak:{rec['nb_leak_id']}" if rec.get("nb_leak") else "")
        rec["lc_class"], rec["lc_reasons"] = npl.lc_class(cat_cls, reasons.strip(";"), rec)
        out.append(rec)
    return sec_df, pd.DataFrame(out)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--batch", type=int, help="whole cones until at least this many stars")
    g.add_argument("--all", action="store_true")
    ap.add_argument("--seed", type=int, default=1023)
    ap.add_argument("--tag", default=None, help="output name (default batch<N> or all)")
    ap.add_argument("--root", default=str(BULK_ROOT))
    ap.add_argument("--n-workers", type=int, default=3)
    ap.add_argument("--max-nb", type=int, default=12)
    ap.add_argument("--persist-snr", type=float, default=12.0)
    ap.add_argument("--cm-snr", type=float, default=8.0)
    ap.add_argument("--cm-frac", type=float, default=0.3)
    a = ap.parse_args(argv)
    root = Path(a.root)
    if str(root).startswith("/Volumes/") and not Path("/Volumes/Data_Vault").exists():
        sys.exit("plug in the Data_Vault drive")
    tag = (a.tag or ("all" if a.all else f"batch{a.batch}")) + f"_{CHECK_VERSION}"
    stars = pd.read_csv(root / "stars.csv", low_memory=False)
    sigs = stars[["n_sectors", "n_years", "longest_run", "cadence_mix"]].to_dict("records")
    stars["cov_stratum"] = [npl.coverage_stratum(s) for s in sigs]
    index = pd.read_csv(root / "files_index.csv")
    index = index[index.status.isin(["done", "skipped"])]
    pairs = pd.read_csv(NB_PAIRS, dtype={"nb_id": str})
    cones = pick_cones(stars, None if a.all else a.batch, a.seed)
    sel = stars[stars.cone.isin(cones)]
    print(f"{tag}: {len(cones)} cones, {len(sel)} stars, {index.tic.isin(sel.tic).sum()} files", flush=True)
    pars = dict(persist_snr=a.persist_snr, cm_snr=a.cm_snr, cm_frac=a.cm_frac, max_nb=a.max_nb)
    cdir = WORK / f"cones_{CHECK_VERSION}"
    cdir.mkdir(parents=True, exist_ok=True)
    todo = [c for c in cones if not (cdir / f"cone_{c}.pkl").exists()]
    t0 = time.time()
    with ProcessPoolExecutor(a.n_workers, initializer=determinism.init_worker) as ex:
        futs = [ex.submit(_job, c, stars[stars.cone.eq(c)], index[index.tic.isin(stars.tic[stars.cone.eq(c)])], root,
                          pars, cdir / f"cone_{c}.pkl", pairs[pairs.cone.eq(c)]) for c in todo]
        for k, f in enumerate(as_completed(futs), 1):
            c, n, dt = f.result()
            print(f"  cone {c}: {n} stars, {dt:.0f} s ({k}/{len(todo)}, {time.time() - t0:.0f} s elapsed)", flush=True)
    rows, recs = [], []
    for c in cones:
        with open(cdir / f"cone_{c}.pkl", "rb") as fh:
            r, s = pickle.load(fh)
        rows += r
        recs += s
    sec_df, res = finish(rows, recs)
    sec_df.to_csv(WORK / f"lc_sectors_{tag}.csv.gz", index=False)
    res.to_csv(WORK / f"classes_{tag}.csv", index=False)
    (WORK / f"meta_{tag}.json").write_text(json.dumps(dict(cones=cones, seed=a.seed, n_stars=int(len(res)),
                                                            version=CHECK_VERSION, **pars),
                                                       indent=1))
    print(res.lc_class.value_counts().to_dict())
    print(pd.crosstab(res.catalog_class, res.lc_class))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
