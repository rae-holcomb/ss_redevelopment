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

**SPOC-only recheck** (``--pipeline spoc``, P113, 2026-12-21; the default ``auto`` is the v3 behaviour above, unchanged).
Same checks and thresholds, with these differences:

* Only stars with a TESS-SPOC file, on **all their SPOC sectors**; their QLP files are never used for the star itself.
* Common mode: SPOC neighbours only, when at least ``--min-spoc-nb`` (3) same-cone stars have SPOC data in the star's
  sectors. Otherwise the v3 rule (SPOC neighbours plus QLP ones); ``cm_nb_source`` says which (``spoc`` / ``mixed`` /
  ``none``) and ``n_nb_spoc`` how many SPOC neighbours there were. Every neighbour S/N is kept in the cone checkpoint.
* Shared excess noise compares SPOC stars with SPOC stars.
* Catalogue classes are pool v3.1's (re-vetted cones), and the neighbour list includes the pairs v3.1 added.
* ``cov_stratum`` is the stratum of the SPOC sectors, not of all sectors.
* The main process does all the reading (the drive drops out under parallel reads) and hands the arrays to the workers.
* Output goes to ``data/p113/bulk_checks``.

       python tools/quiet_stars/bulk_checks.py --all --pipeline spoc --n-workers 6

``--persist-min-frac 0.3 --topup`` (version ``spoc_v2``; Rae, 2026-12-21): a persistent period must show in at least 30% of
the star's segments (``noise_pool.persistent_periodicity(min_frac)``), and the multi-sector top-up stars of
``spoc_topup.py`` are checked too and serve as neighbours. SPOC mode also records whether the SAP flux's period is shared by
the neighbours' SAP flux (``sap_common_mode``, ``sap_frac_sharing``; not used for the class).

       python tools/quiet_stars/bulk_checks.py --all --pipeline spoc --persist-min-frac 0.3 --topup --n-workers 6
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
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, as_completed, wait  # noqa: E402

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
#: SPOC-only recheck (``--pipeline spoc``, P113)
SPOC_VERSION = "spoc_v1"
SPOC_V2 = "spoc_v2"  # + 30% of segments for a persistent period, + top-up stars
SPOC_WORK = OUT.parent / "p113" / "bulk_checks"
SPOC_KEY, SPOC_SAP, QLP_KEY = ("spoc", "PDCSAP_FLUX"), ("spoc", "SAP_FLUX"), ("qlp", "SAP_FLUX")


def neighbour_periods(pairs: pd.DataFrame, tic: int) -> list:
    """``(id, period, is_eclipsing)`` of the star's catalogued variable neighbours with a testable period."""
    p = pairs[pairs.tic.eq(tic) & pairs.nb_period.between(0.04, 13.0)]
    return [(r.nb_id, float(r.nb_period), npl.is_eclipsing_class(r.nb_class)) for r in p.itertuples()]


def pipeline_keys(L: dict, pipeline: str = "auto") -> tuple:
    """(pipeline, primary key, SAP-like key, sectors available in any pipeline) for one star's loaded light curves.
    ``pipeline="spoc"`` takes the star's SPOC sectors whatever else it has (``none`` when it has no PDCSAP sector)."""
    by = {"spoc": [x[0] for x in L.get(("spoc", "PDCSAP_FLUX"), [])], "qlp": [x[0] for x in L.get(("qlp", "SAP_FLUX"), [])]}
    if pipeline == "spoc":
        pipe = "spoc" if by["spoc"] else "none"
    else:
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


def spoc_neighbours(stars: pd.DataFrame, s, lcs: dict, my_secs: set, max_nb: int, min_spoc: int) -> tuple:
    """Common-mode neighbours for a SPOC star: ``(neighbours, source, n_spoc)``.

    ``neighbours`` as in ``neighbours``. SPOC neighbours only (``source`` "spoc") when at least ``min_spoc`` of them share
    a sector with the star; otherwise SPOC and QLP neighbours together, the v3 rule ("mixed", or "none")."""
    has = stars[[SPOC_KEY in lcs.get(int(t), {}) for t in stars.tic]]
    nbs = neighbours(has, s, lcs, SPOC_KEY, my_secs, len(has))
    if len(nbs) >= min_spoc:
        return nbs[:max_nb], "spoc", len(nbs)
    n_spoc = len(nbs)
    nbs = neighbours(stars, s, lcs, SPOC_KEY, my_secs, max_nb)
    return nbs, "mixed" if nbs else "none", n_spoc


def sap_sharing(nbs: list, lcs: dict, sp: dict, a: dict) -> dict:
    """Is the star's SAP period (persistent, else strongest) in its SPOC neighbours' SAP flux too? The common-mode rule."""
    P = sp["P_persist"] if sp["persistent"] else sp["P_ref"]
    snr = []
    for _, _, nt, shared in nbs:
        want = {x[0] for x in shared}
        snr += [npl.snr_at(t, y, P) for sec, t, y, _ in lcs[nt].get(SPOC_SAP, []) if sec in want]
    cm = npl.common_mode_from_snr(snr, snr_min=a["cm_snr"], min_frac=a["cm_frac"])
    return dict(sap_n_neighbours=cm["n_neighbours"], sap_frac_sharing=cm["frac_sharing"], sap_common_mode=cm["common_mode"])


def load_cone_spoc(spoc_tics, stars: pd.DataFrame, index: pd.DataFrame, root: Path, a: dict) -> dict:
    """Light curves of one cone for the SPOC-only recheck: every SPOC file of the ``spoc_tics``, plus QLP files (only in
    the sectors needed) of the other cone stars when some star has fewer than ``min_spoc_nb`` SPOC neighbours."""
    lcs = {int(t): load_star(index[index.tic.eq(t) & index["product"].eq("spoc")], root) for t in spoc_tics}
    secs = {t: {x[0] for x in L.get(SPOC_KEY, [])} for t, L in lcs.items()}
    need = set()
    for t, mine in secs.items():
        if mine and sum(bool(mine & o) for u, o in secs.items() if u != t) < a["min_spoc_nb"]:
            need |= mine
    if need:
        q = index[index["product"].eq("qlp") & index.sector.isin(need) & index.tic.isin(set(stars.tic))]
        for t, g in q.groupby("tic"):
            if int(t) not in lcs:  # a neighbour with SPOC files is compared on SPOC only
                lcs[int(t)] = load_star(g, root)
    for t in stars.tic:
        lcs.setdefault(int(t), {})
    return lcs


def run_cone(cone: int, stars: pd.DataFrame, index: pd.DataFrame, root: Path, a: dict, pairs: pd.DataFrame,
             lcs: dict | None = None, nb_stars: pd.DataFrame | None = None) -> tuple:
    """Per-sector rows and per-star partial records (everything but excess RMS and the class) for one cone.

    ``lcs``: preloaded light curves (SPOC-only recheck); by default they are read here. ``nb_stars``: the stars that may
    serve as common-mode neighbours (default: ``stars``)."""
    mode = a.get("pipeline", "auto")
    nb_stars = stars if nb_stars is None else nb_stars
    if lcs is None:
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
        pipe, key, sap_key, allsec = pipeline_keys(L, mode)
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
        min_frac = a.get("persist_min_frac", 0.0)
        pp = npl.persistent_periodicity(segments(secs), snr_min=a["persist_snr"], min_frac=min_frac)
        rec.update({k: pp[k] for k in ("n_segments", "persistent", "P_persist", "snr_persist", "amp_persist",
                                       "P_ref", "snr_ref", "amp_ref", "n_seg_above")})
        P = pp["P_persist"] if pp["persistent"] else pp["P_ref"]
        if mode == "spoc":
            nbs, src, n_spoc = spoc_neighbours(nb_stars, s, lcs, {x[0] for x in secs}, a["max_nb"], a["min_spoc_nb"])
            rec.update(cm_nb_source=src, n_nb_spoc=n_spoc)
        else:
            nbs = neighbours(nb_stars, s, lcs, key, {x[0] for x in secs}, a["max_nb"])
        nb_snr = [npl.snr_at(t, y, P) for *_, shared in nbs for _, t, y, _ in shared]
        if mode == "spoc":  # which neighbour, pipeline and sector each S/N came from
            who = [(nt, "spoc" if SPOC_KEY in lcs[nt] else "qlp", x[0]) for _, _, nt, shared in nbs for x in shared]
            rec["cm_detail"] = json.dumps([[*w, None if not np.isfinite(v) else round(float(v), 2)]
                                           for w, v in zip(who, nb_snr)])
        rec.update(npl.common_mode_from_snr(nb_snr, snr_min=a["cm_snr"], min_frac=a["cm_frac"]), n_nb=len(nbs))
        if sap_key in L:
            sp = npl.persistent_periodicity(segments(L[sap_key]), snr_min=a["persist_snr"], min_frac=min_frac)
            rec.update(sap_flux=f"{sap_key[0]}:SAP_FLUX", sap_persistent=sp["persistent"], sap_P_persist=sp["P_persist"],
                       sap_snr_persist=sp["snr_persist"], sap_P_ref=sp["P_ref"], sap_snr_ref=sp["snr_ref"])
            if mode == "spoc":
                rec.update(sap_amp_persist=sp["amp_persist"], **sap_sharing(nbs, lcs, sp, a))
        rec.update(sectors=json.dumps(sorted(x[0] for x in secs)), cadences=json.dumps(sorted({round(x[3]) for x in secs})))
        rec.update(npl.neighbour_leak([(t, y) for _, t, y, _ in secs], neighbour_periods(pairs, int(s.tic)),
                                      snr_min=a["cm_snr"], min_frac=a["cm_frac"]))
        recs.append(rec)
    return rows, recs


def _job(cone, stars, index, root, a, path, pairs, lcs=None, nb_stars=None):
    t0 = time.time()
    rows, recs = run_cone(cone, stars, index, root, a, pairs, lcs, nb_stars)
    tmp = path.with_suffix(".tmp")
    with open(tmp, "wb") as fh:
        pickle.dump((rows, recs), fh)
    os.replace(tmp, path)
    return cone, len(stars), time.time() - t0


def finish(rows: list, recs: list, ref_tics=None) -> tuple:
    """Excess RMS over the whole run, then the per-star summaries and ``lc_class``. ``ref_tics``: stars that set the noise
    expected at each Tmag (default all). The top-up adds as many sectors as the P102 draw, nearly all from many-sector stars
    near the ecliptic poles, so the fit keeps to the draw and the threshold stays the same for its stars."""
    sec_df = pd.DataFrame(rows)
    grp = sec_df["product"] + "_" + sec_df.flux_column + "_" + sec_df.cadence_s.astype(str)
    sec_df["excess_rms"] = npl.excess_rms(sec_df.rms_1h.values, sec_df.Tmag.values, grp.values,
                                          fit_on=None if ref_tics is None else sec_df.tic.isin(ref_tics).values)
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


def spoc_stars(stars: pd.DataFrame, index: pd.DataFrame, classes: pd.DataFrame) -> pd.DataFrame:
    """The stars with a SPOC file, with pool v3.1's catalogue classes (``classes``) and the coverage stratum of their SPOC
    sectors (``cov_stratum``; the all-pipeline one is kept as ``cov_stratum_any``)."""
    secs = index[index["product"].eq("spoc")].groupby("tic").sector.agg(lambda x: sorted({int(v) for v in x}))
    out = stars[stars.tic.isin(secs.index)].copy()
    new = classes.set_index("tic")[["catalog_class", "catalog_reasons"]].reindex(out.tic)
    if new.catalog_class.isna().any():
        raise ValueError("stars without a v3.1 catalogue class")
    out["catalog_class"], out["catalog_reasons"] = new.catalog_class.values, new.catalog_reasons.values
    out["cov_stratum_any"] = out.cov_stratum
    out["cov_stratum"] = [npl.coverage_stratum(npl.coverage_signature(secs[t])) for t in out.tic]
    return out


def run_spoc(todo: list, stars: pd.DataFrame, spoc: pd.DataFrame, index: pd.DataFrame, root: Path, pars: dict,
             pairs: pd.DataFrame, cdir: Path, n_workers: int) -> None:
    """SPOC-only recheck of the cones ``todo``: this process reads, the workers compute, at most ``n_workers + 2`` cones in
    flight; one atomic checkpoint per cone. Largest cones first, so the last ones to finish are short."""
    size = index[index["product"].eq("spoc")].groupby("cone").size_bytes.sum()
    todo = sorted(todo, key=lambda c: -size.get(c, 0))
    t0, t_read, k, pending = time.time(), 0.0, 0, set()

    def report(done):
        nonlocal k
        for f in done:
            c, n, dt = f.result()
            k += 1
            print(f"  cone {c}: {n} stars, {dt:.0f} s ({k}/{len(todo)}, {time.time() - t0:.0f} s elapsed, "
                  f"{t_read:.0f} s reading)", flush=True)
    with ProcessPoolExecutor(n_workers, initializer=determinism.init_worker) as ex:
        for c in todo:
            if len(pending) >= n_workers + 2:
                done, pending = wait(pending, return_when=FIRST_COMPLETED)
                report(done)
            if not root.exists():
                raise SystemExit("the Data_Vault drive dropped out; plug it in and rerun the same command")
            t1 = time.time()
            nb_stars, mine, idx = stars[stars.cone.eq(c)], spoc[spoc.cone.eq(c)], index[index.cone.eq(c)]
            lcs = load_cone_spoc(mine.tic, nb_stars, idx, root, pars)
            n_read = sum(len(lcs[int(t)].get(SPOC_KEY, [])) for t in mine.tic)
            n_files = int((idx["product"].eq("spoc") & idx.tic.isin(mine.tic)).sum())
            if n_read < n_files:  # empty sectors are normal; a drive dropout is not
                print(f"  cone {c}: {n_files - n_read} of {n_files} SPOC files gave no PDCSAP data", flush=True)
                if not root.exists():
                    raise SystemExit("the Data_Vault drive dropped out; plug it in and rerun the same command")
            t_read += time.time() - t1
            pending.add(ex.submit(_job, c, mine, None, root, pars, cdir / f"cone_{c}.pkl", pairs[pairs.cone.eq(c)], lcs,
                                  nb_stars))
        report(as_completed(pending))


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
    ap.add_argument("--pipeline", choices=["auto", "spoc"], default="auto",
                    help="auto: v3 rule, one pipeline per star; spoc: SPOC sectors only, stars with SPOC files (P113)")
    ap.add_argument("--min-spoc-nb", type=int, default=3,
                    help="spoc: SPOC neighbours needed for a SPOC-only common-mode test")
    ap.add_argument("--persist-min-frac", type=float, default=0.0,
                    help="spoc: fraction of segments that must show a persistent period (default: any two)")
    ap.add_argument("--topup", action="store_true", help="spoc: include the top-up stars of spoc_topup.py")
    a = ap.parse_args(argv)
    if a.pipeline != "spoc" and (a.persist_min_frac or a.topup):
        ap.error("--persist-min-frac and --topup need --pipeline spoc")
    root = Path(a.root)
    if str(root).startswith("/Volumes/") and not Path("/Volumes/Data_Vault").exists():
        sys.exit("plug in the Data_Vault drive")
    is_spoc = a.pipeline == "spoc"
    version, out_dir = (SPOC_V2 if a.persist_min_frac or a.topup else SPOC_VERSION, SPOC_WORK) if is_spoc else (CHECK_VERSION, WORK)
    tag = (a.tag or ("all" if a.all else f"batch{a.batch}")) + f"_{version}"
    stars = pd.read_csv(root / "stars.csv", low_memory=False)
    sigs = stars[["n_sectors", "n_years", "longest_run", "cadence_mix"]].to_dict("records")
    stars["cov_stratum"] = [npl.coverage_stratum(s) for s in sigs]
    index = pd.read_csv(root / "files_index.csv")
    index = index[index.status.isin(["done", "skipped"])]
    pairs = pd.read_csv(NB_PAIRS, dtype={"nb_id": str})
    checked, ref_tics = stars, None
    if is_spoc:
        pairs = pd.concat([pairs, pd.read_csv(WORK / "new_nb_pairs_v3_1.csv", dtype={"nb_id": str})], ignore_index=True)
        classes = pd.read_csv(WORK / "classes_all_v3_1.csv", low_memory=False)
        if a.topup:
            import spoc_topup as st
            new, new_index, new_pairs = st.load()
            ref_tics = set(stars.tic)
            stars = pd.concat([stars, new], ignore_index=True)
            classes = pd.concat([classes, new], ignore_index=True)
            index, pairs = pd.concat([index, new_index], ignore_index=True), pd.concat([pairs, new_pairs], ignore_index=True)
        checked = spoc_stars(stars, index, classes)
        index = index.merge(stars[["tic", "cone"]], on="tic")
    cones = pick_cones(checked, None if a.all else a.batch, a.seed)
    sel = checked[checked.cone.isin(cones)]
    print(f"{tag}: {len(cones)} cones, {len(sel)} stars, {index.tic.isin(sel.tic).sum()} files", flush=True)
    pars = dict(persist_snr=a.persist_snr, cm_snr=a.cm_snr, cm_frac=a.cm_frac, max_nb=a.max_nb)
    if is_spoc:
        pars.update(pipeline="spoc", min_spoc_nb=a.min_spoc_nb, persist_min_frac=a.persist_min_frac)
    cdir = out_dir / f"cones_{version}"
    cdir.mkdir(parents=True, exist_ok=True)
    todo = [c for c in cones if not (cdir / f"cone_{c}.pkl").exists()]
    t0 = time.time()
    if is_spoc:
        run_spoc(todo, stars, checked, index, root, pars, pairs, cdir, a.n_workers)
        todo = []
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
    sec_df, res = finish(rows, recs, ref_tics)
    sec_df.to_csv(out_dir / f"lc_sectors_{tag}.csv.gz", index=False)
    res.to_csv(out_dir / f"classes_{tag}.csv", index=False)
    (out_dir / f"meta_{tag}.json").write_text(json.dumps(dict(cones=cones, seed=a.seed, n_stars=int(len(res)),
                                                            version=version, **pars),
                                                       indent=1))
    print(res.lc_class.value_counts().to_dict())
    print(pd.crosstab(res.catalog_class, res.lc_class))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
