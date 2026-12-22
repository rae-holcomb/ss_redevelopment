#!/usr/bin/env python3
"""P102: does a variable neighbour leak into the star's light curve? Evidence for the ``contaminated_neighbour`` cut.

Rae (2026-12-16) wants examples before deciding on the cut (a Gaia ``VARIABLE`` neighbour within 42" = 2 TESS pixels and
dG < 4, or a VSX entry within 3-42"). For every drawn star of the bulk download:

1. ``pairs``: every Gaia DR3 ``VARIABLE`` source within 42" with dG < 7 (so stars *just outside* the cut are included),
   and every VSX entry within 3-42", with separation, dG (VSX: catalogue max minus Tmag, mixed bands) and the
   neighbour's class and period: Gaia DR3 classifier class, period from the Gaia DR3 variability table of that type
   (eclipsing binary: orbital period; RR Lyrae / Cepheid: fundamental; LPV, rotation, MS oscillators, short timescale),
   else the VSX period.
2. ``test``: for each star with a neighbour period in the searchable range (0.04 d to half a sector), the star's own
   S/N (``noise_pool.snr_at``) at that period, and at half of it for eclipsing binaries (their strongest photometric
   peak), in every sector of its pipeline (``noise_pool.choose_pipeline``). ``leaks`` = S/N >= 8 in >= 30% of the
   sectors (the common-mode rule). Control: the same star at the period of a random other pair (``ctrl_*``), the
   rate at which an unrelated period "leaks" by chance (star's own signals, orbit systematics).

Writes ``data/p102/nb_variables/pairs.csv`` and ``leak_test.csv`` (main checkout). Reads the cached cone catalogues,
the Gaia archive (cached) and the bulk light curves (drive).

Usage: python tools/quiet_stars/nb_variables.py pairs
       python tools/quiet_stars/nb_variables.py test [--n-workers 3]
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
from concurrent.futures import ProcessPoolExecutor  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(HERE))
import catalogs as cat  # noqa: E402
import noise_pool as npl  # noqa: E402
from bulk_checks import pipeline_keys  # noqa: E402
from lc_checks import OUT, load_star  # noqa: E402
from pilot import BULK_ROOT  # noqa: E402

WORK = OUT / "nb_variables"
NB_RADIUS = 42.0
DG_MAX = 7.0
CUT_DG = 4.0
#: Gaia DR3 variability tables with a period-like column: (table, column, is_frequency)
GAIA_PERIODS = [("vari_eclipsing_binary", "frequency", True), ("vari_rrlyrae", "pf", False),
                ("vari_cepheid", "pf", False), ("vari_long_period_variable", "frequency", True),
                ("vari_rotation_modulation", "best_rotation_period", False),
                ("vari_ms_oscillator", "frequency1", True), ("vari_short_timescale", "frequency", True)]


def pairs() -> pd.DataFrame:
    stars = pd.read_csv(BULK_ROOT / "stars.csv", low_memory=False)
    cones = pd.read_csv(OUT / "cones.csv").set_index("cone")
    pad = NB_RADIUS / 3600
    rows = []
    for cone, g in stars.groupby("cone"):
        c = cones.loc[cone]
        gaia = cat.gaia_cone(c.ra, c.dec, c.radius + pad)
        vsx = cat.vsx_cone(c.ra, c.dec, c.radius + pad)
        gid = gaia.source_id.astype("int64").values if not gaia.empty else np.array([], int)
        for r in g.itertuples():
            own = np.flatnonzero(gid == int(r.gaia_dr3)) if pd.notna(r.gaia_dr3) else np.array([], int)
            jj = int(own[0]) if own.size else -1
            g_t = gaia.phot_g_mean_mag.values[jj] if jj >= 0 else (r.Gmag if np.isfinite(r.Gmag) else r.Tmag + 0.5)
            if not gaia.empty:
                sep = cat.angsep_deg(r.ra, r.dec, gaia.ra.values, gaia.dec.values) * 3600
                dg = gaia.phot_g_mean_mag.values - g_t
                m = ((sep < NB_RADIUS) & (sep > 0.5) & (np.arange(len(gaia)) != jj) & (dg < DG_MAX)
                     & (gaia.phot_variable_flag.values == "VARIABLE"))
                for k in np.flatnonzero(m):
                    rows.append(dict(tic=int(r.tic), cone=cone, catalog_class=r.catalog_class, Tmag=r.Tmag,
                                     source="gaia", nb_id=str(int(gid[k])), sep_arcsec=float(sep[k]), dG=float(dg[k])))
            if not vsx.empty and "ra" in vsx:
                sv = cat.angsep_deg(r.ra, r.dec, vsx.ra.values, vsx.dec.values) * 3600
                mx = pd.to_numeric(vsx["max"], errors="coerce").values
                per = pd.to_numeric(vsx["Period"], errors="coerce").values
                for k in np.flatnonzero((sv >= 3) & (sv < NB_RADIUS)):
                    rows.append(dict(tic=int(r.tic), cone=cone, catalog_class=r.catalog_class, Tmag=r.Tmag,
                                     source="vsx", nb_id=str(vsx.Name.values[k]), sep_arcsec=float(sv[k]),
                                     dG=float(mx[k] - r.Tmag) if np.isfinite(mx[k]) else np.nan,
                                     nb_class=str(vsx.Type.values[k]), nb_period=float(per[k])))
    p = pd.DataFrame(rows)
    ids = p.loc[p.source.eq("gaia"), "nb_id"].astype("int64").unique()
    cls = cat.gaia_vari_by_id("vari_classifier_result", "source_id, best_class_name", ids)
    cmap = dict(zip(cls.source_id.astype("int64"), cls.best_class_name))
    per = {}
    for table, col, is_f in GAIA_PERIODS:
        try:
            t = cat.gaia_vari_by_id(table, f"source_id, {col}", ids)
        except Exception as e:  # noqa: BLE001
            print(f"  {table}: {e}")
            continue
        for sid, v in zip(t.source_id.astype("int64"), pd.to_numeric(t[col], errors="coerce")):
            if np.isfinite(v) and v > 0 and int(sid) not in per:
                per[int(sid)] = (1.0 / v if is_f else v, table)
        print(f"  {table}: {len(t)} rows", flush=True)
    gm = p.source.eq("gaia")
    sid = p.loc[gm, "nb_id"].astype("int64")
    p.loc[gm, "nb_class"] = sid.map(cmap).fillna("VARIABLE flag only").values
    p.loc[gm, "nb_period"] = sid.map(lambda s: per.get(int(s), (np.nan, ""))[0]).values
    p.loc[gm, "nb_period_table"] = sid.map(lambda s: per.get(int(s), (np.nan, ""))[1]).values
    # the catalogue rule (build_parent.cone_flags): Gaia dG < 4; VSX unless its max is > 5 mag fainter than Tmag
    p["in_cut"] = np.where(p.source.eq("gaia"), p.dG < CUT_DG, ~(p.dG > CUT_DG + 1))
    WORK.mkdir(parents=True, exist_ok=True)
    p.to_csv(WORK / "pairs.csv", index=False)
    print(f"{len(p)} pairs for {p.tic.nunique()} stars; with a period: {p.nb_period.notna().sum()}")
    return p


def is_eb(cls: str) -> bool:
    """Gaia ``ECL``; VSX EA / EB / EW / E / ELL (and their uncertain or combined forms)."""
    c = str(cls).upper().split("|")[0].split("+")[0].rstrip(":")
    return c.startswith(("ECL", "EA", "EB", "EW", "ELL")) or c == "E"


def test_star(tic: int, files: pd.DataFrame, root: Path, periods: list) -> list:
    """S/N of one star at each neighbour period (and half of it for EBs), per sector of the star's pipeline."""
    L = load_star(files, root)
    pipe, key, _, _ = pipeline_keys(L)
    out = []
    if key is None:
        return out
    secs = L[key]
    for nb_id, P, eb in periods:
        trial = [P, P / 2] if eb else [P]
        snr = []
        for _, t, y, _ in secs:
            vals = [npl.snr_at(t, y, q) for q in trial]
            vals = [v for v in vals if np.isfinite(v)]
            snr.append(max(vals) if vals else np.nan)
        snr = np.array(snr, float)
        ok = np.isfinite(snr)
        out.append(dict(tic=tic, nb_id=nb_id, pipeline=pipe, n_sectors_tested=int(ok.sum()),
                        snr_median=float(np.nanmedian(snr)) if ok.any() else np.nan,
                        snr_max=float(np.nanmax(snr)) if ok.any() else np.nan,
                        frac_sectors_peak=float((snr[ok] >= 8).mean()) if ok.any() else np.nan))
    return out


def test(n_workers: int) -> pd.DataFrame:
    p = pd.read_csv(WORK / "pairs.csv", dtype={"nb_id": str})
    p = p[p.nb_period.between(0.04, 13.0)]
    index = pd.read_csv(BULK_ROOT / "files_index.csv")
    index = index[index.status.isin(["done", "skipped"])]
    # control: the same star at the period (and EB flag) of a random other pair, for the chance rate
    rng = np.random.default_rng(1024)
    p = p.reset_index(drop=True)
    sh = rng.permutation(len(p))
    p["ctrl_period"], p["ctrl_eb"] = p.nb_period.values[sh], [is_eb(c) for c in p.nb_class.values[sh]]
    jobs = {tic: [(r.nb_id, r.nb_period, is_eb(r.nb_class)) for r in g.itertuples()]
            + [("ctrl:" + r.nb_id, r.ctrl_period, r.ctrl_eb) for r in g.itertuples()] for tic, g in p.groupby("tic")}
    print(f"testing {len(p)} pairs on {len(jobs)} stars", flush=True)
    res = []
    with ProcessPoolExecutor(n_workers, initializer=determinism.init_worker) as ex:
        futs = [ex.submit(test_star, int(t), index[index.tic.eq(t)], BULK_ROOT, per) for t, per in jobs.items()]
        for k, f in enumerate(futs, 1):
            res += f.result()
            if k % 200 == 0:
                print(f"  {k}/{len(futs)}", flush=True)
    r = pd.DataFrame(res)
    ctrl = r[r.nb_id.str.startswith("ctrl:")].assign(nb_id=lambda d: d.nb_id.str[5:])
    r = r[~r.nb_id.str.startswith("ctrl:")]
    r = r.merge(ctrl[["tic", "nb_id", "snr_median", "frac_sectors_peak"]].rename(
        columns={"snr_median": "ctrl_snr_median", "frac_sectors_peak": "ctrl_frac_sectors_peak"}), on=["tic", "nb_id"])
    r = r.merge(p, on=["tic", "nb_id"], how="left")
    r["leaks"] = r.frac_sectors_peak >= 0.3
    r["ctrl_leaks"] = r.ctrl_frac_sectors_peak >= 0.3
    r.to_csv(WORK / "leak_test.csv", index=False)
    print(r.groupby([pd.cut(r.dG, [-5, 2, 4, 5.5, 7]), pd.cut(r.sep_arcsec, [0, 21, 42])], observed=True)
          [["leaks", "ctrl_leaks"]].agg(["mean", "size"]))
    return r


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=["pairs", "test"])
    ap.add_argument("--n-workers", type=int, default=3)
    a = ap.parse_args(argv)
    if not Path("/Volumes/Data_Vault").exists():
        sys.exit("plug in the Data_Vault drive")
    if a.cmd == "pairs":
        pairs()
    else:
        test(a.n_workers)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
