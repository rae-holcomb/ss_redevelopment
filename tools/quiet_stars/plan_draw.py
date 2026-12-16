#!/usr/bin/env python3
"""P102 steps 3b and 6: the coverage-aware stratified draw and the sizing of the bulk download (no download).

**Draw** (``noise_pool.stratified_draw``): from candidates whose catalogue class is ``quiet`` or ``contaminated_neighbour``
(the labelled subset is drawn too, and keeps its label), strata = sky cell (ecliptic band x hemisphere x galactic band) x
coverage stratum (``noise_pool.coverage_stratum``: single sector, single sector 200 s only, multi-year, multi-year CVZ...).
Each stratum gets a share proportional to the all-sky candidates it stands for (sum of cone weights) with a floor, so rare
coverage (CVZ multi-year, single-sector near-ecliptic, 200 s only) is oversampled; ``restore_weight`` puts the real mix back.

**Sizing:** per coverage stratum, the candidates in the cone sample and their all-sky estimate, sectors per star, SPOC / QLP /
PDCSAP availability, and the download size and drive time (SPOC + QLP for every sector) for (a) the draw and (b) every
candidate, uncapped and with a
per-star sector cap (``--cap``: the most recent sectors of each year first, round-robin over years, so a capped CVZ star
keeps its multi-year baseline). File sizes per (product, cadence) and the throughput are measured on the pilot download.

Sizes are given for several noise-pool targets (``--targets``, default 2k / 5k / 10k stars after the light-curve checks): each\ntarget is drawn as target / (pilot survival rate). Writes ``data/p102/draw.csv`` (the ``--default-target`` draw; gitignored)\nand ``reports/2026-12-16_p102-quiet-stars/data/sizing_*.csv`` (counts only).
Usage: python tools/quiet_stars/plan_draw.py [--targets 2000 5000 10000 --default-target 5000 --floor 30 --cap 12 --seed 1022]
"""
from __future__ import annotations

import argparse
import json
import re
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
from pilot import resolve_root  # noqa: E402

OUT = cat.main_checkout() / "data" / "p102"
REPORT = REPO / "reports" / "2026-12-16_p102-quiet-stars" / "data"


def cap_sectors(sectors: list, cap: int) -> list:
    """Keep at most ``cap`` sectors, round-robin over years (latest sector of each year first)."""
    if len(sectors) <= cap:
        return sorted(sectors)
    by_year: dict = {}
    for s in sorted(sectors, reverse=True):
        by_year.setdefault(npl.tess_cycle(s), []).append(s)
    keep = []
    while len(keep) < cap:
        for y in sorted(by_year):
            if by_year[y] and len(keep) < cap:
                keep.append(by_year[y].pop(0))
    return sorted(keep)


def file_sizes(root: Path) -> tuple:
    """Median file size (MB) per (product, cadence) and the measured throughput (MB/s) of the pilot download."""
    plan = pd.read_csv(root / "files_plan.csv")
    plan["cadence"] = plan.sector.map(npl.tess_ffi_cadence_s)
    med = plan.groupby(["product", "cadence"]).size_bytes.median() / 1e6
    mbps, sec_per_file = np.nan, np.nan
    log = root / "download.log"
    if log.exists():
        lines = log.read_text().splitlines()
        ts = [pd.Timestamp(ln.split()[0]) for ln in lines if re.search(r"\d+/\d+ files \(", ln)]
        if len(ts) >= 2:
            dt = (ts[-1] - ts[0]).total_seconds()
            n_new = plan.shape[0]
            mbps = plan.size_bytes.sum() / 1e6 / dt if dt > 0 else np.nan
            sec_per_file = dt / n_new
    return med.to_dict(), mbps, sec_per_file


def star_size(spoc: list, qlp: list, sizes: dict, cap: int | None, qlp_all: bool = True) -> tuple:
    """(MB, n_files) for one star over its (capped) sectors: every SPOC file (SAP + PDCSAP in one file), plus QLP for
    every sector (``qlp_all``, Rae 2026-12-15: both products) or only where there is no SPOC (the validation policy)."""
    union = sorted(set(spoc) | set(qlp))
    if cap:
        union = cap_sectors(union, cap)
    mb, nf = 0.0, 0
    for s in union:
        cad = npl.tess_ffi_cadence_s(s)
        prods = (["spoc"] if s in spoc else []) + (["qlp"] if s in qlp and (qlp_all or s not in spoc) else [])
        for prod in prods:
            mb += sizes.get((prod, cad), np.nan)
            nf += 1
    return mb, nf


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--targets", type=int, nargs="+", default=[2000, 5000, 10000],
                    help="noise-pool sizes wanted after the light-curve checks (Rae 2026-12-16: size for a learning curve "
                         "up to ~8k stars); each is drawn as target / pilot survival rate")
    ap.add_argument("--default-target", type=int, default=5000, help="target whose draw is written to draw.csv")
    ap.add_argument("--floor", type=int, default=30)
    ap.add_argument("--cap", type=int, default=12)
    ap.add_argument("--seed", type=int, default=1022)
    ap.add_argument("--root", default=None)
    a = ap.parse_args(argv)
    REPORT.mkdir(parents=True, exist_ok=True)
    cand = pd.read_csv(OUT / "candidates.csv.gz", low_memory=False)
    sigs = cand[["n_sectors", "n_years", "longest_run", "cadence_mix"]].to_dict("records")
    cand["cov_stratum"] = [npl.coverage_stratum(s) for s in sigs]
    cand["stratum"] = cand.cell + "|" + cand.cov_stratum
    elig = cand.catalog_class.isin(["quiet", "contaminated_neighbour"]).values
    # survival through the light-curve checks, measured on the pilot: eligible -> quiet, common mode or contaminated
    pil = pd.read_csv(OUT / "pilot_classes.csv")
    pe = pil[pil.catalog_class.isin(["quiet", "contaminated_neighbour"])]
    survival = float(pe.lc_class.isin(["quiet", "systematic_common_mode", "contaminated_neighbour"]).mean())
    draws = {}
    for tgt in a.targets:
        n = int(np.ceil(tgt / survival))
        sel, rw = npl.stratified_draw(cand.stratum[elig].values, cand.weight[elig].values, n, a.floor, a.seed)
        draws[tgt] = (sel, rw)
    sel, rw = draws[a.default_target]
    cand["drawn"] = False
    cand["restore_weight"] = np.nan
    cand.loc[elig, "drawn"] = sel
    cand.loc[elig, "restore_weight"] = rw
    cand[cand.drawn].to_csv(OUT / "draw.csv", index=False)
    for tgt, (sel_t, rw_t) in draws.items():  # one file per target, for the bulk download (``pilot.py bulk``)
        d_t = cand[elig][sel_t].assign(restore_weight=rw_t[sel_t], drawn=True)
        d_t.to_csv(OUT / f"draw_target{tgt}.csv", index=False)

    sizes, mbps, spf = file_sizes(resolve_root(a.root))
    spoc = cand.sectors_spoc.map(json.loads)
    qlp = cand.sectors_qlp.map(json.loads)
    for tag, cp in (("uncapped", None), (f"cap{a.cap}", a.cap)):
        ms = [star_size(s, q, sizes, cp, qlp_all=True) for s, q in zip(spoc, qlp)]
        cand[f"mb_{tag}"] = [m for m, _ in ms]
        cand[f"files_{tag}"] = [n for _, n in ms]
    cand["has_spoc"] = cand.n_spoc > 0
    cand["has_qlp"] = cand.n_qlp > 0

    def summarize(df, by):
        g = df.groupby(by)
        out = pd.DataFrame({
            "n_sample": g.size(), "n_allsky_est": g.weight.sum().round(),
            "sectors_median": g.n_sectors.median(), "sectors_p90": g.n_sectors.quantile(0.9),
            "frac_spoc_pdcsap": g.has_spoc.mean().round(3), "frac_qlp": g.has_qlp.mean().round(3),
            "frac_after_s96": (g.n_after_s96.apply(lambda x: (x > 0).mean())).round(3),
            "mb_per_star_uncapped": g.mb_uncapped.median().round(1),
            f"mb_per_star_cap{a.cap}": g[f"mb_cap{a.cap}"].median().round(1),
            "gb_uncapped": (g.mb_uncapped.sum() / 1e3).round(2), f"gb_cap{a.cap}": (g[f"mb_cap{a.cap}"].sum() / 1e3).round(2),
            "files_uncapped": g.files_uncapped.sum(), f"files_cap{a.cap}": g[f"files_cap{a.cap}"].sum()})
        for c in ("uncapped", f"cap{a.cap}"):
            out[f"hours_{c}"] = ((out[f"gb_{c}"] * 1e3 / mbps if np.isfinite(mbps) else np.nan) / 3600).round(2)
        return out.reset_index()

    pool = cand[elig]
    s1 = summarize(pool, "cov_stratum")
    s2 = summarize(pool[pool.drawn], "cov_stratum")
    s3 = summarize(pool, "cell")
    s1.to_csv(REPORT / "sizing_pool_by_coverage.csv", index=False)
    s2.to_csv(REPORT / "sizing_draw_by_coverage.csv", index=False)
    s3.to_csv(REPORT / "sizing_pool_by_cell.csv", index=False)
    by_target = []
    for tgt, (sel_t, _) in draws.items():
        d_t = pool[sel_t]
        t_cov = summarize(d_t, "cov_stratum")
        tot = t_cov.sum(numeric_only=True)
        t_cov = pd.concat([t_cov, pd.DataFrame([{**tot.to_dict(), "cov_stratum": "TOTAL",
                                                  "sectors_median": d_t.n_sectors.median()}])], ignore_index=True)
        by_target.append(t_cov.assign(target_pool=tgt, n_draw=int(sel_t.sum()))[
            ["target_pool", "n_draw", "cov_stratum", "n_sample", "sectors_median", "gb_uncapped", f"gb_cap{a.cap}",
             "files_uncapped", f"files_cap{a.cap}", "hours_uncapped", f"hours_cap{a.cap}"]])
    bt = pd.concat(by_target, ignore_index=True)
    for c in bt.columns:
        if c.startswith(("gb_", "hours_")):
            bt[c] = bt[c].round(2)
    bt.to_csv(REPORT / "sizing_by_target.csv", index=False)
    print(bt[bt.cov_stratum.eq("TOTAL")].to_string())
    fb = [star_size(s_, q, sizes, None, qlp_all=False) for s_, q in zip(spoc[elig], qlp[elig])]
    tot = lambda df, c: round(float(df[c].sum()) / 1e3, 2)  # noqa: E731
    meta = dict(gb_pool_uncapped=tot(pool, "mb_uncapped"), gb_pool_cap=tot(pool, f"mb_cap{a.cap}"),
                gb_draw_uncapped=tot(pool[pool.drawn], "mb_uncapped"), gb_draw_cap=tot(pool[pool.drawn], f"mb_cap{a.cap}"),
                gb_pool_uncapped_qlp_fallback_only=round(sum(m for m, _ in fb) / 1e3, 2),
                files_pool_uncapped=int(pool.files_uncapped.sum()), files_draw_cap=int(pool[pool.drawn][f"files_cap{a.cap}"].sum()),
                file_mb_median={f"{k[0]}_{k[1]}s": round(v, 3) for k, v in sizes.items()},
                pilot_mb_per_s=round(mbps, 3) if np.isfinite(mbps) else None,
                pilot_s_per_file=round(spf, 2) if np.isfinite(spf) else None,
                n_draw=int(cand.drawn.sum()), default_target=a.default_target, pilot_survival=round(survival, 3),
                n_pool=int(elig.sum()), floor=a.floor, cap=a.cap,
                n_candidates=int(len(cand)), n_allsky_candidates_est=float(cand.weight.sum().round()),
                n_allsky_pool_est=float(pool.weight.sum().round()))
    (REPORT / "sizing_meta.json").write_text(json.dumps(meta, indent=1))
    print(json.dumps(meta, indent=1))
    print(s2.to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
