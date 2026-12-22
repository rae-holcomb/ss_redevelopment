#!/usr/bin/env python3
"""P110: a ~1,000-star quiet TIC list for Robby's TGLC-like pipeline (Rae, 2026-12-17).

Criteria, in Rae's order:
1. Tmag 8-16 as evenly as practical: ``--n-per-bin`` (125) per 1-mag bin.
   * 8-15: stars that passed P102's light-curve checks (``quiet`` + ``systematic_common_mode``, before the common-mode
     cap; ``lc_checked`` True). Where a bin runs short (8-9), catalogue-``quiet`` candidates in the same cones that were
     never drawn for light-curve checks top it up (``lc_checked`` False).
   * 15-16: catalogue-``quiet`` TIC stars from the same cones (``faint_extension.py``; ``lc_checked`` False).
2. Sky spread: within each bin, round-robin over P102's 28 sky cells, at most ``--cone-cap`` (5) stars per cone over the
   whole list (``noise_pool.spread_draw``).
2b. More TESS coverage first (Rae, 2026-12-17: many sectors can be degraded to few in training, not the reverse): within
   each bin every eligible star with >= ``--many`` (13) sectors is taken first, still round-robin over cells; the rest
   are drawn with probability proportional to their number of sectors (``n_sectors_used`` for checked stars, the
   product sectors for unchecked candidates, the cone's on-sky sectors for 15-16 stars). Cone cap 5, 10 in the CVZ
   cells (``cvz78-90_*``) so the polar many-sector stars aren't throttled. In the catalogue-only fill (8-9 top-up and
   15-16) every sky cell first gets up to 2 stars, since there the many-sector stars sit almost all in the CVZ cells. ``--uniform`` gives the plain spread draw.
3. Recorded, not targeted: coverage group and ``within_500pc`` (TIC distance; TARS covers stars within 500 pc).
4. Never a ``tess_validation_v1`` star; no known rotator, EB or pulsator (catalogue ``variable`` and LC-variable classes
   are never eligible; unchecked stars must be catalogue ``quiet``).

``selection_weight`` = the star's population weight (P102 ``restore_weight`` for drawn stars, else its cone weight) / its
inclusion probability in its (Tmag bin, sky cell, tier): many-sector stars n_selected / n_eligible; the rest
n_selected x n_sectors / sum(n_sectors), capped at 1 (the usual approximation for sampling proportional to size).
Weighted, the list stands for the eligible all-sky population of its bin; bins are deliberately flat in Tmag.

Writes ``datasets/proposed/p110_robby_tic_list.csv`` and ``p110_robby_tics.txt``. Catalogue tables only; nothing reads the
drive. Usage: python tools/quiet_stars/robby_list.py [--n-per-bin 125 --cone-cap 5 --seed 110]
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

PROP = REPO / "datasets" / "proposed"
OUT_CSV = PROP / "p110_robby_tic_list.csv"
OUT_TXT = PROP / "p110_robby_tics.txt"
FAINT = cat.main_checkout() / "data" / "p102" / "faint_15_16.csv.gz"
#: P102 cones whose Gaia, VSX or TIC query cached a VizieR error page as "empty" during the 2026-12-16 parent build, re-vetted
#: by ``faint_extension.py --tmin 8 --tmax 15 --cones ...``. Their stars enter only if the re-vetted catalogue class is quiet.
REVET = cat.main_checkout() / "data" / "p102" / "revet_8_15.csv.gz"
PASSED = ("quiet", "systematic_common_mode")
BIN_EDGES = np.arange(8, 17)
COLS = ["tic", "ra", "dec", "Tmag", "tmag_bin", "class", "lc_checked", "n_sectors", "coverage_group", "sectors", "sky_cell",
        "cone",
        "dist_pc", "within_500pc", "giant", "catalog_reasons", "selection_weight"]


def tmag_bin(t):
    return pd.cut(t, BIN_EDGES, labels=[f"{a}-{a + 1}" for a in BIN_EDGES[:-1]], right=True).astype(str)


def eligible() -> pd.DataFrame:
    pool = pd.read_csv(PROP / "p102_noise_pool_v3.csv.gz")
    cand = pd.read_csv(PROP / "p102_noise_candidates.csv.gz",
                       usecols=["tic", "ra", "dec", "Dist", "f_giant", "weight", "catalog_class", "catalog_reasons",
                                "Tmag", "cone", "cell", "cov_stratum", "sectors"])
    val = set(pd.read_csv(REPO / "datasets" / "tess_validation_v1.csv", usecols=["tic"]).tic.astype(np.int64))
    p = pool[pool.lc_class.isin(PASSED)].merge(cand[["tic", "ra", "dec", "Dist", "f_giant"]], on="tic", how="left")
    p = p.assign(**{"class": p.lc_class, "lc_checked": True, "base_weight": p.restore_weight})
    # unchecked top-up for short bins: catalogue-quiet candidates never drawn for light-curve checks
    u = cand[~cand.tic.isin(pool.tic) & cand.catalog_class.eq("quiet")].copy()
    u = u.assign(**{"class": "catalogue_quiet", "lc_checked": False, "base_weight": u.weight})
    if not FAINT.exists():  # 15-16 not yet queried: the 8-15 list alone
        print("NOTE: no 15-16 table; building Tmag 8-15 only", flush=True)
        f = u.iloc[:0].copy()
    else:
        f = pd.read_csv(FAINT)
        f = f[f.removed.fillna("").eq("") & f.catalog_class.eq("quiet")]
    f = f.assign(**{"class": "catalogue_quiet", "lc_checked": False, "base_weight": f.weight, "f_giant": f.f_giant,
                    "Dist": f.Dist})
    keep = ["tic", "ra", "dec", "Tmag", "class", "lc_checked", "cov_stratum", "sectors", "cell", "cone", "Dist", "f_giant",
            "catalog_reasons", "base_weight"]
    r = pd.read_csv(REVET)
    r_ok = set(r.loc[r.removed.fillna("").eq("") & r.catalog_class.eq("quiet"), "tic"])
    rc = set(r.cone)
    p, u = p[~p.cone.isin(rc) | p.tic.isin(r_ok)], u[~u.cone.isin(rc)]
    u2 = r[r.tic.isin(r_ok) & ~r.tic.isin(p.tic)].copy()  # re-vetted, never light-curve checked
    u2 = u2.assign(**{"class": "catalogue_quiet", "lc_checked": False, "base_weight": u2.weight})
    e = pd.concat([p[keep], u[keep], u2[keep], f[keep]], ignore_index=True).drop_duplicates("tic")
    e = e[~e.tic.isin(val) & (e.Tmag > 8) & (e.Tmag <= 16)]
    e["n_sectors"] = [len(json.loads(x)) if isinstance(x, str) and x.startswith("[") else 0 for x in e.sectors]
    nsu = dict(zip(pool.tic, pool.n_sectors_used))
    e.loc[e.lc_checked, "n_sectors"] = e.loc[e.lc_checked, "tic"].map(nsu).astype(int)
    e["tmag_bin"] = tmag_bin(e.Tmag)
    return e


def sector_bin(n):
    return pd.cut(n, [0, 1, 3, 12, 26, 999], labels=["1", "2-3", "4-12", "13-26", "27+"]).astype(str)


def build(e: pd.DataFrame, n_per_bin: int, cone_cap: int, seed: int, many: int = 13, cvz_cap: int = 10,
          uniform: bool = False, min_per_cell: int = 2) -> pd.DataFrame:
    """Checked stars first; unchecked stars only fill what the checked ones of a bin can't."""
    e = e[e.n_sectors > 0].copy()
    caps = {"default": cone_cap, **{k: cvz_cap for k in e.cone[e.cell.str.startswith("cvz")].unique()}}
    e["many"] = (e.n_sectors >= many) & (not uniform)
    wts = None if uniform else "n_sectors"
    e["sel"] = False

    def draw(sub, n, sd, mpc=0):
        used = e[e.sel].groupby("cone").size().to_dict()
        left = {k: max(0, (caps.get(k, cone_cap)) - used.get(k, 0)) for k in sub.cone.unique()}
        sub = sub[sub.cone.map(left) > 0]
        return sub.index[npl.spread_draw(sub.tmag_bin, sub.cell, sub.cone, n, {**left, "default": 0}, sd,
                                          priority=sub.many.values, weights=sub[wts].values if wts else None,
                                          min_per_cell=mpc)]

    e.loc[draw(e[e.lc_checked], n_per_bin, seed), "sel"] = True
    for b in sorted(e.tmag_bin.unique(), key=lambda x: float(x.split("-")[0])):  # 8-9 before 15-16: adding 15-16 leaves 8-15 as is
        need = n_per_bin - int((e.sel & e.tmag_bin.eq(b)).sum())
        r = e[~e.lc_checked & e.tmag_bin.eq(b)]
        if need > 0 and len(r):
            # unchecked fill (8-9 top-up, 15-16): every sky cell gets up to ``min_per_cell`` stars before the many-sector
            # tier, which at 15-16 (on-sky sectors only) is plentiful in the CVZ cells alone
            e.loc[draw(r, need, seed + 1, min_per_cell), "sel"] = True
    # inclusion probability per (bin, cell, checked, tier), then weight = population weight / probability
    g = [e.tmag_bin, e.cell, e.lc_checked, e.many]
    n_sel = e.sel.groupby(g).transform("sum")
    if uniform:
        pi = n_sel / e.groupby(g).tic.transform("size")
    else:
        pi = np.where(e.many, n_sel / e.groupby(g).tic.transform("size"),
                      n_sel * e.n_sectors / e.groupby(g).n_sectors.transform("sum"))
    e["selection_weight"] = np.where(e.sel, e.base_weight / np.clip(pi, 1e-9, 1), np.nan)
    return e


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n-per-bin", type=int, default=125)
    ap.add_argument("--cone-cap", type=int, default=5)
    ap.add_argument("--seed", type=int, default=110)
    ap.add_argument("--cvz-cap", type=int, default=10)
    ap.add_argument("--many", type=int, default=13)
    ap.add_argument("--uniform", action="store_true", help="plain spread draw (no sector preference), for comparison")
    a = ap.parse_args(argv)
    el = eligible()
    e = build(el, a.n_per_bin, a.cone_cap, a.seed, a.many, a.cvz_cap, a.uniform)
    if not a.uniform:  # the uniform draw it replaces, for the report (sector mix per Tmag bin)
        un = build(el, a.n_per_bin, a.cone_cap, a.seed, a.many, a.cvz_cap, uniform=True)
        mix = pd.concat({"sector_weighted": e[e.sel], "uniform": un[un.sel]}, names=["draw"]).reset_index(level=0)
        mix = mix.groupby(["draw", "tmag_bin", sector_bin(mix.n_sectors).rename("sectors")]).size().rename("n")
        mix.reset_index().to_csv(PROP.parent.parent / "reports" / "2026-12-16_p102-quiet-stars" / "data"
                                 / "p110_sector_mix.csv", index=False)
    s = e[e.sel].rename(columns={"cov_stratum": "coverage_group", "cell": "sky_cell", "Dist": "dist_pc",
                                 "f_giant": "giant"})
    s["within_500pc"] = s.dist_pc < 500
    s["giant"] = s.giant.fillna(False).astype(bool)
    s = s[COLS].sort_values(["Tmag", "tic"])
    s.to_csv(OUT_CSV, index=False)
    OUT_TXT.write_text("\n".join(str(int(t)) for t in s.tic) + "\n")
    elig = e.groupby("tmag_bin").agg(eligible=("tic", "size"), eligible_checked=("lc_checked", "sum"))
    print(pd.concat([elig, s.groupby("tmag_bin").agg(selected=("tic", "size"), checked=("lc_checked", "sum"),
                                                      cells=("sky_cell", "nunique"))], axis=1).to_string())
    print(pd.crosstab(s.tmag_bin, sector_bin(s.n_sectors)).to_string())
    print(f"{len(s)} stars, {s.cone.nunique()} cones, {s.sky_cell.nunique()} cells; max per cone "
          f"{s.groupby('cone').size().max()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
