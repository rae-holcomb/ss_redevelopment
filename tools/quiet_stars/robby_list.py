#!/usr/bin/env python3
"""P110: a ~1,000-star quiet TIC list for Robby's TGLC-like pipeline (Rae, 2026-12-17; v2 balanced in Teff, 2026-12-21).

Criteria, in Rae's order:
1. Even in Tmag (8-16) **and** Teff at every Tmag (Rae, 2026-12-21; v1's 14-15 bin was all cool dwarfs, because QLP covers
   only those there). Per quarter-magnitude step: ``--n-per-teff`` (8) stars in each of < 4000, 4000-5000, 5000-6000 and
   6000-7000 K, and ``--n-hot`` (1) above 7000 K. A step short in one Teff bin is topped up from its other bins, by at most 3
   stars each, so no Teff bin dominates; at Tmag 8-10 the cones hold too few stars and the steps stay short.
   * First the stars that passed P102's light-curve checks (``quiet`` + ``systematic_common_mode``; ``lc_checked`` True).
   * Then catalogue-``quiet`` TIC stars in the same cones never drawn for those checks (``lc_checked`` False), with or
     without an existing light curve: Robby's pipeline extracts its own. No Gaia variability flag of any kind.
2. Sky spread and more TESS coverage first, within each Tmag x Teff cell (``noise_pool.spread_draw``): round-robin over
   P102's 28 sky cells, stars with >= ``--many`` (13) sectors first, the rest with probability proportional to their
   sectors (used sectors for checked stars, the cone's on-sky sectors for unchecked ones). Half of each unchecked fill
   first goes to different sky cells, since on-sky many-sector stars sit almost all in the CVZ cells. At most
   ``--cone-cap`` (5) stars per cone over the whole list, 10 in the CVZ cells. ``--uniform``: no sector preference.
3. Every star needs a TIC Teff and its own Gaia source with a brightness that fits the TIC (``rematch_gaia.py``).
4. Recorded, not targeted: TIC radius (evolved stars are the large ones; the TIC's GIANT class is only a Teff-dependent
   radius cut, so it isn't carried), expected neighbour light, coverage group, ``within_500pc``.
5. Never a ``tess_validation_v1`` star, known rotator, EB, pulsator or other variable class.

``selection_weight`` = the star's population weight (P102 ``restore_weight`` for checked stars, else its cone weight) / its
approximate inclusion probability in its (Tmag step, Teff bin, sky cell, checked, tier). Bins are deliberately flat.

Writes ``datasets/proposed/p110_robby_tic_list.csv`` and ``p110_robby_tics.txt``. Catalogue tables only (run
``rematch_gaia.py`` first); nothing reads the drive. Usage: python tools/quiet_stars/robby_list.py [--seed 110]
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
DATA = cat.main_checkout() / "data" / "p102"
PASSED = ("quiet", "systematic_common_mode")
TMAG_STEPS = np.arange(8, 16.01, 0.25)
TEFF_EDGES = [0, 4000, 5000, 6000, 7000, np.inf]
TEFF_LABELS = ["<4000", "4000-5000", "5000-6000", "6000-7000", ">7000"]
COLS = ["tic", "ra", "dec", "Tmag", "Teff", "rad_rsun", "tmag_bin", "teff_bin", "class", "lc_checked", "n_sectors",
        "coverage_group", "sectors", "sky_cell", "cone", "dist_pc", "within_500pc", "tic_contratio", "neighbour_light",
        "brightest_nb_dT", "catalog_reasons", "selection_weight"]


def tmag_bin(t):
    e = np.arange(8, 17)
    return pd.cut(t, e, labels=[f"{a}-{a + 1}" for a in e[:-1]], right=True).astype(str)


def refresh_reasons(old, bright, ruwe, var_nb) -> str:
    """Catalogue reasons with the Gaia-matched ones recomputed from the fixed match, and the TIC giant class dropped."""
    keep = {r for r in str(old if isinstance(old, str) else "").split(";") if r}
    keep -= {"giant", "bright_neighbour", "high_ruwe"}
    keep |= {k for k, v in (("bright_neighbour", bright), ("high_ruwe", ruwe), ("variable_neighbour", var_nb)) if v}
    return ";".join(sorted(keep))


def eligible() -> pd.DataFrame:
    pool = pd.read_csv(PROP / "p102_noise_pool_v3_1.csv.gz", low_memory=False)
    val = set(pd.read_csv(REPO / "datasets" / "tess_validation_v1.csv", usecols=["tic"]).tic.astype(np.int64))
    cols = ["tic", "ra", "dec", "Tmag", "Teff", "Rad", "contratio", "Dist", "cone", "cell", "weight", "removed", "catalog_class",
            "catalog_reasons", "f_variable_neighbour"]
    # every catalogue star, re-vetted rows first; cones that were re-vetted use only their re-vetted rows
    revet = pd.read_csv(DATA / "revet_8_15.csv.gz", usecols=cols, low_memory=False)
    parent = pd.read_csv(DATA / "parent_catalog.csv.gz", usecols=cols, low_memory=False)
    faint = pd.read_csv(DATA / "faint_15_16.csv.gz", usecols=cols, low_memory=False)
    e = pd.concat([revet, parent[~parent.cone.isin(set(revet.cone))], faint], ignore_index=True).drop_duplicates("tic")
    e = e.merge(pool[["tic", "lc_class", "restore_weight", "n_sectors_used", "sectors", "cov_stratum"]], on="tic", how="left")
    g = pd.read_csv(DATA / "gaia_rematch.csv.gz", low_memory=False).drop(columns="cone")
    e = e.merge(g[["tic", "gaia_dr3", "ruwe", "gaia_varflag", "tmag_mismatch", "nb_brightest_dG", "nb_var_gaia_ids",
                   "neighbour_light", "brightest_nb_dT"]], on="tic", how="left")
    e["lc_checked"] = e.lc_class.isin(PASSED)
    drawn = e.tic.isin(set(pool.tic))  # drawn but not passed: out
    var_nb = e.f_variable_neighbour.fillna(False).astype(bool) | e.nb_var_gaia_ids.fillna("").ne("")
    unchecked = ~drawn & e.catalog_class.eq("quiet") & ~e.gaia_varflag.astype(bool) & ~var_nb
    ok = (e.lc_checked | unchecked) & e.removed.fillna("").eq("") & e.catalog_class.ne("variable") & ~e.tic.isin(val)
    ok &= e.gaia_dr3.notna() & ~e.tmag_mismatch.astype(bool) & e.Teff.notna() & (e.Tmag > 8) & (e.Tmag <= 16)
    e = e[ok].copy()
    e["catalog_reasons"] = [refresh_reasons(*x) for x in zip(e.catalog_reasons, e.nb_brightest_dG < 2.5, e.ruwe > 1.4,
                                                             e.nb_var_gaia_ids.fillna("").ne(""))]
    cov = pd.read_csv(DATA / "cone_coverage.csv").set_index("cone").sectors_geom
    e["sectors"] = np.where(e.lc_checked, e.sectors, e.cone.map(cov))
    n_sky = e.sectors.map(lambda x: len(json.loads(x)) if isinstance(x, str) else 0)
    e["n_sectors"] = np.where(e.lc_checked, e.n_sectors_used, n_sky).astype(int)
    group = {x: npl.coverage_stratum(npl.coverage_signature(json.loads(x))) for x in e.sectors.dropna().unique() if json.loads(x)}
    e["cov_stratum"] = np.where(e.lc_checked, e.cov_stratum, e.sectors.map(group))
    e["base_weight"] = np.where(e.lc_checked, e.restore_weight, e.weight)
    e["class"] = np.where(e.lc_checked, e.lc_class, "catalogue_quiet")
    e["tmag_bin"] = tmag_bin(e.Tmag)
    e["tmag_step"] = pd.cut(e.Tmag, TMAG_STEPS, labels=[f"{a:.2f}" for a in TMAG_STEPS[:-1]]).astype(str)
    e["teff_bin"] = pd.cut(e.Teff, TEFF_EDGES, labels=TEFF_LABELS).astype(str)
    return e.reset_index(drop=True)


def sector_bin(n):
    return pd.cut(n, [0, 1, 3, 12, 26, 999], labels=["1", "2-3", "4-12", "13-26", "27+"]).astype(str)


def build(e: pd.DataFrame, n_per_teff: int = 8, n_hot: int = 1, cone_cap: int = 5, seed: int = 110, many: int = 13,
          cvz_cap: int = 10, uniform: bool = False, max_topup: int = 3) -> pd.DataFrame:
    """Fill every Tmag step x Teff bin to its target: light-curve-checked stars first, then catalogue-only ones."""
    e = e[e.n_sectors > 0].reset_index(drop=True)
    caps = {k: cvz_cap for k in e.cone[e.cell.str.startswith("cvz")].unique()}
    e["many"] = (e.n_sectors >= many) & (not uniform)
    e["stratum"] = e.tmag_step + "|" + e.teff_bin
    e["sel"] = False
    target = {t: n_hot if t == TEFF_LABELS[-1] else n_per_teff for t in TEFF_LABELS}
    calls = iter(range(10 ** 6))

    def draw(mask, n, per_cell=0):
        used = e[e.sel].groupby("cone").size().to_dict()
        sub = e[mask & ~e.sel]
        left = {k: max(0, caps.get(k, cone_cap) - used.get(k, 0)) for k in sub.cone.unique()}
        sub = sub[sub.cone.map(left) > 0]
        if n > 0 and len(sub):
            got = npl.spread_draw(sub.stratum, sub.cell, sub.cone, n, {**left, "default": 0}, seed + next(calls),
                                  priority=sub.many.values, weights=None if uniform else sub.n_sectors.values,
                                  min_per_cell=per_cell)
            e.loc[sub.index[got], "sel"] = True

    strata = e.groupby("stratum").size().sort_values(kind="stable").index  # scarcest first, before cones fill up
    for st in strata:
        m, n = e.stratum.eq(st), target[st.split("|")[1]]
        draw(m & e.lc_checked, n)
        need = n - int((e.sel & m).sum())
        draw(m & ~e.lc_checked, (need + 1) // 2, per_cell=1)
        draw(m & ~e.lc_checked, n - int((e.sel & m).sum()))
    total = sum(target.values())
    for step in sorted(e.tmag_step.unique(), key=float):  # short Teff bins: top up one star at a time, thinnest bin first
        m = e.tmag_step.eq(step) & e.teff_bin.ne(TEFF_LABELS[-1])
        dead: set = set()
        while int((e.sel & e.tmag_step.eq(step)).sum()) < total:
            have = {t: int((e.sel & m & e.teff_bin.eq(t)).sum()) for t in TEFF_LABELS[:-1] if t not in dead}
            have = {t: k for t, k in have.items() if k < n_per_teff + max_topup}  # no Teff bin may dominate a step
            if not have:
                break
            t = min(have, key=have.get)
            draw(m & e.teff_bin.eq(t) & e.lc_checked, 1)
            if int((e.sel & m & e.teff_bin.eq(t)).sum()) == have[t]:
                draw(m & e.teff_bin.eq(t), 1)
            if int((e.sel & m & e.teff_bin.eq(t)).sum()) == have[t]:
                dead.add(t)
    g = [e.stratum, e.cell, e.lc_checked, e.many]
    n_sel, n_all = e.sel.groupby(g).transform("sum"), e.groupby(g).tic.transform("size")
    pi = n_sel / n_all if uniform else np.where(e.many, n_sel / n_all,
                                                n_sel * e.n_sectors / e.groupby(g).n_sectors.transform("sum"))
    e["selection_weight"] = np.where(e.sel, e.base_weight / np.clip(pi, 1e-9, 1), np.nan)
    return e


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n-per-teff", type=int, default=8)
    ap.add_argument("--n-hot", type=int, default=1)
    ap.add_argument("--cone-cap", type=int, default=5)
    ap.add_argument("--cvz-cap", type=int, default=10)
    ap.add_argument("--many", type=int, default=13)
    ap.add_argument("--seed", type=int, default=110)
    ap.add_argument("--uniform", action="store_true", help="plain spread draw (no sector preference), for comparison")
    a = ap.parse_args(argv)
    el = eligible()
    kw = dict(n_per_teff=a.n_per_teff, n_hot=a.n_hot, cone_cap=a.cone_cap, seed=a.seed, many=a.many, cvz_cap=a.cvz_cap)
    e = build(el, uniform=a.uniform, **kw)
    if not a.uniform:  # the uniform draw it replaces, for the report (sector mix per Tmag bin)
        un = build(el, uniform=True, **kw)
        mix = pd.concat({"sector_weighted": e[e.sel], "uniform": un[un.sel]}, names=["draw"]).reset_index(level=0)
        mix = mix.groupby(["draw", "tmag_bin", sector_bin(mix.n_sectors).rename("sectors")]).size().rename("n")
        mix.reset_index().to_csv(REPO / "reports" / "2026-12-16_p102-quiet-stars" / "data" / "p110_sector_mix.csv", index=False)
    s = e[e.sel].rename(columns={"cov_stratum": "coverage_group", "cell": "sky_cell", "Dist": "dist_pc", "Rad": "rad_rsun",
                                 "contratio": "tic_contratio"})
    s["within_500pc"] = s.dist_pc < 500
    s = s[COLS].sort_values(["Tmag", "tic"]).round({"neighbour_light": 5, "brightest_nb_dT": 3})
    s.to_csv(OUT_CSV, index=False)
    OUT_TXT.write_text("\n".join(str(int(t)) for t in s.tic) + "\n")
    print(pd.crosstab(s.tmag_bin, s.teff_bin)[TEFF_LABELS].to_string())
    print(s.groupby("tmag_bin").agg(selected=("tic", "size"), checked=("lc_checked", "sum"), cells=("sky_cell", "nunique"),
                                    med_sectors=("n_sectors", "median")).to_string())
    print(f"{len(s)} stars, {s.cone.nunique()} cones, {s.sky_cell.nunique()} cells; max per cone "
          f"{s.groupby('cone').size().max()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
