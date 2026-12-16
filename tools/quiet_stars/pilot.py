#!/usr/bin/env python3
"""P102 step 4a: draw the ~200-star light-curve pilot and download it (approved by Rae via the coordinator, 2026-12-16).

``draw``: ~40 cones spread over the sky cells (one per cell, the rest by population weight), 5 candidates per cone, so every
pilot star has 4 detector neighbours in each of its sectors (common-mode test). Per cone: up to 4 catalogue-``quiet`` stars
spread in Tmag plus one catalogue ``contaminated_neighbour`` or ``variable`` star as a control when the cone has one. Per cone,
up to 3 sectors, one per FFI cadence era where possible (30 min / 10 min / 200 s), choosing the sectors most of its pilot
stars have. Writes ``data/p102/pilot_stars.csv`` and ``data/p102/pilot_sectors.csv``.

``download``: the pilot stars' files in the chosen sectors, from the MAST data URIs of ``products.py`` (no product-list calls), TESS-SPOC ``*_lc.fits`` (SAP_FLUX + PDCSAP_FLUX) and QLP ``*_llc.fits`` (SAP_FLUX, plus SYS_RM_FLUX when present).
Resumable and atomic (``.part`` then rename; present files are skipped). Root: ``--root``, else
``/Volumes/Data_Vault/p102_quiet_pilot`` when the drive is mounted, else the main checkout's ``data/p102/pilot_lc``.

Usage: python tools/quiet_stars/pilot.py draw [--n-cones 40 --per-cone 5 --seed 1021]
       python tools/quiet_stars/pilot.py refresh-catalog   # after a catalogue flag changes; keeps the drawn stars
       python tools/quiet_stars/pilot.py download [--root DIR]
       python tools/quiet_stars/pilot.py bulk [--target 10000] [--root DIR]

``bulk``: every SPOC and QLP file, all sectors (no cap; a cap can be applied when reading), of the stars in
``data/p102/draw_target<N>.csv`` from ``plan_draw.py``. Root: ``--root``, else ``/Volumes/Data_Vault/p102_quiet_noise``.
The drive is required. Resumable: rerun the same command and present files are skipped. Approved by Rae for the 10k
target, 2026-12-16.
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
sys.path.insert(0, str(REPO / "tools"))
import catalogs as cat  # noqa: E402
import noise_pool as npl  # noqa: E402

OUT = cat.main_checkout() / "data" / "p102"
DRIVE_ROOT = Path("/Volumes/Data_Vault/p102_quiet_pilot")
BULK_ROOT = Path("/Volumes/Data_Vault/p102_quiet_noise")


def era(s: int) -> int:
    """FFI cadence (s) of a sector: the era label."""
    return npl.tess_ffi_cadence_s(s)


def choose_sectors(star_sectors: list, k: int = 3) -> list:
    """Up to ``k`` sectors for a group of stars: per cadence era the sector most stars share (latest on ties), then the
    next most shared sectors (non-adjacent to the chosen ones first) until ``k``."""
    count: dict = {}
    for secs in star_sectors:
        for s in secs:
            count[s] = count.get(s, 0) + 1
    if not count:
        return []
    chosen = []
    for e in (1800, 600, 200):
        cand = [s for s in count if era(s) == e]
        if cand:
            chosen.append(max(cand, key=lambda s: (count[s], s)))
    chosen = sorted(chosen, key=lambda s: (-count[s], -s))[:k]
    rest = sorted((s for s in count if s not in chosen),
                  key=lambda s: (any(abs(s - c) <= 1 for c in chosen), -count[s], -s))
    chosen += rest[: k - len(chosen)]
    return sorted(chosen)


def pick_stars(g: pd.DataFrame, per_cone: int, rng) -> pd.DataFrame:
    """Up to per_cone-1 catalogue-quiet stars spread in Tmag plus one non-quiet control when present."""
    q = g[g.catalog_class.eq("quiet")].sort_values("Tmag")
    ctrl = g[~g.catalog_class.eq("quiet")]
    n_ctrl = 1 if len(ctrl) else 0
    nq = min(len(q), per_cone - n_ctrl)
    if nq:
        idx = np.unique(np.round(np.linspace(0, len(q) - 1, nq)).astype(int))
        q = q.iloc[idx]
    else:
        q = q.iloc[:0]
    pick = [q]
    if n_ctrl:
        pick.append(ctrl.iloc[[int(rng.integers(len(ctrl)))]])
    return pd.concat(pick)


def draw(n_cones: int, per_cone: int, seed: int) -> None:
    rng = np.random.default_rng(seed)
    cand = pd.read_csv(OUT / "candidates.csv.gz", low_memory=False)
    ok = cand.groupby("cone").filter(lambda g: (g.catalog_class.eq("quiet")).sum() >= per_cone - 1)
    cones = ok.groupby("cone").agg(cell=("cell", "first"), w=("weight", "first"), n=("tic", "size")).reset_index()
    chosen = [int(rng.choice(g.cone.values)) for _, g in cones.groupby("cell")]
    rest = cones[~cones.cone.isin(chosen)]
    pop = rest.w * rest.n  # all-sky stars each cone stands for
    extra = rng.choice(rest.cone.values, size=max(0, n_cones - len(chosen)), replace=False, p=pop / pop.sum())
    chosen = sorted(set(chosen) | set(int(x) for x in extra))
    stars, secs = [], []
    for c in chosen:
        g = ok[ok.cone.eq(c)]
        p = pick_stars(g, per_cone, rng)
        sectors = choose_sectors([json.loads(s) for s in p.sectors])
        p = p.assign(pilot_sectors=json.dumps(sectors))
        stars.append(p)
        secs += [dict(cone=c, sector=s, cadence_s=era(s)) for s in sectors]
    stars = pd.concat(stars, ignore_index=True)
    stars.to_csv(OUT / "pilot_stars.csv", index=False)
    pd.DataFrame(secs).to_csv(OUT / "pilot_sectors.csv", index=False)
    print(f"{len(stars)} pilot stars in {len(chosen)} cones, {len(secs)} cone-sectors")
    print(stars.catalog_class.value_counts().to_dict())


def refresh_catalog() -> None:
    """Update the pilot stars' catalogue columns from the current ``candidates.csv.gz`` (e.g. after a new flag such as
    TARS), keeping the drawn stars and sectors."""
    stars = pd.read_csv(OUT / "pilot_stars.csv")
    cand = pd.read_csv(OUT / "candidates.csv.gz", low_memory=False).set_index("tic")
    cols = [c for c in cand.columns if c.startswith(("f_", "tars_")) or c in ("catalog_class", "catalog_reasons",
                                                                               "tars_checked")]
    keep = [c for c in stars.columns if c not in cols]
    stars = stars[keep].join(cand[cols], on="tic")
    stars.to_csv(OUT / "pilot_stars.csv", index=False)
    print(stars.catalog_class.value_counts().to_dict())


def resolve_root(arg) -> Path:
    if arg:
        return Path(arg)
    if Path("/Volumes/Data_Vault").exists():
        return DRIVE_ROOT
    return OUT / "pilot_lc"


def plan_from_products(stars: pd.DataFrame, all_sectors: bool = False) -> pd.DataFrame:
    """Download plan (``download_tess_validation.PLAN_COLS``) from the products table's MAST data URIs, kept to each
    pilot star's chosen sectors. No product-list calls (they took ~30 s per 40 observations); sizes are filled from the
    downloaded files afterwards (``size_bytes`` 0 = accept any size)."""
    obs = pd.read_csv(OUT / "products_long.csv.gz")
    if all_sectors:
        obs = obs[obs.tic.isin(set(stars.tic.astype(int)))]
    else:
        want = {(int(t), int(s)) for t, ss in zip(stars.tic, stars.pilot_sectors) for s in json.loads(ss)}
        obs = obs[[(int(t), int(s)) in want for t, s in zip(obs.tic, obs.sector)]]
    obs = obs.drop_duplicates("dataURL")
    prod = obs.provenance.map({"TESS-SPOC": "spoc", "QLP": "qlp"})
    fn = obs.dataURL.str.split("/").str[-1]
    plan = pd.DataFrame(dict(star_id="TIC" + obs.tic.astype(str), tic=obs.tic.astype(int), product=prod,
                             sector=obs.sector.astype(int), filename=fn,
                             relpath=prod + "/TIC" + obs.tic.astype(str) + "/" + fn, size_bytes=0, data_uri=obs.dataURL))
    return plan.sort_values(["tic", "product", "sector"]).reset_index(drop=True)


def download(root_arg, target: int | None = None) -> None:
    import download_tess_validation as dtv
    if target is None:
        root = resolve_root(root_arg)
        stars = pd.read_csv(OUT / "pilot_stars.csv")
    else:
        root = Path(root_arg) if root_arg else BULK_ROOT
        stars = pd.read_csv(OUT / f"draw_target{target}.csv", low_memory=False)
    dtv.check_mount(root)
    root.mkdir(parents=True, exist_ok=True)
    log = dtv.Log(root / "download.log")
    plan_path = root / "files_plan.csv"
    if plan_path.exists():
        plan = pd.read_csv(plan_path)
    else:
        plan = plan_from_products(stars, all_sectors=target is not None)
        if target is not None:
            stars.to_csv(root / "stars.csv", index=False)
        plan.to_csv(plan_path, index=False)
    log(dtv.summarize(plan, stars))
    res = dtv.download(plan, root, log)
    res["size_bytes"] = [(root / r).stat().st_size if (root / r).exists() else 0 for r in res.relpath]
    plan.assign(size_bytes=res.size_bytes.values).to_csv(plan_path, index=False)
    dtv.write_index(res, root)
    log(f"done: {res.status.value_counts().to_dict()}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("draw")
    d.add_argument("--n-cones", type=int, default=40)
    d.add_argument("--per-cone", type=int, default=5)
    d.add_argument("--seed", type=int, default=1021)
    sub.add_parser("refresh-catalog")
    w = sub.add_parser("download")
    w.add_argument("--root", default=None)
    b = sub.add_parser("bulk")
    b.add_argument("--target", type=int, default=10000)
    b.add_argument("--root", default=None)
    a = ap.parse_args(argv)
    if a.cmd == "draw":
        draw(a.n_cones, a.per_cone, a.seed)
    elif a.cmd == "refresh-catalog":
        refresh_catalog()
    elif a.cmd == "bulk":
        download(a.root, a.target)
    else:
        download(a.root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
