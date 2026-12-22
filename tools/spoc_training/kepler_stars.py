"""Kepler rotators for the PDC-loss test (P140b, rules in KEPLER_PLAN.md). Catalogue and file-list queries only; reads no light curve.

Usage: P27_CACHE=<main>/data/p140/catalog_cache python tools/spoc_training/kepler_stars.py select   -> kepler_stars.csv, data/p140/files_plan.csv
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "tools" / "validation_set")]
MAIN = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment")
OUT = MAIN / "data" / "p140"
NOISE = Path("/Volumes/Data_Vault/smarts_data/extracted/galaxy_ids/noise_source_flags.csv.gz")
EDGES = [1, 3, 5, 8, 12, 16, 24, 40]
AMPS = [3000, 7000, 20000]  # ppm
PER_CELL, SPARE, SEED = 15, 45, 140
KP_MAX, CONTRATIO_MAX = 14.0, 0.2


def excluded_tics() -> set:
    """TICs that must not be used: validation (both splits), every SMARTS noise star, EB lists. Never printed or written."""
    out = set()
    for v in ("v0", "v1"):
        out |= set(pd.read_csv(ROOT / f"datasets/tess_validation_{v}.csv", usecols=["tic"]).tic)
    if not NOISE.exists():
        raise SystemExit("plug in the Data_Vault drive: the list of SMARTS noise stars is needed")
    out |= set(pd.read_csv(NOISE, usecols=["tic"]).tic)  # every SMARTS noise star, so the holdout file is never opened
    out |= set(pd.read_csv(MAIN / "data/p114/files_plan_all.csv").tic)
    return {int(x) for x in out if pd.notna(x)}


def candidates() -> pd.DataFrame:
    """Kepler stars whose McQuillan and Santos periods agree, in the period and amplitude range."""
    import vo
    m = vo.vizier_table("J/ApJS/211/24/table1")
    a, b = vo.vizier_table("J/ApJS/244/21/table3"), vo.vizier_table("J/ApJS/255/17/table1")
    s = pd.concat([a[["KIC", "Prot", "Kpmag", "Fl1"]].rename(columns=dict(Fl1="flag1")), b[["KIC", "Prot", "Kpmag", "flag1"]]]).drop_duplicates("KIC")
    d = m.merge(s, on="KIC", suffixes=("", "_santos"))
    n0 = len(d)
    r = d.Prot_santos.astype(float) / d.Prot.astype(float)
    d["flagged"] = pd.to_numeric(d.flag1, errors="coerce").fillna(0).ne(0)  # Santos: possible close binary or classical pulsator
    d = d[r.between(1 / 1.1, 1.1) & (~d.flagged | (d.Prot < EDGES[1])) & (d.Kpmag < KP_MAX)]
    d["pbin"], d["abin"] = pd.cut(d.Prot, EDGES, labels=False, right=False), pd.cut(d.Rper, AMPS, labels=False, right=False)
    print(f"{n0} stars in both catalogues; factor-2 disagreements {int((~r.between(1 / 1.7, 1.7)).sum())}; {len(d)} agree, are bright, and are unflagged (or below 3 d)")
    return d.dropna(subset=["pbin", "abin"])


def select() -> None:
    import download_tess_validation as dtv
    import vo
    from tic_lookup import COLS
    d = candidates().sample(frac=1, random_state=SEED)

    def tic(v):
        js = vo.mast_invoke({"service": "Mast.Catalogs.Filtered.Tic", "format": "json", "pagesize": 5000, "page": 1,
                             "params": {"columns": COLS, "filters": [{"paramName": "KIC", "values": [str(int(x)) for x in v]}]}})
        return pd.DataFrame(js["data"])
    k = d.groupby(["pbin", "abin"]).head(400).KIC.tolist()
    with ThreadPoolExecutor(4) as ex:
        t = pd.concat(list(ex.map(tic, [k[i:i + 400] for i in range(0, len(k), 400)])), ignore_index=True)
    t["KIC"] = pd.to_numeric(t.KIC, errors="coerce")
    t = t[t.disposition.isna() | t.disposition.eq("")].drop_duplicates("KIC")
    d = d.merge(t[["ID", "KIC", "Tmag", "contratio"]].rename(columns=dict(ID="tic")), on="KIC").astype(dict(tic=int))
    ok = d.Tmag.between(8, 13.5) & (d.contratio < CONTRATIO_MAX) & ~d.tic.isin(excluded_tics())
    d = d[ok]
    print("eligible per period bin x amplitude half\n", d.groupby(["pbin", "abin"]).size().unstack().to_string())
    d = d.groupby(["pbin", "abin"]).head(PER_CELL + SPARE)
    OUT.mkdir(parents=True, exist_ok=True)
    stars = pd.DataFrame(dict(star_id="TIC" + d.tic.astype(str), tic=d.tic))
    with ThreadPoolExecutor(4) as ex:  # MAST metadata, 25 stars per query
        p = pd.concat(list(ex.map(lambda i: dtv.query_plan(stars.iloc[i:i + 25], ["spoc"], dtv.Log(None)), range(0, len(stars), 25))), ignore_index=True)
    n = p.groupby("tic").sector.nunique()
    d["n_sectors"] = d.tic.map(n).fillna(0).astype(int)
    d = d[d.n_sectors >= 2].groupby(["pbin", "abin"]).head(PER_CELL)
    p = p[p.tic.isin(d.tic)]
    p.to_csv(OUT / "files_plan.csv", index=False)
    d[["tic", "KIC", "Tmag", "Teff", "Prot", "Prot_santos", "Rper", "pbin", "abin", "contratio", "n_sectors", "flagged"]].sort_values(["pbin", "abin", "tic"]).to_csv(HERE / "kepler_stars.csv", index=False)
    print("chosen\n", d.groupby(["pbin", "abin"]).size().unstack().to_string())
    print(f"{len(d)} stars, {len(p)} files, {p.size_bytes.sum() / 1e9:.2f} GB; largest file {p.size_bytes.max() / 1e6:.1f} MB; files with no size {int((p.size_bytes <= 0).sum())}")


if __name__ == "__main__":
    select()
