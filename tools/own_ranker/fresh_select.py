"""P154: choose fresh real rotators (a development and a judging set) and list their TESS-SPOC files. Catalogue and file-list queries only; reads no light curve.

Usage: python tools/own_ranker/fresh_select.py   -> fresh_stars.csv here, <main>/data/p147/files_plan.csv
Download with fresh_download.py. The `set` column is fixed here: never tune on `judge`.
"""
import glob
import hashlib
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

MAIN = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment")
os.environ.setdefault("P27_CACHE", str(MAIN / "data/p140/catalog_cache"))
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "tools/validation_set")]
import pandas as pd  # noqa: E402

import download_tess_validation as dtv  # noqa: E402
import vo  # noqa: E402
from tic_lookup import COLS  # noqa: E402

OUT = MAIN / "data/p147"
EDGES = [0, 1, 3, 5, 8, 12, 16, 24, 40]
LABELS = [f"{a}-{b}" for a, b in zip(EDGES, EDGES[1:])]
PER_SET = dict(zip(LABELS, [15, 25, 35, 45, 45, 45, 45, 30]))
CLUSTER_SHARE = dict(zip(LABELS, [1, 1, 1, 1 / 3, 1 / 3, 1 / 3, 1 / 3, 0]))  # clusters first below 5 d, a third of the bin above
WEAK_SHARE, WEAK_PPM = 0.25, 3000  # of the Kepler stars; clusters have no Kepler amplitude
SEED = 154


def excluded_tics() -> set:
    """TICs already used or unsuitable, from laptop files only (Data_Vault not needed). Never printed or written."""
    out = set()
    for v in ("v0", "v1"):
        out |= set(pd.read_csv(ROOT / f"datasets/tess_validation_{v}.csv", usecols=["tic"]).tic)
    for f in ("kepler_stars", "pilot_stars", "step2_stars"):
        out |= set(pd.read_csv(ROOT / f"tools/spoc_training/{f}.csv", usecols=["tic"]).tic)
    out |= set(pd.read_csv(MAIN / "data/p102/draw.csv", usecols=["tic"]).tic) | set(pd.read_csv(MAIN / "data/p114/files_plan_all.csv", usecols=["tic"]).tic)
    for f in glob.glob(str(MAIN / "data/*/cutouts/log.jsonl")):
        out |= set(pd.read_json(f, lines=True).tic)
    for f in glob.glob(str(MAIN / "data/*/files_index.csv")) + glob.glob(str(MAIN / "data/p113/topup/*.csv")):
        if Path(f).parent != OUT and "tic" in pd.read_csv(f, nrows=0):
            out |= set(pd.read_csv(f, usecols=["tic"]).tic)
    return {int(x) for x in out if pd.notna(x)}


def clusters() -> pd.DataFrame:
    r = pd.read_csv(ROOT / "reports/2026-11-12_validation-set-scoping/data/rotators_all.csv", low_memory=False)
    r = r[r.cluster.ne("Kepler-field") & r.tess_independent.astype(bool) & r.tic.notna()].drop_duplicates("tic")
    return pd.DataFrame(dict(tic=r.tic.astype("int64"), source=r.cluster, period=r.prot, Tmag=r.Tmag, contratio=r.contratio, ra=r.ra, dec=r.dec))


def kepler() -> pd.DataFrame:
    m = vo.vizier_table("J/ApJS/211/24/table1")
    a, b = vo.vizier_table("J/ApJS/244/21/table3"), vo.vizier_table("J/ApJS/255/17/table1")
    s = pd.concat([a[["KIC", "Prot", "Fl1"]].rename(columns=dict(Fl1="flag1")), b[["KIC", "Prot", "flag1"]]]).drop_duplicates("KIC")
    kp = pd.concat([a[["KIC", "Kpmag"]], b[["KIC", "Kpmag"]]]).drop_duplicates("KIC")
    d = m[["KIC", "Prot", "Rper"]].merge(s, on="KIC", suffixes=("", "_santos")).merge(kp, on="KIC")
    ok = (d.Prot_santos.astype(float) / d.Prot.astype(float)).between(1 / 1.1, 1.1) & (d.Kpmag < 14) & pd.to_numeric(d.flag1, errors="coerce").fillna(0).eq(0)
    d = d[ok].sample(frac=1, random_state=SEED)
    d["bin"] = pd.cut(d.Prot, EDGES, right=False, labels=LABELS)
    d = d.groupby("bin", observed=True).head(900)

    def tic(v):
        return pd.DataFrame(vo.mast_invoke({"service": "Mast.Catalogs.Filtered.Tic", "format": "json", "pagesize": 5000, "page": 1,
                                            "params": {"columns": COLS, "filters": [{"paramName": "KIC", "values": [str(int(x)) for x in v]}]}})["data"])
    k = d.KIC.tolist()
    with ThreadPoolExecutor(4) as ex:
        t = pd.concat(list(ex.map(tic, [k[i:i + 400] for i in range(0, len(k), 400)])), ignore_index=True)
    t["KIC"] = pd.to_numeric(t.KIC, errors="coerce")
    t = t[t.disposition.isna() | t.disposition.eq("")].drop_duplicates("KIC")
    d = d.merge(t[["ID", "KIC", "Tmag", "contratio", "ra", "dec"]], on="KIC")
    return pd.DataFrame(dict(tic=d.ID.astype("int64"), source="Kepler", period=d.Prot, period_2=d.Prot_santos, amp_ppm=d.Rper, KIC=d.KIC, Tmag=d.Tmag, contratio=d.contratio, ra=d.ra, dec=d.dec))


def cached(name: str, tics: list, fn) -> pd.DataFrame:
    """Run a MAST query for 25 stars at a time, one CSV per chunk under data/p147/mast_cache, so a stopped run resumes."""
    folder = OUT / "mast_cache"
    folder.mkdir(parents=True, exist_ok=True)

    def one(v):
        f = folder / f"{name}_{hashlib.sha1(str(v).encode()).hexdigest()[:16]}.csv"
        if not f.exists():
            for attempt in range(3):
                try:
                    r = fn(v)
                    break
                except Exception:  # noqa: BLE001 - network errors: back off, retry, then raise
                    if attempt == 2:
                        raise
                    time.sleep(5 * (attempt + 1))
            r.to_csv(f.with_suffix(".tmp"), index=False)
            os.replace(f.with_suffix(".tmp"), f)
        return pd.read_csv(f)
    with ThreadPoolExecutor(4) as ex:
        return pd.concat(list(ex.map(one, [tics[i:i + 25] for i in range(0, len(tics), 25)])), ignore_index=True)


def sectors(v: list) -> pd.DataFrame:
    from astroquery.mast import Observations
    o = Observations.query_criteria(obs_collection="HLSP", target_name=[str(t) for t in v], provenance_name=dtv.PROVENANCE["spoc"])
    return pd.DataFrame(dict(tic=[int(x) for x in o["target_name"]], sector=[int(x) for x in o["sequence_number"]]) if len(o) else dict(tic=[], sector=[]))


def files(v: list) -> pd.DataFrame:
    return dtv.query_plan(pd.DataFrame(dict(tic=v)), ["spoc"], dtv.Log(None))


def choose(d: pd.DataFrame) -> pd.DataFrame:
    """Fill each period bin (two sets' worth), then split it at random, balanced over source and weak/strong. `d` is already in random order."""
    out = []
    for b, g in d.groupby("bin", observed=True):
        n = 2 * PER_SET[b]
        c, k = g[g.source.ne("Kepler")], g[g.source.eq("Kepler")]
        c = c.head(round(n * CLUSTER_SHARE[b]))
        w = k[k.amp_ppm < WEAK_PPM].head(round((n - len(c)) * WEAK_SHARE))
        s = k[k.amp_ppm >= WEAK_PPM].head(n - len(c) - len(w))
        extra = k[~k.tic.isin([*w.tic, *s.tic])].head(n - len(c) - len(w) - len(s))
        q = pd.concat([c, w, s, extra])
        q = q.assign(group=q.source.where(q.source.ne("Kepler"), "Kepler " + q.amp_ppm.lt(WEAK_PPM).map({True: "weak", False: "strong"})))
        q = q.sort_values("group", kind="stable").reset_index(drop=True)  # alternate within the sorted random order; a coin decides who starts
        first = int(pd.Series([0, 1]).sample(1, random_state=SEED + LABELS.index(b)).iloc[0])
        out.append(q.assign(set=[("dev", "judge")[(i + first) % 2] for i in range(len(q))]))
    return pd.concat(out, ignore_index=True)


def main() -> None:
    bad = excluded_tics()
    d = pd.concat([clusters(), kepler()], ignore_index=True).drop_duplicates("tic")
    n_all = len(d)
    hit = d.tic.isin(bad)
    d = d[~hit & d.Tmag.between(8, 13.5) & (d.contratio < 0.2)].sample(frac=1, random_state=SEED)
    d["bin"] = pd.cut(d.period, EDGES, right=False, labels=LABELS)
    d = d.dropna(subset=["bin"])
    d["is_k"] = d.source.eq("Kepler")
    print(f"{n_all} candidates, {int(hit.sum())} already used or excluded, {len(d)} pass brightness and contamination")
    print(d.groupby(["bin", "is_k"], observed=False).size().unstack().to_string())
    d = d.groupby(["bin", "is_k"], observed=True).head(270).drop(columns="is_k")
    n = cached("sectors", d.tic.tolist(), sectors)
    d["n_sectors"] = d.tic.map(n.groupby("tic").sector.nunique()).fillna(0).astype(int)
    print(f"{int((d.n_sectors >= 2).sum())} of {len(d)} have 2 or more TESS-SPOC sectors")
    c = choose(d[d.n_sectors >= 2])
    p = cached("files", c.tic.tolist(), files)
    assert set(p.tic) == set(c.tic) and p.groupby("tic").sector.nunique().ge(2).all()
    assert c.tic.is_unique and not c.tic.isin(bad).any()
    OUT.mkdir(parents=True, exist_ok=True)
    p.to_csv(OUT / "files_plan.csv", index=False)
    c.sort_values(["set", "bin", "tic"]).to_csv(HERE / "fresh_stars.csv", index=False)
    print(c.groupby(["bin", "set"], observed=False).size().unstack().to_string())
    print(c.groupby(["group", "set"]).size().unstack().to_string())
    print(f"{len(c)} stars, {len(p)} files, {p.size_bytes.sum() / 1e9:.2f} GB, no size given {int((p.size_bytes <= 0).sum())}, same sector twice {int(p.duplicated(['tic', 'sector']).sum())}")


if __name__ == "__main__":
    main()
