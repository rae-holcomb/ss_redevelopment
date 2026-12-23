"""K2 stars with two published periods, and their TESS-SPOC light curves (P174; Rae's OK 2026-12-22, about 0.3 GB).

Usage: python tools/two_signals/k2_fetch.py plan <cache>  -> k2_stars.csv here, <main>/data/p174/k2/files_index.csv (catalogue queries only)
       python tools/two_signals/k2_fetch.py go            -> the light curves, resumable; stops at LIMIT
<cache>: folder of the VizieR tables of the literature report (its make_tables.py downloads them).
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import search as s
import astropy.units as u
import kepler_fetch as kf
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

ROOT = s.HERE.parents[1]
OUT = s.MAIN / "data" / "p174" / "k2"
N_MAX = 14  # sectors the search uses
LIMIT = 330_000_000


def published(cache) -> pd.DataFrame:
    """Every star of the four K2 cluster tables with two periods."""
    sys.path.insert(0, str(ROOT / "reports" / "2026-12-22_p174-two-signal-literature"))
    import make_tables as mt
    out = []
    for k in ("pleiades", "praesepe", "usco", "taurus"):
        d = mt.read(Path(cache), k)
        pc, _, _, dist, _ = mt.CLUSTERS[k]
        c = SkyCoord(d.RAJ2000.astype(float).to_numpy(), d.DEJ2000.astype(float).to_numpy(), unit="deg") if k == "pleiades" else SkyCoord(d.RAJ2000, d.DEJ2000, unit=(u.hourangle, u.deg))
        out.append(pd.DataFrame(dict(cluster=k, EPIC=d.EPIC.to_numpy(), ra=c.ra.deg, dec=c.dec.deg, p1=mt.num(d[pc[0]]).to_numpy(), p2=mt.num(d[pc[1]]).to_numpy(),
                                     p3=mt.num(d[pc[2]]).to_numpy(), p4=mt.num(d[pc[3]]).to_numpy(), far_apart=d[dist].to_numpy() == "yes")))
    return pd.concat(out, ignore_index=True).dropna(subset=["p1", "p2"])


def eligible(p1, p2) -> bool:
    """Two periods the TESS search could report as separate: class separate, at least 3 cycles of the second in a sector."""
    return s.period_class(p2, p1, span=27.0) == "separate" and 0.1 <= p2 <= 9


def forbidden() -> set:
    """Validation stars and the judging half of the fresh rotators. Never printed or written."""
    f = pd.read_csv(ROOT / "tools/own_ranker/fresh_stars.csv")
    out = set(f[f.set == "judge"].tic)
    for v in ("v0", "v1"):
        out |= set(pd.read_csv(ROOT / f"datasets/tess_validation_{v}.csv", usecols=["tic"]).tic)
    return {int(t) for t in out}


def tic(r):
    x = kf.invoke("Mast.Catalogs.Tic.Cone", dict(ra=r.ra, dec=r.dec, radius=3 / 3600))
    if not len(x):
        return None
    b = x[x.disposition.isna() | x.disposition.eq("")].sort_values("Tmag").iloc[:1]
    return (int(b.ID.iloc[0]), float(b.Tmag.iloc[0]), float(pd.to_numeric(b.contratio, errors="coerce").iloc[0])) if len(b) else None


def plan(cache):
    d = published(cache)
    d = d[[eligible(a, b) for a, b in zip(d.p1, d.p2)]].reset_index(drop=True)
    with ThreadPoolExecutor(6) as ex:
        t = list(ex.map(tic, d.itertuples()))
    d[["tic", "Tmag", "contratio"]] = [x or (np.nan,) * 3 for x in t]
    print(len(d), "eligible pairs;", d.tic.notna().sum(), "in the TIC")
    d = d.dropna(subset=["tic"]).drop_duplicates("tic").astype(dict(tic=int))
    d = d[~d.tic.isin(forbidden())]
    o = kf.invoke("Mast.Caom.Filtered", dict(columns="obsid,target_name,sequence_number,dataURL", filters=[
        dict(paramName="provenance_name", values=["TESS-SPOC"]), dict(paramName="target_name", values=[str(x) for x in d.tic])]))
    o = o.assign(tic=o.target_name.astype(int), sector=o.sequence_number.astype(int))
    o = o[o.dataURL.str.endswith("_lc.fits")].sort_values(["tic", "sector"]).drop_duplicates(["tic", "sector"])
    n = o.groupby("tic").size()
    d = d[d.tic.map(n).fillna(0) >= 2]
    f = o[o.tic.isin(d.tic)].groupby("tic").head(N_MAX)
    f = f.assign(product="spoc", relpath=[f"spoc/TIC{t}/{x.split('/')[-1]}" for t, x in zip(f.tic, f.dataURL)], dataURI=f.dataURL)
    f["size_bytes"] = [kf.size(x) for x in f.dataURI.iloc[:8]] + [0] * (len(f) - 8) if len(f) > 8 else 0
    print(f"{len(d)} stars with 2 or more TESS-SPOC sectors, {len(f)} files, about {len(f) * f.size_bytes.iloc[:8].mean() / 1e6:.0f} MB; Tmag {d.Tmag.quantile([0, .5, 1]).round(1).tolist()}")
    print(d.cluster.value_counts().to_dict(), "| contratio < 0.2:", int((d.contratio < 0.2).sum()), "| Tmag < 13.5:", int((d.Tmag < 13.5).sum()))
    OUT.mkdir(parents=True, exist_ok=True)
    f[["tic", "product", "sector", "relpath", "size_bytes", "dataURI"]].to_csv(OUT / "files_index.csv", index=False)
    d.assign(n_sectors=d.tic.map(n).astype(int)).to_csv(s.HERE / "k2_stars.csv", index=False, float_format="%.7g")


def go():
    kf.download(OUT, LIMIT)


if __name__ == "__main__":
    plan(sys.argv[2]) if sys.argv[1] == "plan" else go()
