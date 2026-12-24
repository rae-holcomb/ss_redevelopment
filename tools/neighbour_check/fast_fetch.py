"""Real fast rotators in the crowded Kepler field, the missing test of the neighbour check (P181; Rae's OK 2026-12-23 for about 50 stars, 0.13 GB).

Usage: python tools/neighbour_check/fast_fetch.py list   -> <main>/data/p181/candidates.csv, files_all.csv (catalogue and file lists only)
       python tools/neighbour_check/fast_fetch.py plan   -> <main>/data/p181/files_index.csv, fast_stars.csv here (the choice; FAST_PROTOCOL.md, section 2)
       python tools/neighbour_check/fast_fetch.py go     -> the light curves; resumable; stops at LIMIT
"""
import sys

import cases as c
import numpy as np
import pandas as pd

for p in ("two_signals", "own_ranker"):
    sys.path.insert(0, str(c.HERE.parent / p))
import kepler_fetch as kf  # noqa: E402

OUT = c.MAIN / "data" / "p181"
STARS = c.HERE / "fast_stars.csv"
LIMIT = 184_000_000  # 130 MB approved first, then the last 88 files (51.6 MB), Rae 2026-12-23
CACHE = c.MAIN / "data/p140/catalog_cache"
TABLES = {"McQuillan 2014": "7763b4eb3fad5eb1", "Santos 2021": "d6c032f0fef5a6fe", "Santos 2019": "55ee1e18e9af58c2"}


def used() -> set:
    """Validation stars and every star this project has used before. Never printed or written."""
    import fresh_select as fs
    fs.OUT = OUT  # skip this sample's own file list; the P154 stars are added by name
    return fs.excluded_tics() | set(pd.read_csv(c.HERE.parent / "own_ranker/fresh_stars.csv").tic.astype(int)) | set(pd.read_csv(c.RUN / "cases.csv").tic.astype(int))


def rotators() -> pd.DataFrame:
    """Kepler stars with a period of 0.1-1 d in Santos et al., and whether McQuillan et al. find the same."""
    K = {n: pd.read_csv(CACHE / f"{h}.csv") for n, h in TABLES.items()}
    s = pd.concat([K["Santos 2021"], K["Santos 2019"].rename(columns=dict(Fl1="flag1"))]).drop_duplicates("KIC")
    s = s[s.Prot.between(0.1, 1, inclusive="left")][["KIC", "Kpmag", "Teff", "logg", "Prot", "Sph", "flag1"]]
    s["P_mcq"] = s.KIC.map(K["McQuillan 2014"].set_index("KIC").Prot)
    s["confirmed"] = np.abs(s.P_mcq - s.Prot) < np.maximum(0.03 * s.Prot, 0.0101)  # Santos gives two decimals
    return s


def listing():
    d = rotators()
    t = kf.invoke("Mast.Catalogs.Filtered.Tic", dict(columns="ID,KIC,Tmag,contratio,ra,dec,disposition", filters=[dict(paramName="KIC", values=[str(k) for k in d.KIC])]))
    t = t[t.disposition.isna() | t.disposition.eq("")].assign(KIC=lambda x: pd.to_numeric(x.KIC)).drop_duplicates("KIC")
    d = d.merge(t[["ID", "KIC", "Tmag", "contratio", "ra", "dec"]], on="KIC").rename(columns=dict(ID="tic")).astype(dict(tic=int))
    n, d = len(d), d[~d.tic.isin(used())]
    o = kf.invoke("Mast.Caom.Filtered", dict(columns="obsid,target_name,sequence_number,dataURL", filters=[
        dict(paramName="provenance_name", values=["TESS-SPOC"]), dict(paramName="target_name", values=[str(x) for x in d.tic])]))
    o = o[o.dataURL.str.endswith("_lc.fits")].assign(tic=o.target_name.astype(int), sector=o.sequence_number.astype(int))
    o = o.sort_values(["tic", "sector"]).drop_duplicates(["tic", "sector"])
    d["n_sectors"] = d.tic.map(o.groupby("tic").size()).fillna(0).astype(int)
    OUT.mkdir(parents=True, exist_ok=True)
    d.to_csv(OUT / "candidates.csv", index=False)
    o[["tic", "sector", "dataURL"]].to_csv(OUT / "files_all.csv", index=False)
    print(f"{n} stars in the TIC, {len(d)} not used before, {(d.n_sectors >= 2).sum()} with 2 or more TESS-SPOC sectors")


def plan():
    """The 50 weakest signals, all sectors; fewer, spread evenly, if the files would not fit."""
    d, f = pd.read_csv(OUT / "candidates.csv"), pd.read_csv(OUT / "files_all.csv")
    d = d[d.n_sectors >= 2].sort_values("Sph").head(50)
    assert d.tic.is_unique and not d.tic.isin(used()).any()
    f = f[f.tic.isin(d.tic)]
    mb = np.mean([kf.size(x) for x in f.groupby("tic").dataURL.first().iloc[::5]]) / 1e6
    for most in range(13, 3, -1):
        p = pd.concat([g.iloc[np.unique(np.linspace(0, len(g) - 1, min(most, len(g))).round().astype(int))] for _, g in f.groupby("tic")])
        if len(p) * mb * 1e6 <= 0.97 * LIMIT:
            break
    p = p.assign(product="spoc", relpath=[f"spoc/TIC{t}/{x.split('/')[-1]}" for t, x in zip(p.tic, p.dataURL)], size_bytes=0, dataURI=p.dataURL)
    p[["tic", "product", "sector", "relpath", "size_bytes", "dataURI"]].to_csv(OUT / "files_index.csv", index=False)
    d.assign(n_used=d.tic.map(p.groupby("tic").size())).to_csv(STARS, index=False, float_format="%.8g")
    print(f"{len(d)} stars, {len(p)} files, at most {most} sectors each, {mb:.2f} MB per file, about {len(p) * mb:.0f} MB; Sph {d.Sph.min():.0f}-{d.Sph.max():.0f} ppm, confirmed {d.confirmed.sum()}, flag1 {int(d.flag1.fillna(0).sum())}")


def go():
    kf.download(OUT, LIMIT)


if __name__ == "__main__":
    dict(list=listing, plan=plan, go=go)[sys.argv[1]]()
