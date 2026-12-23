"""Data of the neighbours that share the second period: Kepler Bonus light curves and Gaia epoch photometry (P174; Rae asked for it 2026-12-22).

Usage: python tools/two_signals/neighbour_fetch.py   -> <main>/data/p174/neighbours/{files_index.csv, lc/, gaia/, list.csv}; resumable
"""
import os
import urllib.parse
from concurrent.futures import ThreadPoolExecutor

import search as s
import causes
import kepler_fetch as kf
import pandas as pd

OUT = s.MAIN / "data" / "p174" / "neighbours"
LIMIT = 150_000_000
GAIA = "https://gea.esac.esa.int/data-server/data?"


def listed() -> pd.DataFrame:
    """One row per Kepler star and Gaia variable within 3 arcmin that has the second period, half or twice it within 3%."""
    h = pd.read_csv(s.RUN / "hints.csv").query("source == 'Kepler'")
    gp = pd.concat([pd.read_csv(f) for f in causes.CACHE.glob("vari_*.csv")]).drop_duplicates(["source_id", "table"])
    out = []
    for r in h.itertuples():
        g = causes.gaia(r.tic, r.ra, r.dec).merge(gp, on="source_id")
        g = g[(g.sep > 5 / 3600)].rename(columns=dict(period="adopted_period")).reset_index(drop=True)
        g = g.loc[causes.matches(r.p2, g)]
        g = g[g.table != "vari_short_timescale"] if (g.table != "vari_short_timescale").any() else g  # prefer a classified period
        g = g[["source_id", "ra", "dec", "sep", "phot_g_mean_mag", "table", "adopted_period"]].drop_duplicates("source_id")
        out.append(g.assign(tic=r.tic, p2=r.p2, G_star=r.G))
    return pd.concat(out, ignore_index=True).rename(columns=dict(adopted_period="p_gaia", phot_g_mean_mag="G"))


def bonus(r) -> str:
    """Address of the neighbour's Kepler Bonus light curve, or an empty string."""
    x = kf.invoke("Mast.Caom.Filtered", dict(columns="target_name,dataURL", filters=[
        dict(paramName="provenance_name", values=["KBONUS-BKG"]), dict(paramName="target_name", values=[f"Gaia DR3 {r.source_id}"])]))
    return x.dataURL.iloc[0] if len(x) else ""


def epochs(source_id):
    f = OUT / "gaia" / f"{source_id}.csv"
    if not f.exists():
        q = urllib.parse.urlencode(dict(ID=source_id, RETRIEVAL_TYPE="EPOCH_PHOTOMETRY", FORMAT="csv"))
        b = kf.get(GAIA + q)
        f.parent.mkdir(parents=True, exist_ok=True)
        f.with_suffix(".part").write_bytes(b)
        os.replace(f.with_suffix(".part"), f)


if __name__ == "__main__":
    d = listed()
    with ThreadPoolExecutor(4) as ex:
        d["dataURI"] = list(ex.map(bonus, d.itertuples()))
        list(ex.map(epochs, d.source_id))
    OUT.mkdir(parents=True, exist_ok=True)
    d.to_csv(OUT / "list.csv", index=False)
    k = d[d.dataURI != ""]
    k = k.assign(product="Kepler Bonus", sector=-1, relpath="lc/" + k.dataURI.str.split("/").str[-1], size_bytes=0)
    k[["tic", "source_id", "product", "sector", "relpath", "size_bytes", "dataURI"]].to_csv(OUT / "files_index.csv", index=False)
    print(f"{len(d)} neighbours of {d.tic.nunique()} stars; {len(k)} with a Kepler Bonus light curve, {len(list((OUT / 'gaia').glob('*.csv')))} with Gaia measurements")
    kf.download(OUT, LIMIT)
