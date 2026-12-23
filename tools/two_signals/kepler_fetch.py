"""Download the Kepler long-cadence light curves of the Kepler stars with a second signal (P174; Rae's OK 2026-12-22, about 0.2 GB).

Usage: python tools/two_signals/kepler_fetch.py plan   -> <main>/data/p174/kepler/files_index.csv (names and sizes, no light curves)
       python tools/two_signals/kepler_fetch.py go     -> the files, three at a time; resumable; stops at 0.4 GB
"""
import json
import os
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

import search as s

OUT = s.MAIN / "data" / "p174" / "kepler"
LIMIT = 400_000_000
FILE_URL = "https://mast.stsci.edu/api/v0.1/Download/file?uri="


def get(url, data=None, tries=4) -> bytes:
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=data, headers={"User-Agent": "python-urllib"}), timeout=120) as h:
                b, want = h.read(), h.headers["Content-Length"]
            if want and len(b) != int(want):
                raise OSError(f"{len(b)} of {want} bytes")
            return b
        except OSError:
            if k == tries - 1:
                raise
            time.sleep(3 * (k + 1))


def invoke(service, params):
    req = dict(service=service, params=params, format="json", pagesize=5000, page=1)
    r = json.loads(get("https://mast.stsci.edu/api/v0/invoke", urllib.parse.urlencode(dict(request=json.dumps(req))).encode()))
    assert r["status"] == "COMPLETE", r.get("msg")
    return pd.DataFrame(r["data"])


def stars() -> pd.DataFrame:
    h = pd.read_csv(s.RUN / "hints.csv")
    h = h[h.source == "Kepler"].merge(s.rotators()[["tic", "KIC"]], on="tic", validate="1:1")
    return h.assign(KIC=h.KIC.astype(int))


def plan():
    h = stars()
    o = invoke("Mast.Caom.Filtered", dict(columns="obsid,obs_id,target_name", filters=[
        dict(paramName="obs_collection", values=["Kepler"]), dict(paramName="dataproduct_type", values=["timeseries"]),
        dict(paramName="target_name", values=[f"kplr{k:09d}" for k in h.KIC])]))
    o = o[o.obs_id.str.contains("_lc_")]
    p = invoke("Mast.Caom.Products", dict(obsid=",".join(o.obsid.astype(str))))
    p = p[p.productFilename.str.endswith("_llc.fits")].drop_duplicates("productFilename")
    p["KIC"] = p.productFilename.str[4:13].astype(int)
    d = p.merge(h[["tic", "KIC"]], on="KIC", validate="m:1")
    d = d.assign(product="Kepler long cadence", sector=-1, relpath="lc/" + d.productFilename, size_bytes=d["size"])
    OUT.mkdir(parents=True, exist_ok=True)
    d[["tic", "KIC", "product", "sector", "relpath", "size_bytes", "dataURI"]].sort_values("relpath").to_csv(OUT / "files_index.csv", index=False)
    n = d.groupby("KIC").size()
    print(f"{len(d)} files, {d.size_bytes.sum() / 1e6:.0f} MB, {len(n)} of {len(h)} stars, {n.min()}-{n.max()} files each")


def size(uri) -> int:
    with urllib.request.urlopen(urllib.request.Request(FILE_URL + urllib.parse.quote(uri), method="HEAD", headers={"User-Agent": "python-urllib"}), timeout=60) as h:
        return int(h.headers["Content-Length"])


def download(out, limit):
    """Every file of <out>/files_index.csv that is not there yet, three at a time; real sizes go back into the index."""
    d = pd.read_csv(out / "files_index.csv")
    total = [sum((out / r).stat().st_size for r in d.relpath if (out / r).exists())]

    def one(r):
        f = out / r.relpath
        if f.exists():
            return f.stat().st_size, ""
        if total[0] > limit:
            return 0, "size limit"
        try:
            b = get(FILE_URL + urllib.parse.quote(r.dataURI))
            if not b.startswith(b"SIMPLE"):
                raise OSError("not a FITS file")
        except OSError as e:
            return 0, str(e)
        f.parent.mkdir(parents=True, exist_ok=True)
        f.with_suffix(".part").write_bytes(b)
        os.replace(f.with_suffix(".part"), f)
        total[0] += len(b)
        return len(b), ""
    with ThreadPoolExecutor(3) as ex:
        res = list(ex.map(one, d.itertuples()))
    d["size_bytes"] = [x for x, _ in res]
    d.to_csv(out / "files_index.csv", index=False)
    bad = [(r, e) for r, (_, e) in zip(d.relpath, res) if e]
    print(f"{len(d) - len(bad)} of {len(d)} files, {total[0] / 1e6:.0f} MB; failed: {bad[:10]} ({len(bad)})")


def go():
    download(OUT, LIMIT)


if __name__ == "__main__":
    dict(plan=plan, go=go)[sys.argv[1]]()
