"""P112: download the published light curves (not images) of a few pilot stars inside their windows, to check the selection and test the code.

Files go to ``<main checkout>/data/p112/lc/<tic>/<PROVENANCE>/``; resumable and atomic. Kept to a handful of stars on purpose.

Usage: python tools/lc_pilot/fetch_published.py 123,456 [--provenances TESS-SPOC,QLP,TARS,CDIPS,TGLC]
"""
from __future__ import annotations

import argparse
import os
import sys
import urllib.parse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import select_stars as S  # noqa: E402
import pandas as pd  # noqa: E402

LC = S.K.OUT.parent / "lc"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("tics")
    ap.add_argument("--provenances", default="TESS-SPOC,QLP,TARS,CDIPS,TGLC")
    a = ap.parse_args(argv)
    tics = [int(x) for x in a.tics.split(",")]
    if set(tics) & S.K.forbidden_tics():
        raise SystemExit("validation stars are off limits")
    m = pd.read_csv(S.OUTFILE).set_index("tic")
    p = pd.read_csv(S.K.OUT / "products.csv")
    p = p[p.tic.isin(tics) & p["product"].isin(a.provenances.split(","))]
    p = p[[str(s) in m.sectors[t].split() for t, s in zip(p.tic, p.sector)]]

    def one(r):
        dest = LC / str(r.tic) / r.product / r.uri.split("/")[-1]
        if not dest.exists():
            dest.parent.mkdir(parents=True, exist_ok=True)
            tmp = dest.with_suffix(".part")
            tmp.write_bytes(S._get("https://mast.stsci.edu/api/v0.1/Download/file?uri=" + urllib.parse.quote(r.uri)))
            os.replace(tmp, dest)
        return dest.stat().st_size
    with ThreadPoolExecutor(4) as ex:
        size = list(ex.map(one, p.itertuples()))
    print(p.assign(mb=[s / 1e6 for s in size]).groupby(["tic", "product"]).mb.agg(["size", "sum"]).round(2))
    print(f"{len(size)} files, {sum(size) / 1e6:.1f} MB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
