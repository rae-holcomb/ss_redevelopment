"""P112: download the pilot's TESScut cutouts: 50x50 pixels, and 90x90 for the three TGLC stars. Resumable; every file is checked before it is kept.

Files: ``<main checkout>/data/p112/cutouts/<tic>/tess-sNNNN-*.fits``; one line per download in ``cutouts/log.jsonl``. About 43 GB (approved by Rae,
2026-12-21).

Usage: python tools/lc_pilot/fetch_cutouts.py [--streams 3] [--tics 123,456]
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
import threading
import time
import urllib.request
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import select_stars as S  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import price  # noqa: E402
from astropy.io import fits  # noqa: E402

CUT = S.K.OUT.parent / "cutouts"
LOCK = threading.Lock()


def jobs(m: pd.DataFrame) -> pd.DataFrame:
    """One row per star-sector, with the cutout size; big cutouts first, then star by star."""
    big = set(price.tglc_stars(m).tic)
    r = [dict(tic=s.tic, ra=s.ra, dec=s.dec, era=s.era, sector=int(k), size=90 if s.tic in big else 50) for s in m.itertuples() for k in s.sectors.split()]
    return pd.DataFrame(r).sort_values("size", ascending=False, kind="stable").reset_index(drop=True)


def path_of(tic: int, sector: int, size: int):
    """The finished cutout of a star-sector, or None."""
    f = sorted((CUT / str(tic)).glob(f"tess-s{sector:04d}-*_{size}x{size}_astrocut.fits"))
    return f[0] if f else None


def check(p: Path, size: int) -> int:
    """Number of cadences; raises if the file is not a complete cutout of this size."""
    with fits.open(p, memmap=True) as h:
        shape = h[1].data["FLUX"].shape
        if shape[1:] != (size, size) or shape[0] < 500 or len(h) < 3:
            raise RuntimeError(f"{p.name}: unexpected shape {shape}")
        h[1].data["FLUX"][-1].sum()  # reads the end of the table: fails if truncated
        return int(shape[0])


def coverage(p: Path) -> tuple[float, float]:
    """(finite, non-zero share of the central 11x11 pixels, of the whole cutout) in a mid-sector image."""
    with fits.open(p, memmap=True) as h:
        im = h[1].data["FLUX"][len(h[1].data) // 2]
        ok = np.isfinite(im) & (im != 0)
        c = im.shape[0] // 2
        return float(ok[c - 5:c + 6, c - 5:c + 6].mean()), float(ok.mean())


def get(j) -> None:
    if path_of(j.tic, j.sector, j.size):
        return
    url = f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={j.ra:.6f}&dec={j.dec:.6f}&x={j.size}&y={j.size}&units=px&sector={j.sector}"
    d = CUT / str(j.tic)
    for k in range(6):
        tmp = d / f".tmp_{j.sector}_{j.size}"
        shutil.rmtree(tmp, ignore_errors=True)
        tmp.mkdir(parents=True)
        t0 = time.time()
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "python-urllib"}), timeout=300) as r, open(tmp / "c.zip", "wb") as f:
                shutil.copyfileobj(r, f, 1 << 20)
            with zipfile.ZipFile(tmp / "c.zip") as z:
                names = [n for n in z.namelist() if n.endswith(".fits")]
                if not names or any(Path(n).name != n for n in names):
                    raise RuntimeError(f"unexpected zip contents {names}")
                for x in names:
                    z.extract(x, tmp)
            if len(names) > 1:  # the position falls on two detectors: keep the one with real pixels around the star
                cov = {x: coverage(tmp / x) for x in names}
                print("two detectors", j.tic, j.sector, cov, flush=True)
                names = sorted(names, key=cov.get, reverse=True)
            n = check(tmp / names[0], j.size)
            mb = (tmp / names[0]).stat().st_size / 1e6
            os.replace(tmp / names[0], d / names[0])
            rec = dict(tic=int(j.tic), sector=int(j.sector), size=int(j.size), era=j.era, mb=round(mb, 1), n_cad=n, seconds=round(time.time() - t0, 1), attempt=k)
            with LOCK, open(CUT / "log.jsonl", "a") as f:
                f.write(json.dumps(rec) + "\n")
            print(rec, flush=True)
            return
        except Exception as e:  # noqa: BLE001  (a long unattended run: report, wait, try again)
            print("retry", j.tic, j.sector, k, type(e).__name__, str(e)[:120], flush=True)
            time.sleep(20 * (k + 1))
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    print("FAILED", j.tic, j.sector, flush=True)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--streams", type=int, default=3)
    ap.add_argument("--tics")
    a = ap.parse_args(argv)
    m = pd.read_csv(S.OUTFILE)
    if set(m.tic) & S.K.forbidden_tics():
        raise SystemExit("validation stars are off limits")
    j = jobs(m)
    if a.tics:
        j = j[j.tic.isin([int(x) for x in a.tics.split(",")])]
    CUT.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(a.streams) as ex:
        list(ex.map(get, j.itertuples()))
    miss = [(x.tic, x.sector) for x in j.itertuples() if not path_of(x.tic, x.sector, x.size)]
    print("DONE", len(j) - len(miss), "of", len(j), "missing", miss, flush=True)
    return 1 if miss else 0


if __name__ == "__main__":
    raise SystemExit(main())
