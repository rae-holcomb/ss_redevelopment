#!/usr/bin/env python3
"""P135: download the light curves in <main>/data/p114/files_plan.csv (written by price.py) to <main>/data/p114/lc/. Needs Rae's OK.

Two streams; resumable (complete files are skipped, partial ones are ``.part``); stops before the folder passes 2 GB; every failure is listed by star
and sector in files_index.csv and in the exit message. Nothing is moved or deleted.

Usage: python tools/eb_second_look/fetch.py --dry-run | --go
"""
from __future__ import annotations

import argparse
import os
import sys
import threading
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

BASE = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p114")
ROOT, LIMIT = BASE / "lc", 2_000_000_000
URL = "https://mast.stsci.edu/api/v0.1/Download/file?uri="
lock, state = threading.Lock(), dict(bytes=0, n=0)


def fetch(r) -> tuple:
    """(status, size) of one file: present / done / failed: reason / not tried."""
    dest = ROOT / r.relpath
    if dest.exists():
        return "present", dest.stat().st_size
    err = ""
    for k in range(4):
        if state["bytes"] >= LIMIT - 10_000_000:
            return "not tried: 2 GB limit", 0
        try:
            q = urllib.request.Request(URL + r.data_uri, headers={"User-Agent": "ss-redevelopment/0.1"})
            with urllib.request.urlopen(q, timeout=60) as h:
                b, want = h.read(), int(h.headers["Content-Length"])
            if len(b) != want or not b.startswith(b"SIMPLE"):
                raise OSError(f"{len(b)} of {want} bytes, or not a FITS file")
            dest.parent.mkdir(parents=True, exist_ok=True)
            part = dest.with_name(dest.name + ".part")
            part.write_bytes(b)
            os.replace(part, dest)
            with lock:
                state["bytes"] += len(b)
                state["n"] += 1
                if state["n"] % 50 == 0:
                    print(f"{state['n']} new files, folder {state['bytes'] / 1e9:.2f} GB", flush=True)
            return "done", len(b)
        except OSError as e:
            err = str(e)
            time.sleep(3 * (k + 1))
    return f"failed: {err}", 0


def main() -> int:
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--dry-run", action="store_true")
    g.add_argument("--go", action="store_true")
    a = ap.parse_args()
    p = pd.read_csv(BASE / "files_plan.csv")
    have = [ROOT / r for r in p.relpath if (ROOT / r).exists()]
    state["bytes"] = sum(x.stat().st_size for x in have)
    print(f"{len(p)} files planned ({p.size_bytes.sum() / 1e9:.2f} GB, {p.tic.nunique()} stars), {len(have)} present, to {ROOT}", flush=True)
    if a.dry_run:
        return 0
    with ThreadPoolExecutor(2) as ex:
        p["status"], p["size_bytes"] = zip(*ex.map(fetch, p.itertuples()))
    p.to_csv(BASE / "files_index.csv.tmp", index=False)
    os.replace(BASE / "files_index.csv.tmp", BASE / "files_index.csv")
    bad = p[~p.status.isin(["done", "present"])]
    print(f"finished: {len(p) - len(bad)} of {len(p)} files, {state['bytes'] / 1e9:.2f} GB; {len(bad)} missing")
    if len(bad):
        print(bad[["star_id", "sector", "product", "status"]].to_string())
    return int(len(bad) > 0)


if __name__ == "__main__":
    sys.exit(main())
