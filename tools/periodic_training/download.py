#!/usr/bin/env python3
"""P142: download the light curves of <main>/data/p142/files_plan.csv to <main>/data/p142/lc/ (approved by Rae, 2026-12-22), and check them.

Reuses P135's downloader (resumable, atomic, stops before 2 GB) with four streams. `--check` opens every file: planned size, right star and sector, SAP and
PDCSAP flux present. It prints totals and problems only.   Usage: python tools/periodic_training/download.py --dry-run | --go | --check
"""
import argparse
import os
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

import bulk
import fetch as fe  # tools/eb_second_look

fe.BASE, fe.ROOT = bulk.DATA, bulk.DATA / "lc"
INDEX = bulk.DATA / "files_index.csv"


def go(p: pd.DataFrame) -> int:
    fe.state["bytes"] = sum((fe.ROOT / r).stat().st_size for r in p.relpath if (fe.ROOT / r).exists())
    with ThreadPoolExecutor(4) as ex:
        p["status"], p["got_bytes"] = zip(*ex.map(fe.fetch, p.itertuples()))
    bad = p[~p.status.isin(["done", "present"])]
    ok = p.drop(index=bad.index).drop(columns="got_bytes")
    ok.assign(relpath="lc/" + ok.relpath).to_csv(str(INDEX) + ".tmp", index=False)  # paths relative to data/p142, as in the other sets
    os.replace(str(INDEX) + ".tmp", INDEX)
    print(f"finished: {len(ok)} of {len(p)} files, {fe.state['bytes'] / 1e9:.3f} GB; {len(bad)} missing", bad[["star_id", "sector", "status"]].to_string() if len(bad) else "")
    return int(len(bad) > 0)


def check(p: pd.DataFrame) -> int:
    from astropy.io import fits
    d, bad = pd.read_csv(INDEX), []
    for r in d.itertuples():
        f = bulk.DATA / r.relpath
        try:
            assert f.stat().st_size == r.size_bytes, "size differs from the plan"
            with fits.open(f, memmap=False) as h:
                assert int(h[0].header["TICID"]) == r.tic and int(h[0].header["SECTOR"]) == r.sector, "wrong star or sector"
                for c in ("SAP_FLUX", "PDCSAP_FLUX"):
                    assert np.isfinite(h[1].data[c]).sum() > 100, f"{c} nearly empty"
        except Exception as e:  # noqa: BLE001 - report every kind of problem
            bad.append((r.tic, r.sector, r.role, str(e)))
    print(f"{len(d)} of {len(p)} planned files, {d.tic.nunique()} of {p.tic.nunique()} stars, {d.size_bytes.sum()} bytes (planned {p.size_bytes.sum()}); "
          f".part files left {len(list(fe.ROOT.rglob('*.part')))}; problems {len(bad)}")
    for b in bad:
        print("  ", *b)
    return int(len(bad) > 0 or len(d) < len(p))


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    for m in ("dry-run", "go", "check"):
        a.add_argument(f"--{m}", action="store_true")
    a, plan = a.parse_args(), pd.read_csv(bulk.DATA / "files_plan.csv")
    if a.go:
        raise SystemExit(go(plan))
    if a.check:
        raise SystemExit(check(plan))
    print(f"{len(plan)} files, {plan.size_bytes.sum() / 1e9:.3f} GB, {plan.tic.nunique()} stars, to {fe.ROOT}; present {sum((fe.ROOT / r).exists() for r in plan.relpath)}")
