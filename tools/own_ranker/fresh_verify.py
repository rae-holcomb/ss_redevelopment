"""Check the P154 download: every planned file present with its listed size, opens, belongs to its star and holds SAP and PDCSAP flux.

Prints totals only: no light curve is plotted or measured, so the judging set stays unseen. Usage: python tools/own_ranker/fresh_verify.py
"""
import fresh_select as fs  # sets the import paths
import numpy as np
import pandas as pd
from astropy.io import fits

plan, stars = pd.read_csv(fs.OUT / "files_index.csv"), pd.read_csv(fs.HERE / "fresh_stars.csv")
bad = []
for r in plan.itertuples():
    f = fs.OUT / r.relpath
    try:
        assert f.stat().st_size == r.size_bytes, "size"
        with fits.open(f, memmap=False) as h:
            assert int(h[0].header["TICID"]) == r.tic and int(h[0].header["SECTOR"]) == r.sector, "star or sector"
            for c in ("SAP_FLUX", "PDCSAP_FLUX"):
                assert np.isfinite(h[1].data[c]).sum() > 100, f"{c} nearly empty"
    except Exception as e:  # noqa: BLE001 - report every kind of problem
        bad.append((r.tic, r.sector, str(e)))
full = pd.read_csv(fs.OUT / "files_plan.csv")
n_full, n_have = full.groupby("tic").size(), plan.groupby("tic").size()
print("stars with only some of their files:", int((n_have != n_full.loc[n_have.index]).sum()), "| still waiting:", stars[~stars.tic.isin(plan.tic)].groupby("set").size().to_dict())
used = fs.excluded_tics()
dev, judge = (set(stars.tic[stars.set == s]) for s in ("dev", "judge"))
print(f"{len(plan)} files, {plan.size_bytes.sum() / 1e9:.2f} GB, {plan.tic.nunique()} stars; dev {len(dev)}, judge {len(judge)}, in both {len(dev & judge)}")
print("leftover .part files", len(list(fs.OUT.rglob("*.part"))), "| already used", stars.tic.isin(used).sum())
print("problems:", len(bad), pd.Series([b[2] for b in bad], dtype=object).value_counts().to_dict(), bad[:10])
