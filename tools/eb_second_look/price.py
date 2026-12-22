#!/usr/bin/env python3
"""P135: size of the light-curve download for datasets/proposed/p135_periodic_vars.csv, and figures of the sample. No light curve is fetched.

SPOC files hold SAP and PDCSAP flux; QLP is used only for stars without SPOC (the validation set's rule). Star files already on this machine or on the
drive are counted from the existing files_index.csv lists, not re-downloaded. Writes the download plan to <main>/data/p114/files_plan.csv.
"""
from __future__ import annotations

import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
MAIN = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data")
HAVE = [Path("/Volumes/Data_Vault") / d for d in ("tess_validation", "p102_quiet_noise", "p102_quiet_pilot", "p113_spoc_topup")] + [MAIN / "p103" / "tess"]
COL = {"EB_unequal": "#4269d0", "EB_near_equal": "#efb118", "EB_contact": "#ff725c", "pulsator": "#6cc5b0"}
NAME = {"EB_unequal": "EB, unequal eclipses", "EB_near_equal": "EB, near-equal eclipses", "EB_contact": "EB, contact / ellipsoidal", "pulsator": "pulsator"}


def true_size(uri: str) -> int:
    """Size in bytes from the headers of a MAST file (nothing is downloaded); 0 if MAST has no such file."""
    for k in range(4):
        try:
            r = urllib.request.Request("https://mast.stsci.edu/api/v0.1/Download/file?uri=" + uri, method="HEAD", headers={"User-Agent": "ss-redevelopment/0.1"})
            with urllib.request.urlopen(r, timeout=30) as h:
                return int(h.headers["Content-Length"])
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return 0
        except OSError:
            pass
        time.sleep(2 * (k + 1))
    raise RuntimeError(f"no answer from MAST for {uri}")


def main(out: str) -> None:
    s = pd.read_csv(REPO / "datasets" / "proposed" / "p135_periodic_vars.csv")
    f = pd.read_csv(MAIN / "p114" / "files_plan_all.csv")
    f = f.merge(s[["tic", "product", "split", "cls", "label_period"]], on=["tic", "product"]).sort_values(["tic", "sector"])
    # MAST file sizes depend almost only on product and sector: use the median of files already downloaded for other samples
    ref = pd.concat([pd.read_csv(r / "files_index.csv", usecols=["product", "sector", "size_bytes"]) for r in HAVE[:2]])
    med = ref.groupby(["product", "sector"]).size_bytes.median().rename("size_bytes").reset_index()
    f = f.drop(columns="size_bytes", errors="ignore").merge(med, on=["product", "sector"], how="left")
    print("files in sectors without a reference size (given the largest median):", f.size_bytes.isna().sum())
    f["size_bytes"] = f.size_bytes.fillna(f["product"].map(med.groupby("product").size_bytes.max())).astype(int)
    f = f.sort_values(["tic", "sector"]).reset_index(drop=True)
    # check that the light curve really exists where MAST only named the pixel file, and test the size estimate on 60 other files
    tp = f.index[f.from_tp == True]  # noqa: E712
    probe = f.index.difference(tp).to_series().sample(60, random_state=0).index
    with ThreadPoolExecutor(3) as ex:
        real = pd.Series(list(ex.map(true_size, f.data_uri[tp.union(probe)])), index=tp.union(probe))
    print(f"files named after a pixel file: {len(tp)}, missing at MAST: {(real[tp] == 0).sum()}; 60 random others missing: {(real[probe] == 0).sum()}; "
          f"true / estimated size of the 60: {real[probe].sum() / f.size_bytes[probe].sum():.3f}")
    f.loc[real.index, "size_bytes"] = real
    f = f[f.size_bytes > 0]
    f["have"] = [any((d / r).exists() for d in HAVE) for r in f.relpath]
    f.to_csv(MAIN / "p114" / "files_plan.csv", index=False)
    for name, g in (("all sectors", f), ("at most 13 sectors", f.groupby("tic").head(13)), ("at most 6 sectors", f.groupby("tic").head(6))):
        n = g[~g.have]
        print(f"{name}: {len(g)} files, {g.size_bytes.sum() / 1e9:.2f} GB; on disk {g.have.sum()}; to fetch {len(n)} files, {n.size_bytes.sum() / 1e9:.2f} GB, "
              f"stars {g.tic.nunique()}", n.groupby("product").agg(files=("tic", "size"), GB=("size_bytes", lambda x: round(x.sum() / 1e9, 2))).to_dict())
    print(s.n_sectors.describe().to_string())
    s["grp"] = s.cls.where(s.cls.str.startswith("EB_"), "pulsator")
    fig, ax = plt.subplots(2, 2, figsize=(11, 7.5))
    pb = np.geomspace(0.1, 110, 22)
    order = list(COL)
    ax[0, 0].hist([s.label_period[s.grp == g] for g in order], bins=pb, stacked=True, color=[COL[g] for g in order], label=[NAME[g] for g in order])
    ax[0, 0].set(xscale="log", xlabel="label period (d)", ylabel="stars")
    ax[0, 0].legend(fontsize=8)
    ax[0, 1].hist([s.Tmag[s.grp == g] for g in order], bins=np.arange(4, 17), stacked=True, color=[COL[g] for g in order])
    ax[0, 1].set(xlabel="Tmag", ylabel="stars")
    for g in order[:3]:
        for sp, mk in (("tune", "o"), ("judge", "^")):
            d = s[(s.grp == g) & (s.split == sp)]
            ax[1, 0].scatter(d.p_orb, d.depth1.clip(1e-3, 1), s=16, marker=mk, color=COL[g], alpha=0.8, label=f"{NAME[g]}, {sp}")
    ax[1, 0].set(xscale="log", yscale="log", xlabel="orbital period (d)", ylabel="catalogue eclipse depth (fraction, clipped to 0.001-1)")
    ax[1, 0].legend(fontsize=6.5, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3)
    ax[1, 1].scatter(s.n_sectors, s.contratio.clip(1e-3, None), s=14, c=[COL[g] for g in s.grp])
    ax[1, 1].set(yscale="log", xlabel="sectors with a light curve", ylabel="contamination ratio (TIC; floor 0.001)")
    ax[1, 1].axhline(0.2, color="0.5", ls=":")
    fig.tight_layout()
    fig.savefig(Path(out) / "sample.png", dpi=130)


if __name__ == "__main__":
    main(sys.argv[1])
