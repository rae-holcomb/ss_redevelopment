"""P126 (env ss_arm64): share of a star's light in 1-pixel and 3x3 apertures for the 0.8-pixel Gaussian and the TGLC star images fitted in P109/P112,
and the measured 1-pixel / 3x3 flux ratio of the pilot's uncrowded quiet stars. -> ../data/psf_apertures.csv, ../data/observed_ratio.csv, ../data/psf_grids.npz"""
import csv
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve()
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "claude_files"))
import pixel_injection as P  # noqa: E402

DATA = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data")
OUT = HERE.parents[1] / "data"
files = {re.sub(r".*tglc/(\d+)/none/s0*(\d+)/.*", r"\1 S\2", str(p)): p for p in sorted((DATA / "p112/pilot/tglc").glob("*/none/*/epsf/**/*.npz"))}
files |= {f"P109 S{p.parts[-4].split('_s')[1]}": p for p in sorted((DATA / "p109").glob("tglc_s*/epsf/**/*.npz"))}
psfs = {"gaussian 0.8": P.GaussianPSF()} | {k: P.GridPSF.from_tglc(p) for k, p in files.items()}


def shares(psf, dr, dc):
    im = psf((15, 15), 7 + dr, 7 + dc)
    return im[7, 7], im[6:9, 6:9].sum()


rows, off = [], (np.arange(10) - 4.5) / 10  # star positions across the central pixel
for name, psf in psfs.items():
    s = np.array([shares(psf, a, b) for a in off for b in off])
    im = psf((15, 15), 7, 7)
    yx = np.indices(im.shape) - 7
    rows.append(dict(psf=name, centred_1px=shares(psf, 0, 0)[0], centred_3x3=shares(psf, 0, 0)[1], mean_1px=s[:, 0].mean(), min_1px=s[:, 0].min(), max_1px=s[:, 0].max(),
                     mean_3x3=s[:, 1].mean(), min_3x3=s[:, 1].min(), max_3x3=s[:, 1].max(), centroid_row=(im * yx[0]).sum(), centroid_col=(im * yx[1]).sum(),
                     most_negative=im.min()))
obs = []
for r in csv.DictReader(open(ROOT / "datasets/proposed/p112_pilot_stars.csv")):
    if r["group"] != "quiet" or float(r["nb_frac"]) > 0.05:
        continue
    for s in map(int, r["sectors"].split()):
        with np.load(DATA / "p112/pilot/unpopular" / r["tic"] / f"s{s:04d}_none.npz") as z:
            row, col, f1, f3 = float(z["row"]), float(z["col"]), float(np.nanmedian(z["raw1"])), float(np.nanmedian(z["raw3"]))
        d = row - round(row), col - round(col)
        pred = {k: shares(p, *d) for k, p in psfs.items()}
        t = np.array([v for k, v in pred.items() if k != "gaussian 0.8"])
        g = pred["gaussian 0.8"]
        obs.append(dict(tic=r["tic"], sector=s, camera=r["camera_ccd"].split()[r["sectors"].split().index(str(s))], nb_frac=r["nb_frac"], d_row=d[0], d_col=d[1],
                        observed_ratio=f1 / f3, gaussian_ratio=g[0] / g[1], tglc_ratio=np.median(t[:, 0] / t[:, 1]),
                        observed_3x3_share=f3 / P.star_flux(float(r["Tmag"]), P.PILOT_TMAG10_E_PER_S), observed_1px_share=f1 / P.star_flux(float(r["Tmag"]), P.PILOT_TMAG10_E_PER_S), gaussian_1px=g[0], gaussian_3x3=g[1],
                        tglc_1px=np.median(t[:, 0]), tglc_3x3=np.median(t[:, 1])))
for name, R in (("psf_apertures.csv", rows), ("observed_ratio.csv", obs)):
    with open(OUT / name, "w", newline="") as f:
        w = csv.DictWriter(f, R[0].keys())
        w.writeheader()
        w.writerows([{k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()} for r in R])
np.savez_compressed(OUT / "psf_grids.npz", **{k.replace(" ", "_"): v.grid / v.grid.sum() for k, v in psfs.items() if k in files})
for r in rows:
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})
o = {k: np.array([x[k] for x in obs], float) for k in obs[0] if k not in ("tic", "camera")}
print(len(obs), "star-sectors; median observed/predicted ratio: gaussian", np.median(o["observed_ratio"] / o["gaussian_ratio"]), "tglc", np.median(o["observed_ratio"] / o["tglc_ratio"]))
for k in ("1px", "3x3"):
    for m in ("gaussian", "tglc"):
        q = o[f"observed_{k}_share"] / o[f"{m}_{k}"]
        print(k, m, "observed/predicted flux: median", np.median(q), "16-84%", np.percentile(q, [16, 84]))
for m in ("gaussian", "tglc"):
    q = o["observed_ratio"] / o[f"{m}_ratio"]
    print(m, "1px/3x3 ratio, observed/predicted: median", np.median(q), "16-84%", np.percentile(q, [16, 84]))
for sigma in np.arange(0.5, 0.86, 0.05):
    q = o["observed_ratio"] / np.array([np.divide(*shares(P.GaussianPSF(sigma), a, b)) for a, b in zip(o["d_row"], o["d_col"])])
    q3 = o["observed_3x3_share"] / np.array([shares(P.GaussianPSF(sigma), a, b)[1] for a, b in zip(o["d_row"], o["d_col"])])
    print("gaussian", round(sigma, 2), "ratio: median", round(np.median(q), 3), "16-84%", np.percentile(q, [16, 84]).round(3), "| 3x3 flux: median", round(np.median(q3), 3))
