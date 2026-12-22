"""P126 (env ss_arm64): how well each star image matches 43 real star-sectors (star_images.npz). Each model is fitted to the central 5x5 pixels with a free
brightness and constant, at the catalogue position and with the position free. -> ../data/prf_vs_stars.csv"""
import csv
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve()
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "claude_files"))
import pixel_injection as P  # noqa: E402

D = HERE.parents[1] / "data"
z, g = np.load(D / "star_images.npz"), np.load(D / "psf_grids.npz")
tglc = P.GridPSF(np.mean([g[k] for k in g.files], axis=0), 2, "mean of 15 TGLC")
box = (slice(3, 8), slice(3, 8))


def fit(psf, im, r, c):
    m = psf((11, 11), r, c)[box].ravel()
    A = np.column_stack([m, np.ones(25)])
    x, *_ = np.linalg.lstsq(A, im[box].ravel(), rcond=None)
    return np.sqrt(np.mean((A @ x - im[box].ravel()) ** 2)) / x[0], x[0]  # rms per pixel, as a share of the star's light


rows = []
for im, m in zip(z["images"].astype(float), z["meta"]):
    tic, s, cam, ccd, cr, cc, r, c, tmag = m
    prf = P.TessPRF(int(s), int(cam), int(ccd), (cr, cc)).at(r, c)
    turned = lambda a: P.GridPSF(a, 9)  # noqa: E731
    models = {"Gaussian 0.8": P.GaussianPSF(), "Gaussian 0.65": P.GaussianPSF(0.65), "TGLC mean": tglc, "TESS PRF": prf, "PRF rows flipped": turned(prf.grid[::-1]),
              "PRF columns flipped": turned(prf.grid[:, ::-1]), "PRF both flipped": turned(prf.grid[::-1, ::-1]), "PRF transposed": turned(prf.grid.T),
              "PRF shifted 44 columns": P.TessPRF(int(s), int(cam), int(ccd), (cr, cc - 44)).at(r, c)}
    i, j = int(round(r)), int(round(c))
    obs = im[i, j] / im[i - 1:i + 2, j - 1:j + 2].sum()
    for k, psf in models.items():
        e = psf((11, 11), r, c)
        o = minimize(lambda d: fit(psf, im, r + d[0], c + d[1])[0], [0.0, 0.0], method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-6, initial_simplex=[[0, 0], [0.15, 0], [0, 0.15]]))
        rows.append(dict(tic=int(tic), sector=int(s), camera=int(cam), ccd=int(ccd), model=k, rms=fit(psf, im, r, c)[0], rms_free=o.fun, d_row=o.x[0], d_col=o.x[1],
                         ratio=obs / (e[i, j] / e[i - 1:i + 2, j - 1:j + 2].sum()), share_1px=e[i, j], share_3x3=e[i - 1:i + 2, j - 1:j + 2].sum(),
                         flux_3x3=im[i - 1:i + 2, j - 1:j + 2].sum() / e[i - 1:i + 2, j - 1:j + 2].sum() / P.star_flux(tmag, P.PILOT_TMAG10_E_PER_S)))
with open(D / "prf_vs_stars.csv", "w", newline="") as f:
    w = csv.DictWriter(f, rows[0].keys())
    w.writeheader()
    w.writerows([{k: round(v, 5) if isinstance(v, float) else v for k, v in r.items()} for r in rows])
base = np.array([r["rms"] for r in rows if r["model"] == "TESS PRF"])
for k in models:
    q = [r for r in rows if r["model"] == k]
    a = lambda n: np.array([r[n] for r in q])  # noqa: E731
    print(f"{k:24s} rms% {100 * np.median(a('rms')):.2f}  free {100 * np.median(a('rms_free')):.2f} | PRF better in {int((base < a('rms')).sum())}/43 | centre/3x3 obs/pred {np.median(a('ratio')):.2f} "
          f"[{np.percentile(a('ratio'), 16):.2f}, {np.percentile(a('ratio'), 84):.2f}] | shift {np.median(a('d_row')):+.2f} {np.median(a('d_col')):+.2f} | flux {np.median(a('flux_3x3')):.2f}")
