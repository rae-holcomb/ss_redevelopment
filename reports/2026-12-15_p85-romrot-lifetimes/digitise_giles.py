"""Digitise Giles, Collier Cameron & Haywood 2017, Fig. 5 (lower panels: tau_AR vs Teff, 10-d and 20-d samples) by marker colour.

Input: the figure PNG from the arXiv HTML rendering (ar5iv.labs.arxiv.org/html/1707.08583/assets/four_plot_RMS_tau_Teff.png,
1184 x 1081 px; not committed). Markers are found as connected blobs of each type's colour (M red, K green, G blue, F
magenta); a blob larger than the type's median marker counts as round(area / median) overlapping markers. Overlaps
hide markers (we find ~60% of the 913 + 861 fitted stars), so the percentiles are approximate. Axis: tau_AR 0-450 d
linear between pixel rows 960 and 533 (the panel frame). Writes data/giles_fig5_digitised.csv.

    /opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-15_p85-romrot-lifetimes/digitise_giles.py <png>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from scipy import ndimage

im = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int)
COLOURS = {"M": (255, 0, 0), "K": (0, 128, 0), "G": (0, 0, 255), "F": (191, 0, 191)}
PANELS = {10: (90, 583), 20: (655, 1148)}
Y0, Y450 = 960, 533
rows = []
for p, (xa, xb) in PANELS.items():
    for st, c in COLOURS.items():
        m = np.abs(im[Y450 + 1:Y0, xa:xb] - np.array(c)).sum(axis=2) < 60
        lab, n = ndimage.label(m)
        idx = range(1, n + 1)
        area = np.array(ndimage.sum(m, lab, idx))
        cy = np.array([q[0] for q in ndimage.center_of_mass(m, lab, idx)])
        keep = area >= 3
        area, cy = area[keep], cy[keep]
        w = np.maximum(1, np.round(area / np.median(area)))
        tau = (Y0 - (cy + Y450 + 1)) / (Y0 - Y450) * 450
        o = np.argsort(tau)
        cw = np.cumsum(w[o]) / w.sum()
        q = {f"tau_p{int(100 * x)}": float(tau[o][np.searchsorted(cw, x)]) for x in (0.05, 0.16, 0.5, 0.84, 0.95)}
        rows.append(dict(sample_P_days=p, stype=st, n_markers_found=int(w.sum()), **q))
df = pd.DataFrame(rows)
for c in [c for c in df if c.startswith("tau_p")]:
    df[c.replace("tau_", "rot_")] = df[c] / df["sample_P_days"]
out = Path(__file__).resolve().parent / "data" / "giles_fig5_digitised.csv"
df.round(2).to_csv(out, index=False)
print(df.round(2).to_string())
