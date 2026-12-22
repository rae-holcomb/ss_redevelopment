"""P126 (env ss_arm64): median 11x11-pixel images of the pilot's uncrowded quiet stars, from ~150 good cadences per star-sector. -> ../data/star_images.npz"""
import csv
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve()
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "claude_files"))
import pixel_injection as P  # noqa: E402

DATA = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p112/cutouts")
im, meta = [], []
for r in csv.DictReader(open(ROOT / "datasets/proposed/p112_pilot_stars.csv")):
    if r["group"] != "quiet" or float(r["nb_frac"]) > 0.05:
        continue
    for s in map(int, r["sectors"].split()):
        p, = (DATA / r["tic"]).glob(f"tess-s{s:04d}-*_astrocut.fits")
        with fits.open(p, memmap=True) as h:  # only the chosen rows are read
            d = h[1].data
            ok = np.flatnonzero((np.array(d["QUALITY"]) == 0) & np.isfinite(np.array(d["TIME"])))
            f = np.array(d["FLUX"][ok[np.linspace(0, ok.size - 1, 150).astype(int)]], float)
            k = h[1].columns.names.index("FLUX") + 1
            cut = P.Cutout(None, None, name=p.name, wcs_header=h[2].header.copy())
            corner, cam, ccd = (h[1].header[f"2CRV{k}P"], h[1].header[f"1CRV{k}P"]), h[0].header["CAMERA"], h[0].header["CCD"]
        row, col = cut.pixel_of(float(r["ra"]), float(r["dec"]))
        level = np.nanmedian(np.sort(f.reshape(len(f), -1), axis=1)[:, :300], axis=1)
        m = np.nanmedian(f - level[:, None, None], axis=0)
        a, b = int(round(row)) - 5, int(round(col)) - 5
        im.append(m[a:a + 11, b:b + 11])
        meta.append((int(r["tic"]), s, cam, ccd, corner[0] + a, corner[1] + b, row - a, col - b, float(r["Tmag"])))
np.savez_compressed(HERE.parents[1] / "data" / "star_images.npz", images=np.array(im, np.float32), meta=np.array(meta), columns="tic sector camera ccd corner_row corner_col row col tmag")
print(len(im), "images")
