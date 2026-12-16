"""P102: calibrate noise_pool.persistent_periodicity on the T20 SMARTS noise stacks (diagnostic use only).

Positives: the 34 `periodic_low_amplitude` sources (coherent ~300 ppm, 0.1-2.2 d) that T20's first `periodic` cut missed,
and the other 206 periodic sources. Negatives: the 1,479 `quiet` sources. Each year-long stack (median of ~80 SMARTS files
of that noise source, 30 min) is cut into 27.4-d "sectors"; we run the detector on (a) 3 sectors (S1, S5, S9) and (b) one
sector split in halves, and record the joint S/N (second-largest segment S/N at one frequency) so thresholds can be scanned. Reads the drive (1 process).
Writes data/periodicity_calibration.csv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "claude_files"))
import noise_pool as npl  # noqa: E402

STACK = Path("/Volumes/Data_Vault/smarts_data/extracted/galaxy_stack/fits")
SRC = REPO / "reports/2026-10-21_t20-noise-sources-phase2/data/sources.csv"
SECTOR = 27.4


def load(galaxy: int):
    d = fits.getdata(STACK / f"{galaxy:04d}_all.fits", 1)
    t, g = np.asarray(d["time"], float), np.asarray(d["flux"], float)
    ok = np.isfinite(g) & (np.abs(g - 1) < 0.1)
    return t[ok], g[ok] - 1


def main():
    if not STACK.exists():
        sys.exit("plug in the Data_Vault drive")
    s = pd.read_csv(SRC)
    s = s[s.classification.isin(["quiet", "periodic_low_amplitude", "contamination_known_variable",
                                 "contamination_candidate_crowded", "source_specific_unexplained"])]
    rows = []
    for k, r in enumerate(s.itertuples()):
        t, y = load(int(r.galaxy))
        t = t - t.min()
        secs = [(t[(t >= a) & (t < a + SECTOR)], y[(t >= a) & (t < a + SECTOR)]) for a in (0, 4 * SECTOR, 8 * SECTOR)]
        secs = [(a, b) for a, b in secs if a.size > 200]
        rec = dict(galaxy=r.galaxy, tic=r.tic, classification=r.classification, P_ref_t20=r.P_ref,
                   amp_t20=r.amp1_ppm_all)
        for tag, segs in (("multi", secs), ("single", npl.star_segments(*secs[0]) if secs else [])):
            r2 = npl.persistent_periodicity(segs, snr_min=np.inf)
            for key in ("P_persist", "snr_persist", "amp_persist", "P_ref", "snr_ref", "amp_ref"):
                rec[f"{tag}_{key}"] = r2[key]
        rows.append(rec)
        if k % 200 == 0:
            print(k, flush=True)
    pd.DataFrame(rows).to_csv(HERE / "data/periodicity_calibration.csv", index=False)


if __name__ == "__main__":
    main()
