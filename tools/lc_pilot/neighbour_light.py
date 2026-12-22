"""P123's check for the false-period stars: how much of the 3x3 aperture's light belongs to other stars? Writes data/neighbours.csv.

Every TIC star within 150 arcsec counts, weighted by the part of its light that the real TESS PRF puts into the aperture (first sector's detector position).
The old check added up all stars within 42 arcsec, unweighted, and missed bright ones further out. Catalogue queries only, plus one image header per star.
"""
from __future__ import annotations

import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import false_periods as FP  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

RADIUS, OLD = 150.0, 42.0


def one(s) -> dict:
    import pixel_injection as PI
    t = FP.S.K.asu_table("IV/39/tic82", "TIC,RAJ2000,DEJ2000,Disp,Tmag", **{"-c": f"{s.ra:.5f} {s.dec:+.5f}", "-c.rs": f"{RADIUS:.0f}"})
    if not len(t) or not (t.TIC == s.tic).any():
        raise RuntimeError(f"incomplete TIC cone for TIC {s.tic}: {len(t)} rows")
    t = t[t.Disp.fillna("").astype(str).str.strip() == ""].assign(Tmag=lambda x: pd.to_numeric(x.Tmag, errors="coerce")).dropna(subset=["Tmag"])
    t = t[t.TIC != s.tic]
    cut = PI.read_cutout(FP.FC.path_of(s.tic, int(s.sectors.split()[0]), 50))
    psf = PI.TessPRF.for_cutout(cut, root=FP.S.K.OUT.parents[1] / "tess_prf")
    r0, c0 = cut.pixel_of(s.ra, s.dec)
    i, j = int(round(r0)), int(round(c0))

    def caught(ra, dec):
        r, c = cut.pixel_of(ra, dec)
        return float(psf((50, 50), r, c)[i - 1:i + 2, j - 1:j + 2].sum())
    ratio = 10 ** (-0.4 * (t.Tmag.to_numpy(float) - s.Tmag))
    part = np.array([caught(a, d) for a, d in zip(t.RAJ2000.astype(float), t.DEJ2000.astype(float))]) / caught(s.ra, s.dec)
    sep = 3600 * np.hypot((t.RAJ2000.astype(float) - s.ra) * np.cos(np.radians(s.dec)), t.DEJ2000.astype(float) - s.dec).to_numpy()
    light = ratio * part
    k = int(np.argmax(light)) if len(t) else None
    return dict(tic=s.tic, n_neighbours=len(t), old_check=float(ratio[sep < OLD].sum()), foreign_over_own=float(light.sum()), foreign_beyond_42=float(light[sep >= OLD].sum()),
                worst_sep=np.nan if k is None else float(sep[k]), worst_dTmag=np.nan if k is None else float(t.Tmag.to_numpy(float)[k] - s.Tmag),
                brightest_beyond_42_dTmag=float(np.min(t.Tmag.to_numpy(float)[sep >= OLD] - s.Tmag, initial=99.0)))


def main() -> None:
    FP.FC.CUT = FP.BASE / "cutouts"
    m = pd.read_csv(FP.D / "stars.csv")
    ready = [s for s in m.itertuples() if FP.FC.path_of(s.tic, int(s.sectors.split()[0]), 50)]
    with ThreadPoolExecutor(3) as ex:
        n = pd.DataFrame(list(ex.map(one, ready)))
    n.to_csv(FP.D / "neighbours.csv", index=False, float_format="%.4g")
    print(len(n), "of", len(m), "stars;", (n.foreign_over_own > 1).sum(), "with more foreign than own light")
    print(n.describe().round(2).to_string())


if __name__ == "__main__":
    main()
