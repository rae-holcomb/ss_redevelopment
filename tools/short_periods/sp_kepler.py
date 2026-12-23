"""Is the short TESS wave also in the Kepler light curve of the same star? (P164; the 10 wrong development stars, files of P174)

Usage: python tools/short_periods/sp_kepler.py    -> runs/p164/kepler.csv
Kepler's pixels are 4 arcsec wide, TESS's 21, so light from a neighbour should vanish. Same measurement in both: 27-day pieces, slow variation removed, both fluxes.
"""
import sys

import sp_measure as me  # pins BLAS threads before numpy
import numpy as np
import pandas as pd
from astropy.io import fits

KEP = me.MAIN / "data" / "p174" / "kepler"
SPAN = 27.0


def pieces(tic: int) -> list:
    i = pd.read_csv(KEP / "files_index.csv")
    out = []
    for rel in sorted(i[i.tic == tic].relpath):
        if not (KEP / rel).exists():
            continue
        with fits.open(KEP / rel) as h:
            d, share = h[1].data, h[1].header.get("CROWDSAP") or 1.0
            t, sap, pdc = (np.asarray(d[c], float) for c in ("TIME", "SAP_FLUX", "PDCSAP_FLUX"))
            ok = np.isfinite(t) & np.isfinite(sap) & np.isfinite(pdc) & (d["SAP_QUALITY"] == 0)
        t, sap, pdc = t[ok], sap[ok], pdc[ok]
        while len(t):
            k = t < t[0] + SPAN
            if t[k][-1] - t[0] > 20:
                s = dict(t=t[k], sap=(sap[k] / np.median(sap[k]) - 1) / share, pdcsap=pdc[k] / np.median(pdc[k]) - 1)
                good = np.ones(k.sum(), bool)
                for c in ("sap", "pdcsap"):
                    r = s[c] - pd.Series(s[c]).rolling(9, center=True, min_periods=1).median().to_numpy()
                    good &= np.abs(r) < 6 * 1.4826 * np.median(np.abs(r)) + 1e-12
                out.append({c: v[good] for c, v in s.items()})
            t, sap, pdc = t[~k], sap[~k], pdc[~k]
    return me.prepare(out)


def compare(tic: int, P: float) -> dict:
    """P: the TESS period. The Kepler peak is the highest within 0.5/27 cycles per day of it."""
    S = pieces(tic)
    fr = np.arange(1 / P - 0.5 / SPAN, 1 / P + 0.5 / SPAN, 1 / SPAN / 40)
    f = fr[me.power(S, "pdcsap", fr)[0].argmax()]
    size, _ = me.wave_size(S, "pdcsap", 1 / f)
    wide = np.arange(1 / P - 1, 1 / P + 1, 1 / SPAN / 5)
    a = np.sqrt(me.power(S, "pdcsap", wide)[0])
    f0, keep, chance = me.coherent(S, "pdcsap", f)
    return dict(tic=tic, n_pieces=len(S), P_kepler=1 / f, size_kepler=size, snr_kepler=float(np.sqrt(me.power(S, "pdcsap", np.array([f]))[0][0]) / np.median(a)), steady_kepler=keep, steady_kepler_by_chance=chance, P_kepler_steady=1 / f0)


if __name__ == "__main__":
    s = pd.read_csv(me.RUN / "stars.csv").merge(pd.read_csv(me.RUN / "measures.csv"), on="star_id")
    have = set(pd.read_csv(KEP / "files_index.csv").tic)
    r = pd.DataFrame([compare(x.tic, x.P_fit) for x in s[s.tic.isin(have)].itertuples()])
    r = r.merge(s[["tic", "P_fit", "size_pdcsap", "size_sap"]], on="tic")
    r["ratio"] = r.size_kepler / r.size_pdcsap
    r["in_kepler"] = np.select([r.ratio < 0.2, r.ratio >= 0.5], ["gone", "stays"], "unclear")
    r.to_csv(me.RUN / "kepler.csv", index=False, float_format="%.6g")
    print(r.round(4).to_string())
