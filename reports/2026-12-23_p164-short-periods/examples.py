"""Folded light curves of typical cases -> data/folds.csv (needs the light curves in the main checkout and, for the quiet star, Data_Vault)."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools" / "short_periods"))
import sp_measure as me  # noqa: E402  pins BLAS threads before numpy
import sp_kepler as kp  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

CASES = {67785558: "right", 123313014: "near", 407002580: "far", 273499255: "far2", 270614909: "rrlyr", 440694910: "second", 121598941: "background", 440063478: "giant", 120253373: "unknown"}
N = 30


def fold(S, key, P, epoch, shift_by=None):
    """Median of the cleaned points in 30 phase bins (%). Without an epoch every sector is lined up on the maximum of its own wave (that of `shift_by`)."""
    ph, y = [], []
    for s in S:
        v = {"sap": s["r_sap"], "pdcsap": s["r_pdcsap"]}.get(key)
        if v is None:  # minus the subtracted background, in the units of SAP
            b = -s["bkg"] / s["share"]
            v = b - s["q"] @ (s["q"].T @ b)
        t0 = epoch
        if t0 is None:
            X = me.waves(s["t"], 1 / P, 1)
            a, b = np.linalg.lstsq(X, s["r_" + (shift_by or key)], rcond=1e-8)[0]
            t0 = (np.arctan2(a, b) / (2 * np.pi) - 0.5) * P  # the maximum lands at phase 0.5
        ph.append(((s["t"] - t0) / P) % 1)
        y.append(100 * v)
    ph, y = np.concatenate(ph), np.concatenate(y)
    b = np.floor(ph * N).astype(int)
    return pd.DataFrame(dict(phase=(np.arange(N) + 0.5) / N, y=[np.median(y[b == i]) for i in range(N)], err=[1.25 * 1.4826 * np.median(np.abs(y[b == i] - np.median(y[b == i]))) / np.sqrt((b == i).sum()) for i in range(N)]))


if __name__ == "__main__":
    d = pd.read_csv(HERE / "data" / "per_star.csv").set_index("tic")
    e = pd.read_csv(me.RUN / "eclipse_times.csv")
    out = []
    for tic, case in CASES.items():
        r = d.loc[tic]
        S = me.prepare([me.read(p) for p in me.files(tic, r["sample"])])
        P, epoch = r.P_fit, None
        if case in ("near", "far", "far2", "unknown"):  # fold on the neighbour's orbit, eclipse at phase 0
            x = e[(e.star_id == r.star_id) & e.catalogue.eq(r.epoch_from)].iloc[0]
            P, epoch = x.P_orb, x.day - (x.cycles + x.late) * x.P_orb / 2
        for key in ("sap", "pdcsap", "minus background"):
            out.append(fold(S, key, P, epoch, "sap").assign(tic=tic, case=case, curve=key, P=P))
        if isinstance(r.in_kepler, str):
            K = kp.pieces(tic)
            for s in K:
                s["t"] = s["t"] + 2454833 - 2457000 if epoch is not None else s["t"]  # Kepler's clock to TESS's
            out.append(fold(K, "pdcsap", P, epoch).assign(tic=tic, case=case, curve="Kepler", P=P))
    pd.concat(out).to_csv(HERE / "data" / "folds.csv", index=False, float_format="%.5g")
