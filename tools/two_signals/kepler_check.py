"""Is the second signal found with TESS also in the Kepler light curve, and as strong? (P174; rules in PROTOCOL.md, "Kepler check")

Usage: python tools/two_signals/kepler_check.py [--n-workers 6]   -> runs/p174/kepler_check.csv and kepler_chance.csv
"""
import argparse
from concurrent.futures import ProcessPoolExecutor

import search as s  # pins BLAS before numpy
import numpy as np
import pandas as pd
from astropy.io import fits

import determinism
from grade import CLEAR, isolation
from kepler_fetch import OUT, stars
from tess_lc import _regrid_mean

SPAN = 27.0  # days per piece


def verdict(isolation_, ratio_) -> str:
    if ratio_ < 0.2:
        return "gone"
    return "stays" if isolation_ >= CLEAR and ratio_ >= 0.5 else "unclear"


def chance_period(p, p1, p2) -> bool:
    """May another star's second period p be used to measure how often this star passes by chance?"""
    return s.period_class(p, p1, span=SPAN) == "separate" and all(abs(1 / p - 1 / q) > 2 / SPAN for q in (p2, 2 * p2))


def pieces(files, flux) -> list:
    """(t, relative flux - 1) of 27-day pieces of every quarter, 30-min grid; SAP corrected for the light of neighbours as in TESS."""
    out = []
    for f in files:
        with fits.open(f) as h:
            d, share = h[1].data, h[1].header.get("CROWDSAP", 1.0)
            y = np.asarray(d["PDCSAP_FLUX" if flux == "pdcsap" else "SAP_FLUX"], float)
            t = np.asarray(d["TIME"], float)
            ok = np.isfinite(t) & np.isfinite(y) & (d["SAP_QUALITY"] == 0)
        t, y = t[ok], y[ok]
        while len(t):
            i = t < t[0] + SPAN
            a, b, t, y = t[i], y[i], t[~i], y[~i]
            if a[-1] - a[0] < 20:
                continue
            g, v = _regrid_mean(a, b / np.median(b) - 1, 1800)
            k = np.isfinite(v)
            if k.sum() > 200:
                out.append((g[k] - g[k][0], v[k] / (share if flux == "sap" else 1.0)))
    return out


def peak(S, p):
    """(period, isolation) of the highest share within 0.5/27 cycles per day of p."""
    w = np.flatnonzero(np.abs(s.FREQ - 1 / p) <= 0.5 / SPAN)
    q = float(s.PER[w[S[w].argmax()]])
    return q, isolation(S, s.PER, q, SPAN)


def main_isolation(x, p1):
    """Can the test find a signal we know is there? Isolation of the main period itself (nothing removed), at the period measured with TESS."""
    return peak(s.share(*s.spectra(x, [])), p1)[1] if p1 <= 12 else np.nan


def one(job):
    r, others = job
    fl = "pdcsap" if r["pdcsap_separate"] else "sap"
    x = pieces(r["files"], fl)
    p1 = s.refine(x, r["p1"])
    S = s.share(*s.spectra(x, [p1]))
    p, iso = peak(S, r["p2"])
    xt = s.load(r["path"], fl)
    p1t = s.refine(xt, r["p1"])
    at, ak = s.amplitude(xt, r["p2"], [p1t]), s.amplitude(x, p, [p1])
    row = dict(tic=r["tic"], KIC=r["KIC"], flux=fl, n_pieces=len(x), p1_tess=p1t, p1_kepler=p1, p2_tess=r["p2"], p2_kepler=p, isolation_kepler=iso,
               amp2_tess=at, amp2_kepler=ak, ratio=ak / at, verdict=verdict(iso, ak / at),
               isolation1_tess=main_isolation(xt, p1t), isolation1_kepler=main_isolation(x, p1t),
               amp1_tess=s.amplitude(xt, p1t, []), amp1_kepler=s.amplitude(x, p1, []))
    ch = [dict(tic=r["tic"], p=q, isolation=peak(S, q)[1]) for q in others if chance_period(q, p1, r["p2"])]
    return row, ch


def jobs():
    h = stars().merge(s.rotators()[["tic", "path"]], on="tic", validate="1:1")
    ix = pd.read_csv(OUT / "files_index.csv")
    h["files"] = [[str(OUT / f) for f in ix[ix.tic == t].relpath] for t in h.tic]
    # hints.csv keeps the published main period; stars() keeps the measured second one
    return [(r, [q for t, q in zip(h.tic, h.p2) if t != r["tic"]]) for r in h.to_dict("records")]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-workers", type=int, default=6)
    a = ap.parse_args()
    with ProcessPoolExecutor(a.n_workers, initializer=determinism.init_worker) as ex:
        res = list(ex.map(one, jobs()))
    d = pd.DataFrame([r for r, _ in res])
    c = pd.DataFrame([x for _, ch in res for x in ch])
    c["present"] = c.isolation >= CLEAR
    d.to_csv(s.RUN / "kepler_check.csv", index=False, float_format="%.6g")
    c.to_csv(s.RUN / "kepler_chance.csv", index=False, float_format="%.6g")
    print(len(d), "stars; present by chance:", int(c.present.sum()), "of", len(c))
