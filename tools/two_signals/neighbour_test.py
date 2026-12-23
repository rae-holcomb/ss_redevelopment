"""Is the second period really the neighbour's? (P174; PROTOCOL.md, "Neighbour test", tests A-D)

Usage: python tools/two_signals/neighbour_test.py   -> runs/p174/neighbours.csv
"""
import pickle
from concurrent.futures import ProcessPoolExecutor

import search as s  # pins BLAS before numpy
import numpy as np
import pandas as pd
from astropy.io import fits

import determinism
from grade import CLEAR, isolation
from neighbour_fetch import OUT
from tess_lc import _regrid_mean

N = 1000


def bonus_pieces(f) -> list:
    """27-day pieces (8 d or longer) of every quarter of a Kepler Bonus light curve, PSF flux."""
    with fits.open(f) as h:
        d = h["LIGHTCURVE_STITCHED"].data
        t, y, q = (np.asarray(d[c], float) for c in ("TIME", "FLUX", "QUARTER"))
        ok = np.isfinite(t) & np.isfinite(y) & (d["SAP_QUALITY"] == 0)
    out = []
    for k in np.unique(q[ok]):
        a, b = t[ok & (q == k)], y[ok & (q == k)]
        while len(a):
            i = a < a[0] + 27
            u, v, a, b = a[i], b[i], a[~i], b[~i]
            if u[-1] - u[0] >= 8 and np.median(v) > 0:
                g, w = _regrid_mean(u, v / np.median(v) - 1, 1800)
                m = np.isfinite(w)
                if m.sum() > 200:
                    out.append((g[m] - g[m][0], w[m]))
    return out


def sines(t, periods):
    w = 2 * np.pi * np.outer(t, 1 / np.asarray(periods))
    return np.c_[np.ones(len(t)), np.sin(w), np.cos(w)]


def gaia_fit(t, y, p, p2, rng):
    """(explained share, share of shuffles it beats, 5-95% range of the sine nearest p2)."""
    per = [p, p / 2]
    X = sines(t, per)
    H = X @ np.linalg.pinv(X)
    y = y / np.median(y) - 1

    def r2(v):
        v = v - v.mean()
        return 1 - np.sum((v - H @ v) ** 2) / np.sum(v**2)
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    j = int(np.argmin(np.abs(np.log(np.array(per) / p2))))
    base = r2(y)
    return base, float(np.mean([r2(rng.permutation(y)) < base for _ in range(N)])), 2 * np.sin(0.45 * np.pi) * float(np.hypot(b[1 + j], b[3 + j]))


def coherence(resid, freqs):
    """|sum of vectors| / sum of lengths over sectors, at each frequency; resid = [(absolute time, residual)]."""
    z = np.array([[np.sum(f * np.exp(-2j * np.pi * q * t)) / len(t) for q in freqs] for t, f in resid])
    return np.abs(z.sum(0)) / np.abs(z).sum(0)


def one(r):
    rng = np.random.default_rng(s.SEED)
    out = {k: r[k] for k in ("tic", "source_id", "sep", "G", "G_star", "table", "p_gaia", "p2")}
    m = min((0.5, 1, 2), key=lambda x: abs(np.log(x * r["p_gaia"] / r["p2"])))
    pn = m * r["p_gaia"]  # the neighbour's own value of the second period
    out["p2_neighbour"] = pn
    if isinstance(r["dataURI"], str):
        x = bonus_pieces(OUT / "lc" / r["dataURI"].split("/")[-1])
        if x:
            span = max(t[-1] for t, _ in x)
            S = s.share(*s.spectra(x, []))
            w = np.flatnonzero(np.abs(s.FREQ - 1 / r["p2"]) <= 0.5 / span)
            p = float(s.PER[w[S[w].argmax()]])
            out |= dict(kepler_pieces=len(x), kepler_longest=span, kepler_period=p, kepler_isolation=isolation(S, s.PER, p, span), kepler_amp=s.amplitude(x, p, []),
                        kepler_strongest=float(s.PER[S.argmax()]))
    g = pd.read_csv(OUT / "gaia" / f"{r['source_id']}.csv")
    g = g[g.g_transit_flux.notna() & ~g.variability_flag_g_reject.astype(str).str.lower().eq("true")]
    e, beat, amp = gaia_fit(g.g_transit_time.to_numpy(), g.g_transit_flux.to_numpy(), max(pn, r["p_gaia"]), pn, rng)
    out |= dict(gaia_n=len(g), gaia_share=e, gaia_beats=beat, gaia_amp=amp)
    fl = "pdcsap" if r["pdcsap_separate"] else "sap"
    d = sorted(pickle.load(open(r["path"], "rb"))[fl], key=lambda q: q["t"][0])
    p1 = s.refine(s.sectors({fl: d}, fl), r["p1"])
    res = []
    for q in d:
        t, f = _regrid_mean(q["t"], q["f"] / np.median(q["f"]) - 1, 1800)
        ok = np.isfinite(f)
        if ok.sum() > 200:
            t, f = t[ok], f[ok]
            b = s.basis(np.column_stack([s.slow_terms(t - t[0], 5.0), s.main_terms(t - t[0], p1)]))
            res.append((t, f - b @ (b.T @ f)))
    fr = 1 / pn + rng.uniform(-0.5, 0.5, N) / 27
    c = coherence(res, np.r_[1 / pn, fr])
    amp_t = s.amplitude(s.sectors({fl: d}, fl), pn, [p1])
    out |= dict(tess_sectors=len(res), tess_years=(res[-1][0][-1] - res[0][0][0]) / 365.25, coherence=c[0], coherence_beats=float(np.mean(c[1:] < c[0])), coherence_typical=float(np.median(c[1:])),
                tess_amp=amp_t, light_needed=amp_t / (amp * 10 ** (-0.4 * (r["G"] - r["G_star"]))))
    return out


if __name__ == "__main__":
    d = pd.read_csv(OUT / "list.csv").merge(s.rotators()[["tic", "path", "p1"]], on="tic").merge(pd.read_csv(s.RUN / "hints.csv")[["tic", "pdcsap_separate"]], on="tic")
    with ProcessPoolExecutor(6, initializer=determinism.init_worker) as ex:
        t = pd.DataFrame(list(ex.map(one, d.to_dict("records"))))
    t["A_found"] = np.where(t.kepler_isolation.notna(), t.kepler_isolation >= CLEAR, None)
    t["B_found"] = t.gaia_beats > 0.99
    t["C_same_clock"] = np.where(t.tess_sectors >= 3, t.coherence_beats > 0.99, None)
    t["D_bright_enough"] = t.light_needed <= 1
    t.to_csv(s.RUN / "neighbours.csv", index=False, float_format="%.8g")
    print(t.drop(columns=["source_id", "table"]).round(4).to_string())
    print({c: (int((t[c] == True).sum()), int(t[c].notna().sum())) for c in ("A_found", "B_found", "C_same_clock", "D_bright_enough")})  # noqa: E712
