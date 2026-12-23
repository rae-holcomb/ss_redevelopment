"""Light-curve tests of every short period: refined period, steadiness, shape, further frequencies, centre of light, Kepler (P164; PROTOCOL.md).

Usage: python tools/short_periods/sp_measure.py [--n-workers 6]    -> runs/p164/measures.csv, offsets.csv (one row per star and sector)
"""
import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "claude_files"))
import determinism  # noqa: E402

determinism.pin_blas_threads()
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from astropy.io import fits  # noqa: E402

MAIN = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment")
RUN = MAIN / "runs" / "p164"
VAULT = Path("/Volumes/Data_Vault/p102_quiet_noise")  # read only, for the 7 quiet stars
CUT = 2.0  # d; slower variation is removed
PIX = 21.0  # arcsec


# ---------------------------------------------------------------- light curves
def files(tic: int, sample: str) -> list:
    root = MAIN / "data/p147" if sample == "known" else VAULT
    i = pd.read_csv(root / "files_index.csv")
    i = i[(i.tic == tic) & i["product"].eq("spoc") & i.status.isin(["done", "skipped"]) & i.relpath.str.endswith("lc.fits")]
    return [root / p for p in i.sort_values("sector").relpath]


def read(path) -> dict:
    """One sector on a 30-min grid of bins: time, both fluxes (relative - 1), centroid and pointing, aperture and WCS."""
    with fits.open(path) as h:
        d, hd, ap, ah = h[1].data, h[1].header, h[2].data.copy(), h[2].header.copy()
        x = {k: np.asarray(d[c], float) for k, c in dict(t="TIME", sap="SAP_FLUX", pdcsap="PDCSAP_FLUX", bkg="SAP_BKG", cx="MOM_CENTR1", cy="MOM_CENTR2", px="POS_CORR1", py="POS_CORR2").items()}
        ok = (d["QUALITY"] == 0) & np.all([np.isfinite(v) for v in x.values()], axis=0)
        sector, share = h[0].header["SECTOR"], hd["CROWDSAP"]
    x = {k: v[ok] for k, v in x.items()}
    b = np.floor((x["t"] - x["t"][0]) * 48).astype(int)
    n = np.bincount(b)
    x = {k: np.bincount(b, v)[n > 0] / n[n > 0] for k, v in x.items()}
    raw = np.median(x["sap"])
    for k in ("sap", "pdcsap", "bkg"):
        x[k] = x[k] / np.median(x[k] if k != "bkg" else raw) - (k != "bkg")
    x["sap"] = x["sap"] / share  # PDCSAP is already corrected for the neighbours' light
    keep = np.ones(len(x["t"]), bool)
    for k in ("sap", "pdcsap", "cx", "cy"):  # single bad points, against a running median
        r = x[k] - pd.Series(x[k]).rolling(9, center=True, min_periods=1).median().to_numpy()
        keep &= np.abs(r) < 6 * 1.4826 * np.median(np.abs(r)) + 1e-12
    return dict({k: v[keep] for k, v in x.items()}, sector=sector, share=share, ap=ap, ah=ah, path=str(path))


def slow(t, cut=CUT):
    T = t[-1] - t[0]
    return np.cos(np.pi * np.outer((t - t[0]) / T, np.arange(int(2 * T / cut) + 1)))


def clean(t, y, extra=None):
    """y without its slow variation (and without `extra` columns); also the basis that was removed."""
    A = slow(t) if extra is None else np.c_[slow(t), extra]
    u, s, _ = np.linalg.svd(A, full_matrices=False)
    q = u[:, s > 1e-8 * s[0]]
    return y - q @ (q.T @ y), q


def waves(t, freqs, n_harm=1):
    w = 2 * np.pi * np.outer(t, np.arange(1, n_harm + 1) * freqs)
    return np.c_[np.sin(w), np.cos(w)]


# ---------------------------------------------------------------- power
def ft(t, r, freqs):
    """Complex amplitude of a sine at every frequency (r is already free of slow variation)."""
    return 2 * np.exp(-2j * np.pi * np.outer(freqs, t)) @ r / len(t)


def power(S, flux, freqs):
    """Mean squared amplitude over sectors, weighted by their number of points: each sector has its own phase."""
    n = np.array([len(s["t"]) for s in S], float)
    a = np.array([ft(s["t"], s["r_" + flux], freqs) for s in S])
    return (n[:, None] * np.abs(a) ** 2).sum(0) / n.sum(), a, n


def coherent(S, flux, f0):
    """(frequency, share of the per-sector power that one phase for all sectors keeps, the same expected by chance) near f0."""
    T = max(s["t"][-1] for s in S) - min(s["t"][0] for s in S)
    fr = np.arange(f0 - 0.4 / 27, f0 + 0.4 / 27, 1 / T / 6)
    n = np.array([len(s["t"]) for s in S], float)
    a = np.array([ft(s["t"], s["r_" + flux], fr) for s in S])
    c = np.abs((n[:, None] * a).sum(0)) ** 2 / n.sum() ** 2
    k = int(c.argmax())
    p = (n * np.abs(a[:, k]) ** 2).sum() / n.sum()
    rng = np.random.default_rng(164)  # phases drawn at random: how high does the best frequency get anyway?
    ph = np.exp(2j * np.pi * rng.random((200, len(S), 1)))
    by_chance = [(np.abs((n[:, None] * a * q).sum(0)) ** 2 / n.sum() ** 2).max() / p for q in ph]
    return fr[k], c[k] / p, float(np.percentile(by_chance, 95))


def wave_size(S, flux, P, n_harm=2):
    """5-95% range of the fitted wave, root mean square over sectors, and per sector."""
    out = []
    for s in S:
        X = waves(s["t"], 1 / P, n_harm)
        R = X - s["q"] @ (s["q"].T @ X)
        out.append(np.subtract(*np.percentile(X @ np.linalg.lstsq(R, s["r_" + flux], rcond=1e-8)[0], [95, 5])))
    return float(np.sqrt(np.mean(np.square(out)))), out


def further(S, flux, P, n_max=6):
    """Separate peaks between 0.1 and 1 d above four times the local median amplitude, after removing P (and P/2, 2P) with harmonics; strongest first."""
    fr = np.arange(1.0, 10.0, 1 / 27 / 5)
    S = [dict(s) for s in S]
    found, gone = [], [1 / P, 0.5 / P]

    def remove(f, m):
        for s in S:
            X = waves(s["t"], f, m)
            s["r_" + flux] = s["r_" + flux] - X @ np.linalg.lstsq(X, s["r_" + flux], rcond=1e-8)[0]
    remove(1 / P, 6)
    for _ in range(20):
        a = np.sqrt(power(S, flux, fr)[0])
        lev = pd.Series(a).rolling(271, center=True, min_periods=60).median().to_numpy()  # about 2 cycles per day
        k = int((a / lev).argmax())
        if a[k] < 4 * lev[k] or len(found) == n_max:
            break
        if all(min(abs(fr[k] - m * g) for m in range(1, 12)) > 1.5 / 27 for g in gone):
            found.append((fr[k], a[k], a[k] / lev[k]))
        gone.append(fr[k])
        remove(fr[k], 1)
    return found


# ---------------------------------------------------------------- centre of light
def sky(ah, x, y):
    """Sky offsets (arcsec, east and north of the star) of a position in aperture pixels, counted from 0."""
    dx, dy = x + 1 - ah["CRPIX1"], y + 1 - ah["CRPIX2"]
    c1, c2 = ah["CDELT1"], ah["CDELT2"]
    e = c1 * (ah["PC1_1"] * dx + ah["PC1_2"] * dy)
    n = c2 * (ah["PC2_1"] * dx + ah["PC2_2"] * dy)
    cd = np.cos(np.radians(ah["DEC_OBJ"]))
    return 3600 * (e + (ah["CRVAL1"] - ah["RA_OBJ"]) * cd), 3600 * (n + ah["CRVAL2"] - ah["DEC_OBJ"])


def centre_shift(s, P, n_harm=2):
    """Where the wave's light sits: (east, north) in arcsec from the star, the error of each, and the raw pixel offset from the aperture's centre of light.

    In the aperture's own (raw) flux, dF/F * (x_source - x_centre) = dx. The wave comes from SAP with the crowding correction undone; the error is the scatter of the same fit at nearby periods."""
    t = s["t"]
    extra = np.c_[s["px"], s["py"]]
    _, q = clean(t, s["cx"], extra)
    res = {k: s[k] - q @ (q.T @ s[k]) for k in ("cx", "cy")}
    f = s["sap"] * s["share"]
    f = f - q @ (q.T @ f)

    def slope(p):
        X = waves(t, 1 / p, n_harm)
        X = X - q @ (q.T @ X)
        m = X @ np.linalg.lstsq(X, f, rcond=1e-8)[0]
        return m, m @ m

    m, mm = slope(P)
    if mm <= 0:
        return None
    d = np.array([m @ res["cx"] / mm, m @ res["cy"] / mm])
    # noise: the wave's own shape at 60 other periods and phases, the same size as the real one
    rng, bad = np.random.default_rng(1), []
    X0 = waves(t, 1 / P, n_harm)
    co = np.linalg.lstsq(X0 - q @ (q.T @ X0), f, rcond=1e-8)[0]
    for p in P * np.r_[np.linspace(0.80, 0.94, 30), np.linspace(1.07, 1.25, 30)]:
        X = waves(t + rng.random() * p, 1 / p, n_harm)
        g = X @ co
        g = g - q @ (q.T @ g)
        bad.append([g @ res["cx"] / (g @ g), g @ res["cy"] / (g @ g)])
    err = np.sqrt(np.mean(np.square(bad), axis=0))
    ah = s["ah"]
    col0, row0 = ah["CRVAL1P"], ah["CRVAL2P"]
    cen = np.array([np.median(s["cx"]) - col0, np.median(s["cy"]) - row0])
    e, n = sky(ah, *(cen + d))
    # errors rotated to the sky with the same matrix
    J = np.array([[ah["CDELT1"] * ah["PC1_1"], ah["CDELT1"] * ah["PC1_2"]], [ah["CDELT2"] * ah["PC2_1"], ah["CDELT2"] * ah["PC2_2"]]]) * 3600
    C = J @ np.diag(err**2) @ J.T
    ce, cn = sky(ah, *cen)
    return dict(sector=s["sector"], east=e, north=n, cov_ee=C[0, 0], cov_nn=C[1, 1], cov_en=C[0, 1], centre_east=ce, centre_north=cn, share=s["share"], n_pix=int(((s["ap"] & 2) > 0).sum()))


def background_share(S, P, n_harm=2) -> tuple:
    """(share, error) of the SAP wave that is minus the wave in the subtracted background: near 1 when the background correction made it (amendment 2)."""
    def one(p, shapes=None):
        top, low, used = 0.0, 0.0, []
        for i, s in enumerate(S):
            f, b = s["sap"] * s["share"], s["bkg"]
            q = s["q"]
            X = waves(s["t"], 1 / p, n_harm)
            X = X - q @ (q.T @ X)
            co = np.linalg.lstsq(X, f - q @ (q.T @ f), rcond=1e-8)[0] if shapes is None else shapes[i]
            m = X @ co
            top, low = top - m @ (b - q @ (q.T @ b)), low + m @ m
            used.append(co)
        return top / low, used
    share, co = one(P)
    err = [one(p, co)[0] for p in P * np.r_[np.linspace(0.80, 0.94, 30), np.linspace(1.07, 1.25, 30)]]
    return float(share), float(np.sqrt(np.mean(np.square(err))))


def combine(o: pd.DataFrame) -> dict:
    """Weighted mean position over sectors, with errors widened when the sectors disagree."""
    W = [np.linalg.inv([[r.cov_ee, r.cov_en], [r.cov_en, r.cov_nn]]) for r in o.itertuples()]
    x = o[["east", "north"]].to_numpy()
    C = np.linalg.inv(np.sum(W, axis=0))
    m = C @ np.sum([w @ v for w, v in zip(W, x)], axis=0)
    chi = sum((v - m) @ w @ (v - m) for w, v in zip(W, x)) / max(2 * (len(x) - 1), 1)
    C = C * max(chi, 1)
    dist = float(np.hypot(*m))
    return dict(east=m[0], north=m[1], dist=dist, dist_err=float(np.sqrt(np.trace(C) / 2)), off_sigma=float(np.sqrt(m @ np.linalg.inv(C) @ m)), chi_red=float(chi))


# ---------------------------------------------------------------- one star
def prepare(S):
    for s in S:
        for fl in ("sap", "pdcsap"):
            s["r_" + fl], s["q"] = clean(s["t"], s[fl])
    return [s for s in S if len(s["t"]) > 200]


def refine(S, flux, P):
    fr = 1 / P * np.linspace(1 / 1.02, 1 / 0.98, 801)
    return 1 / fr[power(S, flux, fr)[0].argmax()]


def star(job) -> tuple:
    tic, sample, P, P_known = job
    S = prepare([read(p) for p in files(tic, sample)])
    out = dict(star_id=f"TIC{tic}", n_used=len(S), span=max(s["t"][-1] for s in S) - min(s["t"][0] for s in S))
    P1 = refine(S, "pdcsap", P)
    f, keep, chance = coherent(S, "pdcsap", 1 / P1) if len(S) > 1 else (1 / P1, np.nan, np.nan)
    out.update(P_fit=P1, P_steady=1 / f, steady=keep, steady_by_chance=chance)
    for fl in ("pdcsap", "sap"):
        out[f"size_{fl}"], per = wave_size(S, fl, P1)
        out[f"size_{fl}_spread"] = float(np.std(per) / np.mean(per))
        fr = np.arange(1.0, 10.0, 1 / 27 / 5)
        a = np.sqrt(power(S, fl, fr)[0])
        near = np.abs(fr - 1 / P1) < 1.0
        out[f"snr_{fl}"] = float(np.sqrt(power(S, fl, np.array([1 / P1]))[0][0]) / np.median(a[near]))
    H = [np.sqrt(power(S, "pdcsap", np.array([k / P1]))[0][0]) for k in (1, 2, 3, 4, 0.5, 1.5)]
    out.update(h2=H[1] / H[0], h3=H[2] / H[0], h4=H[3] / H[0], sub=H[4] / H[0], sub3=H[5] / H[0])
    x = further(S, "pdcsap", P1)
    out.update(n_further=len(x), further="; ".join(f"{1 / g:.4f} d ({1e2 * a:.4f}%, {q:.1f})" for g, a, q in x), further_max=max([a for _, a, _ in x], default=0) / H[0])
    if np.isfinite(P_known):
        T = max(s["t"][-1] - s["t"][0] for s in S)
        out["harmonic_gap"] = float(min(abs(1 / P1 - m / P_known) for m in (2, 3, 4, 5)) * T)  # in resolution elements 1/T
        big = []
        for fl in ("pdcsap", "sap"):  # the known period, with only a line removed
            v = []
            for s in S:
                t = s["t"]
                A = np.c_[np.ones_like(t), (t - t.mean()), waves(t, 1 / P_known, 2)]
                c = np.linalg.lstsq(A, s[fl], rcond=1e-8)[0]
                v.append(np.subtract(*np.percentile(A[:, 2:] @ c[2:], [95, 5])))
            big.append(float(np.sqrt(np.mean(np.square(v)))))
        out["size_known_pdcsap"], out["size_known_sap"] = big
    o = pd.DataFrame([r for r in (centre_shift(s, P1) for s in S) if r])
    out.update(combine(o))
    out["bkg_share"], out["bkg_share_err"] = background_share(S, P1)
    out["star_centre"] = float(np.hypot(o.centre_east, o.centre_north).median())  # how far the aperture's centre of light is from the star
    return out, o.assign(star_id=out["star_id"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-workers", type=int, default=6)
    ap.add_argument("--first", type=int)
    a = ap.parse_args()
    s = pd.read_csv(RUN / "stars.csv")
    jobs = list(zip(s.tic, s["sample"], s.P, s.P_known))[: a.first]
    t0 = time.time()
    with ProcessPoolExecutor(a.n_workers, initializer=determinism.init_worker) as ex:
        r = list(ex.map(star, jobs))
    if not a.first:
        pd.DataFrame([x for x, _ in r]).to_csv(RUN / "measures.csv", index=False, float_format="%.7g")
        pd.concat([o for _, o in r]).to_csv(RUN / "offsets.csv", index=False, float_format="%.6g")
    print(len(r), "stars in", round(time.time() - t0), "s")
