"""P122: many ``unpopular`` settings and many injected signals from one solve per pixel.

``unpopular`` fits each target pixel, in units of its own median, by ridge regression on other pixels, holding out one block of cadences at a time.
That is linear in the target's flux, and an injected star never reaches the predictor pixels (at least 6 pixels away). With F the pixel's flux and L the
linear map "held-out prediction that gets subtracted" (predictor part, plus the intercept if there is a polynomial), the package returns

    F - L(F) + median(F) * L(1)

so L(F), L(signal) and L(1) give every injected version. One approximation: the package picks predictors by brightness, using the median of the *injected*
pixel; here the uninjected median is used for all versions. ``tests/test_tune_unpopular.py`` compares with a direct ridge fit, and
``tune_unpopular.py --check`` compares with stored package runs.
"""
from __future__ import annotations

import numpy as np
from astropy.io import fits

import measure as M

BASE_NOPOLY = dict(n=100, reg=0.1, k=100, terms=0, preg=0.0)
BASE_POLY = dict(n=100, reg=0.1, k=100, terms=4, preg=0.1)


def name(c: dict) -> str:
    return f"n{c['n']}_r{c['reg']:g}_k{c['k']}" + (f"_t{c['terms']}_p{c['preg']:g}" if c["terms"] else "_nopoly")


def folds(n_cad: int, k: int) -> list:
    """Contiguous blocks, as scikit-learn's unshuffled KFold."""
    size = np.full(k, n_cad // k)
    size[: n_cad % k] += 1
    e = np.r_[0, np.cumsum(size)]
    return [slice(a, b) for a, b in zip(e[:-1], e[1:])]


def load(path, crop: int = 50, bkg_n: int = 300) -> tuple:
    """(time, flux) of the unflagged cadences, central ``crop`` pixels, background removed as the package does."""
    with fits.open(path, memmap=False) as h:
        d = h[1].data
        off = (d["FLUX"].shape[1] - crop) // 2
        sl = slice(off, off + crop)
        ok = np.array(d["QUALITY"]) == 0
        t, f = np.array(d["TIME"], float)[ok], np.array(d["FLUX"][:, sl, sl], np.float32)[ok]
    med = np.nanmedian(f, axis=0)
    r, c = np.unravel_index(np.argpartition(med.ravel(), bkg_n)[:bkg_n], med.shape)
    return t, f - np.nanmedian(f[:, r, c], axis=1).reshape(-1, 1, 1)


def solve(t, flux, row: float, col: float, tmag: float, signals: np.ndarray, configs: list, exclusion: int = 5, scale: float = 2.0) -> dict:
    """``signals``: (n_signal, n_cad) fractional light curves of unit amplitude. Returns per setting the pieces that ``version`` combines."""
    nc, side = t.size, flux.shape[1]
    med = np.nanmedian(flux, axis=0)
    norm = (flux / med - 1).reshape(nc, -1).astype(float)
    r0, c0 = int(round(row)), int(round(col))
    star = M.TMAG10_E_PER_S * 10 ** (-0.4 * (tmag - 10)) * M.star_image(flux.shape[1:], row, col)
    x = scale * (t - (t.max() + t.min()) / 2) / (t.max() - t.min())
    nmax, tmax = max(c["n"] for c in configs), max(c["terms"] for c in configs)
    V = np.vander(x, tmax, increasing=True) if tmax else np.zeros((nc, 0))
    pix = [(r, c) for r in range(r0 - 1, r0 + 2) for c in range(c0 - 1, c0 + 2)]
    out = {name(c): dict(base=np.zeros(nc), sig=np.zeros((len(signals), nc)), one=np.zeros((len(pix), nc))) for c in configs}
    F = np.stack([flux[:, r, c].astype(float) for r, c in pix])
    A = np.array([star[r, c] for r, c in pix])
    for j, (r, c) in enumerate(pix):
        ex = np.zeros((side, side), bool)
        ex[max(0, r - exclusion):r + exclusion + 1, max(0, c - exclusion):c + exclusion + 1] = True
        valid = np.flatnonzero(~ex.ravel())
        idx = valid[np.argsort(np.abs(med.ravel()[valid] - med[r, c]))[:nmax]]
        m = np.hstack([norm[:, idx], V])                                 # predictors (brightness order), then 1, x, x^2 ...
        y = np.column_stack([F[j], np.ones(nc)] + [A[j] * s for s in signals])
        G, B = m.T @ m, m.T @ y
        for k in sorted({q["k"] for q in configs}):
            fs = folds(nc, k)
            Gk = np.stack([G - m[f].T @ m[f] for f in fs])
            Bk = np.stack([B - m[f].T @ y[f] for f in fs])
            for q in (q for q in configs if q["k"] == k):
                use = np.r_[np.arange(q["n"]), nmax + np.arange(q["terms"])]
                pen = np.r_[np.full(q["n"], q["reg"]), [0.0] * min(1, q["terms"]), np.full(max(0, q["terms"] - 1), q["preg"])]
                w = np.linalg.solve(Gk[:, use[:, None], use[None]] + np.diag(pen), Bk[:, use])
                sub = use[: q["n"] + min(1, q["terms"])]                  # subtracted: predictors, and the intercept
                L = np.concatenate([m[f][:, sub] @ w[i, : sub.size] for i, f in enumerate(fs)])
                o = out[name(q)]
                o["base"] += F[j] - L[:, 0]
                o["one"][j] = L[:, 1]
                o["sig"] += (y[:, 2:] - L[:, 2:]).T
    return dict(settings=out, F=F, A=A, signals=np.asarray(signals))


def version(sol: dict, setting, i=None, amp: float = 0.0) -> np.ndarray:
    """Aperture light curve [e-/s] of one setting (None = plain 3x3 aperture) with signal ``i`` at semi-amplitude ``amp`` (None = as observed)."""
    s = 0.0 if i is None else amp * sol["signals"][i]
    if setting is None:
        return sol["F"].sum(0) + sol["A"].sum() * s
    o = sol["settings"][setting]
    med = np.median(sol["F"] + sol["A"][:, None] * s, axis=1)
    return o["base"] + med @ o["one"] + (0.0 if i is None else amp * o["sig"][i])
