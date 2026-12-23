"""The second signal of the main star (TESS) beside the neighbour's own light curves (Kepler Bonus and Gaia), folded at the neighbour's Gaia period (P174).

Usage: python tools/two_signals/neighbour_show.py <output png> <tic> [<tic> ...]
"""
import pickle
import sys

import search as s
import numpy as np
import pandas as pd
import show  # noqa: F401  matplotlib settings
from astropy.io import fits
from neighbour_fetch import OUT
from show import BLUE, MUTED, ORANGE, plt
from tess_lc import _regrid_mean

GREEN = "#2a8a5b"


def panel(ax, t, y, p, color, title, bins):
    """Everything folded in absolute time on one period; the deepest bin is put at phase 0."""
    ph = (t / p) % 1
    e = np.linspace(0, 1, bins + 1)
    i = np.clip(np.digitize(ph, e) - 1, 0, bins - 1)
    m = np.array([np.median(y[i == j]) if (i == j).any() else np.nan for j in range(bins)])
    ph = (ph - (np.nanargmin(m) + .5) / bins) % 1
    big = len(t) > 200
    for k in (0, 1):
        ax.plot(ph + k, 100 * y, ".", ms=1.2 if big else 5, color="#c9c9c9" if big else color, rasterized=True)
    if big:
        m = np.roll(m, -int(np.nanargmin(m)))
        x = np.arange(2 * bins) / bins
        ax.plot(x, 100 * np.r_[m, m], color=color, lw=2)
        lo, hi = np.percentile(100 * y, [1, 99])
        ax.set_ylim(lo - .1 * (hi - lo), hi + .1 * (hi - lo))
    ax.set(title=title, xlabel="Phase (two cycles)", xlim=(0, 2))


def main(out, tics):
    L = pd.read_csv(OUT / "list.csv").merge(s.rotators()[["tic", "path", "p1"]], on="tic").set_index("tic")
    fig, axes = plt.subplots(len(tics), 3, figsize=(11, 2.3 * len(tics)), squeeze=False)
    for ax, tic in zip(axes, tics):
        r = L.loc[tic]
        d = sorted(pickle.load(open(r.path, "rb"))["pdcsap"], key=lambda q: q["t"][0])
        p1, T, Y = s.refine(s.sectors(dict(pdcsap=d), "pdcsap"), r.p1), [], []
        for q in d:
            t, f = _regrid_mean(q["t"], q["f"] / np.median(q["f"]) - 1, 1800)
            ok = np.isfinite(f)
            t, f = t[ok], f[ok]
            b = s.basis(np.column_stack([s.slow_terms(t - t[0], 5.0), s.main_terms(t - t[0], p1)]))
            T.append(t)
            Y.append(f - b @ (b.T @ f))
        panel(ax[0], np.concatenate(T), np.concatenate(Y), r.p_gaia, ORANGE, f"TIC {tic} in TESS, main {p1:.1f} d removed", 30)
        with fits.open(OUT / "lc" / r.dataURI.split("/")[-1]) as h:
            k = h["LIGHTCURVE_STITCHED"].data
            t, y, qu = (np.asarray(k[c], float) for c in ("TIME", "FLUX", "QUARTER"))
            ok = np.isfinite(t) & np.isfinite(y) & (k["SAP_QUALITY"] == 0)
        for u in np.unique(qu[ok]):
            y[qu == u] = y[qu == u] / np.median(y[ok & (qu == u)]) - 1
        panel(ax[1], t[ok], y[ok], r.p_gaia, BLUE, f"neighbour in Kepler, {60 * r.sep:.2f}' away, G = {r.G:.1f}", 30)
        g = pd.read_csv(OUT / "gaia" / f"{r.source_id}.csv")
        g = g[g.g_transit_flux.notna() & ~g.variability_flag_g_reject.astype(str).str.lower().eq("true")]
        panel(ax[2], g.g_transit_time.to_numpy(), (g.g_transit_flux / g.g_transit_flux.median() - 1).to_numpy(), r.p_gaia, GREEN, f"neighbour in Gaia, {r.p_gaia:.4f} d", 10)
        ax[0].set_ylabel("Flux (%)")
    fig.tight_layout()
    fig.savefig(out, dpi=130)


if __name__ == "__main__":
    main(sys.argv[1], [int(x) for x in sys.argv[2:]])
