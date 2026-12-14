#!/usr/bin/env python3
"""P68: contact sheets for the visual pass, one per (coverage mode, period bin) cell of the sample.

Each star gets two small panels: the light curve binned to P/8 (min 30 min) over the first ~8 P, and the
Lomb-Scargle (long grid, solid) / ACF-FFT short view (dashed) / wavelet (dotted) spectra, each normalised
to its own maximum over 0.2-5 P, with P (green, shaded success window), P/2 and 2P (grey) marked. The
title carries the automatic cause and the star's contrast percentile at P within its own nulls.

    python reports/2026-11-22_p68-missing-candidates/contact_sheets.py --cache <dir> --outdir <dir>
"""
from __future__ import annotations

import argparse
import os
import pickle

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
BINS = ["<1d", "1-3d", "3-10d", "10-30d", ">30d"]


def lc_panel(ax, t, f, P):
    """Binned light curve over the first ~8 P with data (whole LC if shorter)."""
    ok = np.isfinite(f)
    t, f = t[ok], f[ok]
    span = max(8 * P, 3.0)
    sel = t <= t[0] + span
    w = max(P / 8, 1 / 48)
    e = np.arange(t[sel][0], t[sel][-1] + w, w)
    i = np.digitize(t[sel], e)
    tb = np.array([t[sel][i == k].mean() for k in np.unique(i)])
    fb = np.array([np.median(f[sel][i == k]) for k in np.unique(i)])
    ax.plot(t[sel], f[sel], ",", color="0.75")
    ax.plot(tb, fb, ".-", ms=1.5, lw=0.5, color="k")
    lo, hi = np.percentile(fb, [1, 99])
    ax.set_ylim(lo - 0.3 * (hi - lo), hi + 0.3 * (hi - lo))
    for n in range(9):
        ax.axvline(t[0] + n * P, color="#1a9850", lw=0.4, alpha=0.5)
    ax.tick_params(labelsize=5)


def spec_panel(ax, d, r):
    """LS / ACF-FFT / wavelet spectra over 0.2-5 P with P, P/2, 2P marked."""
    P, lo, hi = r.true_period, r.P_lo, r.P_hi
    for nm, ls in (("lombscargle", "-"), ("acf_fft_short", "--"), ("wavelet", ":")):
        if nm not in d["spectra"]:
            continue
        p, pw = d["spectra"][nm]
        m = (p > 0.2 * P) & (p < 5 * P)
        if m.sum() < 3:
            continue
        ax.plot(p[m], pw[m] / np.nanmax(pw[m]), ls, lw=0.6)
    a = min(lo, 0.9 * P) if np.isfinite(lo) else 0.9 * P
    b = max(hi, 1.1 * P) if np.isfinite(hi) else 1.1 * P
    ax.axvspan(a, b, color="#1a9850", alpha=0.2, lw=0)
    ax.axvline(P, color="#1a9850", lw=0.8)
    for k in (0.5, 2):
        ax.axvline(k * P, color="0.4", ls=":", lw=0.6)
    ax.set_xscale("log")
    ax.set_xlim(0.2 * P, 5 * P)
    ax.tick_params(labelsize=5)


def main(argv=None):
    """CLI entry point."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cache", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.outdir, exist_ok=True)
    c = pd.read_csv(os.path.join(HERE, "data", "causes.csv"))
    s = pd.read_csv(os.path.join(HERE, "data", "sample.csv"))[["set", "mode", "star_id"]]
    c = s.merge(c, on=["set", "mode", "star_id"])
    for (mode, b), g in c.groupby(["mode", "period_bin"]):
        g = g.sort_values("true_period").reset_index(drop=True)
        n = len(g)
        ncol = 4
        nrow = int(np.ceil(n / ncol))
        fig = plt.figure(figsize=(16, 3.1 * nrow))
        gs = fig.add_gridspec(2 * nrow, ncol, hspace=0.55, wspace=0.18)
        for k, r in g.iterrows():
            with open(os.path.join(a.cache, f"{r['set']}__{r['mode']}__{r['star_id']}.pkl"), "rb") as fh:
                d = pickle.load(fh)
            i, j = divmod(k, ncol)
            ax1 = fig.add_subplot(gs[2 * i, j])
            ax2 = fig.add_subplot(gs[2 * i + 1, j])
            lc_panel(ax1, d["t"].astype(float), d["f"].astype(float), r.true_period)
            spec_panel(ax2, d, r)
            ax1.set_title(f"#{k} {r.star_id[-6:]} {r['set'][-1] if r['set'].endswith('b') else 'a'} "
                          f"P={r.true_period:.3g} amp {r.amp_tier}\n{r.cause} pctP {r.pct_P:.2f}", fontsize=6.5)
        fig.suptitle(f"{mode} {b}: top = LC over first ~8 P (green = P spacing); bottom = LS (solid), "
                     f"ACF-FFT short (dashed), wavelet (dotted); green = P, grey = P/2, 2P", fontsize=9)
        tag = b.replace("<", "lt").replace(">", "gt")
        fig.savefig(os.path.join(a.outdir, f"sheet_{mode}_{tag}.png"), dpi=75, bbox_inches="tight")
        plt.close(fig)


if __name__ == "__main__":
    main()
