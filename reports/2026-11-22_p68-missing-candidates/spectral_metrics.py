#!/usr/bin/env python3
"""P68: per-star spectral metrics at the true period from the rerun_sample.py cache.

For every cached star and every Stage-1 spectrum (Lomb-Scargle, LS short, ACF-FFT short/long view,
ACF-FFT high-pass windows, wavelet GWPS) this measures the strongest local maximum inside the
success window W = [min(P_lo, 0.9 P), max(P_hi, 1.1 P)] and inside the same window scaled to P/2
and 2P:

- ``rank``: 1 + the number of local maxima anywhere in the spectrum with more power (raw-power rank;
  the methods themselves use a hybrid power / local-SNR ranking, so this is a guide, not their order);
- ``snr``: peak power over the median power in [P/2.5, 2.5P] outside W (a local contrast);
- ``in_range``: whether W overlaps the spectrum's period grid at all.

A null for the same contrast: ``null_best_snr_<i>`` (i < N_NULL) is the family-max contrast at a random
period drawn log-uniformly in [P/3, 3P], avoiding +-15% around P/2, P and 2P (seeded per star). The
detection threshold is a high quantile of this null, per period bin.

``null_half_snr_<i>`` / ``null_dbl_snr_<i>`` are the same null centred on P/2 and 2P (the contrast
drifts with period, so each alias window gets its own null).

Near misses: ``near_snr`` / ``near_period`` are the strongest peak in [0.75P, 1.33P] outside W, with its
own null ``null_near_snr_<i>`` (the same annulus around random periods in [P/4, 4P] that keep clear of
P/2, P and 2P).

It also records which methods' Stage-1 guesses (P0) fall in W, as a check against the tables'
``stage1_*_outcome`` columns.

    python reports/2026-11-22_p68-missing-candidates/spectral_metrics.py --cache <dir> --out data/x.csv
"""
from __future__ import annotations

import argparse
import glob
import os
import pickle
import zlib

import numpy as np
import pandas as pd
from scipy.signal import find_peaks

FAMILIES = {"ls": ("lombscargle", "lombscargle_short"), "acf": ("acf_fft", "acf_fft_short", "acf_fft_long"),
            "hp": ("acf_fft_hp2d", "acf_fft_hp5d", "acf_fft_hp10d", "acf_fft_hp20d", "acf_fft_hp40d"),
            "wav": ("wavelet",)}


def window(P, lo, hi, scale=1.0):
    """Success window (diffrot band union +-10%), scaled by `scale` (0.5 for P/2, 2 for 2P)."""
    a = min(lo, 0.9 * P) if np.isfinite(lo) else 0.9 * P
    b = max(hi, 1.1 * P) if np.isfinite(hi) else 1.1 * P
    return a * scale, b * scale


def peak_in(p, pw, w, P):
    """(rank, snr, in_range, period) of the strongest local maximum of (p, pw) inside window w.

    The contrast reference is the median power in [P/2.5, 2.5P] outside w (P = the window's centre).
    """
    if w[1] < p[0] or w[0] > p[-1]:
        return np.nan, np.nan, False, np.nan
    ok = np.isfinite(pw)
    p, pw = p[ok], pw[ok]
    idx, _ = find_peaks(pw)
    if len(idx) == 0:
        return np.nan, np.nan, True, np.nan
    inw = idx[(p[idx] >= w[0]) & (p[idx] <= w[1])]
    if len(inw) == 0:
        return np.nan, 0.0, True, np.nan
    best = inw[np.argmax(pw[inw])]
    rank = 1 + int((pw[idx] > pw[best]).sum())
    ref = (p >= P / 2.5) & (p <= 2.5 * P) & ~((p >= w[0]) & (p <= w[1]))
    med = np.median(pw[ref]) if ref.sum() > 5 else np.median(pw)
    return rank, float(pw[best] / med) if med > 0 else np.nan, True, float(p[best])


N_NULL = 20


def null_periods(P, rng, n=N_NULL):
    """n random periods log-uniform in [P/3, 3P], at least 15% away from P/2, P and 2P."""
    out = []
    while len(out) < n:
        q = P * np.exp(rng.uniform(np.log(1 / 3), np.log(3)))
        if all(abs(q / (k * P) - 1) > 0.15 for k in (0.5, 1, 2)):
            out.append(q)
    return out


def null_periods_near(P, rng, n=N_NULL):
    """n random periods log-uniform in [P/4, 4P] whose near-annulus (0.75-1.33x) avoids P/2, P and 2P."""
    out = []
    while len(out) < n:
        q = P * np.exp(rng.uniform(np.log(1 / 4), np.log(4)))
        if all(not (0.6 < q / (k * P) < 1.7) for k in (0.5, 1, 2)):
            out.append(q)
    return out


def family_best(spectra, w, Pc):
    """Max contrast over all spectra of each family, and over all families, for window w.

    Returns ({family: contrast}, overall max contrast, period of the overall-max peak).
    """
    best, per = {}, {}
    for fam, names in FAMILIES.items():
        v = [peak_in(*spectra[n], w, Pc) for n in names if n in spectra]
        v = [x for x in v if np.isfinite(x[1])]
        best[fam] = max(x[1] for x in v) if v else np.nan
        per[fam] = max(v, key=lambda x: x[1])[3] if v else np.nan
    fams = [f for f in best if np.isfinite(best[f])]
    if not fams:
        return best, np.nan, np.nan
    top = max(fams, key=lambda f: best[f])
    return best, best[top], per[top]


NEAR = (0.75, 1.33)  # near-miss annulus around P (outside the success window W)


def near_best(spectra, P, lo, hi, scale=1.0):
    """Max contrast (and its period) of a peak in [0.75P, 1.33P] but outside W, everything scaled by `scale`."""
    w = window(P, lo, hi, scale)
    Pc = P * scale
    a = family_best(spectra, (NEAR[0] * Pc, w[0]), Pc)
    b = family_best(spectra, (w[1], NEAR[1] * Pc), Pc)
    cands = [x for x in (a, b) if np.isfinite(x[1])]
    if not cands:
        return 0.0, np.nan
    x = max(cands, key=lambda x: x[1])
    return x[1], x[2]


def star_metrics(d: dict) -> dict:
    """All metrics for one cached star."""
    r = d["row"]
    P, lo, hi = r["true_period"], r["P_lo"], r["P_hi"]
    out = dict(set=r["set"], mode=r["mode"], star_id=r["star_id"])
    for tag, sc in (("P", 1.0), ("half", 0.5), ("dbl", 2.0)):
        w = window(P, lo, hi, sc)
        for name, (p, pw) in d["spectra"].items():
            rk, snr, inr, _ = peak_in(p, pw, w, P * sc)
            out[f"{name}__{tag}_rank"], out[f"{name}__{tag}_snr"], out[f"{name}__{tag}_inrange"] = rk, snr, inr
    w = window(P, lo, hi)
    prop = sorted({m for m, p0, _, _ in d["guesses"] if w[0] <= p0 <= w[1]})
    out["stage1_methods_in_W"] = ";".join(prop)
    for fam, names in FAMILIES.items():
        for tag in ("P", "half", "dbl"):
            snrs = [out.get(f"{n}__{tag}_snr", np.nan) for n in names]
            rks = [out.get(f"{n}__{tag}_rank", np.nan) for n in names]
            out[f"{fam}_{tag}_snr"] = np.nanmax(snrs) if np.isfinite(snrs).any() else np.nan
            out[f"{fam}_{tag}_rank"] = np.nanmin(rks) if np.isfinite(rks).any() else np.nan
    rng = np.random.default_rng(zlib.crc32((r["star_id"] + r["mode"] + r["set"]).encode()))
    for i, q in enumerate(null_periods(P, rng)):
        # same relative width as W
        out[f"null_best_snr_{i}"] = family_best(d["spectra"], window(P, lo, hi, q / P), q)[1]
    for tag, k in (("half", 0.5), ("dbl", 2.0)):  # nulls centred on P/2 and 2P (contrast depends on period)
        for i, q in enumerate(null_periods(k * P, rng)):
            out[f"null_{tag}_snr_{i}"] = family_best(d["spectra"], window(P, lo, hi, q / P), q)[1]
    for i, q in enumerate(null_periods_near(P, rng)):
        out[f"null_near_snr_{i}"] = near_best(d["spectra"], P, lo, hi, q / P)[0]
    _, out["best_P_snr"], out["best_P_period"] = family_best(d["spectra"], window(P, lo, hi), P)
    _, out["best_half_snr"], _ = family_best(d["spectra"], window(P, lo, hi, 0.5), P / 2)
    _, out["best_dbl_snr"], _ = family_best(d["spectra"], window(P, lo, hi, 2.0), 2 * P)
    out["near_snr"], out["near_period"] = near_best(d["spectra"], P, lo, hi)
    for k in ("ls", "acf", "wav"):
        out[f"{k}_P_inrange"] = any(out.get(f"{n}__P_inrange", False) for n in FAMILIES[k])
    return out


def main(argv=None):
    """CLI entry point."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cache", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    rows = []
    for fn in sorted(glob.glob(os.path.join(a.cache, "*.pkl"))):
        with open(fn, "rb") as fh:
            rows.append(star_metrics(pickle.load(fh)))
    pd.DataFrame(rows).to_csv(a.out, index=False)
    print(len(rows), "stars")


if __name__ == "__main__":
    main()
