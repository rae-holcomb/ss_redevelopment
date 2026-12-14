#!/usr/bin/env python3
"""P68: one diagnostic figure per star (light curve, ACF, LS, ACF-FFT, wavelet) from the rerun cache.

Panels: (a) 30-min light curve over the whole baseline (grey) with a 1-day running median;
(b) a zoom on the first ~6 true periods (raw points); (c) the comb-fit ACF with true-period teeth;
(d) Lomb-Scargle (long + short grid); (e) ACF-FFT (short/long view; best high-pass window dashed);
(f) wavelet GWPS. In (c-f) green = true P (shaded: success window), grey dotted = P/2 and 2P, ticks
at the top = the star's candidates in the feature table (fitted P; red = wrong, orange = half/double).

    python reports/2026-11-22_p68-missing-candidates/star_figures.py --cache <dir> --sample data/sample.csv \
        --outdir <scratch>/figs [--only set,mode,star_id ...]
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

MAIN_RUNS = "/Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs"
TABLES = {"dev_medium": "p31_l0x_dev_medium", "dev_medium_b": "p31_l0x_dev_medium_b"}
C_TRUE, C_WRONG, C_ALIAS = "#1a9850", "#d73027", "#fc8d59"


def load_candidates(keys) -> pd.DataFrame:
    """Candidate rows (P0, fitted P, method, outcome) for the (set, mode) tables in `keys`."""
    out = []
    for s, m in sorted(set(keys)):
        c = pd.read_csv(os.path.join(MAIN_RUNS, f"{TABLES[s]}_{m}", "candidates.csv.gz"),
                        usecols=["star_id", "period", "P_eval", "method", "outcome", "passed_base_gates"])
        c["set"], c["mode"] = s, m
        out.append(c)
    return pd.concat(out, ignore_index=True)


def _marks(ax, P, lo, hi, cands, log=True):
    """True P, its window and aliases, plus candidate ticks on one spectrum axis."""
    a = min(lo, 0.9 * P) if np.isfinite(lo) else 0.9 * P
    b = max(hi, 1.1 * P) if np.isfinite(hi) else 1.1 * P
    ax.axvspan(a, b, color=C_TRUE, alpha=0.15, lw=0)
    ax.axvline(P, color=C_TRUE, lw=1.2)
    for k in (0.5, 2.0):
        ax.axvline(k * P, color="0.4", ls=":", lw=1)
    for _, r in cands.iterrows():
        col = C_ALIAS if r.outcome in ("half", "double") else C_WRONG
        ax.plot(r.P_eval, 1.0, marker="v", color=col, ms=5, transform=ax.get_xaxis_transform(), clip_on=False)
    if log:
        ax.set_xscale("log")


def _running_median(t, f, width):
    """Running median of f in bins of `width` days (for display only)."""
    ok = np.isfinite(f)
    if ok.sum() < 10:
        return t, f
    edges = np.arange(t[ok][0], t[ok][-1] + width, width)
    idx = np.digitize(t[ok], edges)
    tb = np.array([t[ok][idx == i].mean() for i in np.unique(idx)])
    fb = np.array([np.median(f[ok][idx == i]) for i in np.unique(idx)])
    return tb, fb


def plot_star(d: dict, cands: pd.DataFrame, meta: dict, path: str):
    """Write one star's 6-panel figure."""
    r = d["row"]
    P, lo, hi = r["true_period"], r["P_lo"], r["P_hi"]
    t, f = d["t"].astype(float), d["f"].astype(float)
    sp = d["spectra"]
    fig, axs = plt.subplots(3, 2, figsize=(12, 9.5))
    ax = axs[0, 0]
    ax.plot(t, f, ",", color="0.6")
    tb, fb = _running_median(t, f, max(min(P / 4, 1.0), 1 / 24))
    ax.plot(tb, fb, "-", color="k", lw=0.6)
    ok = np.isfinite(f)
    lo_y, hi_y = np.percentile(f[ok], [0.5, 99.5])
    ax.set_ylim(lo_y - 0.2 * (hi_y - lo_y), hi_y + 0.2 * (hi_y - lo_y))
    ax.set(xlabel="time [d]", ylabel="flux", title="(a) light curve; black = running median (bin P/4, <= 1 d)")
    ax = axs[0, 1]
    # zoom: the first stretch of >= 6 P with data
    span = max(6 * P, 2.0)
    t0 = t[ok][0]
    sel = ok & (t >= t0) & (t <= t0 + span)
    ax.plot(t[sel], f[sel], ".", ms=2, color="0.4")
    if span / (P / 8) < 2000:
        tb2, fb2 = _running_median(t[sel], f[sel], P / 8)
        ax.plot(tb2, fb2, "-", color="k", lw=1)
    for n in range(0, 7):
        ax.axvline(t0 + n * P, color=C_TRUE, lw=0.6, alpha=0.6)
    ax.set(xlabel="time [d]", title=f"(b) zoom, first {span:.1f} d; green = P spacing (phase arbitrary)")
    ax = axs[1, 0]
    ax.plot(d["lags"], d["acf"], "-", color="k", lw=0.7)
    for n in range(1, int(d["lags"][-1] / P) + 1 if P > 0 else 1):
        if n > 40:
            break
        ax.axvline(n * P, color=C_TRUE, lw=0.6, alpha=0.6)
    ax.set_xlim(0, min(d["lags"][-1], max(12 * P, 5)))
    ax.set(xlabel="lag [d]", ylabel="ACF", title="(c) comb-fit ACF")
    why = r["oracle_decline"] if isinstance(r["oracle_decline"], str) and r["oracle_decline"] else (
        r["oracle_decline_kind"] or "passes")
    ax.text(0.98, 0.95, "comb seeded at P fails:\n" + str(why).replace(";", "\n") if why != "passes"
            else "comb seeded at P passes", transform=ax.transAxes, ha="right", va="top", fontsize=7)
    panels = [(axs[1, 1], ["lombscargle", "lombscargle_short"], "(d) Lomb-Scargle (long grid; short grid)"),
              (axs[2, 0], ["acf_fft", "acf_fft_short", "acf_fft_long"], "(e) ACF-FFT (short view; P<15 d; long)"),
              (axs[2, 1], ["wavelet"], "(f) wavelet GWPS")]
    for ax, names, title in panels:
        styles = ["-", "--", "-."]
        for nm, ls in zip([n for n in names if n in sp], styles):
            p, pw = sp[nm]
            ax.plot(p, pw / np.nanmax(pw), ls, lw=0.8, label=nm)
        if names[0] == "acf_fft":
            hp = [k for k in sp if k.startswith("acf_fft_hp")]
            if hp:
                # the high-pass window whose spectrum is strongest inside the success window
                best = max(hp, key=lambda k: np.nanmax(np.where((sp[k][0] > 0.9 * P) & (sp[k][0] < 1.1 * P),
                                                                sp[k][1] / np.nanmax(sp[k][1]), 0)))
                ax.plot(sp[best][0], sp[best][1] / np.nanmax(sp[best][1]), ":", lw=0.8, label=best)
        _marks(ax, P, lo, hi, cands)
        ax.set_xlim(0.04, 400)
        ax.set(xlabel="period [d]", ylabel="power / max", title=title)
        ax.legend(fontsize=7, loc="upper left")
    fig.suptitle(f"{r['star_id']}  {r['set']} {r['mode']}  P = {P:.3f} d ({meta.get('period_bin')})  "
                 f"amp {meta.get('amp_tier')}  cov {meta.get('coverage_class')}  "
                 f"cause: {meta.get('cause', '?')}", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=80)
    plt.close(fig)


def main(argv=None):
    """CLI entry point."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cache", required=True)
    ap.add_argument("--sample", required=True, help="CSV with set, mode, star_id (+ period_bin, amp_tier, cause...)")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.outdir, exist_ok=True)
    s = pd.read_csv(a.sample)
    cands = load_candidates(zip(s["set"], s["mode"]))
    for _, m in s.iterrows():
        fn = os.path.join(a.cache, f"{m['set']}__{m['mode']}__{m['star_id']}.pkl")
        with open(fn, "rb") as fh:
            d = pickle.load(fh)
        c = cands[(cands["set"] == m["set"]) & (cands["mode"] == m["mode"]) & (cands.star_id == m["star_id"])]
        tag = str(m.get("period_bin", "")).replace("<", "lt").replace(">", "gt")
        plot_star(d, c, m.to_dict(), os.path.join(a.outdir, f"{m['mode']}_{tag}_{m['set']}_{m['star_id'][-6:]}.png"))


if __name__ == "__main__":
    main()
