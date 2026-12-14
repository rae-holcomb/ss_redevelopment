"""Figures for the romrot_v0 build report; everything comes from datasets/romrot_v0.csv and data/rehearsal.csv."""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "claude_files")]
import make_roman_rotators as mr  # noqa: E402

TYPES = ["F", "G", "K", "M", "active", "giant"]
MC = {17: "#1b4f9c", 19: "#2a9d8f", 21: "#e08a1e"}
OC = {"correct": "#2a9d8f", "diffrot": "#8ecae6", "half": "#e9c46a", "double": "#f4a261", "wrong": "#d1495b", "none": "0.75"}


def table():
    d = mr.load_romrot()
    for m in mr.ROMROT_MAGS:
        d[f"snr{m}"] = d.rvar_f146_mmag * d[f"f_blend_m{m}"] / d[f"sigma_mmag_m{m}"]
    return d


def _save(fig, name):
    fig.savefig(HERE / "figures" / name, dpi=130, bbox_inches="tight")
    return fig


def fig_examples(ids=("romrot-1010000", "romrot-1015000", "romrot-1019001")):
    d = table().set_index("star_id", drop=False)
    fig, ax = plt.subplots(len(ids), 3, figsize=(13, 2.5 * len(ids)), sharex=True, constrained_layout=True)
    for i, s in enumerate(ids):
        r = d.loc[s]
        for j, m in enumerate(mr.ROMROT_MAGS):
            lc, a = mr.make_romrot(r, m), ax[i, j]
            a.plot(lc.time, 1e3 * lc.flux, ",", color="0.6")
            k = 40
            n = lc.flux.size // k * k
            a.plot(lc.time[:n].reshape(-1, k).mean(1), 1e3 * lc.flux[:n].reshape(-1, k).mean(1), ".", ms=3, color=MC[m], label="8 h means")
            sig = 1e3 * r[f"f_blend_m{m}"] * mr.romrot_signal(r, lc.time)
            a.plot(lc.time, sig - np.median(sig), "k-", lw=0.9, label="true signal")
            y = np.percentile(np.abs(1e3 * lc.flux), 99)
            a.set_ylim(-1.5 * y, 1.5 * y)
            a.set_title(f"{r.stype}, {r.P_eq:.1f} d, F146 {m}: own light {100 * r[f'f_blend_m{m}']:.0f}%, Rvar/σ {r[f'snr{m}']:.2f}", fontsize=9)
        ax[i, 0].set_ylabel("flux (ppt)")
    ax[0, 0].legend(fontsize=7, loc="upper right")
    for a in ax[-1]:
        a.set_xlabel("time (d)")
    return _save(fig, "examples.png")


def fig_noise_blend():
    d = table()
    fig, ax = plt.subplots(1, 3, figsize=(14, 3.8), constrained_layout=True)
    m = np.linspace(15, 23, 100)
    ax[0].semilogy(m, mr.sigma_f146_mmag(m), "--", color="0.5", label="WG6 improved")
    ax[0].semilogy(m, mr.noise_mmag(m), "k-", label="with Wilson's 1.3 ppt floor")
    ax[0].set(xlabel="F146", ylabel="σ per 12.1-min point (mmag)", title="Noise per point")
    ax[0].legend(fontsize=8)
    ax[1].semilogy(mr.COUNT_MAG, mr.COUNT_1E6, "ko-", label="Penny+2019 Table 2 (used)")
    ax[1].semilogy([15, 17, 19, 21, 23], [0.5, 1.7, 8.9, 59, 220], "s--", color="#d1495b", label="Wilson+2023 Table 1")
    ax[1].set(xlabel="F146 limit", ylabel="stars brighter (millions, ~2 deg²)", title="Star counts behind the blending")
    ax[1].legend(fontsize=8)
    for k in mr.ROMROT_MAGS:
        x = np.sort(d[f"f_blend_m{k}"])
        ax[2].plot(x, np.arange(1, x.size + 1) / x.size, color=MC[k], label=f"F146 {k}: median {np.median(x):.2f}, {100 * (x < .5).mean():.1f}% below 0.5")
    ax[2].axvline(0.5, color="0.6", ls=":")
    ax[2].set(xlabel="star's share of the light in its aperture", ylabel="cumulative fraction of stars", title="Dilution of the rotation signal")
    ax[2].legend(fontsize=8)
    return _save(fig, "noise_blend.png")


def fig_signal():
    d = table()
    d = d[(d.eval_set == "dev")]
    fig, ax = plt.subplots(figsize=(10, 4), constrained_layout=True)
    for j, m in enumerate(mr.ROMROT_MAGS):
        pos = np.arange(6) + 0.26 * (j - 1)
        b = ax.boxplot([np.log10(d.loc[d.stype == s, f"snr{m}"]) for s in TYPES], positions=pos, widths=0.22, whis=(5, 95), showfliers=False,
                       patch_artist=True, medianprops=dict(color="k"))
        for p in b["boxes"]:
            p.set_facecolor(MC[m])
        ax.plot([], [], "s", color=MC[m], label=f"F146 {m}")
    ax.axhline(np.log10(0.7), color="#d1495b", ls="--", label="0.7: prototype's lowest recovered")
    ax.set_xticks(range(6), TYPES)
    ax.set_yticks(range(-2, 4), [f"{10.0 ** k:g}" for k in range(-2, 4)])
    ax.set(ylabel="diluted Rvar / σ per point", title="Signal strength by star type (box: quartiles, whiskers: 5-95%)")
    ax.legend(fontsize=8, ncol=4, loc="upper left")
    return _save(fig, "signal_strength.png")


def achievable_stats():
    """Share of reachable dev stars whose diagnostic periods miss P_eq by > 10%, and miss the whole success window."""
    d = table()
    d = d[(d.eval_set == "dev") & ~d.beyond_reach]
    w = np.array([mr.active_band_period_range(*x) for x in d[["P_eq", "shear", "minlat", "maxlat"]].to_numpy()])
    out = {}
    for c in ("p_best_achievable", "p_season_noisefree"):
        p = d[c]
        off = (p / d.P_eq - 1).abs() > 0.1
        out[c] = dict(n=int(p.notna().sum()), off_P_eq=off[p.notna()].mean(),
                      off_window=(off & ((p < w[:, 0]) | (p > w[:, 1])))[p.notna()].mean(), no_peak=int(p.isna().sum()))
    return pd.DataFrame(out).T


def fig_achievable():
    d = table()
    d = d[(d.eval_set == "dev") & ~d.beyond_reach]
    fig, ax = plt.subplots(1, 2, figsize=(13, 4), sharey=True, constrained_layout=True)
    for a, c, t in zip(ax, ("p_best_achievable", "p_season_noisefree"), ("Long noise-free draw (p_best_achievable)", "Its own 71 d season, noise-free")):
        for s, col in zip(TYPES, plt.cm.tab10.colors):
            g = d[d.stype == s]
            a.semilogx(g.P_eq, 100 * (g[c] / g.P_eq - 1), ".", ms=4, color=col, label=s)
        a.axhspan(-10, 10, color="0.9", zorder=0)
        a.set(xlabel="P_eq (d)", title=t)
    ax[0].set_ylabel("period − P_eq (%)")
    ax[0].legend(fontsize=8, ncol=3)
    return _save(fig, "achievable.png")


def rehearsal():
    r = pd.read_csv(HERE / "data" / "rehearsal.csv")
    r["snr"] = r.meta_rvar_f146_mmag * r.meta_f_blend / r.meta_sigma_mmag
    return r


def fig_rehearsal():
    r = rehearsal()
    fig, ax = plt.subplots(1, 3, figsize=(14, 4), sharey=True, constrained_layout=True)
    for a, m in zip(ax, mr.ROMROT_MAGS):
        g = r[r.meta_f146 == m]
        for o, c in OC.items():
            x = g[g.final_outcome == o]
            if len(x):
                a.loglog(x.true_period, x.snr, "o", ms=6, color=c, mec="k", mew=0.4, label=f"{o} ({len(x)})")
        a.axvline(35.5, color="0.6", ls=":")
        a.axhline(0.7, color="#d1495b", ls="--", lw=0.8)
        a.set(xlabel="P_eq (d)", title=f"F146 {m} (n={len(g)})")
        a.legend(fontsize=7)
    ax[0].set_ylabel("diluted Rvar / σ per point")
    return _save(fig, "rehearsal.png")


def fig_failures(cases=(("romrot-1019000", 17), ("romrot-1007000", 19), ("romrot-1016001", 17))):
    d, r = table().set_index("star_id", drop=False), rehearsal()
    fig, ax = plt.subplots(len(cases), 2, figsize=(13, 2.7 * len(cases)), constrained_layout=True)
    for i, (s, m) in enumerate(cases):
        row = d.loc[s]
        q = r[(r.star_id == s) & (r.meta_f146 == m)].iloc[0]
        lc = mr.make_romrot(row, m)
        n = lc.flux.size // 10 * 10
        ax[i, 0].plot(lc.time[:n].reshape(-1, 10).mean(1), 1e3 * lc.flux[:n].reshape(-1, 10).mean(1), "-", lw=0.6, color=MC[m])
        ans = "declined" if not np.isfinite(q.final_period) else f"answered {q.final_period:.2f} d"
        ax[i, 0].set_title(f"{s}: {row.stype}, F146 {m}, P_eq {row.P_eq:.2f} d, {ans} ({q.final_outcome})", fontsize=9)
        ax[i, 0].set_ylabel("flux (ppt, 2 h means)")
        x = lc.flux - lc.flux.mean()
        f = np.fft.rfft(x, 2 * x.size)
        a = np.fft.irfft(f * np.conj(f))[:x.size] / np.arange(x.size, 0, -1)
        hi = int(min(5 * row.P_eq, 60) / mr.CADENCE_DAYS)
        ax[i, 1].plot(np.arange(1, hi) * mr.CADENCE_DAYS, a[1:hi] / a[0], "k-", lw=0.9)
        for v, c, lab in ((row.P_eq, "#1b4f9c", "P_eq"), (q.final_period, "#d1495b", "answer"), (row.band1_period, "#2a9d8f", "spot bands"), (row.band2_period, "#2a9d8f", None)):
            if np.isfinite(v):
                ax[i, 1].axvline(v, color=c, ls="--", lw=1, label=lab)
        ax[i, 1].set_ylabel("ACF")
        ax[i, 1].legend(fontsize=7, loc="upper right")
    ax[-1, 0].set_xlabel("time (d)")
    ax[-1, 1].set_xlabel("lag (d)")
    return _save(fig, "failures.png")


ALL = [fig_examples, fig_noise_blend, fig_signal, fig_achievable, fig_rehearsal, fig_failures]
if __name__ == "__main__":
    for f in ALL:
        f()
    print(achievable_stats().round(3).to_string())
    d = table()
    d = d[d.eval_set == "dev"]
    print(d.groupby("stype")[["snr17", "snr19", "snr21"]].agg(lambda x: (x > 0.7).mean()).round(2))
    print({m: (round(d[f"f_blend_m{m}"].median(), 3), round((d[f"f_blend_m{m}"] < .5).mean(), 3)) for m in mr.ROMROT_MAGS})
    print({m: round((d.loc[~d.beyond_reach, f"snr{m}"] > 0.7).mean(), 3) for m in mr.ROMROT_MAGS})
