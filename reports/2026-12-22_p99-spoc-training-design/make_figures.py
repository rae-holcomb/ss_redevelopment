"""Figures of the P99 design report, from data/ only (examples need data/example_lcs.npz)."""
import os
import numpy as np, pandas as pd, matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else os.getcwd()
D, F = HERE + "/data/", HERE + "/figures/"
BLUE, ORANGE, GREY, GREEN, RED = "#2a6fb0", "#d9822b", "#8a8a8a", "#3a9a6a", "#c0392b"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 130, "legend.frameon": False})
def save(fig, n): fig.tight_layout(); fig.savefig(F + n + ".png"); return fig

def coverage():
    d = pd.read_csv(D + "coverage.csv.gz"); fig, ax = plt.subplots(1, 3, figsize=(12, 3.5))
    S = [("catalogue", "SPOC stars on the sky", GREY), ("pool", "quiet stars passing now", BLUE), ("topup", "522 top-up candidates", ORANGE)]
    for k, l, c in S:
        g = d[d.set == k]; w = g.w / g.w.sum()
        ax[0].hist(g.Tmag, np.arange(8, 15.1, 1), weights=w, histtype="step", lw=2, color=c, label=l)
        b = [1, 2, 3, 4, 7, 13, 26, 99]; ax[1].plot(range(7), np.histogram(g.n_sec, b, weights=w)[0], "o-", color=c)
        x = np.geomspace(3, 100, 200); ax[2].plot(x, [(w * (g.p_max >= v)).sum() for v in x], color=c, lw=2)
    ax[0].set(xlabel="Tmag", ylabel="fraction of stars", title="Brightness"); ax[0].legend(fontsize=8)
    ax[1].set_xticks(range(7), ["1", "2", "3", "4-6", "7-12", "13-25", "26+"]); ax[1].set(xlabel="SPOC sectors", title="Number of sectors")
    ax[2].axvline(13.7, color=RED, ls=":", lw=1); ax[2].text(14.3, .95, "TESS orbit", color=RED, fontsize=8); ax[2].set(xscale="log", xlabel="period (d)", title="Fraction searchable to this period", ylim=(0, 1.02)); ax[2].set_xticks([3, 5, 10, 20, 50, 100], ["3", "5", "10", "20", "50", "100"])
    return save(fig, "fig_coverage")

def params():
    d = pd.read_csv(D + "proposed_draws.csv.gz"); z = np.load(D + "tars_hist.npz")["H"]; pb, rb = np.linspace(-1, 2, 61), np.linspace(-2, 1.5, 71)
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.7)); b = np.linspace(-1, 2, 25); db = b[1] - b[0]
    for sel, c, l in ((d.inside, BLUE, "injected, searchable"), (~d.inside, "#a9c7e3", "injected, beyond the star's range")):
        ax[0].hist(np.log10(d.P[sel]), b, weights=np.full(sel.sum(), 1 / len(d) / db), histtype="step", lw=2, color=c, label=l)
    ax[0].stairs(z.sum(1) / z.sum() / (pb[1] - pb[0]), pb, color=ORANGE, lw=1.3, label="TARS periods, Tmag < 13.5"); ax[0].legend(fontsize=7.5); ax[0].set(ylabel="fraction per dex", title="Period (before log-flat weights)")
    ax[1].hist(np.log10(d.rvar_pct), np.linspace(-2, 1.5, 30), density=True, histtype="step", lw=2, color=BLUE, label="proposed"); ax[1].stairs(z.sum(0) / z.sum() / (rb[1] - rb[0]), rb, color=ORANGE, label="TARS"); ax[1].legend(fontsize=8)
    ax[1].set(xlabel="amplitude, 5-95% range (%)", title="Amplitude", ylabel="fraction per dex")
    ax[2].pcolormesh(pb, rb, np.where(z.T > 0, np.log10(np.maximum(z.T, 1)), np.nan), cmap="Oranges", vmin=0); g = d.sample(1200, random_state=0); ax[2].plot(np.log10(g.P), np.log10(g.rvar_pct), ".", ms=2, color=BLUE)
    e = pd.read_csv(D + "examples.csv").groupby("flux").noise_rvar_pct.median()
    for k, ls in (("SAP_FLUX", "--"), ("PDCSAP_FLUX", ":")): ax[2].axhline(np.log10(e[k]), color="k", ls=ls, lw=1); ax[2].text(1.98, np.log10(e[k]) + .05, "typical range of " + k.split("_")[0] + " noise", ha="right", fontsize=7.5)
    ax[2].set(ylabel="amplitude (%)", title="Both (orange: TARS; blue: proposed)")
    for a in (ax[1].xaxis, ax[2].yaxis): a.set_ticks([-2, -1, 0, 1], ["0.01", "0.1", "1", "10"])
    for a in (ax[0], ax[2]): a.set_xticks([-1, 0, 1, 2], ["0.1", "1", "10", "100"]); a.set_xlabel("period (d)")
    return save(fig, "fig_params")

def pdc():
    d = pd.read_csv(D + "pdc_bound.csv"); fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.8), sharey=True)
    for K, c in ((4, GREEN), (8, BLUE)):
        g = d[d.K == K].groupby("P").rms_kept.quantile([.16, .5, .84]).unstack(); ax[0].plot(g.index, g[.5], "o-", color=c, label=f"refit with {K} trend vectors"); ax[0].fill_between(g.index, g[.16], g[.84], color=c, alpha=.15)
    ax[0].axhline(1, color="k", lw=1, label="added after the correction (no loss)"); ax[0].legend(fontsize=8, loc="lower left"); ax[0].set(ylabel="fraction of the signal kept within a sector", title="Range the real PDC loss should lie in")
    for e, c in (("30 min", "k"), ("10 min", ORANGE), ("200 s", BLUE)): g = d[(d.K == 8) & (d.era == e)].groupby("P").rms_kept.median(); ax[1].plot(g.index, g, "o-", color=c, label=e)
    ax[1].legend(title="cadence era", fontsize=8); ax[1].set_title("8 vectors, by cadence era")
    for a in ax: a.set(xscale="log", xlabel="period (d)", ylim=(0, 1.05)); a.axvline(13.7, color=RED, ls=":", lw=1); a.set_xticks([1, 2, 5, 10, 20, 40], ["1", "2", "5", "10", "20", "40"])
    return save(fig, "fig_pdc")

def examples():
    z = np.load(D + "example_lcs.npz"); e = pd.read_csv(D + "examples.csv"); ids = sorted({int(k.split("_")[0]) for k in z.files}); fig, ax = plt.subplots(len(ids), 2, figsize=(12, 1.75 * len(ids)), sharex="row")
    for i, x in enumerate(ids):
        for j, col in enumerate(("SAP_FLUX", "PDCSAP_FLUX")):
            r = e[(e.ex == x) & (e.flux == col)].iloc[0]; t, f, s = z[f"{x}_{col}"]; s = s - np.nanmedian(s - f); a = ax[i, j]; a.plot(t, 100 * f, ".", ms=1.5, color=GREY); a.plot(t, 100 * s, "-", lw=1, color=BLUE)
            a.set_ylim(*np.nanpercentile(100 * np.r_[f, s], [.3, 99.7]) * 1.15); ans = "declined" if pd.isna(r.final_period) else f"reported {r.final_period:.3g} d"
            a.set_title(f"{col.split('_')[0]}: P = {r.P:.3g} d, range {r.rvar_pct:.2g}%, Tmag {r.Tmag:.1f}, sectors: {r.n_sectors}; {ans}", fontsize=8.5); a.set_ylabel("%")
    ax[-1, 0].set_xlabel("days"); ax[-1, 1].set_xlabel("days"); return save(fig, "fig_examples")

def outcomes():
    e = pd.read_csv(D + "examples.csv"); fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.6), sharey=True)
    for a, col in zip(ax, ("SAP_FLUX", "PDCSAP_FLUX")):
        g = e[e.flux == col]
        for o, c, m, l in ((("correct", "diffrot"), GREEN, "o", "right (within 10% or in the shear band)"), (("wrong", "half", "double"), RED, "X", "wrong"), (("none",), GREY, "s", "declined")):
            k = g.outcome.isin(o); a.plot(g.P[k], (g.rvar_pct / g.noise_rvar_pct)[k], m, color=c, label=l, ls="none")
        a.set(xscale="log", yscale="log", xlabel="injected period (d)", title=col.split("_")[0]); a.axhline(1, color="k", lw=.7, ls=":")
    ax[0].set_ylabel("injected range / noise range"); ax[0].legend(fontsize=7.5); return save(fig, "fig_outcomes")

def power():
    from scipy.stats import beta
    fig, ax = plt.subplots(figsize=(5.6, 3.5)); n = np.arange(100, 1001, 10)
    for r, c in ((.01, BLUE), (.02, GREEN), (.05, ORANGE)): k = r * n; ax.fill_between(n, 100 * beta.ppf(.025, k, n - k + 1), 100 * beta.ppf(.975, k + 1, n - k), color=c, alpha=.2); ax.axhline(100 * r, color=c, label=f"true rate {100*r:.0f}%")
    ax.axvline(570, color="k", ls=":", lw=1); ax.text(580, 9, "proposed: about 570", fontsize=8); ax.set(xlabel="held-out quiet stars", ylabel="false periods (%), 95% range", ylim=(0, 10)); ax.legend(fontsize=8, loc="upper right", bbox_to_anchor=(1, .88)); return save(fig, "fig_power")

if __name__ == "__main__":
    for f in (coverage, params, pdc, examples, outcomes, power): f()
