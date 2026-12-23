"""All figures of the report from its data folder. Usage: python make_figures.py"""
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
D, F = HERE / "data", HERE / "figures"
BLUE, ORANGE, AQUA, VIOLET, INK, MUTED, PALE = "#257de0", "#f47230", "#00b894", "#6a4ce2", "#191919", "#666666", "#d9d9d9"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "axes.titlesize": 10, "savefig.dpi": 130, "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "axes.labelcolor": MUTED, "text.color": INK, "legend.frameon": False})
s = pd.read_csv(D / "per_star.csv")
head = json.load(open(D / "headline.json"))
k = s["sample"].eq("known")
right, kep, clu, quiet = k & s.right.eq(True), k & s.field.eq("Kepler"), k & s.field.eq("cluster") & ~s.right.eq(True), ~k
GROUPS = ((right, "Right", BLUE, "o"), (kep, "Wrong, Kepler field", ORANGE, "^"), (clu, "Wrong, clusters", VIOLET, "s"))


def save(fig, name):
    fig.tight_layout()
    fig.savefig(F / f"{name}.png")
    plt.close(fig)


def causes():
    fig, ax = plt.subplots(figsize=(8.6, 3.1))
    C = {"rotation": BLUE, "second star's rotation": VIOLET, "published period in doubt": VIOLET, "neighbour": ORANGE, "pulsation": AQUA, "systematic": "#f2a600", "unknown": "#b5b5b5"}
    name = {"rotation": "rotation", "neighbour": "a neighbour"}
    for y, (m, lab) in enumerate(((quiet, "7 quiet stars"), (clu, "3 wrong, clusters"), (kep, "21 wrong, Kepler field"), (right, "28 right, clusters"))):
        x = 0
        for c in C:
            n = int((m & s.cause.eq(c)).sum())
            if n:
                ax.barh(y, n - 0.12, left=x, color=C[c], height=0.62)
                if n > 5:
                    ax.text(x + n / 2, y, f"{n} {name[c]}", ha="center", va="center", color="white")
                x += n
    # small groups are named beside the bar
    for y, m in ((0, quiet), (1, clu), (2, kep)):
        n = s[m].groupby("cause").size()
        t = {0: "4 red giants (hint only), 1 a neighbour, 1 background, 1 unknown", 1: "2 a second published period, 1 the K2 period", 2: "2 unknown"}[y]
        assert {0: n.get("pulsation") == 4 and n.get("neighbour") == 1, 1: n.sum() == 3, 2: n.get("unknown") == 2}[y]
        ax.text(int(m.sum()) + 0.4, y, t, va="center", fontsize=9)
    ax.set_yticks(range(4), ["7 quiet stars", "3 wrong, clusters", "21 wrong, Kepler field", "28 right, clusters"], color=INK)
    ax.set(xlim=(0, 34), xlabel="Stars", title="What the periods below 1 d are")
    ax.tick_params(length=0)
    save(fig, "fig_causes")


def examples():
    f = pd.read_csv(D / "folds.csv")
    T = {"right": "Right answer (Pleiades)", "near": "Eclipsing binary 65'' away", "far": "Eclipsing binary 88'' away", "far2": "Eclipsing binary 133'' away", "rrlyr": "RR Lyrae star 42'' away", "second": "Second period in K2 (Pleiades)", "background": "Daily background light", "giant": "Red giant (hint only)", "unknown": "Unknown: tests disagree"}
    fig, axes = plt.subplots(9, 3, figsize=(9.6, 15.5), sharex=True)
    for ax, (case, title) in zip(axes, T.items()):
        x = f[f.case.eq(case)]
        r = s[s.tic.eq(x.tic.iloc[0])].iloc[0]
        for a, c, col in ((ax[0], "sap", BLUE), (ax[1], "minus background", ORANGE), (ax[2], "Kepler", AQUA)):
            y = x[x.curve.eq(c)]
            if len(y):
                a.axhline(0, color=PALE, lw=0.8)
                a.errorbar(y.phase, y.y, y.err, fmt="o", ms=3, lw=0.8, color=col)
            else:
                a.text(0.5, 0.5, "no Kepler light curve here" if c == "Kepler" else "", transform=a.transAxes, ha="center", color=MUTED)
                a.set_yticks([])
        lim = np.array(ax[0].get_ylim())
        for a in ax[1:]:
            y = x[x.curve.eq("minus background")]
            if a is ax[1] and y.y.abs().max() > 3 * np.abs(lim).max():
                a.text(0.02, 0.86, "own scale", transform=a.transAxes, color=MUTED, fontsize=8)
                continue
            a.set_ylim(lim)
        ax[0].set_ylabel("Flux (%)")
        ax[0].set_title(f"{title}: TIC {r.tic}, {r.P_fit:.3f} d", fontsize=9)
    axes[0, 1].set_title("What the background correction added", fontsize=9)
    axes[0, 2].set_title("The same star in Kepler", fontsize=9)
    for a in axes[-1]:
        a.set_xlabel("Phase")
    save(fig, "fig_examples")


def positions():
    fig, ax = plt.subplots(figsize=(6.4, 5.8))
    for m, lab, c, mk in GROUPS:
        ax.scatter(s.east[m], s.north[m], s=38, color=c, marker=mk, label=lab, edgecolor="white", lw=0.8, zorder=3)
    off = s[kep & (s.dist > 10)]
    for r in off.itertuples():
        if np.isfinite(r.n_east):
            u = np.array([r.n_east, r.n_north]) / np.hypot(r.n_east, r.n_north)
            ax.plot([0, 34 * u[0]], [0, 34 * u[1]], color=MUTED, lw=0.8, ls=":", zorder=1)
    ax.plot([], [], color=MUTED, lw=0.8, ls=":", label="Direction of the matched neighbour")
    ax.add_patch(plt.Rectangle((-10.5, -10.5), 21, 21, fill=False, color=MUTED, lw=1))
    ax.text(-10.2, 11, "one TESS pixel", color=MUTED, fontsize=8)
    ax.set(xlim=(35, -35), ylim=(-35, 35), xlabel="East of the star (arcsec)", ylabel="North of the star (arcsec)", title="Where the light of the short wave comes from")
    ax.set_aspect("equal")
    ax.legend(loc="upper right", fontsize=8)
    save(fig, "fig_positions")


def two_senses():
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.9))
    x = s[s.late.notna() & s.cause.eq("neighbour") & (s.sectors_agree > 0.8)]
    ax[0].axvline(80, color=PALE, lw=6, zorder=0)
    for y in (0, 0.5):
        ax[0].axhline(y, color=MUTED, lw=0.8, ls=":")
    ax[0].scatter(x.sep, x.late.abs(), s=44, color=ORANGE, marker="^", edgecolor="white", lw=0.8, zorder=3)
    ax[0].set(xlabel="Distance of the neighbour (arcsec)", ylabel="Dip after predicted eclipse (cycles)", ylim=(-0.05, 0.56), xlim=(0, 150), title="Near: dips on time. Far: upside down")
    ax[0].text(148, 0.02, "dips in eclipse", ha="right", color=MUTED)
    ax[0].text(3, 0.515, "brightest in eclipse", color=MUTED)
    ok = s.bkg_share_err < 0.35
    a = ax[1]
    a.axhline(0, color=MUTED, lw=0.8, ls=":")
    a.axhline(1, color=MUTED, lw=0.8, ls=":")
    for lo, m in ((20, kep & (s.sep <= 80)), (60, kep & (s.sep > 80)), (100, right)):
        g = s[m & ok].sort_values("bkg_share")
        xx = lo + np.linspace(-12, 12, len(g)) if len(g) > 1 else [lo]
        a.errorbar(xx, g.bkg_share, g.bkg_share_err, fmt="o" if lo == 100 else "^", color=BLUE if lo == 100 else ORANGE, ms=5, lw=1)
    a.set_xticks([20, 60, 100], ["Wrong, near\n(within 80'')", "Wrong, far\n(beyond 80'')", "Right"], color=INK)
    a.text(118, 1.03, "all of it", color=MUTED, ha="right")
    a.set(ylabel="Share of the wave made by\nthe background correction", title="The background correction makes the far ones", xlim=(0, 120))
    save(fig, "fig_two_senses")


def size():
    fig, ax = plt.subplots(1, 2, figsize=(10.4, 4.1), gridspec_kw=dict(width_ratios=[1.5, 1]))
    L = 100 * head["size limit"]
    for m, lab, c, mk in GROUPS + ((quiet, "Quiet stars", "#8a8a8a", "D"),):
        for w, fill in ((s["set"].ne("judge"), True), (s["set"].eq("judge"), False)):
            ax[0].scatter(s.P_fit[m & w], 100 * s.size_pdcsap[m & w], s=36, marker=mk, facecolor=c if fill else "white", edgecolor=c, lw=1.2, label=lab if fill and (m & w).any() or (not fill and lab == "Wrong, clusters") else None, zorder=3)
    ax[0].axhline(L, color=INK, lw=1, ls="--")
    ax[0].text(1.03, L * 1.08, f"limit {L:.2f}%", ha="right", fontsize=8)
    ax[0].set(yscale="log", xlabel="Reported period (d)", ylabel="Size of the wave (%)", title="Contamination makes small waves", xlim=(0.1, 1.04), ylim=(0.018, 14))
    ax[0].set_yticks([0.03, 0.1, 0.3, 1, 3, 10], ["0.03", "0.1", "0.3", "1", "3", "10"])
    ax[0].legend(fontsize=8, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.36), handletextpad=0.1, columnspacing=1)
    ax[0].text(1.03, 0.0205, "filled: development, open: judging", ha="right", fontsize=8, color=MUTED)
    f = pd.read_csv(D / "real_fast.csv")
    f = f[f.stars.ne("all") & ~f.catalogue.str.contains("Santos")]
    lab = [f"{'Kepler' if 'Kepler' in r.catalogue else 'TARS (TESS)'},\n{r.stars}" for r in f.itertuples()]
    ax[1].barh(range(len(f)), 100 * f.share_below_limit, color="#9dc8f7", height=0.6)
    for i, v in enumerate(f.share_below_limit):
        ax[1].text(100 * v + 1, i, f"{100 * v:.0f}%", va="center")
    ax[1].set_yticks(range(len(f)), lab, color=INK)
    ax[1].invert_yaxis()
    ax[1].tick_params(length=0)
    ax[1].set(xlim=(0, 100), xlabel="Share below the limit (%)", title="Published periods below 1 d")
    save(fig, "fig_size")


def kepler():
    g = s[s.in_kepler.notna()].sort_values("size_pdcsap")
    fig, ax = plt.subplots(figsize=(7.6, 3.8))
    y = np.arange(len(g))
    t, q = 100 * g.size_pdcsap, 100 * g.size_pdcsap * g.kepler_over_tess
    ax.hlines(y, q, t, color=PALE, lw=2)
    ax.scatter(t, y, color=ORANGE, marker="^", s=42, zorder=3, label="TESS")
    ax.scatter(q, y, color=AQUA, marker="o", s=36, zorder=3, label="Kepler, highest at this period (noise)")
    ax.set_yticks(y, [f"TIC {a}, {p:.3f} d" for a, p in zip(g.tic, g.P_fit)], color=INK)
    ax.set(xscale="log", xlabel="Size of the wave (%)", title="The 10 wrong development stars: gone in Kepler")
    ax.set_xticks([0.001, 0.01, 0.1, 1], ["0.001", "0.01", "0.1", "1"])
    ax.legend(loc="lower right", fontsize=8)
    save(fig, "fig_kepler")


def handling():
    h = pd.read_csv(D / "handling.csv")
    names = ["As now", "Second look,\ncandidates below 1 d left out", "Second look,\nwave removed, all run again"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 3), sharey=True)
    for ax, w, t in zip(axes, ("dev", "judge"), ("285 development stars", "285 judging stars")):
        x = h[h.set.eq(w) & h.way.ne("better flag")].reset_index(drop=True)
        for i, r in x.iterrows():
            ax.barh(i, r.right - 0.6, color=BLUE, height=0.6)
            ax.barh(i, r.wrong, left=r.right, color=ORANGE, height=0.6)
            ax.text(r.right / 2, i, f"{int(r.right)} right", color="white", ha="center", va="center")
            ax.text(r.right + r.wrong + 1.5, i, f"{int(r.wrong)} wrong", va="center")
        ax.set_yticks(range(3), names, color=INK)
        ax.tick_params(length=0)
        ax.set(xlim=(0, 165), xlabel="Stars with a period, all periods", title=t)
    axes[0].invert_yaxis()
    save(fig, "fig_handling")


def giants():
    g = pd.read_csv(D / "giants.csv")
    fig, ax = plt.subplots(1, 2, figsize=(9.6, 3.7), gridspec_kw=dict(width_ratios=[1, 1.15]))
    a, b = head["giants among quiet stars"], head["giants among quiet stars with a period below 1 d"]
    allg = (a["training"][0] + a["set aside"][0], a["training"][1] + a["set aside"][1])
    c = head["giants with a longer false period"]
    for i, (n, m) in enumerate((allg, c, b)):
        ax[0].barh(i, 100 * n / m, color=AQUA if i == 2 else "#b5b5b5", height=0.6)
        ax[0].text(100 * n / m + 1.5, i, f"{n} of {m:,}", va="center")
    ax[0].set_yticks(range(3), ["All quiet stars", "False period\n1 d or longer", "False period\nbelow 1 d"], color=INK)
    ax[0].tick_params(length=0)
    ax[0].set(xlim=(0, 85), xlabel="Red giants (%)", title="Giants among the quiet stars")
    x = g[g.giant & (g.P < 1)]
    v = np.array([0.08, 3])
    ax[1].fill_between(v, v / 2, v * 2, color="#e9f7f3", zorder=0)
    ax[1].plot(v, v, color=MUTED, lw=0.8, ls=":")
    ax[1].scatter(x.P_giant, x.P, color=AQUA, s=44, edgecolor="white", zorder=3)
    ax[1].set(xscale="log", yscale="log", xlim=(0.08, 2.5), ylim=(0.2, 1.6), xlabel="Oscillation period expected from size and temperature (d)", ylabel="Reported period (d)", title="Shaded: within a factor of 2")
    ax[1].set_xticks([0.1, 0.3, 1, 2], ["0.1", "0.3", "1", "2"])
    ax[1].set_yticks([0.3, 0.5, 1], ["0.3", "0.5", "1"])
    ax[1].minorticks_off()
    save(fig, "fig_giants")


if __name__ == "__main__":
    F.mkdir(exist_ok=True)
    for f in (causes, examples, positions, two_senses, size, kepler, handling, giants):
        f()
