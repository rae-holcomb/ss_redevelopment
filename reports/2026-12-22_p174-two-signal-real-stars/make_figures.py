"""Figures of the second-signal report, from the tables in data/ (made by tools/two_signals)."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).parent
D, F = HERE / "data", HERE / "figures"
BLUE, ORANGE, MUTED, GREY = "#257de0", "#f47230", "#666666", "#b5b5b5"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "axes.titlesize": 10.5,
                     "savefig.dpi": 160, "legend.frameon": False})


def load():
    h = pd.read_csv(D / "hints.csv")
    h["named"] = h.gaia_hint | h.neighbour_hint
    g = pd.read_csv(D / "grades.csv")
    g = g[(g.flux == "pdcsap") & g.set.isin(["fresh_dev", "kepler195"])].merge(h[["tic", "named", "companion_hint"]], on="tic", validate="1:1")
    g["grade"] = np.where(g.clear & g.named, "named", np.where(g.clear, "clear", "hump"))
    return g


KINDS = (("named", ORANGE, "clear peak, neighbour with the same period"), ("clear", BLUE, "clear peak, no such neighbour known"), ("hump", GREY, "top of a broad hump, probably leftovers"))


def save(fig, name):
    F.mkdir(exist_ok=True)
    fig.savefig(F / name, bbox_inches="tight")
    return fig


def periods():
    """Main against second period: first rules, and the graded cases after the resolution rule."""
    a = pd.read_csv(D / "first_rules_known_rotators.csv")
    a = a[a.pdcsap_separate == True]  # noqa: E712
    b = load()
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 4.9), sharex=True, sharey=True)
    axes[0].plot(a.pdcsap_p1, a.pdcsap_p2_separate, "o", ms=6, color=GREY, mec="white", mew=.7)
    axes[0].set_title(f"First rules: {len(a)} stars, not graded")
    for k, c, lab in KINDS:
        g = b[b.grade == k]
        axes[1].plot(g.p1, g.p2, "o", ms=6.5, color=c, mec="white", mew=.7, label=f"{lab} ({len(g)})")
    axes[1].set_title(f"With the resolution rule: {len(b)} stars")
    axes[1].legend(loc="upper left", bbox_to_anchor=(0, -.15), fontsize=9)
    x = np.geomspace(.3, 45, 50)
    for ax in axes:
        ax.fill_between(x, x / 1.3, x * 1.3, color="#ececec", lw=0)
        ax.set(xscale="log", yscale="log", xlim=(.3, 45), ylim=(.09, 13), xlabel="Main period (d)")
        ax.set_xticks([.3, 1, 3, 10, 30], ["0.3", "1", "3", "10", "30"])
        ax.set_yticks([.1, .3, 1, 3, 10], ["0.1", "0.3", "1", "3", "10"])
        ax.minorticks_off()
    axes[0].text(.62, .72, "close pairs", rotation=40, fontsize=8, color=MUTED, ha="center", va="center")
    axes[0].set_ylabel("Second period (d)")
    fig.tight_layout()
    return save(fig, "fig_periods.png")


def isolation():
    """The grade against the second period."""
    b = load()
    fig, ax = plt.subplots(figsize=(6.6, 4))
    for k, c, lab in KINDS:
        g = b[b.grade == k]
        ax.plot(g.p2, g.isolation, "o", ms=6.5, color=c, mec="white", mew=.7, label=lab)
    ax.axhline(3, color=MUTED, lw=.8)
    ax.text(.11, 3.3, "clear above this line", fontsize=8, color=MUTED)
    ax.set(xscale="log", yscale="log", xlabel="Second period (d)", ylabel="Peak / its surroundings", xlim=(.1, 13))
    ax.set_xticks([.1, .3, 1, 3, 10], ["0.1", "0.3", "1", "3", "10"])
    ax.set_yticks([1, 10, 100], ["1", "10", "100"])
    ax.minorticks_off()
    ax.legend(loc="upper left", bbox_to_anchor=(0, -.17), fontsize=9)
    return save(fig, "fig_isolation.png")


def rates():
    """Our rates beside published ones."""
    r = pd.read_csv(D / "summary.csv").set_index(["stars", "what"])
    f = pd.read_csv(D / "first_rules_rates.csv")
    f = f[(f.flux == "pdcsap") & (f.stars == "all") & (f.split == 1.3) & (f.what == "separate")].iloc[0]
    rows = [("First rules (not trusted)", f, GREY)]
    rows += [(n, r.loc[("all", w)], ORANGE) for n, w in (("Amended rules, every case", "every case"), ("Clear peaks", "clear"), ("Clear peaks, no neighbour known", "clear, no neighbour named"))]
    fig, ax = plt.subplots(figsize=(7.4, 3.3))
    for y, (_, q, c) in enumerate(rows):
        ax.plot([100 * q.lo, 100 * q.hi], [y, y], color=c, lw=2.5)
        ax.plot(100 * q.rate, y, "o", ms=8, color=c)
    ax.plot(2, 4, "o", ms=8, color=BLUE)
    ax.plot([5, 13], [5, 5], "-", color=BLUE, lw=5, solid_capstyle="round")
    ax.set(yticks=range(6), yticklabels=[n for n, _, _ in rows] + ["Published: TARS and Kepler, about", "Published: young clusters, range"],
           xlabel="Stars with a separate second signal (%)", xlim=(0, 24))
    ax.invert_yaxis()
    ax.grid(axis="x", color="#e6e6e6")
    ax.set_axisbelow(True)
    return save(fig, "fig_rates.png")


def kepler():
    """Strength in Kepler relative to TESS: the second signals, and the main signals as a control."""
    d = pd.read_csv(D / "kepler_check.csv")
    d["grade"] = np.where(d.clear & d.named, "named", np.where(d.clear, "clear", "hump"))
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    c = d[d.isolation1_kepler.notna()]
    ax.plot(c.p1_tess, c.amp1_kepler / c.amp1_tess, "x", ms=6, color=MUTED, label=f"main signal up to 12 d, as a control ({len(c)})")
    for k, col, lab in KINDS:
        g = d[d.grade == k]
        ax.plot(g.p2_tess, g.ratio, "o", ms=7, color=col, mec="white", mew=.7, label=f"second signal: {lab} ({len(g)})")
    ax.axhline(1, color=MUTED, lw=.8, ls=":")
    ax.axhspan(5e-4, .2, color="#f2f2f2", lw=0, zorder=0)
    ax.text(12.5, .15, "gone in Kepler", fontsize=8.5, color=MUTED, ha="right", va="center")
    ax.text(.105, 1.12, "same strength", fontsize=8.5, color=MUTED, va="bottom")
    ax.set(xscale="log", yscale="log", xlim=(.1, 13), ylim=(5e-4, 5), xlabel="Period (d)", ylabel="Strength in Kepler / strength in TESS")
    ax.set_xticks([.1, .3, 1, 3, 10], ["0.1", "0.3", "1", "3", "10"])
    ax.set_yticks([.001, .01, .1, 1], ["0.001", "0.01", "0.1", "1"])
    ax.minorticks_off()
    ax.legend(loc="upper left", bbox_to_anchor=(0, -.15), fontsize=9)
    return save(fig, "fig_kepler.png")


def k2():
    """K2 stars with two known periods: which second periods does the TESS search find?"""
    d = pd.read_csv(D / "k2_recovery.csv").query("flux == 'pdcsap'")
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    for q, c, m, lab in ((d[d.found], ORANGE, "o", "found"), (d[~d.found & d.present], BLUE, "s", "visible in TESS, but not reported"), (d[~d.found & ~d.present], GREY, "X", "not visible in TESS")):
        ax.plot(q.Tmag, 100 * q.amp2, m, ms=7, color=c, mec="white", mew=.7, label=f"{lab} ({len(q)})")
    ax.axvspan(8, 13.5, color="#f2f2f2", lw=0, zorder=0)
    ax.text(8.1, 13, "brightness of our rotators", fontsize=8.5, color=MUTED, va="center")
    ax.set(yscale="log", ylim=(.01, 20), xlabel="TESS magnitude (fainter to the right)", ylabel="Strength of the second signal in TESS (%)")
    ax.set_yticks([.01, .1, 1, 10], ["0.01", "0.1", "1", "10"])
    ax.minorticks_off()
    ax.legend(loc="upper left", bbox_to_anchor=(0, -.15), fontsize=9)
    return save(fig, "fig_k2.png")


ALL = (periods, isolation, rates, kepler, k2)


if __name__ == "__main__":
    for f in ALL:
        f()
