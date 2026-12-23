"""Figures for the two-signal literature report, drawn from the small tables in data/ (published numbers only)."""
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).parent
DATA, FIG = HERE / "data", HERE / "figures"
BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#191919", "#666666"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": MUTED,
                     "text.color": INK, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": INK,
                     "axes.titlesize": 10.5, "axes.titlelocation": "left", "savefig.dpi": 160, "legend.frameon": False})


def save(fig, name):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / name, bbox_inches="tight")
    return fig


def dots(ax, x, g, color, label=None):
    y = 100 * g.rate
    ax.errorbar(x, y, yerr=[y - 100 * g.lo, 100 * g.hi - y], fmt="o", ms=6, lw=1.6, color=color, label=label)


def rates():
    d = pd.read_csv(DATA / "published_rates.csv")
    rows = [("reinhold13", "Kepler, active stars (Reinhold+ 2013)", "range ≥ 0.3%"),
            ("pleiades", "K2 Pleiades (Rebull+ 2016)", "≳ 0.3%"), ("taurus", "K2 Taurus (Rebull+ 2020)", "none found in the text"),
            ("usco", "K2 Upper Sco + ρ Oph (Rebull+ 2018)", "none found in the text"), ("praesepe", "K2 Praesepe (Rebull+ 2017)", "none found in the text"),
            ("douglas17", "K2 Praesepe (Douglas+ 2017)", "none found in the text"),
            ("rappaport14", "Kepler M dwarfs, P < 2 d (Rappaport+ 2014)", "peak > 4× local mean"),
            ("ucl_lcc", "TESS UCL/LCC (Rebull+ 2022)", "none found in the text"),
            ("fetherolf23", "TESS 2-min variables (Fetherolf+ 2023)", "2nd peak power > 0.1"),
            ("tars", "TESS all-sky rotators (Boyle+ 2026)", "2nd peak power > 0.2"),
            ("santos19", "Kepler K and M dwarfs (Santos+ 2019)", "by eye, in two apertures")]
    fig, ax = plt.subplots(figsize=(8.6, 5))
    for i, (key, _, lim) in enumerate(rows):
        for kind, c in (("any", BLUE), ("separate", ORANGE)):
            g = d[(d.study == key) & (d.definition == kind)]
            if len(g):
                r = g.iloc[0]
                ax.plot([100 * r.lo, 100 * r.hi], [i, i], color=c, lw=2)
                ax.plot(100 * r.rate, i, "o", ms=8, color=c, mec="white", mew=1,
                        label={"any": "any second period", "separate": "well separated or strong second period only"}[kind]
                        if key == "pleiades" else None)
        ax.text(1.02, i, lim, transform=ax.get_yaxis_transform(), va="center", fontsize=9, color=MUTED)
    ax.text(1.02, -0.9, "limit on the signal", transform=ax.get_yaxis_transform(), va="center", fontsize=9)
    ax.set(yticks=range(len(rows)), yticklabels=[r[1] for r in rows], xscale="log", xlim=(1, 100), ylim=(len(rows) - .5, -1.3),
           xlabel="Share of stars that already have one period, % (log scale)")
    ax.set_xticks([1, 2, 5, 10, 20, 50, 100], ["1", "2", "5", "10", "20", "50", "100"])
    ax.minorticks_off()
    ax.grid(axis="x", color="#e6e6e6", lw=.8)
    ax.set_axisbelow(True)
    ax.legend(loc="upper center", bbox_to_anchor=(.4, -.12), ncol=2)
    return save(fig, "fig_rates.png")


def ratios():
    h = pd.read_csv(DATA / "period_ratio_hist.csv")
    h["k2"] = h[["pleiades", "praesepe", "usco", "taurus"]].sum(axis=1)
    panels = [("reinhold13", "Kepler active stars (Reinhold+ 2013): searched only within 30%"),
              ("k2", "K2 young clusters (Rebull+ 2016, 2017, 2018, 2020)"), ("ucl_lcc", "TESS UCL/LCC (Rebull+ 2022)"),
              ("fetherolf23", "TESS 2-min variables (Fetherolf+ 2023): harmonics not removed"),
              ("santos19", "Kepler K and M dwarfs (Santos+ 2019): only well separated periods")]
    fig, axes = plt.subplots(5, 1, figsize=(7.6, 8), sharex=True)
    for ax, (k, title) in zip(axes, panels):
        n = h[k].sum()
        ax.bar(h.lo, 100 * h[k] / n, width=(h.hi - h.lo) * .92, align="edge", color=BLUE)
        ax.axvline(2, color=MUTED, lw=1, ls="--")
        ax.axvline(1.3, color=ORANGE, lw=1.4)
        ax.set_title(f"{title}, n = {n:,}")
        ax.set_ylabel("% of pairs")
    axes[0].text(1.33, .75, "1.3: my\nsplit", transform=axes[0].get_xaxis_transform(), fontsize=9, va="top")
    axes[0].text(2.05, .75, "2: harmonic", transform=axes[0].get_xaxis_transform(), fontsize=9, va="top")
    axes[-1].set(xscale="log", xlim=(1, 32), xlabel="Longer period / shorter period")
    axes[-1].set_xticks([1, 1.3, 2, 3, 5, 10, 20, 30], ["1", "1.3", "2", "3", "5", "10", "20", "30"])
    axes[-1].minorticks_off()
    fig.tight_layout()
    return save(fig, "fig_period_ratios.png")


def strengths():
    s = pd.read_csv(DATA / "strength_ratio_fetherolf23.csv")
    fig, ax = plt.subplots(figsize=(6.6, 3.4))
    w = (s.hi - s.lo).iloc[0] * .9
    ax.bar(s.lo, s.other, width=w, align="edge", color=BLUE, label="other period ratios")
    ax.bar(s.lo, s.near2, width=w, align="edge", bottom=s.other, color=ORANGE, edgecolor="white", lw=.8,
           label="period ratio within 10% of 2 (maybe one signal)")
    ax.set(xlabel="Amplitude of second signal / amplitude of first", ylabel="Stars", xlim=(0, 1.3), ylim=(0, 1450))
    ax.legend(loc="upper left", fontsize=9)
    return save(fig, "fig_strength_ratio.png")


def tars():
    t = pd.read_csv(DATA / "tars_second_peak.csv")
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.3), sharey=True)
    for ax, (k, xl, title) in zip(axes, [("period", "Main period (d)", "T 11-13, 2 sectors"),
                                         ("sectors", "Sectors used", "T 11-13, main period 3-8 d"),
                                         ("Tmag", "TESS magnitude", "2 sectors, main period 3-8 d")]):
        g = t[t.split == k].reset_index(drop=True)
        dots(ax, np.arange(len(g)), g, BLUE)
        if k == "sectors":
            lab = [f"{int(a) + 1}" if b - a == 1 else f"{int(a) + 1}+" if b > 100 else f"{int(a) + 1}-{int(b)}" for a, b in zip(g.bin_lo, g.bin_hi)]
        else:
            lab = [f"{a:g}-{b:g}" for a, b in zip(g.bin_lo, g.bin_hi)]
        ax.set_xticks(range(len(g)), lab, rotation=45, ha="right")
        ax.set(xlabel=xl, title=title, ylim=(0, 20))
        ax.grid(axis="y", color="#e6e6e6", lw=.8)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("Stars with a strong\nsecond peak (%)")
    fig.tight_layout()
    return save(fig, "fig_tars_second_peak.png")


def colour():
    d = pd.read_csv(DATA / "rate_by_colour.csv")
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.5), sharey=True)
    for ax, kind, title in zip(axes, ("close", "separate"), ("Close pairs of periods", "Well separated periods")):
        for m, c, dx in (("K2", BLUE, -.08), ("TESS", ORANGE, .08)):
            g = d[(d.definition == kind) & (d.mission == m)].reset_index(drop=True)
            dots(ax, np.arange(len(g)) + dx, g, c, {"K2": "K2, four regions", "TESS": "TESS, UCL/LCC"}[m])
        ax.set_xticks(range(len(g)), ["< 1.5\n(F, G)", "1.5-2.5", "2.5-3.5", "3.5-4.5", "4.5-5.5", "> 5.5\n(mid M)"])
        ax.set(title=title, xlabel="Colour V − K", ylim=(0, 55))
        ax.grid(axis="y", color="#e6e6e6", lw=.8)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("Share of periodic stars (%)")
    axes[1].legend(loc="upper right")
    fig.tight_layout()
    return save(fig, "fig_colour.png")


if __name__ == "__main__":
    for f in (rates, ratios, strengths, tars, colour):
        f()
