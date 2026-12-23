"""Pages of the second signals found: light curve, strength against period with the main signal removed, and both signals folded (P174 stage 2).

Usage: python tools/two_signals/show.py <folder with known_rotators.csv> <output folder> [--which separate|unresolved|quiet]
"""
import argparse
from pathlib import Path

import search as s
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#191919", "#666666"
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "axes.titlesize": 8.5, "savefig.dpi": 110})


def cleaned(x, periods, p):
    """Every sector with `periods` and slow variation removed: (t, residual)."""
    cut = 5.0 if p < 2 else 12.5 if p < 5 else 30.75
    out = []
    for t, f in x:
        q = s.basis(np.column_stack([s.slow_terms(t, cut)] + [s.main_terms(t, r) for r in periods]))
        out.append((t, f - q @ (q.T @ f)))
    return out


def folded(ax, x, p, color):
    """Each sector folded with its own zero phase (peak of the fitted sine at 0.25), thin; median of all thick."""
    ph, y = [], []
    for t, f in x:
        w = 2 * np.pi * t / p
        a, b = np.linalg.lstsq(np.c_[np.sin(w), np.cos(w)], f, rcond=None)[0]
        ph.append((t / p + np.arctan2(b, a) / (2 * np.pi)) % 1)
        y.append(100 * f)
    ph, y = np.concatenate(ph), np.concatenate(y)
    ax.plot(ph, y, ".", ms=1, color="#c9c9c9", rasterized=True)
    e = np.linspace(0, 1, 26)
    i = np.digitize(ph, e) - 1
    m = [np.median(y[i == j]) if (i == j).sum() > 3 else np.nan for j in range(25)]
    ax.plot((e[1:] + e[:-1]) / 2, m, color=color, lw=2)
    lo, hi = np.percentile(y, [1, 99])
    ax.set_ylim(lo - 0.15 * (hi - lo), hi + 0.15 * (hi - lo))


def row(axes, r, fl):
    x = s.load(r.path, fl)
    lev, _, _ = s.levels(fl, r.Tmag, len(x), r.tic)
    t, f = x[0]
    axes[0].plot(t, 100 * f, ".", ms=1.5, color=INK)
    axes[0].set_title(f"TIC {r.tic}  {r.source}  T={r.Tmag:.1f}")
    axes[0].set(xlabel="Days (first sector)", ylabel="Flux (%)")
    S = s.share(*s.spectra(x, [r.p1])) / lev
    axes[1].plot(s.PER, S, color=BLUE, lw=.8)
    axes[1].axvline(r.p2, color=ORANGE, lw=1, ls="--")
    axes[1].axvline(r.p1, color=MUTED, lw=1, ls=":")
    axes[1].axhline(r.limit, color=MUTED, lw=.6)
    axes[1].set(xscale="log", yscale="symlog", xlim=(.1, 13), xlabel="Period (d)", ylabel="Strength S")
    axes[1].set_xticks([.1, .3, 1, 3, 10], ["0.1", "0.3", "1", "3", "10"])
    axes[1].set_title(f"after removing {r.p1:.2f} d; S={r.S:.0f}, {r.rep:.0f} of {len(x)} sectors")
    folded(axes[2], cleaned(x, [], min(r.p1, 12)), r.p1, BLUE)
    axes[2].set_title(f"main, {r.p1:.3f} d")
    folded(axes[3], cleaned(x, [r.p1], r.p2), r.p2, ORANGE)
    axes[3].set_title(f"second, {r.p2:.3f} d")
    for a in axes[2:]:
        a.set_xlabel("Phase")


def pages(d, out, name, fl, per=7):
    out.mkdir(parents=True, exist_ok=True)
    d = d.reset_index(drop=True)
    for i in range(0, len(d), per):
        g = d.iloc[i:i + per]
        fig, ax = plt.subplots(len(g), 4, figsize=(12, 1.9 * len(g)), squeeze=False, gridspec_kw=dict(width_ratios=[1.5, 1.4, 1, 1]))
        for a, r in zip(ax, g.itertuples()):
            row(a, r, fl)
        fig.tight_layout()
        fig.savefig(out / f"{name}_{i // per + 1}.png")
        plt.close(fig)
    print(name, len(d))


def main():
    import json
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--which", default="separate")
    ap.add_argument("--flux", default="pdcsap")
    ap.add_argument("--tics", type=int, nargs="*", help="only these stars, on one page")
    a = ap.parse_args()
    k = json.load(open(a.folder / "limit.json"))[a.flux]
    d = pd.read_csv(a.folder / f"peaks_{a.flux}.csv.gz")
    src = s.quiet_table().assign(source="quiet") if a.which == "quiet" else s.rotators()
    cls = "separate" if a.which == "quiet" else a.which
    d = d[d.cls.eq(cls) & (d.S >= k) & (d.n_repeat >= 2) & (d.cycles >= 3)].sort_values("S", ascending=False).drop_duplicates("tic")
    d = d.drop(columns=["p1_cat"]).merge(src[["tic", "source", "Tmag", "path"]], on="tic").assign(limit=k).rename(columns=dict(n_repeat="rep"))
    if a.tics:
        pages(d.set_index("tic").loc[a.tics].reset_index(), a.out, "examples", a.flux, len(a.tics))
    else:
        pages(d.sort_values("p2"), a.out, f"{a.which}_{a.flux}", a.flux)


if __name__ == "__main__":
    main()
