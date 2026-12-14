"""Tables and figures for the P58 report. `--collect` refreshes data/ from baselines + runs/; otherwise plots from data/."""
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA, FIG = HERE / "data", HERE / "figures"
RUNS = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs/ranker_p62")
BL = ROOT / "benchmarks" / "baselines"
MODES = ("fullyear", "assigned")
HAND, RANK = "#4C78A8", "#E1812C"


def collect():
    """Write data/summary.csv (ranker + hand by target), data/by_class.csv, data/dropped.csv."""
    rows = []
    for ver, d in (("v1 (874)", "base"), ("v2 (852)", "clean_v2")):
        s = pd.read_csv(RUNS / d / "summary.csv")
        s = s[(s.bin == "all") & s.set.isin(["dev_medium", "dev_medium_b"])
              & (s.rule.eq("hand") | s.rule.str.startswith("head_perbin_p"))]
        rows.append(s.assign(version=ver))
    pd.concat(rows)[["version", "rule", "set", "mode", "n", "success", "wrong"]].to_csv(DATA / "summary.csv", index=False)
    keep = set(pd.read_csv(ROOT / "datasets/dev_medium_clean_v2.csv").star_id)
    cls, drop = [], []
    for m in MODES:
        ps = pd.read_csv(BL / f"dev_medium_clean_v2_{m}_v9_tables/per_star.csv")
        for c, g in ps.groupby("noise_class"):
            cls.append(dict(mode=m, noise_class=c, n=len(g), n_wrong=int(g.final_outcome.eq("wrong").sum())))
        old = pd.read_csv(BL / f"dev_medium_clean_{m}_v9_tables/per_star.csv")
        drop.append(old[~old.star_id.isin(keep)].assign(mode=m)[
            ["mode", "star_id", "noise_tic", "true_period", "final_period", "final_outcome", "noise_P_ref"]])
    pd.DataFrame(cls).to_csv(DATA / "by_class.csv", index=False)
    pd.concat(drop).to_csv(DATA / "dropped.csv", index=False)


def fig_before_after():
    """Success and wrong on the old and new dev_medium, hand and ranker."""
    s = pd.read_csv(DATA / "summary.csv")
    s = s[(s.set == "dev_medium") & s.rule.isin(["hand", "head_perbin_p0.85"])]
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.6))
    for ax, col in zip(axs, ("success", "wrong")):
        for j, (rule, name, c) in enumerate((("hand", "hand", HAND), ("head_perbin_p0.85", "ranker", RANK))):
            for k, ver in enumerate(("v1 (874)", "v2 (852)")):
                v = [s[(s.rule == rule) & (s["mode"] == m) & (s.version == ver)][col].iloc[0] for m in MODES]
                x = np.arange(2) + (j * 2 + k - 1.5) * 0.2
                b = ax.bar(x, v, 0.18, color=c, alpha=0.4 if k == 0 else 1, label=f"{name}, {ver} stars")
                ax.bar_label(b, fmt="%.3f", fontsize=7)
        ax.set_xticks([0, 1], ["full-year", "assigned"]); ax.set_ylabel(f"{col} fraction"); ax.margins(y=0.15)
    axs[0].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(FIG / "before_after.png", dpi=150); return fig


def fig_pick():
    """Ranker wrong rate vs target precision, against the hand limit, all four tables."""
    s = pd.read_csv(DATA / "summary.csv")
    s = s[s.version == "v2 (852)"]
    fig, axs = plt.subplots(1, 4, figsize=(13, 3.2))
    for ax, (st, m) in zip(axs, [(a, b) for a in ("dev_medium", "dev_medium_b") for b in MODES]):
        g = s[(s.set == st) & (s["mode"] == m)]
        r = g[g.rule != "hand"]; t = r.rule.str[-4:].astype(float)
        ok = (t >= 0.80) & (t <= 0.90)
        ax.plot(t[ok], r.wrong[ok], "o-", color=RANK, ms=4, label="ranker")
        ax.axhline(g[g.rule == "hand"].wrong.iloc[0], color=HAND, ls="--", label="hand (limit)")
        ax.axvline(0.85, color="0.6", lw=1, ls=":"); ax.set_title(f"{st} {m}", fontsize=9); ax.set_xlabel("target precision")
    axs[0].set_ylabel("wrong fraction"); axs[0].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(FIG / "pick.png", dpi=150); return fig


def fig_class():
    """Hand wrong rate on quiet vs common-mode noise sources (Wilson 95% intervals)."""
    d = pd.read_csv(DATA / "by_class.csv")
    fig, ax = plt.subplots(figsize=(5.5, 3.5))
    for j, (c, col) in enumerate((("quiet", HAND), ("systematic_common_mode", RANK))):
        g = d[d.noise_class == c].set_index("mode").loc[list(MODES)]
        p, n, z = (g.n_wrong / g.n).to_numpy(), g.n.to_numpy(), 1.96
        mid = (p + z**2 / (2 * n)) / (1 + z**2 / n); h = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / (1 + z**2 / n)
        ax.errorbar(np.arange(2) + (j - .5) * .2, p, yerr=np.clip([p - mid + h, mid + h - p], 0, None), fmt="o", color=col, capsize=3, label=f"{c} (n={n[0]})")
    ax.set_xticks([0, 1], ["full-year", "assigned"]); ax.set_xlim(-.5, 1.5); ax.set_ylim(0); ax.set_ylabel("hand wrong fraction"); ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(FIG / "noise_class.png", dpi=150)
    for m in MODES:
        g = d[d["mode"] == m].set_index("noise_class"); a, b = g.loc["quiet"], g.loc["systematic_common_mode"]
        print(m, f"quiet {a.n_wrong}/{a.n}, common-mode {b.n_wrong}/{b.n}, Fisher p =",
              round(fisher_exact([[a.n_wrong, a.n - a.n_wrong], [b.n_wrong, b.n - b.n_wrong]])[1], 3))
    return fig


def fig_dropped():
    """Wrong answers among the 22 dropped stars: reported period vs the noise source's own period."""
    d = pd.read_csv(DATA / "dropped.csv"); w = d[d.final_outcome == "wrong"]
    fig, ax = plt.subplots(figsize=(4.8, 4.2)); x = np.array([0.1, 40])
    for k, ls in ((1, "-"), (2, "--"), (.5, "--")):
        ax.plot(x, k * x, color="0.7", ls=ls, lw=1)
    for m, mk, c in (("fullyear", "s", HAND), ("assigned", "o", RANK)):
        g = w[w["mode"] == m]; ax.plot(g.noise_P_ref, g.final_period, mk, color=c, mfc="none", label=f"{m} ({len(g)} wrong)")
    ax.set(xscale="log", yscale="log", xlabel="noise source's own period (d)", ylabel="reported period (d)"); ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(FIG / "dropped_wrong.png", dpi=150)
    print(w[["mode", "star_id", "true_period", "final_period", "noise_P_ref"]].to_string(index=False)); return fig


if __name__ == "__main__":
    if "--collect" in sys.argv:
        collect()
    for f in (fig_before_after, fig_pick, fig_class, fig_dropped):
        f()
