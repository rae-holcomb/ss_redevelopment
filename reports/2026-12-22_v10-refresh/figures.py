"""Every figure of this report from data/ (a few seconds). Imported by notebook.ipynb."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
D, F = HERE / "data", HERE / "figures"
NAMES = {"a_fy": "A, full-year (852)", "a_as": "A, assigned (852)", "b_fy": "B, full-year (1000)", "b_as": "B, assigned (1000)",
         "synth": "synthetic (200)"}
STEPS = {"v9": "_v9", "base": "same code,\nnew laptop", "c34": "+ mission,\nwrong split", "c1": "+ evolving\nspots", "c2": "+ shortest\nperiod"}
SYS, OTH, OK = "#7b1fa2", "#c62828", "#2e7d32"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})


def save(fig, name):
    fig.tight_layout()
    fig.savefig(F / name, dpi=130, bbox_inches="tight")
    return fig


def steps():
    """Success and wrong counts after each change, in the four judging runs."""
    r = pd.read_csv(D / "rates.csv").query("bin == 'all'")
    fig, ax = plt.subplots(2, 4, figsize=(13, 5.6), sharex=True)
    for j, s in enumerate(list(NAMES)[:4]):
        d = r[r.set == s].set_index("step").loc[list(STEPS)]
        x = np.arange(len(d))
        ax[0, j].plot(x, d.n_success, "o-", color=OK)
        ax[0, j].set_ylim(d.n_success.min() - 8, d.n_success.max() + 8)
        ax[1, j].bar(x, d.n_wrong_other, color=OTH, label="other")
        ax[1, j].bar(x, d.n_wrong_systematic, bottom=d.n_wrong_other, color=SYS, label="systematic")
        for i in x:
            ax[0, j].annotate(d.n_success.iloc[i], (i, d.n_success.iloc[i]), xytext=(0, 6), textcoords="offset points", ha="center")
            ax[1, j].text(i, d.n_wrong.iloc[i] + 0.5, d.n_wrong.iloc[i], ha="center")
        ax[1, j].axhline(d.n_wrong["v9"], color="k", ls=":", lw=1)
        ax[1, j].set_ylim(0, 41)
        ax[0, j].set_title(NAMES[s])
        ax[1, j].set_xticks(x, STEPS.values(), fontsize=7, rotation=40, ha="right")
    ax[0, 0].set_ylabel("successful stars")
    ax[1, 0].set_ylabel("wrong stars (dotted: _v9)")
    ax[1, 0].legend(frameon=False, loc="upper left")
    return save(fig, "steps.png")


def by_bin():
    """Change in the number of successful and wrong stars per period bin, _v9 -> proposed _v10."""
    r = pd.read_csv(D / "rates.csv")
    bins = ["<1d", "1-3d", "3-10d", "10-30d", ">30d"]
    fig, ax = plt.subplots(1, 4, figsize=(13, 3), sharey=True)
    for a, s in zip(ax, NAMES):
        p = r[(r.set == s) & r.bin.isin(bins)].pivot(index="bin", columns="step", values=["n_success", "n_wrong"]).loc[bins]
        x = np.arange(5)
        a.bar(x - 0.2, p["n_success"]["c2"] - p["n_success"]["v9"], 0.4, color=OK, label="success")
        a.bar(x + 0.2, p["n_wrong"]["c2"] - p["n_wrong"]["v9"], 0.4, color=OTH, label="wrong")
        a.axhline(0, color="k", lw=0.8)
        a.set_xticks(x, bins)
        a.set_title(NAMES[s])
        a.set_xlabel("true period")
    ax[0].set_ylabel("change in stars, _v9 to _v10")
    ax[0].legend(frameon=False)
    return save(fig, "by_bin.png")


def limit():
    """The limit against cadence, and the candidates it removes."""
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
    c = np.geomspace(1.5, 40, 300)
    ax[0].plot(c, np.maximum(6 * c / 60, 1), color=OK, lw=2, label="now: max(6 cadences, 1 h)")
    ax[0].plot(c, 4 * c / 60, color="0.6", ls="--", label="before: 4 cadences")
    for n, m in {"2 min": 2, "200 s": 200 / 60, "10 min": 10, "Roman 12.1 min": 12.1, "30 min": 30}.items():
        y = max(6 * m / 60, 1)
        ax[0].plot(m, y, "o", color=OK)
        ax[0].annotate(f"{n}\n{y / 24:.4f} d", (m, y), xytext=(28, -22) if m == 12.1 else (-8 if m == 10 else 0, 7),
                       textcoords="offset points", ha="center", fontsize=8)
    ax[0].set(xscale="log", yscale="log", xlabel="cadence [min]", ylabel="shortest period searched [h]", ylim=(0.1, 7))
    ax[0].legend(frameon=False, loc="lower right")
    k = pd.read_csv(D / "short_candidates.csv")
    b = np.linspace(0.05, 0.25, 41)
    for s, col, lab in (("c1", "0.6", "before"), ("c2", OK, "after")):
        ax[1].hist(k[k.step == s].P0, b, histtype="step", color=col, lw=1.8, label=lab)
    ax[1].axvline(0.125, color="k", ls=":")
    ax[1].set(xlabel="candidate period [d]", ylabel="candidates sent to the fit\n(all five runs)")
    ax[1].legend(frameon=False)
    return save(fig, "limit.png")


def short_periods():
    """Stars with true P < 0.5 d: what was reported before and after."""
    d = pd.read_csv(D / "short_period_stars.csv")
    fig, ax = plt.subplots(1, 5, figsize=(14, 3.3), sharex=True, sharey=True)
    col = {"correct": OK, "diffrot": "#81c784", "half": "#f9a825", "double": "#ef6c00", "wrong_other": OTH, "wrong_systematic": SYS}
    for a, s in zip(ax, NAMES):
        e = d[d.set == s]
        a.plot([0.1, 0.5], [0.1, 0.5], color="0.8")
        a.scatter(e.P_true, e.P_base, s=40, facecolors="none", edgecolors="0.4", label="before")
        a.scatter(e.P_true, e.P_v10, s=12, c=[col.get(o, "none") for o in e.v10])
        n = e[e.v10 == "none"]
        a.plot(n.P_true, np.full(len(n), 0.07), "|", color="0.5")
        a.axvline(0.125, color="k", ls=":")
        a.set(xscale="log", yscale="log", xlabel="true period [d]", title=f"{NAMES[s].split(' (')[0]}\nbelow limit: {(e.P_true < 0.125).sum()}")
        a.set_xticks([0.1, 0.2, 0.3, 0.5], ["0.1", "0.2", "0.3", "0.5"])
        a.minorticks_off()
    ax[0].set_ylabel("reported period [d]\n(ticks at the bottom: declined)")
    ax[0].legend(frameon=False, loc="upper left")
    return save(fig, "short_periods.png")


def chance():
    """Systematic matches against what chance would give."""
    c = pd.read_csv(D / "chance_matches.csv")
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.4), sharey=True)
    x = np.arange(4)
    for a, n, e, t in ((ax[0], "n_noise", "chance_noise", "noise source's own period"), (ax[1], "n_orbit", "chance_orbit", "TESS orbit, 13.7 d")):
        a.bar(x - 0.2, c[n], 0.4, color=SYS, label="found")
        a.bar(x + 0.2, c[e], 0.4, color="0.7", label="expected by chance")
        a.set_xticks(x, [NAMES[s].split(" (")[0].replace(", ", "\n") for s in c.set])
        a.set_title(t)
    ax[0].errorbar(x + 0.2, c.chance_noise, yerr=[np.zeros(4), c.chance_noise_p95 - c.chance_noise], fmt="none", color="k", capsize=3)
    ax[0].set_ylabel("wrong answers within 10%")
    ax[0].legend(frameon=False)
    return save(fig, "chance.png")


def worse():
    """Light curve and ACF of every star that got worse through the evolving-spots check."""
    z = np.load(D / "worse_stars.npz")
    keys = sorted({k.split("_")[0] for k in z.files})
    fig, ax = plt.subplots(len(keys), 2, figsize=(13, 2.1 * len(keys)), gridspec_kw=dict(width_ratios=(1, 1.6)))
    for a, k in zip(ax, keys):
        P, lo, hi, got, noise = z[f"{k}_info"]
        s, before, after = z[f"{k}_lab"]
        a[0].plot(z[f"{k}_t"], 100 * z[f"{k}_f"], ",", color="0.3")
        a[0].set_title(f"{k}: {before} → {after} ({NAMES[s].split(' (')[0]})", fontsize=8, loc="left")
        a[0].set_ylabel("flux [%]")
        lag, acf = z[f"{k}_lag"], z[f"{k}_acf"]
        m = lag <= min(8 * got, lag[-1])
        a[1].plot(lag[m], acf[m], color="k", lw=0.9)
        for n in range(1, 9):
            if n * got <= lag[m][-1]:
                a[1].axvline(n * got, color=OTH, lw=0.9, label="reported" if n == 1 else None)
            if n == 1 and P <= lag[m][-1]:
                a[1].axvline(P, color=OK, ls="--", label="true")
            if n == 1 and noise <= lag[m][-1]:
                a[1].axvline(noise, color=SYS, ls=":", lw=2, label="noise source's own")
        a[1].set_title(f"true {P:.2f} d, reported {got:.2f} d, noise source {noise:.2f} d", fontsize=8, loc="left")
        a[1].legend(frameon=False, fontsize=7, loc="upper right")
        a[1].set_ylabel("ACF")
    ax[-1, 0].set_xlabel("time [d]")
    ax[-1, 1].set_xlabel("lag [d]")
    return save(fig, "worse.png")


ALL = (steps, by_bin, worse, limit, short_periods, chance)
if __name__ == "__main__":
    for f in ALL:
        f()
