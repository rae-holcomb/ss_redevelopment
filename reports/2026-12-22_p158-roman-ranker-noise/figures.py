"""Every figure of the report, from data/ (prepare.py). Run `python figures.py [name ...]`, or call one function per figure (the notebook does)."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "tools" / "roman_ranker")]
import noise as nz  # noqa: E402  pins BLAS threads before numpy
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from acf_utils import compute_acf  # noqa: E402

FIG, DATA = HERE / "figures", HERE / "data"
P_MAX, MAGS, RIGHT, NO_SIGNAL = 0.5 * 49.69403, (17, 19, 21), ("correct", "diffrot"), 0.1
GROUPS, LEVELS = (*nz.TYPES, "combined"), nz.LEVEL_NAMES
NAME = dict(trend="slow trend", jumps="jumps", red="correlated, 0.1-3 d", outliers="outliers", gaps="missing blocks", combined="all five")
# colour follows the set of answers in every figure
WHO = {("hand", ""): ("hand-set checks", "#8a8a8a", "s", "-"), ("frozen", "main"): ("current ranker", "#257de0", "o", "-"),
       ("retrained", "main"): ("retrained, same-rule limit", "#e0662b", "D", "-"), ("retrained", "strict"): ("retrained, strict limit", "#7b4fb5", "^", "--")}
P_EDGES = [0.1, 0.3, 1, 3, 10, P_MAX, 35.5, 200.1]
P_LABELS = ["0.1-0.3", "0.3-1", "1-3", "3-10", "10-24.8", "24.8-35.5", "35.5-200"]
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#ececec", "axes.axisbelow": True,
                     "font.size": 9.5, "axes.titlesize": 10.5, "figure.dpi": 100})


def save(fig, name):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / f"{name}.png", dpi=125, bbox_inches="tight")
    return fig


def told(t, answers, limit):
    """Outcome and period per light curve for one set of answers."""
    if answers == "hand":
        return t.final_outcome.to_numpy(), t.final_period.to_numpy()
    o = np.where(t[f"told_{limit}"], t.choice_outcome, "none")
    return o, np.where(o != "none", t.choice, np.nan)


def rows():
    s = pd.read_csv(ROOT / "datasets" / "romrot_ranker_v0.csv", float_precision="round_trip")
    d = pd.read_csv(ROOT / "datasets" / "romrot_v2a.csv", float_precision="round_trip")
    return pd.concat([s, d]).set_index("star_id", drop=False)


def day_bins(t, f, w=0.5):
    k = (t // w).astype(int)
    g = pd.DataFrame(dict(k=k, t=t, f=f)).groupby("k")
    return g.t.mean().to_numpy(), g.f.mean().to_numpy()


def fig_noise():
    r = rows()
    r = r[(r.eval_set == "validation") & (r.P_eq.between(4, 7))]
    a = nz.amplitude_over_noise(r, 19)
    row = r.iloc[int(np.argmin(np.abs(a - 1.5)))].to_dict()
    sig = nz.white_sigma_mmag(row, 19)
    fig, axs = plt.subplots(7, 3, figsize=(13, 13), sharex=True, sharey=True)
    for i, k in enumerate(("white", *GROUPS)):
        for j, lev in enumerate(LEVELS):
            ax = axs[i, j]
            if k == "white" and j:
                ax.axis("off")
                continue
            lc = nz.light_curve(row, 19, "white_v0" if k == "white" else f"{k}_{lev}")
            y = lc.flux * 1000 / (0.921 * sig)
            ax.plot(lc.time, y, ".", ms=0.8, color="#b9c4d0", rasterized=True)
            ax.plot(*day_bins(lc.time, y), ".", ms=3, color="#17324d")
            ax.set_ylim(-9, 9)
            ax.set_title("white only" if k == "white" else f"{NAME[k]}: {lev}", loc="left")
        axs[i, 0].set_ylabel("flux / point noise")
    for ax in axs[-1]:
        ax.set_xlabel("days")
    fig.suptitle(f"One validation star (P = {row['P_eq']:.1f} d, F146 = 19, amplitude {float(np.min(np.abs(a - 1.5))) + 1.5:.1f} x noise). Dark: half-day means. Outliers beyond the axis are cut off.", y=1.0, fontsize=10)
    fig.tight_layout()
    return save(fig, "noise_types")


def fig_levels():
    c = pd.read_csv(DATA / "conditions.csv", keep_default_na=False)
    c = c[c.who == "working"].set_index(["condition", "answers", "limit"])
    panels = [("right_pct", "right period,\n% of stars up to 24.8 d", None), ("no_signal", "periods for stars with\nno visible signal", 0.01 * c.n_no_signal.iloc[0]),
              ("bad", "bad answers\nin 3,000 light curves", 45), ("beyond", "false periods,\nstars beyond 24.8 d", 0.027 * c.n_beyond.iloc[0]), ("short", "false periods below 0.35 d\non slow stars", 0.005 * c.n_slow.iloc[0])]
    fig, axs = plt.subplots(len(panels), 6, figsize=(14, 12.5), sharex=True, sharey="row")
    for i, (q, lab, lim) in enumerate(panels):
        for j, k in enumerate(GROUPS):
            ax = axs[i, j]
            for w, (name, col, mk, ls) in WHO.items():
                ax.plot(range(4), [c.loc[(x, *w), q] for x in ("white_v0", *(f"{k}_{lev}" for lev in LEVELS))], ls, color=col, marker=mk, ms=5, lw=1.6, label=name)
            if lim:
                ax.axhline(lim, color="#c8402f", lw=1, ls=":", label="highest allowed by the plan")
                ax.set_yscale("symlog", linthresh=10)
            if not i:
                ax.set_title(NAME[k])
            ax.set_xticks(range(4), ["white", *LEVELS])
        axs[i, 0].set_ylabel(lab)
    fig.legend(*axs[1, 0].get_legend_handles_labels(), loc="upper center", ncol=5, frameon=False, bbox_to_anchor=(0.5, 1.02))
    fig.tight_layout()
    return save(fig, "by_noise_level")


def fig_where(condition=None):
    """Reported against true period for every bad answer of the current and the retrained ranker, by noise type at the mid level."""
    d = pd.read_csv(DATA / "validation_stars.csv.gz")
    lev = "mid" if condition is None else condition
    fig, axs = plt.subplots(3, 6, figsize=(14, 7.4), sharex=True, sharey=True)
    for i, w in enumerate((("hand", ""), ("frozen", "main"), ("retrained", "strict"))):
        for j, k in enumerate(GROUPS):
            t = d[(d.condition == f"{k}_{lev}") & (d.ranker == ("frozen" if w[0] == "hand" else w[0]))]
            o, p = told(t, *w)
            b = (o != "none") & (~np.isin(o, RIGHT) | (t.snr < NO_SIGNAL).to_numpy())
            ns = (t.snr < NO_SIGNAL).to_numpy()
            ax = axs[i, j]
            ax.plot([0.1, 200], [0.1, 200], color="#cfcfcf", lw=1)
            ax.plot(t.true_period[b & ~ns], p[b & ~ns], "o", ms=3.5, color=WHO[w][1], alpha=0.7, mew=0, label="visible signal")
            ax.plot(t.true_period[b & ns], p[b & ns], "x", ms=5, color="#c8402f", label="no visible signal")
            ax.set(xscale="log", yscale="log")
            ax.set_title((NAME[k] + ", " + lev + "\n" if not i else "") + f"{b.sum()} bad", fontsize=9.5)
        axs[i, 0].set_ylabel(WHO[w][0].replace(", ", ",\n") + "\nreported period (d)")
    for ax in axs[-1]:
        ax.set_xlabel("true period (d)")
    axs[0, 0].legend(fontsize=7.5, frameon=False)
    fig.tight_layout()
    return save(fig, "bad_answers_by_type")


def example_rows(t, noise, title, name, who):
    R = rows()
    fig, axs = plt.subplots(len(t), 3, figsize=(14, 2.25 * len(t)), squeeze=False)
    for ax, r in zip(axs, t.itertuples()):
        lc = nz.light_curve(R.loc[r.star_id.rsplit("-m", 1)[0]].to_dict(), int(r.mag), noise if isinstance(noise, str) else r.condition)
        p, y = r.p, lc.flux * 1000
        ok = np.isfinite(y)
        lo, hi = np.nanpercentile(y, [0.7, 99.3])
        ax[0].plot(lc.time, y, ".", ms=0.8, color="#b9c4d0", rasterized=True)
        ax[0].plot(*day_bins(lc.time, y), ".", ms=3, color="#17324d")
        ax[0].set(ylim=(lo, hi), ylabel="mmag")
        ax[0].set_title(f"{r.star_id[-11:]}  F146 {int(r.mag)}  {'' if noise else NAME[r.condition.split('_')[0]] + ', ' + r.condition.split('_')[1] + ', '}amplitude / noise {r.snr:.2f}", loc="left", fontsize=9)
        lag, acf = compute_acf(lc.time, lc.flux)
        ax[1].plot(lag, acf, lw=0.9, color="#17324d")
        for x, col, lab in ((r.true_period, "#00a07a", f"true {r.true_period:.2f} d"), (p, "#c8402f", f"reported {p:.2f} d")):
            ax[1].axvline(x, color=col, lw=1.4, label=lab, ls="-" if col == "#c8402f" else "--")
        xmax = min(lag[-1], max(4 * p, 1.3 * min(r.true_period, lag[-1] / 1.3)))
        m = (lag > min(p, 0.5) * 0.3) & (lag < xmax)
        ax[1].set(xlim=(0, xmax), ylim=(np.min(acf[m]) - 0.02, np.max(acf[m]) + 0.02))
        ax[1].legend(fontsize=7.5, loc="upper right")
        ph = (lc.time[ok] / p) % 1
        g = pd.Series(y[ok]).groupby((ph * 25).astype(int)).median()
        ax[2].plot(ph, y[ok], ".", ms=0.8, color="#b9c4d0", rasterized=True)
        ax[2].plot((g.index + 0.5) / 25, g, "o", ms=3.5, color="#c8402f")
        ax[2].set(ylim=(lo, hi))
        ax[2].set_title(f"folded at the reported period ({r.o})", fontsize=9)
    axs[-1, 0].set_xlabel("days"), axs[-1, 1].set_xlabel("ACF lag (d)"), axs[-1, 2].set_xlabel("phase")
    fig.suptitle(title, y=1.0, fontsize=10.5)
    fig.tight_layout()
    return save(fig, name)


def fig_new_false():
    """Bad answers of the current ranker that it does not give on white noise: for each noise type, the most confident at the mid level."""
    d = pd.read_csv(DATA / "validation_stars.csv.gz")
    d = d[d.ranker == "frozen"]
    o, p = told(d, "frozen", "main")
    d["o"], d["p"] = o, p
    d["b"] = (o != "none") & (~np.isin(o, RIGHT) | (d.snr < NO_SIGNAL))
    old = set(d.star_id[(d.condition == "white_v0") & d.b])
    pick = []
    for k in GROUPS:
        for lev in ("mid", "high"):
            g = d[(d.condition == f"{k}_{lev}") & d.b & ~d.star_id.isin(old)].sort_values("conf", ascending=False)
            if len(g):
                pick.append(g.iloc[[0]])
                break
    return example_rows(pd.concat(pick), None, "New bad answers of the current ranker: the most confident one per noise type", "new_false_periods", "frozen")


def fig_red_false():
    """Correlated noise alone: periods the current ranker reports for stars with no visible signal, spread over its confidences."""
    d = pd.read_csv(DATA / "validation_stars.csv.gz")
    d = d[(d.ranker == "frozen") & (d.condition == "red_mid") & (d.snr < NO_SIGNAL) & d.told_main].sort_values("conf", ascending=False)
    d["o"], d["p"] = "confidence " + d.conf.map("{:.2f}".format), d.choice
    return example_rows(d.iloc[[0, len(d) // 4, len(d) // 2, 3 * len(d) // 4]], None, "Periods from correlated noise alone: four of the current ranker's answers for stars with no visible signal", "noise_only_periods", "frozen")


def fig_dev():
    c = pd.read_csv(DATA / "dev_counts.csv", keep_default_na=False)
    e = pd.read_csv(DATA / "dev_stars.csv.gz")
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.2), gridspec_kw=dict(width_ratios=[1.15, 1, 1.5]))
    x = np.arange(3)
    for i, (w, (name, col, mk, _)) in enumerate(WHO.items()):
        t = e[e.ranker == ("frozen" if w[0] == "hand" else w[0])]
        o, p = told(t, *w)
        t = t.assign(ok=np.isin(o, RIGHT), pb=pd.cut(t.true_period, P_EDGES, labels=P_LABELS, include_lowest=True))
        f = t[t.true_period <= P_MAX]
        axs[0].bar(x + (i - 1.5) * 0.2, 100 * f.groupby("mag").ok.mean(), 0.18, color=col, label=name)
        s = c[(c.answers == w[0]) & (c.limit == w[1])]
        q = s[s.who == "working"].iloc[0]
        axs[1].plot(q.bad, 100 * q.right / q.n_find, mk, ms=9, color=col, mec="white", zorder=3)
        q = s[s.who != "working"]
        axs[1].plot(q.bad, 100 * q.right / q.n_find, mk, ms=4, color=col, alpha=0.45)
        axs[2].plot(range(5), 100 * f.groupby("pb", observed=True).ok.mean(), mk + "-", color=col, ms=5)
    axs[0].set_xticks(x, [f"F146 = {m}" for m in MAGS])
    axs[0].set_ylabel("right period, % of stars up to 24.8 d")
    axs[0].legend(fontsize=8, frameon=False, loc="upper right")
    axs[0].set_ylim(0, 1.45 * axs[0].get_ylim()[1])
    axs[1].set(xlabel="bad answers in 9,000 light curves", ylabel="right, %, three magnitudes", title="large: average, small: single seeds")
    axs[2].set_xticks(range(5), P_LABELS[:5])
    axs[2].set(xlabel="true period (d)", ylabel="right, %", title="by period, three magnitudes")
    fig.tight_layout()
    return save(fig, "test_stars")


def fig_unseen():
    u = pd.read_csv(DATA / "unseen_stars.csv.gz")
    order = ["fast rotator", "DSCT", "RRLYR", "CEP", "T2CEP", "ELL", "ECL", "HB"]
    lab = dict(zip(order, ["fast rotators\n0.03-0.1 d", "delta Scuti", "RR Lyrae", "Cepheids", "type II\nCepheids", "ellipsoidal\nbinaries", "eclipsing\nbinaries", "heartbeat\nstars"]))
    cats = [("right", "#257de0"), ("half", "#8ec1f5"), ("double", "#f2b233"), ("wrong", "#c8402f"), ("declined", "#d5d5d5")]
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.3), sharey=True)
    for ax, w in zip(axs, (("hand", ""), ("frozen", "main"), ("retrained", "main"))):
        t = u[u.ranker == ("frozen" if w[0] == "hand" else w[0])]
        o, _ = told(t, *w)
        t = t.assign(o=pd.Series(o, index=t.index).replace(dict(correct="right", diffrot="right", none="declined")))
        g = t.groupby("kind").o.value_counts(normalize=True).unstack(fill_value=0).reindex(order)
        left = np.zeros(len(order))
        for k, col in cats:
            v = 100 * g[k].to_numpy() if k in g else np.zeros(len(order))
            ax.barh(range(len(order)), v, left=left, color=col, label=k, edgecolor="white", lw=1)
            left += v
        ax.set_title(WHO[w][0])
        ax.set_yticks(range(len(order)), [f"{lab[k]} (n = {(t.kind == k).sum()})" for k in order])
        ax.set_xlabel("% of light curves")
        ax.grid(axis="y", visible=False)
    axs[0].invert_yaxis()
    fig.legend(*axs[0].get_legend_handles_labels(), ncol=5, loc="upper center", bbox_to_anchor=(0.5, 1.06), frameon=False)
    fig.tight_layout()
    return save(fig, "unseen_types")


ALL = dict(noise=fig_noise, levels=fig_levels, where=fig_where, new_false=fig_new_false, red_false=fig_red_false, dev=fig_dev, unseen=fig_unseen)
if __name__ == "__main__":
    for k in sys.argv[1:] or ALL:
        ALL[k]()
        print(k)
