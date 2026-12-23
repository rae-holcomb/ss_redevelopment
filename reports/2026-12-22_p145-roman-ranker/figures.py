"""Every figure and derived number of the report, from data/ (written by tools/roman_ranker/judge.py and prepare.py).

Run `python figures.py` for all, or import and call one function per figure (the notebook does). Numbers go to data/summary.json.
"""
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
SEASON = 70.99506944
P_MAX, MAGS, RIGHT, NO_SIGNAL = 0.5 * 49.69403, (17, 19, 21), ("correct", "diffrot"), 0.1
HAND, RANK, WARN = "#8a8a8a", "#257de0", "#c8402f"
MAG_COL = {17: "#257de0", 19: "#f47230", 21: "#00b894"}
CEILING = {17: (68, 70), 19: (61, 63), 21: (47, 48)}   # P145 scorecard report, Results 5
P_EDGES = [0.1, 0.3, 1, 3, 10, P_MAX, 35.5, 200.1]
P_LABELS = ["0.1-0.3", "0.3-1", "1-3", "3-10", "10-24.8", "24.8-35.5", "35.5-200"]
SNR_EDGES, SNR_LABELS = [0, .1, .3, 1, 3, 10, 1e5], ["<0.1", "0.1-0.3", "0.3-1", "1-3", "3-10", ">10"]
ROT_EDGES, ROT_LABELS = [0, 1, 2, 5, 15, 1e5], ["<1", "1-2", "2-5", "5-15", ">15"]
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#ececec", "axes.axisbelow": True,
                     "font.size": 9.5, "axes.titlesize": 10.5, "figure.dpi": 100})


def load() -> pd.DataFrame:
    t = pd.read_csv(DATA / "dev_stars.csv.gz")
    t["hand_right"], t["hand_told"] = t.final_outcome.isin(RIGHT), t.final_outcome != "none"
    t["choice_right"] = t.choice_outcome.isin(RIGHT)
    t["rank_right"] = t.choice_right & t.told_main
    t["find"] = t.true_period <= P_MAX
    t["pbin"] = pd.cut(t.true_period, P_EDGES, labels=P_LABELS, include_lowest=True)
    t["sbin"], t["rbin"] = pd.cut(t.snr, SNR_EDGES, labels=SNR_LABELS), pd.cut(t.decay_rot, ROT_EDGES, labels=ROT_LABELS)
    return t


def wilson(k, n):
    k, n, z = np.asarray(k, float), np.asarray(n, float), 1.96
    p = k / n
    c, h = (p + z * z / 2 / n) / (1 + z * z / n), z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / (1 + z * z / n)
    return p, np.clip(p - (c - h), 0, None), np.clip(c + h - p, 0, None)


def save(fig, name):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / f"{name}.png", dpi=130, bbox_inches="tight")
    return fig


def curve(conf, right, bad):
    o = np.argsort(-np.nan_to_num(conf, nan=-1), kind="mergesort")
    return np.cumsum(np.asarray(bad)[o]), np.cumsum(np.asarray(right)[o])


def fig_curve(t):
    seeds = pd.read_csv(DATA / "dev_seeds.csv.gz").merge(t[["star_id", "mag", "snr", "find"]], on="star_id")
    fig, axs = plt.subplots(1, 3, figsize=(12.5, 4.3), sharey=True)
    for ax, m in zip(axs, MAGS):
        g = t[t.mag == m]
        n = g.find.sum()
        for _, x in seeds[seeds.mag == m].groupby("seed"):
            r = x.choice_outcome.isin(RIGHT)
            b, k = curve(x.conf, r & x.find, ~r | (x.snr < NO_SIGNAL))
            ax.plot(b, 100 * k / n, color=RANK, lw=0.6, alpha=0.35)
        b, k = curve(g.conf, g.choice_right & g.find, ~g.choice_right | (g.snr < NO_SIGNAL))
        ax.plot(b, 100 * k / n, color=RANK, lw=2, label="ranker, limit varied (thin: single seeds)")
        ax.axhspan(*CEILING[m], color="#f0dfa8", lw=0, label="estimated ceiling, same candidates")
        for told, mk, lab in (("told_main", "o", "ranker, main limit"), ("told_loose", "D", "ranker, loose limit")):
            q = g[g[told]]
            ax.plot((~q.choice_right | (q.snr < NO_SIGNAL)).sum(), 100 * (q.choice_right & q.find).sum() / n, mk, ms=8, color=RANK, mec="white", mew=1.5, label=lab)
        ax.plot(g.hand_bad.sum(), 100 * (g.hand_right & g.find).sum() / n, "s", ms=8, color=HAND, mec="white", mew=1.5, label="hand-set checks (baseline)")
        ax.set(title=f"F146 = {m}", xlim=(-4, 260), ylim=(0, 80), xlabel="bad answers among 3,000 stars")
    axs[0].set_ylabel("right period, % of stars up to 24.8 d")
    axs[0].legend(loc="lower right", fontsize=8, frameon=True, edgecolor="none")
    fig.tight_layout()
    return save(fig, "right_against_bad")


def fig_period(t):
    fig, axs = plt.subplots(1, 3, figsize=(12.5, 4), sharey=True)
    labs = P_LABELS[:5]
    for ax, m in zip(axs, MAGS):
        g = t[(t.mag == m) & t.find].groupby("pbin", observed=True)
        n = g.size()[labs]
        for col, c, dx, mk, lab in (("hand_right", HAND, -.08, "s", "hand-set checks"), ("rank_right", RANK, .08, "o", "ranker, main limit")):
            p, lo, hi = wilson(g[col].sum()[labs], n)
            ax.errorbar(np.arange(5) + dx, 100 * p, 100 * np.array([lo, hi]), fmt=mk + "-", color=c, ms=7, lw=1.5, mec="white", capsize=0, label=lab)
        ax.set(title=f"F146 = {m}", xticks=range(5), xticklabels=labs, xlabel="true period (d)", ylim=(0, 85))
    axs[0].set_ylabel("right period reported (%)")
    axs[0].legend(frameon=False, loc="lower left")
    fig.tight_layout()
    return save(fig, "success_by_period")


def fig_change(t):
    f = t[t.find]
    fig, axs = plt.subplots(1, 3, figsize=(12.5, 4), sharey=True)
    for ax, (col, labs, xl) in zip(axs, (("pbin", P_LABELS[:5], "true period (d)"), ("sbin", SNR_LABELS, "amplitude / noise"), ("rbin", ROT_LABELS, "spot lifetime (rotations)"))):
        n = f.groupby(col, observed=False).size()[labs]
        up = 100 * f[f.rank_right & ~f.hand_right].groupby(col, observed=False).size()[labs] / n
        dn = 100 * f[~f.rank_right & f.hand_right].groupby(col, observed=False).size()[labs] / n
        x = np.arange(len(labs))
        ax.bar(x, up, 0.6, color=RANK, label="gained: right only with the ranker")
        ax.bar(x, -dn, 0.6, color="#f47230", label="lost: right only with the hand-set checks")
        ax.axhline(0, color="#555", lw=0.8)
        for i in x:
            ax.text(i, up.iloc[i] + .5, f"{up.iloc[i]:.0f}", ha="center", fontsize=8.5)
            ax.text(i, -dn.iloc[i] - .5, f"{dn.iloc[i]:.1f}", ha="center", va="top", fontsize=8.5)
        ax.set(xticks=x, xticklabels=labs, xlabel=xl)
    axs[0].set_ylabel("% of light curves in the bin")
    lo, hi = axs[0].get_ylim()
    axs[0].set_ylim(lo - 2, hi * 1.22)
    axs[0].legend(frameon=False, fontsize=8, loc="upper left")
    fig.tight_layout()
    return save(fig, "gained_and_lost")


def short(period, outcome_right, told, true):
    return told & ~outcome_right & (period < 0.35) & (true > 1)


def fig_short(t):
    s = t[t.true_period > 1].copy()
    sets = [("hand-set checks", short(s.final_period, s.hand_right, s.hand_told, s.true_period), HAND), ("ranker, main limit", short(s.choice, s.choice_right, s.told_main, s.true_period), RANK),
            ("ranker, loose limit", short(s.choice, s.choice_right, s.told_loose, s.true_period), "#9cc4f2")]
    labs = P_LABELS[2:]
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.5, 4.4), gridspec_kw=dict(width_ratios=[1.1, 1]))
    for i, (lab, k, c) in enumerate(sets):
        g = k.groupby(s.pbin, observed=True)
        p, lo, hi = wilson(g.sum()[labs], g.size()[labs])
        x = np.arange(5) + (i - 1) * .27
        a.bar(x, 100 * p, .24, color=c, label=f"{lab}: {int(k.sum())} of {len(s):,} ({100 * k.mean():.2f}%)", yerr=100 * np.array([lo, hi]), error_kw=dict(lw=.8, ecolor="#555"))
    a.axhline(1, color=WARN, lw=1, ls="--")
    a.text(-.42, 1.04, "limit for any one range: 1%", color="#444", fontsize=8.5)
    a.set(xticks=range(5), xticklabels=labs, xlabel="true period (d)", ylabel="false periods below 0.35 d (% of light curves)")
    a.legend(frameon=False, fontsize=8.5, loc="upper left", bbox_to_anchor=(0, 1.0))
    a.set_ylim(0, a.get_ylim()[1] * 1.25)
    h, r = t[t.hand_bad], t[t.told_main & t.bad_if_told]
    b.plot(h.true_period, h.final_period, "s", ms=5, color=HAND, alpha=.7, mec="none", label=f"hand-set checks ({len(h)})")
    b.plot(r.true_period, r.choice, "o", ms=5, color=RANK, alpha=.7, mec="none", label=f"ranker, main limit ({len(r)})")
    b.plot([.1, 200], [.1, 200], color="#aaa", lw=.8)
    b.axhline(.35, color=WARN, lw=1, ls="--")
    b.set(xscale="log", yscale="log", xlabel="true period (d)", ylabel="reported period (d)", title="every bad answer")
    b.legend(frameon=False, fontsize=8.5, loc="upper left")
    fig.tight_layout()
    return save(fig, "false_short_periods")


def fig_validation():
    d, z = pd.read_csv(DATA / "label_rules.csv"), pd.read_csv(DATA / "sizes.csv")
    names = {"as_now": "labels\nas now", "none_right_0.1": "none right\nbelow 0.1", "none_right_0.2": "none right\nbelow 0.2", "left_out_0.1": "left out\nbelow 0.1", "left_out_0.2": "left out\nbelow 0.2"}
    fig, axs = plt.subplots(1, 3, figsize=(12.5, 3.9))
    for ax, col, ttl in ((axs[0], "right", "right answers, main limit"), (axs[1], "told_no_signal_loose", "answers for stars with no visible signal, loose limit")):
        for i, r in enumerate(names):
            v = d[d.rule == r][col]
            ax.plot(np.full(len(v), i) + np.linspace(-.12, .12, len(v)), v, "o", ms=5, color=RANK, alpha=.55, mec="none")
            ax.plot([i - .25, i + .25], [v.mean()] * 2, color="#222", lw=2)
        ax.set(xticks=range(5), xticklabels=names.values(), title=ttl)
        ax.tick_params(axis="x", labelsize=8)
    axs[0].set_ylabel("light curves (3,000 validation)")
    axs[1].set_ylim(0)
    for col, c, lab in (("right_loose", "#9cc4f2", "loose limit"), ("right", RANK, "main limit")):
        g = z.groupby("size")[col]
        axs[2].plot(g.mean().index, g.mean(), "-", color=c, lw=2, label=lab)
        axs[2].plot(z["size"], z[col], "o", ms=5, color=c, mec="white", mew=.5)
    axs[2].axhline(z.hand_right.iloc[0], color=HAND, ls="--", lw=1.2, label="hand-set checks")
    axs[2].set(xscale="log", xticks=[500, 1000, 2000], xticklabels=["500", "1,000", "2,000"], xlabel="training stars", title="right answers by training size", ylim=(800, 1230))
    axs[2].minorticks_off()
    axs[2].legend(frameon=False, fontsize=8.5, loc="center right")
    fig.tight_layout()
    return save(fig, "validation_choices")


def fig_importance():
    d = pd.read_csv(DATA / "importance.csv")
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 5.2))
    for ax, k, ttl in ((axs[0], "ranker", "choosing the candidate"), (axs[1], "head", "deciding whether to report it")):
        g = d[d.model == k].sort_values("share", ascending=False).head(15)[::-1]
        ax.barh(g.feature, 100 * g.share, .7, color=RANK)
        ax.errorbar(100 * g.share, range(len(g)), xerr=[100 * (g.share - g.lo), 100 * (g.hi - g.share)], fmt="none", ecolor="#555", lw=.8)
        ax.set(title=ttl, xlabel="share of mean |SHAP| (%)")
        ax.grid(axis="y", visible=False)
    fig.tight_layout()
    return save(fig, "feature_importance")


def pick(rows, k):
    """``k`` stars spread evenly over ``rows`` in confidence order, each star once."""
    q = rows.sort_values("conf", ascending=False).drop_duplicates("base")
    return q.iloc[np.linspace(0, len(q) - 1, min(k, len(q))).astype(int)]


def gallery(rows, name):
    man = nz.v2a.load().set_index("star_id", drop=False)
    fig, axs = plt.subplots(len(rows), 3, figsize=(13, 2.3 * len(rows)), gridspec_kw=dict(width_ratios=[1.9, 1.5, 1.1]))
    for i, ((a, b, d), (_, r)) in enumerate(zip(axs, rows.iterrows())):
        lc = nz.v2a.make_romrot(man.loc[r.base].to_dict(), int(r.mag))
        y, k = 1e3 * lc.flux, 25
        n = len(y) // k * k
        a.plot(lc.time, y, ".", ms=1, color="#b5b5b5", rasterized=True)
        a.plot(lc.time[:n].reshape(-1, k).mean(1), y[:n].reshape(-1, k).mean(1), color="#222", lw=.9)
        a.set_title(f"{r.base[8:]}, F146 {int(r.mag)}: true {r.true_period:.3g} d, reported {r.choice:.3g} d ({r.choice_outcome});\n"
                    f"confidence {r.conf:.2f}, amplitude / noise {r.snr:.2g}, spots last {r.decay_rot:.3g} rotations", fontsize=8.5, loc="left")
        a.set_ylabel("flux (ppt)")
        lags, acf = compute_acf(lc.time, lc.flux)[:2]
        hi = min(4.4 * r.choice if r.choice < .35 else max(4.4 * r.choice, 2.2 * min(r.true_period, 22)), lags[-1])
        q = (lags > 0) & (lags <= hi)
        b.plot(lags[q], acf[q], color="#222", lw=.9)
        for j in range(1, int(hi / r.choice) + 1):
            b.axvline(j * r.choice, color=WARN, lw=.9, ls="--")
        if r.true_period <= hi:
            b.axvline(r.true_period, color=RANK, lw=1.6)
        ph, e = (lc.time / r.choice) % 1, np.linspace(0, 1, 21)
        w = np.digitize(ph, e) - 1
        mid = np.array([np.mean(y[w == j]) for j in range(20)])
        err = np.array([np.std(y[w == j]) / np.sqrt((w == j).sum()) for j in range(20)])
        d.errorbar((e[1:] + e[:-1]) / 2, mid, err, fmt="o", ms=3.5, color="#222", lw=.8)
        if i == 0:
            b.set_title("ACF; blue: true period, red: multiples of the reported one", fontsize=8.5, loc="left")
            d.set_title("folded at the reported period, 20 bins", fontsize=8.5, loc="left")
    for ax, x in zip(axs[-1], ("time (d)", "lag (d)", "phase")):
        ax.set_xlabel(x)
    fig.tight_layout()
    return save(fig, name)


def fig_wrong(t):
    n = t[t.told_main & t.bad_if_told & ~t.hand_bad]
    half = n.choice_outcome == "half"
    edge = (n.choice - SEASON / 3).abs() < 1e-3
    fast = ~half & ~edge & (n.decay_rot < 2)
    return gallery(pd.concat([pick(n[half], 2), pick(n[fast], 2), pick(n[edge], 1), pick(n[~half & ~edge & ~fast], 1)]), "new_wrong_answers")


def fig_short_examples(t):
    return gallery(pick(t[short(t.choice, t.choice_right, t.told_loose, t.true_period)], 3), "short_false_loose")


def fig_gained(t):
    g = t[t.find & t.rank_right & ~t.hand_told & (t.mag == 19)].sort_values("snr").drop_duplicates("base")
    return gallery(g.iloc[np.linspace(len(g) * .1, len(g) * .9, 4).astype(int)], "gained_examples")


def numbers(t) -> dict:
    f = t[t.find]
    out = dict(gained=int((f.rank_right & ~f.hand_right).sum()), lost=int((~f.rank_right & f.hand_right).sum()),
               lost_declined=int((f.hand_right & ~f.told_main).sum()), lost_wrong=int((f.hand_right & f.told_main & ~f.choice_right).sum()))
    for m in MAGS:
        g = f[f.mag == m].groupby("pbin", observed=True)
        out[f"m{m}"] = {b: [int(n), int(h), int(r)] for b, n, h, r in zip(P_LABELS, g.size(), g.hand_right.sum(), g.rank_right.sum())}
    for col, labs in (("sbin", SNR_LABELS), ("rbin", ROT_LABELS)):
        g = f.groupby(col, observed=False)
        out[col] = {b: [int(n), int(h), int(r)] for b, n, h, r in zip(labs, g.size(), g.hand_right.sum(), g.rank_right.sum())}
    s = t[t.true_period > 1]
    for k, told in (("main", s.told_main), ("loose", s.told_loose)):
        q = s[short(s.choice, s.choice_right, told, s.true_period)]
        out[f"short_{k}"] = dict(n=len(q), stars=int(q.base.nunique()), also_hand=int(short(q.final_period, q.hand_right, q.hand_told, q.true_period).sum()),
                                 snr_quartiles=q.snr.quantile([.25, .5, .75]).round(2).tolist(), by_mag=q.groupby("mag").size().to_dict())
    pct = lambda k, col: {f"m{m}": round(100 * float(k[f.mag == m][col].mean()), 1) for m in MAGS}  # noqa: E731
    out["pct"] = dict(hand=pct(f, "hand_right"), main=pct(f, "rank_right"), loose=pct(f.assign(x=f.choice_right & f.told_loose), "x"),
                      hand_correct=pct(f.assign(x=f.final_outcome == "correct"), "x"), main_correct=pct(f.assign(x=(f.choice_outcome == "correct") & f.told_main), "x"))
    out["any_magnitude"] = dict(stars=int(f.base.nunique()), hand=int(f.groupby("base").hand_right.any().sum()), main=int(f.groupby("base").rank_right.any().sum()))
    out["reported_below_0p35d"] = dict(hand=[int((t.hand_told & (t.final_period < .35)).sum()), int((t.hand_right & (t.final_period < .35)).sum())],
                                       main=[int((t.told_main & (t.choice < .35)).sum()), int((t.rank_right & (t.choice < .35)).sum())])
    b = t[~t.find]
    out["beyond"] = {k: dict(n=len(g), hand_told=int(g.hand_told.sum()), hand_wrong=int((g.hand_told & ~g.hand_right).sum()), told=int(g.told_main.sum()), wrong=int((g.told_main & ~g.choice_right).sum()))
                     for k, g in (("24.8-35.5", b[b.true_period <= 35.5]), ("35.5-200", b[b.true_period > 35.5]))}
    e = t.told_main & ((t.choice - SEASON / 3).abs() < 1e-3)
    out["at_season_over_3"] = dict(told=int(e.sum()), bad=int((e & t.bad_if_told).sum()))
    n = t[t.told_main & t.bad_if_told]
    r = n.choice / n.true_period
    out["bad_groups"] = dict(short_lived_spots_lt2rot=int((n.decay_rot < 2).sum()), within_25pct=int(((r - 1).abs() < .25).sum()), stars=int(n.base.nunique()))
    out["bad_main"] = dict(n=len(n), new=int((~n.hand_bad).sum()), kinds=n.choice_outcome.value_counts().to_dict(), hand_bad_removed=int((t.hand_bad & ~(t.told_main & t.bad_if_told)).sum()))
    return out


def main():
    t = load()
    for f in (fig_curve, fig_period, fig_change, fig_short, fig_wrong, fig_short_examples, fig_gained):
        plt.close(f(t))
    plt.close(fig_validation())
    plt.close(fig_importance())
    out = numbers(t)
    (DATA / "summary.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out))


if __name__ == "__main__":
    main()
