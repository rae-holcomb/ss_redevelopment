"""Every figure of the report, from data/ (prepare.py). Run `python figures.py [name ...]`, or call one function per figure (the notebook does)."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "tools" / "roman_ranker")]
import build as bd  # noqa: E402  pins BLAS threads before numpy
import noise as nz  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from acf_utils import compute_acf  # noqa: E402
from guesses import guess_lombscargle  # noqa: E402
from preprocessing import clip_outliers  # noqa: E402

FIG, DATA = HERE / "figures", HERE / "data"
P_MAX, RIGHT, NO_SIGNAL, BOTH = 0.5 * 49.69403, ("correct", "diffrot"), 0.1, "near5+fineref"
# colour follows the set of answers in every figure: (arm, ranker) -> name, colour, marker
WHO = {("none", "frozen"): ("working ranker, no fixes", "#8a8a8a", "s"), ("near5", "frozen"): ("+ outlier removal", "#257de0", "o"),
       ("fineref", "frozen"): ("+ finer long periods", "#e0962b", "D"), (BOTH, "frozen"): ("+ both fixes", "#7b4fb5", "^"),
       (BOTH, "retrained"): ("both fixes, retrained", "#1c9a72", "v")}
MAIN = [("none", "frozen"), (BOTH, "frozen"), (BOTH, "retrained")]
SAY = dict(correct="right", diffrot="right", half="wrong (half)", double="wrong (double)", wrong="wrong", none="no answer")
OK_COL, BAD_COL = "#257de0", "#c8402f"
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#ececec", "axes.axisbelow": True,
                     "font.size": 9.5, "axes.titlesize": 10.5, "figure.dpi": 100})


def save(fig, name):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / f"{name}.png", dpi=125, bbox_inches="tight")
    return fig


def per_star(split="ranker_test"):
    d = pd.read_csv(DATA / f"{split}_stars.csv.gz")
    d["o"] = np.where(d.told, d.choice_outcome, "none")
    d["ok"] = d.o.isin(RIGHT)
    d["bad"] = (d.o != "none") & (~d.ok | (d.snr < NO_SIGNAL))
    return d


def pick(d, condition, who):
    return d[(d.condition == condition) & (d.arm == who[0]) & (d.ranker == who[1])].set_index("star_id")


def rows():
    f = [ROOT / "datasets" / n for n in ("romrot_ranker_v0.csv", "romrot_ranker_test_v1.csv")]
    return pd.concat([pd.read_csv(p, float_precision="round_trip") for p in f if p.exists()]).set_index("star_id", drop=False)


def day_bins(t, f, w=0.5):
    g = pd.DataFrame(dict(k=(t // w).astype(int), t=t, f=f)).groupby("k")
    return g.t.mean().to_numpy(), g.f.mean().to_numpy()


def fig_shapes():
    d = pd.read_csv(DATA / "shapes.csv")
    names = dict(w5k5="running median, 5 points", w5k5iso="same, neighbours kept", w11k5="running median, 11 points", near4="neighbour range, 4 sigma", near5="neighbour range, 5 sigma (chosen)")
    cols = dict(w5k5="#e0962b", w5k5iso="#f2c879", w11k5="#c8402f", near4="#8ec1f5", near5="#257de0")
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.4), gridspec_kw=dict(width_ratios=[1.5, 1, 1.15]))
    g = d[d["shape"].isin(["fast rotator", "delta Scuti", "RR Lyrae", "contact binary"])].groupby(["shape", "P", "amp", "clip"]).lost.mean().groupby(["shape", "P", "clip"]).max()
    keys = [(s, p) for s in ("fast rotator", "delta Scuti", "RR Lyrae", "contact binary") for p in sorted(d[d["shape"] == s].P.unique())]
    for i, (k, n) in enumerate(names.items()):
        axs[0].plot([100 * g[(*x, k)] for x in keys], range(len(keys)), "o", color=cols[k], ms=7, alpha=0.9, label=n)
    axs[0].axvline(0.1, color="#555555", ls=":", lw=1.2)
    axs[0].text(0.115, 0.1, "most\nallowed", fontsize=8, color="#555555", va="center")
    axs[0].set_xscale("symlog", linthresh=0.01)
    axs[0].set_xlim(-0.002, 60)
    axs[0].set_xticks([0, 0.01, 0.1, 1, 10], ["0", "0.01", "0.1", "1", "10"])
    axs[0].set_yticks(range(len(keys)), [f"{s}, {p:g} d" for s, p in keys])
    axs[0].invert_yaxis()
    axs[0].set(xlabel="% of points lost, worst amplitude (no outliers present)", title="fast signals")
    axs[0].legend(fontsize=7.5, loc="lower center", bbox_to_anchor=(0.5, -0.42), ncol=2, frameon=False)
    e = d[d["shape"].isin(["eclipse", "flare"])].groupby(["shape", "hours", "amp", "clip"]).lost_inside.mean().groupby(["shape", "hours", "clip"]).max()
    for s, ls in (("eclipse", "-"), ("flare", "--")):
        for k in ("w5k5", "near5"):
            axs[1].plot(range(4), [100 * e[(s, h, k)] for h in (0.5, 1, 2, 4)], ls, marker="o" if s == "eclipse" else "s", mfc=cols[k] if s == "eclipse" else "white", color=cols[k], label=f"{s}: {'running median' if k == 'w5k5' else 'chosen'}")
    axs[1].set_xticks(range(4), ["0.5", "1", "2", "4"])
    axs[1].set(xlabel="length of the event (h)", ylabel="% of its points lost, worst depth", title="eclipses and flares")
    axs[1].legend(fontsize=7.5, frameon=False)
    v = d[d["shape"].isin(["validation star"]) & (d.outliers != "none")].groupby(["clip", "outliers"])[["found", "found_10"]].mean()
    lev = ["low", "mid", "high"]
    for k in ("w5k5", "near4", "near5"):
        axs[2].plot(range(3), [100 * v.loc[(k, x), "found"] for x in lev], "o-", color=cols[k], label=f"{names[k].replace(' (chosen)', '')}: all")
        axs[2].plot(range(3), [100 * v.loc[(k, x), "found_10"] for x in lev], "o--", color=cols[k], mfc="white", label="    larger than 10 x noise")
    axs[2].set_xticks(range(3), ["0.1%", "0.5%", "2%"])
    axs[2].set(xlabel="share of points that are outliers", ylabel="% of outliers found", title="150 validation stars", ylim=(80, 100.5))
    axs[2].legend(fontsize=7.5, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)
    fig.tight_layout()
    return save(fig, "clip_on_real_shapes")


def fig_levels():
    c = pd.read_csv(DATA / "validation_counts.csv")
    fig, axs = plt.subplots(2, 3, figsize=(14, 7.2))
    fam = [("outliers", ["0", "0.1%", "0.5%", "2%"], "share of points that are outliers"), ("combined", ["white", "low", "mid", "high"], "all five noise types together")]
    for row, (k, labs, xl) in enumerate(fam):
        for j, (q, lab) in enumerate((("in_list_pct", "right period among the candidates,\n% of visible stars up to 24.8 d"), ("right_pct", "right period reported,\n% of stars up to 24.8 d"), ("bad", "bad answers in 3,000 light curves"))):
            ax = axs[row, j]
            for w, (name, col, mk) in WHO.items():
                if j == 0 and w[1] == "retrained":
                    continue
                g = c[(c.arm == w[0]) & (c.ranker == w[1])].set_index("condition")
                x = ["white_v0", *(f"{k}_{lev}" for lev in nz.LEVEL_NAMES)]
                s = g[g.who != "working"].groupby("condition")[q].agg(["min", "max"]).reindex(x)
                ax.plot(range(4), g[g.who == "working"][q].reindex(x), mk + "-", color=col, label=name, ms=6, lw=1.6)
                if j:
                    ax.fill_between(range(4), s["min"], s["max"], color=col, alpha=0.12, lw=0)
            ax.set_xticks(range(4), labs)
            ax.tick_params(labelbottom=True)
            ax.set_xlabel(xl)
            ax.set_ylabel(lab)
            if j == 2:
                ax.axhline(45, color=BAD_COL, ls=":", lw=1)
                ax.set_ylim(0, 68)
    axs[0, 2].text(3, 45.6, "most allowed by the plan", ha="right", fontsize=8, color=BAD_COL)
    fig.legend(*axs[0, 1].get_legend_handles_labels(), loc="upper center", ncol=5, frameon=False, bbox_to_anchor=(0.5, 1.03))
    fig.tight_layout()
    return save(fig, "by_outlier_level")


def fig_noise():
    """Bad answers for each noise type at the middle level, and all five at the high level: the frozen ranker with fixes against the retrained one."""
    c = pd.read_csv(DATA / "validation_counts.csv")
    names = dict(white_v0="white only", trend_mid="slow trend", jumps_mid="jumps", gaps_mid="missing blocks", outliers_mid="outliers", red_mid="correlated noise", combined_mid="all five, middle level", combined_high="all five, high level")
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.2), sharey=True)
    for ax, (q, lab) in zip(axs, (("right_pct", "right, % of stars up to 24.8 d"), ("bad", "bad answers in 3,000 light curves"), ("no_signal", "of these: periods for stars with no visible signal"))):
        for w in MAIN:
            g = c[(c.arm == w[0]) & (c.ranker == w[1])]
            name, col, mk = WHO[w]
            dy = {MAIN[0]: -0.2, MAIN[1]: 0, MAIN[2]: 0.2}[w]
            for i, k in enumerate(names):
                h = g[g.condition == k]
                ax.plot(h[h.who != "working"][q], [i + dy] * (len(h) - 1), "|", color=col, ms=6, alpha=0.6)
                ax.plot(h[h.who == "working"][q], [i + dy], mk, color=col, ms=6.5, label=name if not i else None)
        ax.set_yticks(range(len(names)), list(names.values()))
        ax.set_xlabel(lab)
    axs[0].invert_yaxis()
    fig.legend(*axs[0].get_legend_handles_labels(), loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.07))
    fig.tight_layout()
    return save(fig, "by_noise_type")


def fig_why():
    """Why 23.665 d fails: one star, its periodogram and ACF, and the failures against the first ACF peak."""
    x = pd.read_csv(DATA / "why_23665.csv")
    R = rows()
    r = R.loc[WHY_STAR].to_dict()
    lc = nz.light_curve(r, 17)
    fig, axs = plt.subplots(1, 3, figsize=(14, 4))
    a, b = (guess_lombscargle(lc.time, lc.flux, None, None, n_guesses=10, long_mode=m) for m in (None, "fine+refine"))
    (p, w), (p2, w2) = a[0].info["periodogram"], b[0].info["periodogram"]
    axs[0].plot(p2, w2, "-", lw=1.2, color="#1c9a72", label="finer step")
    axs[0].plot(p, w, "o", color="#17324d", ms=6, label="periods searched today")
    axs[0].axvline(r["P_eq"], color="#555555", ls="--", lw=1, label=f"true period {r['P_eq']:.1f} d")
    best = max((g for g in b if g.P0 > 20), key=lambda g: g.strength)
    axs[0].plot(best.P0, best.strength, "v", color=BAD_COL, ms=8, label=f"new candidate {best.P0:.1f} d")
    axs[0].set(xlim=(6, 37), xlabel="period (d)", ylabel="Lomb-Scargle power", title=f"{WHY_STAR}, F146 = 17", ylim=(0, 1.75 * w2[(p2 > 6)].max()))
    axs[0].legend(fontsize=8, frameon=False, loc="upper left")
    lag, acf = compute_acf(lc.time, lc.flux)
    t0 = x[(x.star_id == WHY_STAR) & (x.mag == 17)].t0.iloc[0]
    axs[1].plot(lag, acf, color="#17324d", lw=1.2)
    axs[1].axvline(t0, color="#257de0", lw=1.5, label=f"first peak, {t0:.1f} d")
    axs[1].axvline(t0 + 23.665, color=BAD_COL, lw=1.5, label=f"second one expected at {t0 + 23.665:.1f} d")
    axs[1].axvspan(lag[-1], 56, color="#dddddd", label="beyond the ACF's reach")
    axs[1].set(xlim=(0, 56), xlabel="ACF lag (d)", title="the fit needs two peaks", ylim=(acf.min() - 0.05, 1.7))
    axs[1].legend(fontsize=8, frameon=False, loc="upper right")
    lab = {"failed": ("fit failed", BAD_COL), "unmoved": ("returned the start value", "#e0962b"), "moved": ("period corrected", "#257de0")}
    axs[2].hist([x[x.fit == k].t0 for k in lab], bins=np.arange(11, 37, 1), stacked=True, color=[v[1] for v in lab.values()], label=[f"{v[0]} ({(x.fit == k).sum()})" for k, v in lab.items()])
    axs[2].axvline(49.694 - 23.665, color="#555555", ls="--", lw=1.2)
    axs[2].set(xlabel="position of the first ACF peak (d)", ylabel="light curves with a 23.665-d candidate", title="all of them, white noise, validation")
    axs[2].legend(fontsize=8, frameon=False)
    fig.tight_layout()
    return save(fig, "why_the_fit_fails")


WHY_STAR = None    # set from data/why_23665.csv below


def fig_long():
    """Reported against true period near and beyond the longest searchable period, test stars."""
    d = per_star()
    fig, axs = plt.subplots(2, 3, figsize=(14, 8.6), sharex=True, sharey=True)
    for i, cond in enumerate(("white_v0", "combined_mid")):
        for j, w in enumerate(MAIN):
            t = pick(d, cond, w)
            n = int((t.told & (t.choice.sub(23.665).abs() < 0.001)).sum())
            t = t[t.told & (t.true_period > 7)]
            ax = axs[i, j]
            ax.axvspan(10, P_MAX, color="#f1f5fa", lw=0)
            ax.plot([5, 80], [5, 80], color="#bbbbbb", lw=1)
            for ok, col, lab in ((True, OK_COL, "right"), (False, BAD_COL, "not right")):
                g = t[t.ok == ok]
                ax.plot(g.true_period, g.choice, "o", ms=4, color=col, alpha=0.65, mew=0, label=lab)
            m = t[t.true_period.between(10, P_MAX)]
            ax.set(xscale="log", yscale="log", xlim=(7, 80), ylim=(5, 40))
            ax.set_title(f"{WHO[w][0]}\n10-24.8 d: {m.ok.sum()} right, {(~m.ok).sum()} not; exactly 23.665 d: {n}", fontsize=9.5)
            for a, v in ((ax.xaxis, (7, 10, 15, 25, 35, 50, 80)), (ax.yaxis, (5, 7, 10, 15, 25, 35))):
                a.set_major_locator(plt.FixedLocator(v)), a.set_major_formatter(plt.FixedFormatter([str(k) for k in v])), a.set_minor_locator(plt.NullLocator())
        axs[i, 0].set_ylabel(("white noise" if not i else "all five noise types") + "\nreported period (d)")
    for ax in axs[1]:
        ax.set_xlabel("true period (d)")
    axs[0, 0].legend(fontsize=8.5, frameon=False, loc="upper left")
    fig.tight_layout()
    return save(fig, "reported_against_true")


def fig_test():
    c = pd.read_csv(DATA / "ranker_test_counts.csv")
    fig, axs = plt.subplots(2, 4, figsize=(14.5, 6.6))
    for i, cond in enumerate(("combined_mid", "white_v0")):
        g = c[(c.condition == cond) & (c.ranker != "hand")]
        for j, (q, lab) in enumerate((("right_pct", "right, % of stars up to 24.8 d"), ("bad", "bad answers in 9,000"), ("right_long", "right at 10-24.8 d (light curves)"), ("beyond_right", "right beyond 24.8 d (light curves)"))):
            ax = axs[i, j]
            for k, (w, (name, col, mk)) in enumerate(WHO.items()):
                t = g[(g.arm == w[0]) & (g.ranker == w[1])]
                if not len(t):
                    continue
                v = t[t.who == "working"][q].iloc[0]
                ax.plot(t[t.who != "working"][q], [k] * (len(t) - 1), "|", color=col, ms=11, mew=1.6, alpha=0.6)
                ax.plot(v, k, mk, color=col, ms=9, mec="white")
                ax.annotate(f"{v:.1f}" if q == "right_pct" else f"{v:.0f}", (v, k), xytext=(0, 8), textcoords="offset points", ha="center", fontsize=8.5, color="#333333")
            ax.set_yticks(range(len(WHO)), [n[0] for n in WHO.values()] if not j else [""] * len(WHO))
            ax.set_ylim(len(WHO) - 0.5, -0.7)
            ax.margins(x=0.15)
            ax.set_xlabel(lab)
        axs[i, 0].set_title("all five noise types (main result)" if not i else "white noise (check for harm)", loc="left")
    fig.tight_layout()
    return save(fig, "test_stars")


def curve(b):
    """Right periods (stars up to 24.8 d) and bad answers as the decline limit is lowered, most confident answer first."""
    b = b.sort_values("conf", ascending=False)
    ok = b.choice_outcome.isin(RIGHT)
    return (~ok | (b.snr < NO_SIGNAL)).cumsum().to_numpy(), (ok & (b.true_period <= P_MAX)).cumsum().to_numpy()


def fig_curve():
    """Any limit, not only the frozen one: does a fix give more right periods for the same number of bad answers? Worked out after judging."""
    d = per_star()
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6))
    for ax, cond, yl in zip(axs, ("combined_mid", "white_v0"), ((2000, 2750), (2850, 3300))):
        n = pick(d, cond, MAIN[0]).bad.sum()
        for w, (name, col, mk) in WHO.items():
            b = pick(d, cond, w)
            bad, right = curve(b)
            ax.plot(bad, right, color=col, lw=1.5)
            ax.plot(b.bad.sum(), (b.ok & (b.true_period <= P_MAX)).sum(), mk, color=col, ms=9, mec="white", label=f"{name}: {right[bad <= n].max()} right at {n} bad")
        ax.axvline(n, color="#555555", ls=":", lw=1.2)
        ax.set(xlim=(20, 140), ylim=yl, xlabel="bad answers in 9,000 light curves", ylabel="right periods, stars up to 24.8 d", title="all five noise types" if cond == "combined_mid" else "white noise")
        ax.legend(fontsize=8.5, frameon=False, loc="lower right")
    fig.tight_layout()
    return save(fig, "right_at_equal_bad")


def fig_accuracy():
    """What counts as right at 10-24.8 d, and how far off those periods are."""
    d = per_star()
    d = d[d.told & d.true_period.between(10, P_MAX)]
    fig, axs = plt.subplots(1, 4, figsize=(15, 3.9), gridspec_kw=dict(width_ratios=[1.1, 1.1, 1, 1]))
    kinds = (("within 10% of the equatorial period", "#257de0"), ("only within the star's own spread of periods", "#8ec1f5"), ("not right", BAD_COL))
    for i, cond in enumerate(("combined_mid", "white_v0")):
        for k, w in enumerate(WHO):
            t = pick(d, cond, w)
            left = 0
            for n, (lab, col) in zip(((t.choice_outcome == "correct").sum(), (t.choice_outcome == "diffrot").sum(), (~t.ok).sum()), kinds):
                axs[i].barh(k, n, left=left, color=col, label=lab if not k else None)
                axs[i].text(left + n / 2, k, n, ha="center", va="center", fontsize=8.5, color="black" if col == "#8ec1f5" else "white")
                left += n
        axs[i].set_yticks(range(len(WHO)), [v[0] for v in WHO.values()] if not i else [""] * len(WHO))
        axs[i].invert_yaxis()
        axs[i].grid(axis="y", visible=False)
        axs[i].set(xlabel="periods reported, true period 10-24.8 d", title="all five noise types" if not i else "white noise")
        for w in (MAIN[0], MAIN[1]):
            t = pick(d, cond, w)
            axs[i + 2].hist(np.clip(100 * (t.choice / t.true_period - 1), -60, 100), np.arange(-60, 101, 5), histtype="step", lw=1.8, color=WHO[w][1], label=WHO[w][0])
        axs[i + 2].axvspan(-10, 10, color="#eef3f9", lw=0)
        axs[i + 2].set(xlabel="reported minus true period (%)", ylabel="light curves", title="all five noise types" if not i else "white noise")
    axs[3].set_ylim(0, 85)
    axs[3].legend(fontsize=8, frameon=False, loc="upper right")
    fig.legend(*axs[0].get_legend_handles_labels(), loc="upper left", ncol=3, frameon=False, bbox_to_anchor=(0.1, 1.08), fontsize=9)
    fig.tight_layout()
    return save(fig, "long_period_accuracy")


def example(ax, sid, arms, cond, note=""):
    """One star: light curve with removed points, ACF before and after with the answers."""
    base, m = sid.rsplit("-m", 1)
    r = rows().loc[base].to_dict()
    lc = nz.light_curve(r, int(m), cond)
    clean, gone = clip_outliers(lc.flux, **bd.CLIPS["near5"])
    y = lc.flux * 1000
    lo, hi = np.nanpercentile(clean * 1000, [0.1, 99.9])
    pad = 0.45 * (hi - lo)
    ax[0].plot(lc.time, y, ".", ms=0.9, color="#a9b7c6", rasterized=True)
    ax[0].plot(*day_bins(lc.time, clean * 1000), ".", ms=3, color="#17324d")
    ax[0].plot(lc.time[gone], np.clip(y[gone], lo - pad, hi + pad), "x", ms=3.5, mew=0.9, color=BAD_COL)
    ax[0].set(ylim=(lo - 1.1 * pad, hi + 1.1 * pad), ylabel="mmag", xlim=(0, 71))
    ax[0].set_title(f"{sid[-12:]}, true {r['P_eq']:.2f} d, {gone.sum()} points removed {note}", loc="left", fontsize=9)
    P = r["P_eq"]
    for f, col, lab in ((lc.flux, "#b0b0b0", "ACF, no fixes"), (clean, "#17324d", "ACF, outliers removed")):
        lag, acf = compute_acf(lc.time, f)
        ax[1].plot(lag, acf, lw=1, color=col, label=lab)
    ax[1].axvline(P, color="#555555", ls="--", lw=1)
    for (o, p, conf, told), w in arms:
        ax[1].axvline(p, color=WHO[w][1], lw=1.6, label=f"{WHO[w][0].replace('working ranker, ', '')}: {p:.2f} d, {SAY[o] if told else 'declined'}")
    top = max(p for (_, p, _, _), _ in arms)
    k = (lag > 0.3 * P) & (lag < min(lag[-1], 4.5 * max(P, top)))
    ax[1].set(xlim=(0, min(lag[-1], 4.5 * max(P, top))), ylim=(acf[k].min() - 0.05, acf[k].max() * 1.9 + 0.05))
    ax[1].legend(fontsize=7, loc="upper right", frameon=False, ncol=2)


def fig_clip_examples():
    d = per_star("validation")
    a, b = pick(d, "outliers_mid", ("none", "frozen")), pick(d, "outliers_mid", ("near5", "frozen"))
    g = b[(b.o == "correct") & ~a.ok.reindex(b.index) & (b.snr >= 0.5)].sort_values("true_period")
    ids = [g.index[int(q * (len(g) - 1))] for q in (0.05, 0.35, 0.65, 0.92)]
    fig, axs = plt.subplots(4, 2, figsize=(14, 10.4), gridspec_kw=dict(width_ratios=[1.6, 1]))
    for ax, s in zip(axs, ids):
        example(ax, s, [((a.choice_outcome[s], a.choice[s], a.conf[s], a.told[s]), ("none", "frozen")), ((b.choice_outcome[s], b.choice[s], b.conf[s], b.told[s]), ("near5", "frozen"))], "outliers_mid", f"(amplitude / noise {b.snr[s]:.1f})")
    axs[-1, 0].set_xlabel("days"), axs[-1, 1].set_xlabel("ACF lag (d)")
    fig.suptitle("Validation stars gained by removing outliers (0.5% of points). Red crosses: removed points; those off the scale are drawn at the edge. Dark: half-day means.", fontsize=10, y=1.0)
    fig.tight_layout()
    return save(fig, "removed_points")


def gained_lost(d, cond, new):
    a, b = pick(d, cond, MAIN[0]), pick(d, cond, new)
    b = b.reindex(a.index)
    return a, b, b.ok & ~a.ok, a.ok & ~b.ok


def fig_gained_lost():
    d = per_star()
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.3), gridspec_kw=dict(width_ratios=[1, 1, 1.1]))
    e = np.geomspace(0.1, 200, 23)
    for ax, cond in zip(axs, ("combined_mid", "white_v0")):
        a, b, g, x = gained_lost(d, cond, MAIN[2])
        ax.hist(a.true_period[g], e, color="#1c9a72", label=f"gained ({g.sum()})")
        ax.hist(a.true_period[x], e, color=BAD_COL, weights=-np.ones(x.sum()), label=f"lost ({x.sum()})")
        ax.axhline(0, color="#555555", lw=0.8)
        ax.axvline(P_MAX, color="#555555", ls=":", lw=1.2)
        ax.set(xscale="log", xlabel="true period (d)", ylabel="light curves", title="all five noise types" if cond == "combined_mid" else "white noise")
        ax.legend(fontsize=8.5, frameon=False, loc="upper left")
        ax.set_ylim(None, 1.3 * ax.get_ylim()[1])
        ax.yaxis.set_major_formatter(lambda v, _: f"{abs(v):.0f}")
    a, b, g, x = gained_lost(d, "combined_mid", MAIN[2])
    was = a.o.where(a.o.eq("none"), "wrong period").replace("none", "declined")
    now = b.o.where(b.o.eq("none"), "wrong period").replace("none", "declined")
    v = [(was[g] == "declined").sum(), (was[g] != "declined").sum(), (now[x] == "declined").sum(), (now[x] != "declined").sum()]
    axs[2].barh(range(4), v, color=["#1c9a72", "#1c9a72", BAD_COL, BAD_COL])
    for i, k in enumerate(v):
        axs[2].text(k, i, f" {k}", va="center")
    axs[2].set_yticks(range(4), ["gained, declined before", "gained, wrong before", "lost, now declined", "lost, now wrong"])
    axs[2].invert_yaxis()
    axs[2].set(xlabel="light curves, all five noise types", title="what changed")
    fig.tight_layout()
    return save(fig, "gained_and_lost")


def fig_examples():
    """Two stars gained at long periods, two lost, and two new bad answers with both fixes and retraining (test stars, all five noise types)."""
    d = per_star()
    a, b, g, x = gained_lost(d, "combined_mid", MAIN[2])
    top = lambda m, by="conf": b[m].sort_values(by, ascending=False).index[:2]  # noqa: E731
    ids = [(s, "gained") for s in top(g & a.true_period.between(10, 36))] + [(s, "lost") for s in a[x].sort_values("conf", ascending=False).index[:2]] + [(s, "new bad answer") for s in top(b.bad & ~a.bad)]
    fig, axs = plt.subplots(len(ids), 2, figsize=(14, 2.55 * len(ids)), gridspec_kw=dict(width_ratios=[1.6, 1]))
    for ax, (s, k) in zip(axs, ids):
        example(ax, s, [((t.choice_outcome[s], t.choice[s], t.conf[s], t.told[s]), w) for t, w in ((a, MAIN[0]), (b, MAIN[2]))], "combined_mid", f"({k})")
    axs[-1, 0].set_xlabel("days"), axs[-1, 1].set_xlabel("ACF lag (d)")
    fig.tight_layout()
    return save(fig, "examples_gained_lost_bad")


_p = DATA / "why_23665.csv"
if _p.exists():
    _x = pd.read_csv(_p)
    _x = _x[(_x.fit == "failed") & (_x.mag == 17) & _x.true_period.between(25.5, 29)].sort_values("strength", ascending=False)
    WHY_STAR = _x.star_id.iloc[0]

ALL = dict(shapes=fig_shapes, levels=fig_levels, noise=fig_noise, why=fig_why, long=fig_long, test=fig_test, curve=fig_curve, accuracy=fig_accuracy, clip=fig_clip_examples, gained=fig_gained_lost, examples=fig_examples)
if __name__ == "__main__":
    for k in sys.argv[1:] or ALL:
        plt.close(ALL[k]())
        print(k)
