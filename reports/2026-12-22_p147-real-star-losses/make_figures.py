"""Figures from data/ (tables) and, for the example stars, light curves in the main checkout. No validation star IDs are drawn.

Usage: python make_figures.py [tables | stars]
"""
import json
import pickle
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools" / "own_ranker"))
import visible as vi  # noqa: E402  pins BLAS threads before numpy
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from kepler_measure import sectors  # noqa: E402

D, FIG = HERE / "data", HERE / "figures"
C, N = {"sap": "#e08214", "pdcsap": "#542788"}, {"sap": "SAP", "pdcsap": "PDCSAP"}
GROUPS = [("right", ["right"], "#257de0", "w"), ("light curve too short", ["too short"], "#a3a3a3", "k"), ("signal not visible", ["not visible"], "#f47230", "k"),
          ("never proposed, or lost in the comb fit", ["never proposed", "lost in the comb fit"], "#00b894", "k"), ("ranked too low", ["ranked too low"], "#f2a600", "k"), ("ranked first, but declined", ["declined"], "#ee7fac", "k")]
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "font.size": 10, "savefig.dpi": 150})


def stack(ax, y, v, text=str, least=0.0) -> None:
    x = 0
    for (_, _, col, ink), n in zip(GROUPS, v):
        if n > 0:
            ax.barh(y, n, left=x, color=col, edgecolor="w", lw=1.5, height=.72)
            if n > least:
                ax.text(x + n / 2, y, text(n), ha="center", va="center", color=ink, fontsize=9)
        x += n


def legend(fig, y=1.0) -> None:
    fig.legend([plt.Rectangle((0, 0), 1, 1, color=g[2]) for g in GROUPS], [g[0] for g in GROUPS], ncol=3, loc="lower center", bbox_to_anchor=(.5, y), frameon=False, fontsize=9)


def save(fig, name) -> None:
    fig.savefig(FIG / f"{name}.png", bbox_inches="tight")
    plt.close(fig)


def tables() -> None:
    s = pd.read_csv(D / "stages.csv").query("percentile == 95 and set != 'fake'")
    s = s.groupby(["set", "flux", "stage"]).n.sum()
    fig, ax = plt.subplots(figsize=(11, 3))
    lab = []
    for i, (st, fl) in enumerate((a, b) for a in ("real130", "kepler195") for b in N):
        stack(ax, i, [sum(s[st, fl, k] for k in g[1]) for g in GROUPS], str, 3)
        lab.append(f"{'130 real rotators' if st == 'real130' else '195 Kepler rotators'}, {N[fl]}")
    ax.set_yticks(range(4), lab)
    ax.invert_yaxis()
    ax.set_xlabel("number of stars")
    fig.tight_layout()
    legend(fig, .98)
    save(fig, "fig_stages")

    p = pd.read_csv(D / "stage_by_period.csv").groupby(["flux", "true_period", "stage"]).n.sum()
    fig, ax = plt.subplots(1, 2, figsize=(12, 3.3), sharey=True)
    bins = ["<1", "1-5", "5-10", "10-20", ">20"]
    for a, fl in zip(ax, N):
        for i, b in enumerate(bins):
            v = [sum(p.get((fl, b, k), 0) for k in g[1]) for g in GROUPS]
            stack(a, i, np.array(v) / sum(v) * 100, lambda x: f"{x:.0f}", 5)
            a.text(101, i, f"{sum(v)} stars", va="center", fontsize=8.5, color="#666")
        a.set(title=N[fl], xlabel="per cent of stars", xlim=(0, 112))
    ax[0].set_yticks(range(5), [b + " d" for b in bins])
    ax[0].invert_yaxis()
    ax[0].set_ylabel("known period")
    fig.tight_layout()
    legend(fig, .98)
    save(fig, "fig_period")

    m = pd.read_csv(D / "matched.csv").query("kind == 'stage'")
    fig, ax = plt.subplots(figsize=(11, 3))
    lab, i = [], 0
    for fl in N:
        q = m[(m.test == "both") & (m.flux == fl)].set_index("level")
        for w, t in (("real", "real rotators"), ("fake", "matched fake signals")):
            stack(ax, i, [100 * q[w][g[1]].sum() for g in GROUPS], lambda x: f"{x:.0f}", 1.5)
            lab.append(f"{N[fl]}, {t}")
            i += 1
    ax.set_yticks(range(4), lab)
    ax.invert_yaxis()
    ax.set_xlabel("per cent")
    fig.tight_layout()
    legend(fig, .98)
    save(fig, "fig_matched")

    w = pd.read_csv(D / "per_star_real.csv.gz")
    x = pd.read_csv(D / "wrong_stars.csv")
    fig, ax = plt.subplots(1, 2, figsize=(12, 5.4), sharey=True)
    for a, fl in zip(ax, N):
        ok = w[f"{fl}_right"]
        a.plot(w.true_period[ok], w[f"{fl}_answer_period"][ok], "o", ms=4, mfc="none", color="#b0b0b0", label=f"right ({ok.sum()})")
        b = x[~x[f"{fl}_answer"].isin(["correct", "diffrot", "none"])]
        conf = b.same_wrong_both | b.tars_says.eq("our period")
        a.plot(b.true_period[~conf], b[f"{fl}_answer_period"][~conf], "x", ms=7, color="k", label=f"wrong, in this flux only ({(~conf).sum()})")
        a.plot(b.true_period[conf], b[f"{fl}_answer_period"][conf], "s", ms=7, color="#d1382c", label=f"wrong, but the other flux or TARS gives the same period ({conf.sum()})")
        t = np.array([.15, 75])
        for k, ls in ((1, "-"), (.5, ":"), (2, ":")):
            a.plot(t, k * t, "k", ls=ls, lw=.7)
        a.set(xscale="log", yscale="log", ylim=(.1, 60), xlabel="known period (d)", title=N[fl])
        a.legend(fontsize=8, loc="upper left")
    ax[0].set_ylabel("reported period (d)")
    fig.tight_layout()
    save(fig, "fig_wrong")

    g = json.loads((D / "gains.json").read_text())
    t = g["too_short"]
    bars = [("Search longer periods than now", t["clear"], t["n"], f"{t['clear']} clearly visible, {t['visible']} by the looser test, {t['n']} in all"),
            ("Features and ranking", g["b_features"], g["b_features"], "right period proposed, but ranked too low or declined"),
            ("SAP and PDCSAP together, against PDCSAP alone", g["d_two_fluxes_over_pdcsap"], g["d_two_fluxes_over_pdcsap"], "right in SAP only (counts from PDCSAP alone)"),
            ("Pre-treatment", g["a_pretreatment"], g["a_pretreatment"], "signal not visible in either flux"),
            ("Second look at P/2 and 2P in one flux", g["d_factor2_new_stars"], g["d_factor2_new_stars"], "first choice is half or double, right period is in the list"),
            ("Candidate selection", g["c_candidates"], g["c_candidates"], "never proposed, or moved away by the comb fit")]
    fig, ax = plt.subplots(figsize=(11, 3.6))
    for i, (_, a, b, txt) in enumerate(bars):
        ax.barh(i, b, color="#cce3fd", height=.62)
        ax.barh(i, a, color="#257de0", height=.62)
        ax.text(b + 1, i, f"{a}   {txt}" if a == b else txt, va="center", fontsize=9)
    ax.set_yticks(range(len(bars)), [b[0] for b in bars])
    ax.invert_yaxis()
    ax.set(xlabel="stars that could be recovered at most, of 325", xlim=(0, 165))
    save(fig, "fig_gains")

    c = pd.read_csv(D / "limit_curve.csv")
    fig, ax = plt.subplots(1, 2, figsize=(12, 4), sharey=True)
    for a, k, lab in zip(ax, ("wrong", "quiet"), ("real rotators given a wrong period (of 325)", "quiet stars given a period (of 1,493)")):
        for fl in N:
            q = c[(c.flux == fl) & (c.quiet <= 250)]
            a.plot(q[k], q.right, color=C[fl], lw=2, label=N[fl])
            z = c[(c.flux == fl)].iloc[(c[c.flux == fl].limit - g["models"][fl]["hand_rate"]).abs().argmin()]
            a.plot(z[k], z.right, "o", ms=9, color=C[fl], mec="w", mew=2)
        a.set(xlabel=lab)
    ax[0].set_ylabel("real rotators given the right period (of 325)")
    ax[0].legend(title="dot: the limit used here")
    fig.tight_layout()
    save(fig, "fig_limit")


def star_rows(name: str, title: str, pick: pd.DataFrame, quiet) -> None:
    """Per star: both light curves (first sectors, side by side) and how strongly each period shows, against the quiet stars' 95% level."""
    fig, ax = plt.subplots(len(pick), 3, figsize=(15, 2.7 * len(pick)), gridspec_kw=dict(width_ratios=[1.25, 1.25, 1]), squeeze=False)
    for row, r in zip(ax, pick.itertuples()):
        d = pickle.load(open(vi.LC[r.set] / f"{r.star_id[3:]}.pkl", "rb"))
        start = {s["sector"]: s["t"][0] for s in sorted(d["sap"], key=lambda s: s["t"][0])[:3]}
        for a, fl in zip(row, N):
            y = []
            for n, (sec, t0) in enumerate(start.items()):
                for s in [s for s in d[fl] if s["sector"] == sec]:
                    for t, f in sectors({fl: [s]}, fl):
                        a.plot(t + s["t"][0] - t0 + 30 * n, 100 * f, ".", ms=1.8, color=C[fl])
                        y.append(100 * f)
            lim = np.percentile(np.abs(np.concatenate(y)), 98) * 1.45 if y else 1
            for k, (P, col) in enumerate(((r.true_period, "k"), (getattr(r, f"{fl}_first_period"), "#d1382c"))):
                if P > 0:
                    a.plot([2, 2 + P], [lim * (.92 - .16 * k)] * 2, color=col, lw=3, solid_capstyle="butt")
            ans = getattr(r, f"{fl}_answer")
            a.set(ylim=(-lim, lim), xlim=(-1, 88))
            a.set_title(f"{N[fl]}: first choice {getattr(r, f'{fl}_first_period'):.3g} d, " + ("declined" if ans == "none" else "reported, right" if ans in ("correct", "diffrot") else "reported, wrong"), fontsize=9)
        row[0].set_ylabel(f"{'Kepler' if r.set == 'kepler195' else 'cluster / field'} star\nknown {r.true_period:.3g} d\nflux (%)", fontsize=9)
        mag = r.Tmag
        for fl in N:
            a = vi.measured(sectors({fl: sorted(d[fl], key=lambda s: s["t"][0])[:vi.MAX_SEC]}, fl), vi.GRID)
            row[2].plot(vi.GRID, [vi.combine(a[:, i])[2] for i in range(len(vi.GRID))], color=C[fl], lw=1.8, label=N[fl])
            row[2].plot(vi.GRID[::3], [quiet.levels(fl, P, mag, len(a))[2][1] for P in vi.GRID[::3]], color=C[fl], lw=1, ls=":")
        row[2].axvline(r.true_period, color="k", lw=1)
        row[2].set(xscale="log", ylim=(0, 1), ylabel="share of variance", xlim=(.1, 60))
    ax[0, 2].legend(fontsize=8, title="dotted: 95% of quiet stars", title_fontsize=8)
    for a, t in zip(ax[-1], ("days, up to three sectors side by side", "bars: black known period, red first choice", "period (d); line: known period")):
        a.set_xlabel(t)
    fig.suptitle(title, y=1.0, fontsize=11)
    fig.tight_layout()
    save(fig, name)


def stars() -> None:
    import analyze as an
    t = pd.read_pickle(vi.RUN / "trace.pkl")
    w = an.wide(t)
    w["Tmag"] = w.star_id.map(t[t.set != "fake"].drop_duplicates("star_id").set_index("star_id").Tmag)
    x = an.wrong(w)
    quiet = vi.Quiet()
    even = lambda g: g.sort_values("true_period").iloc[[int(q * len(g)) for q in (1 / 6, 1 / 2, 5 / 6)]]  # noqa: E731  fixed rule: no hand-picking
    for name, title, g in (
            ("fig_ex_short", "Period longer than the pipeline searches, signal visible in at least one flux", w[w.furthest.eq("too short") & ~w.right_either & (w.sap_visible | w.pdcsap_visible)]),
            ("fig_ex_sap", "Signal not visible in SAP, visible in PDCSAP", w[w.sap_stage.eq("not visible") & w.pdcsap_visible]),
            ("fig_ex_other", "Both fluxes report the same period, which is not the known one", x[x.same_wrong_both]),
            ("fig_ex_low", "PDCSAP: right period in the list, another one ranked first (not the same wrong period in SAP)", w[w.pdcsap_stage.eq("ranked too low") & ~w.star_id.isin(x.star_id[x.same_wrong_both])]),
            ("fig_ex_declined", "PDCSAP: right period ranked first, but declined", w[w.pdcsap_stage.eq("declined")])):
        print(name, len(g))
        star_rows(name, f"{title} ({len(g)} stars; three shown, spread evenly in period)", even(g), quiet)


if __name__ == "__main__":
    FIG.mkdir(exist_ok=True)
    for f in sys.argv[1:] or ("tables", "stars"):
        dict(tables=tables, stars=stars)[f]()
