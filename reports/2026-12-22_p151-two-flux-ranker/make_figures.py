"""Figures from data/, and for the example stars the light curves in data/p147/lc of the main checkout.

Usage: python make_figures.py [tables | stars]
"""
import json
import pickle
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools" / "own_ranker"))
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

D, FIG = HERE / "data", HERE / "figures"
FROZEN = json.loads((HERE.parents[1] / "tools/own_ranker/two_flux_frozen.json").read_text())
SIMPLE, NEW, START = FROZEN["simple_rule"], FROZEN["design_name"], FROZEN["half_flag_start_d"]
COL = {"SAP": "#d97a0c", "PDCSAP": "#8a4fc4", SIMPLE: "#0a9a6e", NEW: "#2a78d6"}
LAB = {"SAP": "SAP alone", "PDCSAP": "PDCSAP alone", SIMPLE: f"simple rule: {SIMPLE}", NEW: "new two-flux ranker"}
OUTC = {"right": "#2a78d6", "half": "#c23b22", "double": "#e0a100", "wrong": "#8c8c8c"}
MARK = {"right": "o", "half": "v", "double": "^", "wrong": "x"}
INK, GRID = "#333333", "#e6e6e6"
SETS = {"dev": "285 development stars (choices made here)", "judge": "285 judging stars (scored once)"}
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "font.size": 10, "savefig.dpi": 150, "axes.grid": True, "grid.color": GRID, "axes.axisbelow": True, "text.color": INK, "axes.labelcolor": INK})


def save(fig, name) -> None:
    fig.savefig(FIG / f"{name}.png", bbox_inches="tight")
    plt.close(fig)


def stars(which) -> pd.DataFrame:
    return pd.read_csv(D / f"per_star_{which}.csv.gz", index_col="star_id")


def kind(o: pd.Series) -> pd.Series:
    return o.replace(dict(correct="right", diffrot="right"))


def curves() -> None:
    fig, axs = plt.subplots(2, 2, figsize=(11, 9), sharey=True)
    for a, (which, title) in zip(axs.T, SETS.items()):
        c = pd.read_csv(D / f"curves_{which}.csv")
        for k in LAB:
            g = c[c.method == k]
            m = g[g.quiet == 21].iloc[0]
            for ax, x in zip(a, ("wrong", "quiet")):
                ax.plot(g[x], g.right, color=COL[k], lw=2, label=LAB[k])
                ax.plot(m[x], m.right, "o", color=COL[k], ms=9, mec="w", mew=2, zorder=5)
        a[0].set_title(title, fontsize=10)
        a[0].set_xlabel("stars with a wrong period (half and double included)")
        a[1].set_xlabel("quiet stars given a period, of 1,493")
    for ax in axs[:, 0]:
        ax.set_ylabel("stars with the right period")
    axs[0, 0].legend(frameon=False, loc="lower right", fontsize=9)
    fig.tight_layout()
    save(fig, "fig_limit_curves")


def counts() -> None:
    s = pd.read_csv(D / "summary_judge.csv")
    m = s[s.limit == "21"].set_index("method")
    own = s[s.limit == "own"].set_index("method")
    rows = [(LAB.get(k, k), m.loc[k]) for k in ["SAP", "PDCSAP", "both agree", "either one", "agree or strong", "new, full", "new, compact"]]
    rows += [("either flux at its saved limit,\nflagged (79 quiet stars)", own.loc["either, saved limits, flagged"])] + [(f"SMARTS-trained, {f}\n(reference)", own.loc[f"SMARTS-trained, {f}"]) for f in ("SAP", "PDCSAP")]
    rows = [(("new ranker, full" if n == "new, full" else "new ranker, compact" if n == "new, compact" else n), r) for n, r in rows]
    fig, ax = plt.subplots(figsize=(10, 5.6))
    for i, (_, r) in enumerate(rows):
        ax.barh(i, r.right, color="#2a78d6", height=.7)
        ax.barh(i, -r.wrong_not_both, color="#c23b22", height=.7)
        ax.barh(i, -r.wrong_both, left=-r.wrong_not_both - .6 * (r.wrong_not_both > 0), color="#e9a89c", height=.7)
        ax.text(r.right + 1, i, f"{int(r.right)}", va="center", fontsize=9)
        ax.text(-r.wrong - 2, i, f"{int(r.wrong_not_both)} + {int(r.wrong_both)}", va="center", ha="right", fontsize=9)
    ax.set_yticks(range(len(rows)), [n for n, _ in rows], fontsize=9)
    ax.invert_yaxis()
    ax.grid(axis="y", visible=False)
    ax.axvline(0, color=INK, lw=.8)
    ax.axhline(6.5, color="#999999", lw=.8, ls=":")
    lo = -float(max(r.wrong for _, r in rows)) - 16
    ax.set_xlim(lo, None)
    t = [v for v in ax.get_xticks() if v >= lo]
    ax.set_xticks(t, [f"{abs(int(v))}" for v in t])
    ax.set_xlabel("number of the 285 judging stars")
    ax.legend([plt.Rectangle((0, 0), 1, 1, color=c) for c in ("#2a78d6", "#c23b22", "#e9a89c")], ["right", "wrong", "wrong, but both fluxes show that period"], frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(.45, 1))
    save(fig, "fig_counts")


def by_cell() -> None:
    c = pd.read_csv(D / "cells_judge.csv")
    fig, axs = plt.subplots(2, 2, figsize=(12, 7.5), gridspec_kw=dict(width_ratios=[5, 4]))
    for j, (split, order, name) in enumerate((("period_bin", ["<1", "1-5", "5-10", "10-20", ">20"], "known period (days)"), ("strength", ["Kepler <0.1%", "Kepler 0.1-0.3%", "Kepler >0.3%", "cluster star"], "size of the signal in Kepler"))):
        for i, what in enumerate(("right", "wrong")):
            ax = axs[i, j]
            for k, m in enumerate(LAB):
                g = c[(c.split == split) & (c.method == m)].set_index("cell").loc[order]
                x = np.arange(len(order)) + (k - 1.5) * .2
                ax.bar(x, 100 * g[what] / g.n, width=.17, color=COL[m], label=LAB[m])
                for a, n, v in zip(x, g[what], g.n):
                    ax.text(a, 100 * n / v + .6, int(n), ha="center", fontsize=8)
            ax.set_xticks(range(len(order)), [f"{o}\n({v} stars)" for o, v in zip(order, g.n)])
            ax.set_ylabel(f"{what}, % of stars")
            ax.grid(axis="x", visible=False)
        axs[1, j].set_xlabel(name)
    fig.tight_layout()
    h, lab = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, lab, ncol=4, frameon=False, loc="lower center", bbox_to_anchor=(.5, .99))
    save(fig, "fig_by_period")


def flags() -> None:
    f = {w: pd.read_csv(D / f"flags_{w}.csv") for w in SETS}
    rows = [("group", g) for g in ("both agree", "SAP only", "PDCSAP only", "disagree")] + [("PDCSAP period", g) for g in ("<8 d", "8-10 d", ">=10 d")] + [("PDCSAP period, PDCSAP only", g) for g in ("<8 d", "8-10 d", ">=10 d")]
    name = {"group": "", "PDCSAP period": "PDCSAP period ", "PDCSAP period, PDCSAP only": "PDCSAP only, period "}
    fig, ax = plt.subplots(figsize=(10, 5.6))
    for i, (s, g) in enumerate(rows):
        for k, (w, c) in enumerate(zip(SETS, ("#9a9a9a", "#2a78d6"))):
            r = f[w][(f[w].split == s) & (f[w].group == g)]
            if len(r):
                r = r.iloc[0]
                y = i + (k - .5) * .36
                ax.plot([100 * r.lo, 100 * r.hi], [y, y], color=c, lw=2)
                ax.plot(100 * r.share, y, "o", color=c, ms=9, mec="w", mew=1.5)
                ax.text(102, y, f"{int(r.right)} of {int(r.n)}", va="center", fontsize=8.5, color=INK)
    ax.set_yticks(range(len(rows)), [name[s] + g.replace(">=10 d", "10 d or more") for s, g in rows])
    ax.invert_yaxis()
    ax.set_xlim(0, 101)
    for y in (3.5, 6.5):
        ax.axhline(y, color="#999999", lw=.8, ls=":")
    ax.set_xlabel("reported periods that are right (%), with 95% interval")
    ax.legend([plt.Line2D([], [], color=c, marker="o", lw=2) for c in ("#9a9a9a", "#2a78d6")], ["development stars", "judging stars"], frameon=False, ncol=2, loc="lower center", bbox_to_anchor=(.5, 1))
    save(fig, "fig_flags")


def half() -> None:
    fig, axs = plt.subplots(1, 2, figsize=(12, 5), gridspec_kw=dict(width_ratios=[1.25, 1]))
    d = pd.concat([stars("dev"), stars("judge")])
    d = d[d.pdcsap_reported]
    k, ax = kind(d.pdcsap_first_outcome), axs[0]
    for o in OUTC:
        g = d[k == o]
        ax.plot(g.true_period, g.pdcsap_first_period, MARK[o], color=OUTC[o], ms=6, mew=1.5 if o == "wrong" else .5, mec=OUTC[o] if o == "wrong" else "w", ls="", label=f"{o} ({len(g)})")
    x = np.array([.2, 45])
    for m, t in ((1, "right"), (.5, "half")):
        ax.plot(x, m * x, color="#999999", lw=1, zorder=0)
    ax.axhline(START, color=INK, ls="--", lw=1.2)
    ax.text(.22, START * 1.07, f"half-period flag from {START:g} d", fontsize=9)
    ax.set(xscale="log", yscale="log", xlabel="known period (days)", ylabel="PDCSAP period reported (days)", title="All 570 fresh stars")
    ax.set_xticks([.3, 1, 3, 10, 30], ["0.3", "1", "3", "10", "30"])
    ax.set_yticks([.3, 1, 3, 10, 30], ["0.3", "1", "3", "10", "30"])
    ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(.5, 1.06), ncol=4, fontsize=9, columnspacing=1.2, handletextpad=.3)
    h, ax = pd.read_csv(D / "half_starts.csv"), axs[1]
    for w, ls in (("development stars", "-"), ("fake signals", ":")):
        g = h[h.on == w]
        for c, col, t in (("half_flagged", OUTC["half"], "half periods flagged"), ("right_flagged", OUTC["right"], "right periods flagged")):
            ax.plot(g.start, 100 * g[c], ls, color=col, lw=2, label=f"{t}, {w}")
    ax.axvline(START, color=INK, ls="--", lw=1.2)
    ax.set(xlabel="start of the flag (days)", ylabel="flagged (%)", ylim=(0, 103))
    ax.legend(frameon=False, fontsize=9, loc="lower center", bbox_to_anchor=(.5, 1), ncol=2)
    fig.tight_layout()
    save(fig, "fig_half")


def changes() -> None:
    fig, axs = plt.subplots(1, 2, figsize=(12, 5.2), sharey=True)
    d = stars("judge")
    n = kind(d[f"{NEW}|outcome"])
    for ax, base in zip(axs, dict.fromkeys(["PDCSAP", SIMPLE])):
        b = kind(d[f"{base}|outcome"])
        y = d.amp_ppm.fillna(pd.Series(150 * 1.9 ** np.random.default_rng(0).uniform(-1, 1, len(d)), index=d.index)) / 1e4  # cluster stars spread out for legibility
        sets = [("right in both", (n == "right") & (b == "right"), "#c9d6e6", "o", 5), ("right only with the new ranker", (n == "right") & (b != "right"), "#2a78d6", "o", 9), (f"right only with {LAB[base]}", (n != "right") & (b == "right"), "#d97a0c", "s", 8),
                ("new wrong answer", ~n.isin(["right", "none"]) & b.isin(["right", "none"]), "#c23b22", "x", 8), ("wrong answer gone", n.isin(["right", "none"]) & ~b.isin(["right", "none"]), "#0a9a6e", "+", 10)]
        for lab, m, c, mk, s in sets:
            ax.plot(d.true_period[m], y[m], mk, color=c, ms=s, mec=c if mk in "x+" else "w", mew=2 if mk in "x+" else .8, ls="", label=f"{lab} ({int(m.sum())})")
        ax.set(xscale="log", yscale="log", xlabel="known period (days)", title=f"New ranker against {LAB[base]}")
        ax.set_xticks([.3, 1, 3, 10, 30], ["0.3", "1", "3", "10", "30"])
        ax.legend(frameon=False, fontsize=8.5, loc="upper center", bbox_to_anchor=(.5, -.13), ncol=2)
    axs[0].set_yticks([.015, .1, .3, 1, 3], ["cluster stars\n(size unknown,\nspread at random)", "0.1%", "0.3%", "1%", "3%"])
    axs[0].set_ylabel("size of the signal in Kepler")
    save(fig, "fig_changes")


def example(axs, sid, r, note) -> None:
    """One star: both light curves (30-min bins, up to three sectors)."""
    from kepler_measure import sectors
    lc = pickle.load(open(LC / f"{int(r.tic)}.pkl", "rb"))
    for ax, fl in zip(axs, ("sap", "pdcsap")):
        x0, ticks = 0, []
        o = sorted(lc[fl], key=lambda s: s["t"][0])[:3]
        for s, (t, f) in zip(o, sectors({fl: o}, fl)):
            f = 100 * (f - np.median(f))
            ax.plot(t + x0, f, ".", ms=1.8, color=COL["SAP" if fl == "sap" else "PDCSAP"])
            ticks.append(x0)
            x0 += t[-1] + 2
        y = np.concatenate([100 * (f - np.median(f)) for _, f in sectors({fl: o}, fl)])
        lo, hi = np.percentile(y, [.5, 99.5])
        h = hi - lo
        ax.set_ylim(lo - .1 * h, hi + .42 * h)
        P = r[f"{NEW}|period"]
        ax.plot([1, 1 + r.true_period], [hi + .32 * h] * 2, color="k", lw=3, solid_capstyle="butt")
        if np.isfinite(P):
            ax.plot([1, 1 + P], [hi + .2 * h] * 2, color="#2a78d6", lw=3, solid_capstyle="butt")
        q = r[f"{fl}_first_period"]
        ax.plot([1, 1 + q], [hi + .08 * h] * 2, color=COL["SAP" if fl == "sap" else "PDCSAP"], lw=3, ls="-" if r[f"{fl}_reported"] else (0, (1, .6)), solid_capstyle="butt")
        ax.set_title(f"{'SAP' if fl == 'sap' else 'PDCSAP'} alone: {q:.2f} d{'' if r[f'{fl}_reported'] else ' (declined)'}", fontsize=8.5, loc="right")
        ax.grid(False)
        ax.tick_params(labelsize=8)
    axs[0].set_title(f"TIC {int(r.tic)}, known {r.true_period:.2f} d", fontsize=9, loc="left")
    axs[1].set_title(f"new: {r[f'{NEW}|period']:.2f} d" if np.isfinite(r[f"{NEW}|period"]) else "new: declined", fontsize=9, loc="left")
    axs[0].set_ylabel("change (%)", fontsize=8)


def pick(g: pd.DataFrame, n: int = 3) -> pd.DataFrame:
    """n stars spread evenly in known period."""
    g = g.sort_values("true_period")
    return g.iloc[np.unique(np.round(np.linspace(0, len(g) - 1, n + 2)[1:-1] if len(g) > n else np.arange(len(g))).astype(int))]


def examples() -> None:
    global LC
    import two_flux_measure as tm
    LC = tm.FRESH_LC
    d = stars("judge")
    n, b, e = (kind(d[f"{k}|outcome"]) for k in (NEW, "PDCSAP", SIMPLE))
    bad = ~n.isin(["right", "none"])
    G = dict(gained=(n == "right") & (b != "right"), lost=(n != "right") & (e == "right"), half=kind(d.pdcsap_first_outcome).eq("half") & d.pdcsap_reported, new_wrong=bad & ~d[f"{NEW}|wrong_both"])
    for name, m in G.items():
        p = pick(d[m])
        if not len(p):
            continue
        fig, axs = plt.subplots(len(p), 2, figsize=(12, 2.3 * len(p) + .3), squeeze=False)
        for a, (sid, r) in zip(axs, p.iterrows()):
            example(a, sid, r, name)
        for a in axs[-1]:
            a.set_xlabel("days (first three sectors, joined)")
        fig.legend([plt.Line2D([], [], color=c, lw=3) for c in ("k", "#2a78d6", COL["SAP"], COL["PDCSAP"])], ["known period", "new ranker", "SAP alone", "PDCSAP alone (dotted: declined)"], ncol=4, frameon=False, loc="lower center", bbox_to_anchor=(.5, .99))
        fig.tight_layout()
        save(fig, f"fig_ex_{name}")
    folded()


def folded() -> None:
    """Judging stars whose wrong period below 1 d is found in both fluxes, folded on it; slow variation removed with a running median of about one period or 0.5 d."""
    from kepler_measure import sectors
    d = stars("judge")
    m = d["either, saved limits, flagged|wrong_both"] & (d["either, saved limits, flagged|period"] < 1)
    p = pick(d[m], 4)
    fig, axs = plt.subplots(2, len(p), figsize=(13, 5.4), sharex=True)
    for a, (sid, r) in zip(axs.T, p.iterrows()):
        lc, P = pickle.load(open(LC / f"{int(r.tic)}.pkl", "rb")), r["either, saved limits, flagged|period"]
        for ax, fl in zip(a, ("sap", "pdcsap")):
            o = sorted(lc[fl], key=lambda s: s["t"][0])
            t = np.concatenate([s["t"] for s in o])
            y = []
            for s in o:
                f = pd.Series(s["f"] / np.median(s["f"]), index=pd.to_timedelta(s["t"], unit="D"))
                y.append(100 * (f - f.rolling(f"{max(P, .5) * 24:.3f}h", center=True).median()).to_numpy())
            y, ph = np.concatenate(y), (t - t[0]) / P % 1
            b = np.floor(ph * 20).astype(int)
            g = pd.Series(y).groupby(b)
            mean, err = g.mean(), g.std() / np.sqrt(g.size())
            x = (np.arange(40) + .5) / 20
            ax.errorbar(x, np.tile(mean, 2), np.tile(err, 2), fmt="o", ms=4, color=COL["SAP" if fl == "sap" else "PDCSAP"])
            ax.tick_params(labelsize=8)
        a[0].set_title(f"TIC {int(r.tic)}\nknown {r.true_period:.1f} d, reported {P:.3f} d", fontsize=9)
        a[1].set_xlabel("rotations at the reported period")
    axs[0, 0].set_ylabel("SAP: mean change (%)")
    axs[1, 0].set_ylabel("PDCSAP: mean change (%)")
    fig.tight_layout()
    save(fig, "fig_ex_short_both")


def quiet_new() -> None:
    """False periods on the 770 quiet stars never used in training."""
    q = pd.read_csv(D / "quiet_set_aside.csv")
    q = q[q.limit == "21"].set_index("method").loc[list(LAB)]
    fig, ax = plt.subplots(figsize=(8, 2.6))
    for y, (k, r) in enumerate(q.iterrows()):
        ax.plot([r.lo, r.hi], [y, y], color=COL[k], lw=2)
        ax.plot(r.given_a_period, y, "o", color=COL[k], ms=9)
        ax.text(r.given_a_period, y - 0.2, int(r.given_a_period), ha="center", va="bottom", fontsize=9)
    ax.axvline(q.expected.iloc[0], color=INK, lw=1, ls="--")
    ax.text(q.expected.iloc[0], -0.75, " expected from the limit", fontsize=9, va="center")
    ax.set_yticks(range(len(q)), [LAB[k] for k in q.index])
    ax.set_ylim(len(q) - 0.5, -1)
    ax.set_xlim(0, 27)
    ax.set_xlabel("quiet stars given a (false) period, of 770 never used in training; line: 95% range")
    save(fig, "fig_quiet_new")


def tables() -> None:
    for f in (curves, counts, by_cell, flags, half, changes, quiet_new):
        f()


if __name__ == "__main__":
    FIG.mkdir(exist_ok=True)
    w = sys.argv[1] if len(sys.argv) > 1 else "all"
    if w != "stars":
        tables()
    if w != "tables":
        examples()
