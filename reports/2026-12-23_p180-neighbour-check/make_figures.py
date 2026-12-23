"""All figures of this report, from data/ and (for the example stars) runs/p180/*.pkl and the light curves in the main checkout.   Usage: python make_figures.py"""
import pickle
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools" / "neighbour_check"))
import cases as c  # noqa: E402
import measure as me  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import neighbour_check as nc  # noqa: E402
import neighbour_settings as ns  # noqa: E402

D, F = HERE / "data", HERE / "figures"
BLUE, ORANGE, GREY, GREEN = "#2a6fbb", "#e07b1a", "#8a8a8a", "#2f8f5b"
L = dict(score=3.47, shift=0.328, share=0.5)
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 150, "savefig.bbox": "tight"})


def graded():
    g = pd.read_csv(D / "graded.csv", dtype=dict(true_source=str, named=str))
    g["half"] = np.where(g.set == "dev", "development", "judging")
    g["cheap"] = g.flag.isin(["off the star", "background light"])
    g["geom"] = g.score > L["score"]
    return g


def saved():
    return pickle.load(open(c.RUN / "dev.pkl", "rb")) + pickle.load(open(c.RUN / "judge.pkl", "rb"))


def lookup(r, tic, signal=("reported", "second")):
    return next(x for x in r if x["case"]["tic"] == tic and x["case"]["signal"] in signal)


def scores(g):
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.2))
    for grp, col in (("right", BLUE), ("neighbour", ORANGE)):
        for h, m in (("development", "o"), ("judging", "D")):
            q = g[(g.group == grp) & (g.half == h) & g.score.notna()]
            ax[0].scatter(100 * q["size"], q.score, s=26, marker=m, c=col, alpha=0.75, lw=0.4, ec="w", label=f"{'right answer' if grp == 'right' else 'neighbour case'}, {h}")
            ax[1].scatter(q["shift"], q.bkg_share.clip(-3, 5), s=26, marker=m, c=col, alpha=0.75, lw=0.4, ec="w")
    ax[0].axhline(L["score"], c="k", lw=1, ls="--")
    ax[0].text(3.2, 4.4, "limit 3.47", fontsize=8)
    ax[0].set(xscale="log", yscale="symlog", xlabel="size of the wave (%)", ylabel="off-star score", title="Geometry test: who explains the data better?")
    ax[0].text(0.8, 1500, "a neighbour fits better", color=GREY)
    ax[0].text(0.011, -9000, "the star itself fits better", color=GREY)
    ax[0].legend(fontsize=7.5, loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.5, -0.14))
    ax[1].axvline(L["shift"], c="k", lw=1, ls="--")
    ax[1].axhspan(L["share"], 2, color=GREY, alpha=0.15, lw=0)
    ax[1].text(0.75, 1.65, "background made the wave", fontsize=8, color=GREY)
    ax[1].text(0.34, -2.8, "limit 0.33 pixel", fontsize=8)
    ax[1].set(xlabel="shift of the changing light (pixels of 21 arcsec)", ylabel="share made by the background correction", title="Cheap flags: two numbers from the file alone")
    fig.tight_layout()
    fig.savefig(F / "fig_scores.png")


def by_place(g):
    n = g[g.group == "neighbour"]
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    for h, m in (("development", "o"), ("judging", "D")):
        q = n[n.half == h]
        for k, col in ((q.cheap & q.geom, GREEN), (~q.cheap & q.geom, BLUE), (~q.geom, ORANGE)):
            ax.scatter(q.true_sep[k], q.true_G[k], s=58, marker=m, c=col, ec="k", lw=0.5)
    for lab, col in (("cheap flags and geometry", GREEN), ("geometry only", BLUE), ("missed by both", ORANGE)):
        ax.scatter([], [], c=col, ec="k", lw=0.5, s=58, label=lab)
    for h, m in (("development", "o"), ("judging", "D")):
        ax.scatter([], [], c="w", ec="k", marker=m, s=45, label=h)
    for r in n[~n.geom].itertuples():
        ax.annotate(str(r.tic), (r.true_sep, r.true_G), xytext=(5, 6), textcoords="offset points", fontsize=7.5)
    ax.axvline(65, c=GREY, lw=0.8, ls=":")
    ax.axvline(85, c=GREY, lw=0.8, ls=":")
    ax.text(5, 9.9, "in or beside the aperture", fontsize=8, color=GREY)
    ax.text(93, 9.9, "in the background pixels", fontsize=8, color=GREY)
    ax.set(ylim=(18.3, 9.7), xlabel="distance of the true source (arcsec)", ylabel="brightness of the true source (G)", title="Which neighbour cases are caught")
    ax.legend(fontsize=8, frameon=False, loc="lower left", bbox_to_anchor=(1.0, 0.3))
    fig.savefig(F / "fig_by_place.png")


def outcomes(g):
    lab = {"neighbour": "known neighbour case", "right": "right answer", "wrong, 1 d or longer": "wrong, half or double,\n1 d or longer", "other short": "other wrong below 1 d"}
    cols = {nc.NEIGHBOUR: ORANGE, nc.NO_SOURCE: "#f3c08a", nc.UNDECIDED: "#c9c9c9", nc.NONE_ABLE: BLUE, nc.NOT_CHECKED: "#f0f0f0"}
    rows = [(f"{v}, {h}", g[(g.group == k) & (g.half == h)]) for k, v in lab.items() for h in ("development", "judging")]
    rows = [r for r in rows if len(r[1])][::-1]
    fig, ax = plt.subplots(figsize=(9.5, 3.8))
    for i, (n, q) in enumerate(rows):
        left = 0
        for o, col in cols.items():
            own = q.check.eq(o)
            parts = [(own, col, None)] if o != nc.UNDECIDED else [(own & (q.score < -9), "#9dbfe3", None), (own & ~(q.score < -9), col, None)]
            for k, cc, _ in parts:
                w = k.mean()
                if w:
                    ax.barh(i, w, left=left, color=cc, ec="k", lw=0.4)
                    ax.text(left + w / 2, i, int(k.sum()), ha="center", va="center", fontsize=8)
                left += w
    ax.set_yticks(range(len(rows)), [f"{n} ({len(q)})" for n, q in rows], fontsize=8)
    ax.set(xlabel="share of signals", xlim=(0, 1), title="Outcome of the check (Gaia positions as input)")
    h = [plt.Rectangle((0, 0), 1, 1, fc=x, ec="k", lw=0.4) for x in (ORANGE, "#9dbfe3", "#c9c9c9", BLUE, "#f0f0f0")]
    ax.legend(h, ["another star's light", "undecided, but the star itself fits clearly best", "undecided", "no listed star is bright enough", "not checked"], fontsize=7.5, ncol=3, loc="upper center", bbox_to_anchor=(0.4, -0.18), frameon=False)
    fig.savefig(F / "fig_outcomes.png")


def stress(g):
    s = pd.read_csv(D / "stress.csv")
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.9))
    a, o = s[s.used == "all sectors"], s[s.used != "all sectors"]
    n = g[(g.group == "neighbour") & g.score.notna()]
    ax[0].scatter(n.n_able, n.score, c=ORANGE, s=26, ec="w", lw=0.4, label="neighbour cases (able stars only)", zorder=3)
    ax[0].scatter(o.n_neighbours, o.score, c=GREY, s=6, alpha=0.4, label="right answers, one sector at a time")
    ax[0].scatter(a.n_neighbours, a.score, c=BLUE, s=20, ec="w", lw=0.4, label="right answers, all sectors")
    ax[0].axhline(L["score"], c="k", lw=1, ls="--")
    ax[0].set(xscale="log", yscale="symlog", xlabel="number of stars that compete", ylabel="off-star score", title="Every Gaia star competes with the right answers")
    ax[0].legend(fontsize=7.5, frameon=False, loc="lower left")
    n = n[n.check.eq(nc.NEIGHBOUR)].sort_values("true_sep")
    col = np.where(n.named_first.eq(True), GREEN, np.where(n.true_named.eq(True), BLUE, ORANGE))
    ax[1].scatter(n.true_sep, n.n_named, c=col, s=45, ec="k", lw=0.5)
    for lab, cc in (("true source named first", GREEN), ("true source in the list", BLUE), ("true source not in the list", ORANGE)):
        ax[1].scatter([], [], c=cc, ec="k", lw=0.5, s=45, label=lab)
    ax[1].set(yscale="log", xlabel="distance of the true source (arcsec)", ylabel="number of stars named", title="How well is the source pinned down?")
    ax[1].legend(fontsize=7.5, frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(F / "fig_stress_names.png")


def star_panel(r, tic, ax, g, title):
    """Aperture, background pixels, stars and the measured shift of the light in one sector; the folded wave beside it."""
    x = lookup(r, tic)
    k, t = x["case"], x["table"]
    S = [s for s in (nc.read_sector(f, me.SPOC) for f in c.files(tic)) if nc.usable(s, k["period"])]
    i = int(np.argmin([m["col_err"] for m in x["measured"]]))
    s, m = S[i], x["measured"][i]
    A = np.where(s["aperture"], 2, np.where(s["background_pixels"], 1, 0))
    ax[0].imshow(A, origin="lower", cmap=matplotlib.colors.ListedColormap(["#ffffff", "#e4dccb", "#a9c8ea"]), extent=(-0.5, A.shape[1] - 0.5, -0.5, A.shape[0] - 0.5))
    X, Y = nc._pixel_of(s["header"], t.ra, t.dec)
    ab = t.able.to_numpy()
    ab[0] = False
    ax[0].scatter(X[ab], Y[ab], s=np.clip(60 * 10 ** (-0.2 * (t.mag[ab] - t.mag[0])), 3, 90), c=GREY, alpha=0.7, lw=0)
    ax[0].scatter(X[0], Y[0], marker="*", s=110, c="k")
    q = g[(g.tic == tic) & (g.group == "neighbour")].iloc[0]
    h = t.index[t.source_id.astype("int64").astype(str) == str(q.true_source)]
    if len(h):
        ax[0].scatter(X[h], Y[h], s=110, fc="none", ec=ORANGE, lw=2)
    nm = t.index[t.source_id.astype("int64").astype(str) == str(q.named)]
    if len(nm):
        ax[0].scatter(X[nm], Y[nm], s=60, marker="x", c=GREEN, lw=1.6)
    cx, cy = m["centre"]
    end = np.clip([cx + m["col"], cy + m["row"]], -1.8, 11.8)
    ax[0].annotate("", xy=end, xytext=(cx, cy), arrowprops=dict(arrowstyle="->", color="crimson", lw=1.5))
    ax[0].set(xlim=(-3, 13), ylim=(-3, 13), xticks=[], yticks=[], title=f"TIC {tic}, sector {s['sector']}", ylabel=title)
    for sp in ax[0].spines.values():
        sp.set_visible(False)
    P = k["period"]
    b, lev, u = nc._basis(nc._slow(s["time"], max(2.0, 2 * P))), np.median(s["flux"]), np.linspace(0, 1, 60)  # the sector on the left only
    ph = ((s["time"] - s["time"][0]) / P) % 1
    for y, cc, lab in ((s["flux"], BLUE, "light curve (SAP)"), (s["background"], "#a08040", "subtracted background")):
        z = 100 * (y - b @ (b.T @ y)) / lev
        co = np.linalg.lstsq(nc._waves(ph * P, P), z, rcond=None)[0]
        ax[1].plot(u, nc._waves(u * P, P) @ co, c=cc, lw=1.4, label=lab)
        e = np.arange(0, 1, 0.05)
        q2 = [z[(ph >= v) & (ph < v + 0.05)] for v in e]
        ax[1].errorbar(e + 0.025, [v.mean() if len(v) else np.nan for v in q2], [v.std() / max(len(v), 1) ** 0.5 if len(v) else np.nan for v in q2], fmt=".", c=cc, ms=4, lw=0.7)
    ax[1].legend(fontsize=7, frameon=False)
    ax[1].set(xlabel=f"phase at {P:.3f} d", ylabel="% of the star's flux", title=f"score {q.score:.1f}: {q.check}\n{int(q.n_able)} able, {int(q.n_named)} named; true source {q.true_sep:.0f} arcsec, G {q.true_G:.1f}", xlim=(0, 1))
    ax[1].title.set_fontsize(8)


def examples(r, g, tics, name):
    fig, ax = plt.subplots(len(tics), 2, figsize=(8.2, 3.0 * len(tics)), gridspec_kw=dict(width_ratios=[1, 1.5]))
    for a, (tic, t) in zip(ax, tics):
        star_panel(r, tic, a, g, t)
    fig.tight_layout()
    fig.savefig(F / name)


def numbers(g) -> pd.DataFrame:
    """The counts quoted in the README."""
    n, rows = g[g.group == "neighbour"], []
    for lab, q in (("development", n[n.half == "development"]), ("judging, below 1 d", n[n.set == "judge"]), ("judging, second signals", n[n.set == "second-signal check"]), ("judging, both", n[n.half == "judging"]),
                   ("judging, within 65 arcsec", n[(n.half == "judging") & (n.true_sep < 66)]), ("judging, beyond 85 arcsec", n[(n.half == "judging") & (n.true_sep > 80)]),
                   ("judging, source G < 15", n[(n.half == "judging") & (n.true_G < 15)]), ("judging, source G 15-16.5", n[(n.half == "judging") & n.true_G.between(15, 16.5)]), ("judging, source G > 16.5", n[(n.half == "judging") & (n.true_G > 16.5)])):
        rows.append({"neighbour cases": lab, "cases": len(q), "cheap flags": int(q.cheap.sum()), "geometry": int(q.geom.sum()), "either": int((q.cheap | q.geom).sum()), "true source listed": int(q.true_named.eq(True).sum()), "true source first": int(q.named_first.eq(True).sum())})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    g, r = graded(), saved()
    scores(g), by_place(g), outcomes(g), stress(g)
    examples(r, g, [(120962988, "caught: beside the aperture"), (407002580, "caught: in the background")], "examples_caught.png")
    examples(r, g, [(158787121, "missed"), (164527291, "missed"), (298833502, "missed"), (273876975, "missed"), (158429872, "caught, wrong star named")], "examples_wrong.png")
    t = numbers(g)
    t.to_csv(D / "headline.csv", index=False)
    print(t.to_string())
    q = g[(g.group == "right")]
    print("right, judging:", (q.half == "judging").sum(), "flagged", int(((q.half == "judging") & (q.cheap | q.geom)).sum()), "| Kepler field", ((q.half == "judging") & (q.field == "Kepler")).sum(), "| testable", ((q.half == "judging") & q.score.notna()).sum(), "| below 1 d", ((q.half == "judging") & (q.period < 1)).sum())
    print("undecided right", (q.check == nc.UNDECIDED).sum(), "with score < -9", ((q.check == nc.UNDECIDED) & (q.score < -9)).sum(), "neighbour cases with score < -9", (g[g.group == "neighbour"].score < -9).sum())
    print("star centre predicted to (pixels, median)", np.median([np.hypot(x["check"]["model_centre"][0] - x["check"]["seen_centre"][0], x["check"]["model_centre"][1] - x["check"]["seen_centre"][1]) for x in r if "check" in x]).round(3), "n", sum("check" in x for x in r))
    e = np.array([abs(x["share_own"][0] - x["check"]["own_share"]) for x in r if "check" in x])
    print("own share against CROWDSAP: median difference", np.median(e).round(3))
    z = pd.read_csv(D / "outcomes.csv")
    print("without a catalogue:", z[z.set != "dev"].groupby(["group", "check_without_catalogue"]).size().to_dict())
