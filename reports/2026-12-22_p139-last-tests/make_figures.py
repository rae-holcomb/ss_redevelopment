"""Figures of the two last tests. Usage: python make_figures.py (light curves from data/p140 in the main checkout)."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1] / "tools" / "spoc_training"), str(HERE.parents[1] / "claude_files")]
import pilot as pl  # noqa: E402  pins BLAS threads
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

T1, FIG = HERE / "data/test1", HERE / "figures"
C, N = {"sap": "#e08214", "pdcsap": "#542788"}, {"sap": "SAP", "pdcsap": "PDCSAP"}
GOOD = ("correct", "diffrot")
d = pd.read_csv(T1 / "per_star.csv.gz")

k = pd.read_csv(T1 / "counts.csv")
k = k[k.who.eq("quiet") & (k.split.eq("period") | k.cell.eq("too short to test"))]
fig, ax = plt.subplots(1, 2, figsize=(13, 4.6), gridspec_kw=dict(width_ratios=[1.25, 1]))
cells = ["<5", "5-10", "10-24", "too short to test"]
for i, c in enumerate(cells):
    for m, f in enumerate(C):
        r = k[(k.cell == c) & (k.flux == f)].iloc[0]; x = i * 2.6 + m
        ax[0].bar(x, r.right, color=C[f], label=N[f] if i == 0 else None); ax[0].bar(x, -r.wrong, color=C[f], alpha=.45); ax[0].bar(x, -r.half, color="none", edgecolor="k", hatch="///", lw=0, label="half the true period" if i == m == 0 else None)
        ax[0].text(x, r.right + 1, r.right, ha="center"); ax[0].text(x, -r.wrong - 1, r.wrong, ha="center", va="top")
ax[0].axhline(0, color="k", lw=.8); ax[0].set_xticks([i * 2.6 + .5 for i in range(4)], [f"{c}{' d' if c[0] != 't' else ''}\n({k[k.cell == c].n.iloc[0]} stars)" for c in cells])
ax[0].set(ylim=(-38, 56), ylabel="Kepler rotators: right (up), wrong (down)", xlabel="Kepler period; last: light curve too short to test the period", title="Current ranker, quiet-star limit"); ax[0].legend(fontsize=8)
t = pd.read_csv(T1 / "tradeoff.csv")
for f, g in t[t.answered >= 10].groupby("flux"): ax[1].plot(g.answered, 100 * g.right / g.answered, color=C[f], label=N[f])
ax[1].axhline(90, color="k", lw=.6, ls=":"); ax[1].set(xlabel="stars given a period, most confident first", ylabel="share right (%)", title="125 stars with testable periods", ylim=(50, 101)); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig(FIG / "fig_kepler.png", dpi=150); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(12, 5.6), sharey=True)
for a, f in zip(ax, C):
    P, o = d[f"{f}_quiet_period"], d[f"{f}_quiet_outcome"].fillna("none")
    ok = o.isin(GOOD); bad = P.notna() & ~ok
    a.plot(d.true_period[ok], P[ok], "o", color=C[f], ms=5, mfc="none", label=f"right ({ok.sum()})"); a.plot(d.true_period[bad], P[bad], "kx", ms=6, label=f"wrong ({bad.sum()})")
    x = np.array([1, 45]); a.plot(x, x, "k-", lw=.7); a.plot(x, x / 2, "k:", lw=.8); a.plot(x, 2 * x, "k:", lw=.8)
    a.fill_between([10, 45], .08, 10, color="k", alpha=.07, lw=0); a.text(10.5, .1, "slow star,\nreported below 10 d", fontsize=8)
    a.set(xscale="log", yscale="log", xlim=(1, 45), ylim=(.08, 45), xlabel="Kepler period (d)", title=N[f]); a.legend(fontsize=8, loc="upper left")
ax[0].set_ylabel("reported period (d)"); fig.tight_layout(); fig.savefig(FIG / "fig_periods.png", dpi=150); plt.close(fig)

# the first four stars (by TIC) that PDCSAP puts at half the period while SAP is right
import kepler_measure as km  # noqa: E402
import pickle  # noqa: E402
g = d[d.pdcsap_quiet_outcome.eq("half") & d.sap_quiet_outcome.isin(GOOD)].copy(); g["tic"] = g.star_id.str[3:].astype(int); g = g.sort_values("tic")
print("PDCSAP half while SAP right:", len(g))
fig, ax = plt.subplots(min(len(g), 4), 1, figsize=(12, 2.3 * min(len(g), 4)), squeeze=False)
for a, r in zip(ax[:, 0], g.itertuples()):
    D = pickle.load(open(km.OUT / "lc" / f"{r.tic}.pkl", "rb")); st = {s["sector"]: (n, s["t"][0]) for n, s in enumerate(D["sap"][:3])}
    for f in C:
        used = [s for s in D[f] if s["sector"] in st]
        for s, (t_, y) in zip(used, km.sectors({f: used}, f)): n, t0 = st[s["sector"]]; a.plot(t_ + s["t"][0] - t0 + 30 * n, 100 * y, ".", ms=2, color=C[f], label=N[f] if n == 0 else None)
    a.set_title(f"TIC {r.tic}: Kepler {r.true_period:.1f} d, SAP answer {r.sap_quiet_period:.1f} d, PDCSAP answer {r.pdcsap_quiet_period:.1f} d", fontsize=9); a.set_ylabel("flux (%)")
    v = np.concatenate([100 * y for _, y in km.sectors(D, "sap")[:3]]); lim = 1.8 * np.percentile(np.abs(v), 90); a.set_ylim(-lim, lim)
ax[0, 0].legend(fontsize=8, markerscale=4); ax[-1, 0].set_xlabel("days within sector, sectors side by side (30 d apart)"); fig.tight_layout(); fig.savefig(FIG / "fig_half.png", dpi=150); plt.close(fig)

import json  # noqa: E402
v = json.loads((HERE / "data/test2/verdict.json").read_text())
fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.4), sharey=True)
for a, (n, title) in zip(ax, (("real130", "130 real rotators"), ("kepler195", "195 Kepler rotators"))):
    full = json.loads((HERE.parent / "2026-12-22_p139-spoc-step2/data/rules_pdcsap.json").read_text())["new"] if n == "real130" else v["full_strength_on_kepler195"]["new"]
    rows = [("current ranker,\nits own limit", v[n]["current"], "#6baed6"), ("current ranker,\nquiet-star limit", v[n]["current_same_limit"], "#1f77b4"), ("trained on full\nsignals (step 2)", full, "#fc9272"), ("trained on\nweakened signals", v[n]["new"], "#c1272d")]
    for i, (lab, r, c) in enumerate(rows):
        a.bar(i, r["right"], color=c); a.bar(i, -r["wrong"], color=c, alpha=.45); a.text(i, r["right"] + 1.5, f"{r['right']:.0f}", ha="center"); a.text(i, -r["wrong"] - 1.5, f"{r['wrong']:.0f}", ha="center", va="top")
    a.axhline(0, color="k", lw=.8); a.set_xticks(range(4), [r[0] for r in rows], fontsize=8); a.set(title=title, ylim=(-48, 100))
ax[0].set_ylabel("PDCSAP: right (up), wrong (down)"); fig.tight_layout(); fig.savefig(FIG / "fig_test2.png", dpi=150)
