"""Figures of the fast-rotator test (P181).   Usage: python make_fast_figures.py"""
import pickle

import make_figures as mf  # paths, colours, style
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import cases as c
import fast_measure as fm
import measure as me
import neighbour_check as nc
import neighbour_settings as ns

q = pd.read_csv(mf.D / "fast_outcomes.csv").query("seen")
g = mf.graded()
fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
for k, col, lab in ((g.group == "neighbour", mf.ORANGE, "neighbour case, first round"), (g.group == "right", "#c9d6e6", "right answer, first round")):
    ax[0].scatter(100 * g["size"][k], g.score[k], s=20, c=col, label=lab, lw=0)
faint = q.Tmag >= 13.5
for k, m, lab in ((~faint, "o", "new star, brighter than Tmag 13.5"), (faint, "^", "new star, fainter")):
    ax[0].scatter(100 * q["size"][k], q.score[k], s=42, marker=m, c=mf.BLUE, ec="k", lw=0.5, label=lab)
    ax[1].scatter(q.n_able[k], q.score[k], s=42, marker=m, c=mf.BLUE, ec="k", lw=0.5)
for a in ax:
    a.axhline(mf.L["score"], c="k", ls="--", lw=1)
    a.axhline(-9, c=mf.GREY, ls=":", lw=1)
    a.set(yscale="symlog", xscale="log", ylabel="off-star score")
ax[0].set(xlabel="size of the wave (%)", title="Weak real signals reach the limit (dashed)")
ax[1].set(xlabel="neighbours bright enough to make the signal", title="Flagged stars have many possible sources")
fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=4, fontsize=8, frameon=False, bbox_to_anchor=(0.5, -0.05))
fig.tight_layout()
fig.savefig(mf.F / "fig_fast_scores.png")

bad = q[q.score > mf.L["score"]]
R = {x[1]["case"]["tic"]: x[1] for x in pickle.load(open(fm.RUN / "fast.pkl", "rb")) if x[1]}
fig, ax = plt.subplots(len(bad), 3, figsize=(13.5, 3.6 * len(bad)), squeeze=False)
for a, r in zip(ax, bad.itertuples()):
    x = R[r.tic]
    T, M = x["table"], x["measured"]
    S = [dict(s, prf_root=me.PRF) for s in (nc.read_sector(f, me.SPOC) for f in fm.files(r.tic)) if nc.usable(s, r.period)]
    best = T.iloc[1:][T.iloc[1:].able].misfit.idxmin()
    ph, y = [], []
    for s, m in zip(S, M):
        b = nc._basis(nc._slow(s["time"], max(2.0, 2 * r.period)))
        ph.append(s["time"] / r.period % 1)
        y.append(100 * (s["flux"] - b @ (b.T @ s["flux"])) / m["level"])
        G = nc.geometry(s, T.iloc[[0, best]].reset_index(drop=True).assign(mag=T.mag.iloc[[0, best]].to_numpy()), ns.MISSIONS["TESS"])
        full = nc.geometry(s, T[["ra", "dec", "mag"]], ns.MISSIONS["TESS"])
        for j, col, lab, sh in ((0, mf.BLUE, "against the star itself", "o"), (best, mf.ORANGE, "against the best neighbour", "s")):
            a[1].errorbar(m["col"] - full.col[j], m["row"] - full.row[j], xerr=np.hypot(m["col_err"], nc.PLACE_ERR), yerr=np.hypot(m["row_err"], nc.PLACE_ERR), fmt=sh, c=col, ms=5, lw=0.8, label=lab if s is S[0] else None)
    ph, y = np.concatenate(ph), np.concatenate(y)
    k = np.digitize(ph, np.linspace(0, 1, 26)) - 1
    a[0].plot(ph, y, ".", ms=1.5, c="#c9d6e6")
    a[0].plot((np.arange(25) + 0.5) / 25, [np.median(y[k == i]) for i in range(25)], "o-", c=mf.BLUE, ms=3)
    lim = 4 * np.std(y[np.abs(y - np.median(y)) < np.percentile(np.abs(y - np.median(y)), 95)])
    a[0].set(ylim=(-lim, lim), xlabel="phase", ylabel="brightness change (%)", title=f"TIC {r.tic}: {r.period:.3f} d, {len(S)} sectors, Tmag {r.Tmag:.1f}")
    a[1].axhline(0, c=mf.GREY, lw=0.6)
    a[1].axvline(0, c=mf.GREY, lw=0.6)
    a[1].set(xlabel="column, seen minus predicted (pixels)", ylabel="row, seen minus predicted", title="Place of the light, one point per sector")
    a[1].legend(fontsize=7.5, frameon=False)
    o = T.iloc[1:]
    cd = np.cos(np.radians(T.dec[0]))
    near = o[o.able & (o.misfit <= o.misfit[o.able].min() + nc.SAME)]
    a[2].scatter(3600 * (o.ra[o.able] - T.ra[0]) * cd, 3600 * (o.dec[o.able] - T.dec[0]), s=8, c="#c4c4c4", label=f"able to make it ({int(o.able.sum())})")
    a[2].scatter(3600 * (near.ra - T.ra[0]) * cd, 3600 * (near.dec - T.dec[0]), s=16, c=mf.ORANGE, label=f"listed as possible source ({len(near)})")
    a[2].plot(0, 0, "*", c=mf.BLUE, ms=13)
    a[2].set(xlabel="east (arcsec)", ylabel="north (arcsec)", title="Who could be to blame", aspect="equal")
    a[2].legend(fontsize=7.5, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False)
fig.tight_layout()
fig.savefig(mf.F / "fast_flagged.png")
