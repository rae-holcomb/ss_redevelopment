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
rows = []


def sectors(x):
    """Per sector: where the signal comes from, measured from the star, and how far the light model misses the aperture's centre of light (pixels)."""
    T, k = x["table"], x["case"]
    S = [dict(s, prf_root=me.PRF) for s in (nc.read_sector(f, me.SPOC) for f in fm.files(k["tic"])) if nc.usable(s, k["period"])]
    for s, m in zip(S, x["measured"]):
        g = nc.geometry(s, T[["ra", "dec", "mag"]], ns.MISSIONS["TESS"])
        px, py = nc._pixel_of(s["header"], T.ra[0], T.dec[0])
        rows.append(dict(tic=k["tic"], sector=s["sector"], aperture_pixels=int(s["aperture"].sum()), place_col=m["centre"][0] + m["col"] - px[0], place_row=m["centre"][1] + m["row"] - py[0], col_err=m["col_err"], row_err=m["row_err"],
                         model_miss=float(np.hypot(g.model_centre_col[0] - m["centre"][0], g.model_centre_row[0] - m["centre"][1])), own_share=float(g.share[0]), score=nc.off_star_score(T)))
    return S


KEEP = {t: sectors(x) for t, x in R.items()}
P = pd.DataFrame(rows)
P.to_csv(mf.D / "fast_places.csv", index=False, float_format="%.5g")
for r in bad.itertuples():
    x, S, p = R[r.tic], KEEP[r.tic], P[P.tic == r.tic]
    T, M = x["table"], x["measured"]
    fig, a = plt.subplots(1, 4, figsize=(16, 3.7))
    ph, y = [], []
    for s, m in zip(S, M):
        b = nc._basis(nc._slow(s["time"], max(2.0, 2 * r.period)))
        ph.append(s["time"] / r.period % 1)
        y.append(100 * (s["flux"] - b @ (b.T @ s["flux"])) / m["level"])
    ph, y = np.concatenate(ph), np.concatenate(y)
    k = np.digitize(ph, np.linspace(0, 1, 26)) - 1
    a[0].plot(ph, y, ".", ms=1.5, c="#c9d6e6")
    a[0].plot((np.arange(25) + 0.5) / 25, [np.median(y[k == i]) for i in range(25)], "o-", c=mf.BLUE, ms=3)
    lim = np.percentile(np.abs(y), 97)
    a[0].set(ylim=(-lim, lim), xlabel="phase", ylabel="brightness change (%)", title=f"TIC {r.tic}: {r.period:.3f} d, {len(S)} sectors")
    a[1].plot(0, 0, "*", c=mf.ORANGE, ms=16, label="the star")
    a[1].errorbar(p.place_col, p.place_row, xerr=p.col_err, yerr=p.row_err, fmt="o", c=mf.BLUE, ms=5, lw=0.8, label="where the signal comes from")
    for z in p.itertuples():
        a[1].annotate(f"S{z.sector}, {z.aperture_pixels} px", (z.place_col, z.place_row), xytext=(5, 5), textcoords="offset points", fontsize=7)
    a[1].set(xlim=(-1.1, 1.1), ylim=(-1.1, 1.1), xlabel="column (pixels from the star)", ylabel="row", title="Measured place, one point per sector", aspect="equal")
    a[1].legend(fontsize=7, loc="upper left", frameon=False)
    a[2].bar([f"S{z}" for z in p.sector], p.model_miss, color=mf.GREY)
    a[2].axhline(nc.PLACE_ERR, c="k", ls="--", lw=1)
    a[2].set(ylabel="miss (pixels)", title="Light model: predicted centre is off by\n(dashed: error I had allowed for)")
    a[2].tick_params(axis="x", labelsize=8)
    o = T.iloc[1:]
    cd = np.cos(np.radians(T.dec[0]))
    near = o[o.able & (o.misfit <= o.misfit[o.able].min() + nc.SAME)]
    a[3].scatter(3600 * (o.ra[o.able] - T.ra[0]) * cd, 3600 * (o.dec[o.able] - T.dec[0]), s=8, c="#c4c4c4", label=f"able to make it ({int(o.able.sum())})")
    a[3].scatter(3600 * (near.ra - T.ra[0]) * cd, 3600 * (near.dec - T.dec[0]), s=16, c=mf.ORANGE, label=f"wrongly listed ({len(near)})")
    a[3].plot(0, 0, "*", c=mf.BLUE, ms=13)
    a[3].set(xlabel="east (arcsec)", ylabel="north (arcsec)", title="Who the check would blame", aspect="equal")
    a[3].legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, frameon=False)
    fig.tight_layout()
    fig.savefig(mf.F / f"fast_flagged_{r.tic}.png")
