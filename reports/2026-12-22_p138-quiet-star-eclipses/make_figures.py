"""Figures of the report, from data/ only. Each function saves one PNG in figures/ and returns the figure."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

H = Path(__file__).resolve().parent
D, F = H / "data", H / "figures"
BLUE, ORANGE, GREY, GREEN, RED = "#3b6fb6", "#d9772b", "#9a9a9a", "#3a8f5c", "#b5383f"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "figure.dpi": 110})
LC = np.load(D / "light_curves.npz")


def save(fig, name):
    fig.tight_layout()
    fig.savefig(F / f"{name}.png", dpi=130)
    return fig


def tables():
    """All headline counts, from the per-star tables."""
    out = {}
    d = pd.read_csv(D / "diagnose_stars.csv")
    m = pd.read_csv(D / "diagnose_missed_ls.csv")
    miss = m[~m.persistent]
    out["known EBs, old box search"] = f"{d.flag.sum()} of {len(d)} caught"
    out["  missed by box search and by the periodicity test"] = f"{len(miss)} (periods {miss.P.min():.1f}-{miss.P.max():.1f} d), {miss.one.sum()} because the kept sector had one event, {(miss.one & miss.anysec).sum()} with another sector that passes"
    for h in ("tune", "judge"):
        c = pd.read_csv(D / f"cal_{h}.csv")
        e, q, i = c[(c.kind == "eb") & (c.cls != "EB_contact")], c[c.kind == "quiet"], c[(c.kind == "inj") & (c.n_ecl >= 2)]
        o = d.set_index("tic").flag.reindex(e.tic)
        out[f"{h}: EBs without contact systems, new / old check"] = f"{e.flag.sum()} / {int(o.sum())} of {len(e)}"
        out[f"{h}: injected, two or more eclipses in the data"] = f"{i.flag.sum()} of {len(i)}; at least 0.3% deep {i[i.depth >= .003].flag.sum()} of {(i.depth >= .003).sum()}"
        out[f"{h}: injected, one eclipse, at least 1% deep"] = (lambda z: f"{z.flag.sum()} of {len(z)}")(c[(c.kind == "inj") & (c.n_ecl == 1) & (c.depth >= .01)])
        out[f"{h}: quiet stars flagged / upside down"] = f"{q.flag.sum()} / {q.flag_flip.sum()} of {len(q)}"
    p = pd.read_csv(D / "pool_stars.csv.gz")
    p = p[p.tic != 233738966]
    out["pool stars flagged / upside down"] = f"{p.flag.sum()} / {p.flag_flip.sum()} of {len(p)}"
    s = pd.read_csv(D / "suspects.csv")
    s = s[s.verdict != "control"]
    for k, n in s.groupby(["verdict", "kind"]).size().items():
        out[f"suspects: {k[0]}" + (f", {k[1]}" if k[0] != k[1] else "")] = str(n)
    out["suspects in total"] = f"{len(s)}: {s.verdict.value_counts().to_dict()}"
    return pd.Series(out, name="value").to_frame()


def fig_fault():
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
    s = pd.read_csv(D / "removed_star_sectors.csv")
    one = s.bls_n_events < 2
    ax[0].plot(s.sector[~one], s.bls_dip_to_bump[~one], "o", color=BLUE, label="2 to 4 eclipses found: would pass")
    ax[0].plot(s.sector[one], s.bls_dip_to_bump[one], "o", color=RED, label="1 eclipse found: fails")
    k = s.bls_dip_to_bump.idxmax()
    ax[0].annotate("the one sector\nthe old rule keeps", (s.sector[k], s.bls_dip_to_bump[k]), (55, 8.9), arrowprops=dict(arrowstyle="->", color="k"), ha="center")
    ax[0].axhline(2, color="k", ls=":", lw=1)
    ax[0].text(86, 2.1, "limit", ha="right")
    ax[0].set(xlabel="TESS sector", ylabel="best dip / best bump", ylim=(0, 10), title="TIC 233738966, the binary removed by hand")
    ax[0].legend(loc="lower left")
    d = pd.read_csv(D / "diagnose_stars.csv")
    m = pd.read_csv(D / "diagnose_missed_ls.csv").set_index("tic").persistent
    d = d[d.cls != "EB_contact"]
    ls = d.tic.map(m).fillna(False).astype(bool)
    r = np.where(d.flag, 2, np.where(ls, 1, 0)) + np.random.default_rng(0).uniform(-.18, .18, len(d))
    for q, c, l in ((d.flag, BLUE, "caught"), (~d.flag & ls, GREEN, "caught"), (~d.flag & ~ls, RED, "missed")):
        ax[1].scatter(d.P[q], r[q], s=16, color=c)
    ax[1].set_xscale("log")
    ax[1].set_yticks([2, 1, 0], ["caught by the\nbox search", "caught only by the\nperiodicity test", "missed by both"])
    ax[1].axvline(11.9, color="k", ls=":", lw=1)
    ax[1].set(xlabel="orbital period (d)", title=f"{len(d)} known binaries, contact systems left out")
    return save(fig, "fault")


def fig_calibration():
    c = pd.concat([pd.read_csv(D / f"cal_{h}.csv") for h in ("tune", "judge")])
    c["best"] = np.maximum.reduce([c.pdcsap_pair, c.sap_pair / 3, np.where(c.pdcsap_fold_ratio >= 1.25, c.pdcsap_fold, 0)])
    j = c[c.half == "judge"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
    i = j[j.kind == "inj"]
    ax[0].scatter(np.maximum(i.n_ecl[i.flag], .6), 100 * i.depth[i.flag], s=16, color=BLUE, label="found")
    ax[0].scatter(np.maximum(i.n_ecl[~i.flag], .6), 100 * i.depth[~i.flag], s=16, facecolors="none", edgecolors=RED, label="missed")
    ax[0].set(xscale="log", yscale="log", xlabel="eclipses in the data (0 drawn at 0.6)", ylabel="injected depth (%)", ylim=(.012, 13), title="Dips put into 300 quiet stars (judging half)")
    ax[0].legend(loc="lower left", frameon=True)
    b = np.geomspace(2, 400, 45)
    for k, col, l in (("quiet", GREY, "quiet stars"), ("eb", ORANGE, "known binaries (no contact systems)")):
        q = j[(j.kind == k) & (j.cls != "EB_contact")]
        ax[1].hist(np.clip(q.best, 2, 390), b, color=col, alpha=.75, label=f"{l}, {q.flag.sum()} of {len(q)} flagged")
    ax[1].axvline(10, ymax=.8, color="k", ls=":", lw=1)
    ax[1].set(xscale="log", xlabel="strongest S/N of a pair of dips or a fold (limit 10)", ylabel="stars", title="Judging half", ylim=(0, 200))
    ax[1].legend(loc="upper right")
    return save(fig, "calibration")


def fig_clear():
    s = pd.read_csv(D / "suspects.csv").set_index("tic")
    r = pd.read_csv(D / "followup_repeat.csv").set_index("tic")
    fig, ax = plt.subplots(4, 2, figsize=(11, 10), gridspec_kw=dict(width_ratios=[1.5, 1]))
    raw = LC["85790810_raw"]
    for t0, col, x0 in ((2914.863, BLUE, 0), (3310.865, ORANGE, 0)):
        m = np.abs(raw[0] - t0) < 2
        ref = np.median(raw[1][m & (np.abs(raw[0] - t0) > .9)])
        ax[0, 1].plot(raw[0][m] - t0, 100 * (raw[1][m] - ref), ".", ms=2, color=col, label=f"BTJD {t0:.2f}")
    ax[0, 1].legend(markerscale=4, fontsize=8)
    ax[0, 1].set(title="both eclipses on top of each other (SAP)", xlabel="days from mid-eclipse", ylabel="flux (%)")
    ax[0, 0].plot(raw[0], 100 * raw[1], ".", ms=1.5, color=BLUE)
    ax[0, 0].set(title="TIC 85790810 (T = 11.0): two eclipses 396.0 d apart, SAP", xlabel="BTJD", ylabel="flux (%)")
    for a, t in zip(ax[1:], (185014825, 33831432, 349373467)):
        P, t0 = LC[f"{t}_eph"]
        x, y = LC[f"{t}_pdcsap"]
        found = [int(q) for q in r.sectors[t].strip("[]").split(",")]
        ph = (x - t0 + P / 2) % P - P / 2
        lo = {185014825: 2220, 33831432: 1620, 349373467: 1460}[t]
        hi = {185014825: 2285, 33831432: 1685, 349373467: 1545}[t]
        inn = (x > lo) & (x < hi)
        a[0].plot(x[inn], 100 * y[inn], ".", ms=2, color=ORANGE)
        for n in np.arange(np.ceil((lo - t0) / P), (hi - t0) / P):
            a[0].axvline(t0 + n * P, color="k", lw=.6, ls=":", ymax=.12)
        a[0].set(title=f"TIC {t} (T = {s.Tmag[t]:.1f}): sectors {found[0]}-{found[-1]}, dips expected at the ticks", xlabel="BTJD", ylabel="flux (%)")
        for m, col, l in ((inn, ORANGE, f"S{found[0]}-{found[-1]} (found here)"), (~inn, BLUE, "other sectors (independent)")):
            b = np.floor(ph[m] * 24 / 2).astype(int)
            u = np.unique(b)
            a[1].errorbar((u + .5) * 2 / 24, [100 * y[m][b == q].mean() for q in u], [100 * y[m][b == q].std() / np.sqrt((b == q).sum()) for q in u], fmt="o-", ms=3, lw=1, color=col, label=l)
        a[1].set(xlim=(-1.5, 1.5), title=f"folded at {P:.4f} d, 2-h averages", xlabel="days from mid-dip", ylabel="flux (%)")
        a[1].legend(fontsize=7, loc="lower right")
        a[0].set_ylim(-.6, .4)
    return save(fig, "clear")


def fig_singles():
    ev = [(292516922, 18, 1806.86, "doubtful: TIC 292516922"), (266658981, 34, 2230.68, "doubtful: TIC 266658981"), (164451679, 67, 3128.67, "moving object: TIC 164451679"),
          (164405990, 67, 3129.15, "moving object: TIC 164405990"), (352380786, 17, 1780.57, "moving object: TIC 352380786"), (192295951, 18, 1810.82, "moving object: TIC 192295951")]
    fig, ax = plt.subplots(2, 6, figsize=(16, 5), sharex=True)
    for a, (t, s, t0, l) in zip(ax.T, ev):
        x, sap, pdc, bkg = LC[f"ev_{t}_{s}_{t0}"]
        a[0].plot(x, 100 * (sap / np.nanmedian(sap) - 1), ".", ms=3, color=BLUE, label="SAP")
        a[0].plot(x, 100 * (pdc / np.nanmedian(pdc) - 1), ".", ms=3, color=ORANGE, label="PDCSAP")
        a[1].plot(x, 100 * (bkg - np.nanmedian(bkg)) / np.nanmedian(sap), "k.", ms=3)
        a[0].set_title(l, fontsize=8)
        a[1].set_xlabel(f"days from BTJD {t0}")
        if "doubtful" in l:
            a[1].set_ylim(-.7, .7)
    ax[0, 0].set_ylabel("flux of the star (%)")
    ax[1, 0].set_ylabel("background in its aperture\n(% of the star's flux)")
    ax[0, 0].legend(fontsize=7, loc="lower left", markerscale=2)
    return save(fig, "singles")


def fig_edges():
    fig, ax = plt.subplots(1, 3, figsize=(15, 3.8), gridspec_kw=dict(width_ratios=[1.3, 1, 1]))
    x, y = LC["edge_38607851"]
    P, t0 = LC["edge_38607851_eph"]
    ax[0].plot(x, 100 * y, ".", ms=1, color=ORANGE, alpha=.5)
    for n in range(-1, 5):
        c = t0 + n * P
        if x[0] < c < x[-1] and (np.abs(x - c) < .1).sum() > 2:
            ax[0].axvspan(c - .5, c + .5, color="k", alpha=.2)
    ax[0].set(xlabel="BTJD", ylabel="flux (%)", title="TIC 38607851: an artefact, 'dips' at two stretch ends", ylim=(-.6, .5))
    s = pd.read_csv(D / "suspects.csv")
    g = s[s.routes.eq("fold:pdcsap")]
    e = pd.read_csv(D / "orbit_edge.csv")
    real = g[g.verdict.eq("clear")]
    ax[1].hist(e.P, np.arange(0, 42, 1), color=GREY, label=f"at stretch ends ({len(e)})")
    ax[1].hist(real.pdcsap_fold_period, np.arange(0, 42, 1), color=RED, label=f"real ({len(real)})")
    for k in (13.7, 27.4):
        ax[1].axvline(k, color="k", ls=":", lw=1)
    ax[1].set(xlabel="folding period (d)", ylabel="stars flagged only by the fold", title="Dotted: one and two TESS orbits")
    ax[1].legend()
    z = s[s.verdict != "control"].groupby(["verdict", "kind"]).size()
    names = {"clear": "clear", "doubtful": "doubtful", "orbit_edge": "ends of data stretches", "scattered_light": "scattered light", "moving_object": "moving object", "correction": "PDCSAP correction", "no_repeat": "does not repeat"}
    order = ["clear", "doubtful", "orbit_edge", "scattered_light", "moving_object", "correction", "no_repeat"]
    val = [int(z.xs(k, level="kind").sum()) for k in order]
    ax[2].barh([names[k] for k in order][::-1], val[::-1], color=[GREY] * 5 + [ORANGE, RED])
    for i, q in enumerate(val[::-1]):
        ax[2].text(q + .6, i, str(q), va="center")
    ax[2].set(title=f"{sum(val)} suspects by verdict", xlabel="stars")
    return save(fig, "edges")


def main():
    for f in (fig_fault, fig_calibration, fig_clear, fig_singles, fig_edges):
        plt.close(f())
    print(tables().to_string())


if __name__ == "__main__":
    main()
