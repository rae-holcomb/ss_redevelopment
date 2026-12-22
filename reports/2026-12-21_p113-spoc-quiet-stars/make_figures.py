"""P113 report figures and the small tables behind them.

Inputs: the proposed list (``datasets/proposed/p113_spoc_quiet_stars.csv.gz``), P102's pool and per-star pipeline table, the
top-up candidates, and ``data/`` here. ``export`` refreshes ``data/`` from the gitignored checks in ``<main checkout>/data``
and the light curves on the drive (one process, a few dozen files). Everything else runs from committed files.

Run from the repo root: python reports/2026-12-21_p113-spoc-quiet-stars/make_figures.py [export]
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "claude_files"))
sys.path.insert(0, str(REPO / "tools" / "quiet_stars"))
import catalogs as cat  # noqa: E402
import noise_pool as npl  # noqa: E402
import spoc_list as sl  # noqa: E402

FIG, DAT = HERE / "figures", HERE / "data"
MAIN = cat.main_checkout() / "data"
KEEP = sl.KEEP
CLS = ["quiet", "systematic_common_mode", "contaminated_neighbour", "periodic_low_amplitude", "variable"]
LAB = {"quiet": "quiet", "systematic_common_mode": "common mode", "contaminated_neighbour": "neighbour leak",
       "periodic_low_amplitude": "periodic, low amp.", "variable": "variable", "no_data": "no data"}
COL = {"quiet": "#2a78b5", "systematic_common_mode": "#5fb35a", "contaminated_neighbour": "#e8a33d",
       "periodic_low_amplitude": "#b5527a", "variable": "#c23b22", "no_data": "#999999"}
TBINS, TLAB = [8, 10, 11, 12, 13, 14, 15.01], ["8-10", "10-11", "11-12", "12-13", "13-14", "14-15"]
NBINS, NLAB = [0, 1, 2, 3, 6, 12, 25, 60], ["1", "2", "3", "4-6", "7-12", "13-25", "26+"]
STRATA = ["single_sector", "single_sector_200s", "single_year_multi", "single_year_multi_200s", "multiyear", "cvz_multiyear"]
P102_SPOC_PASS = 0.848
plt.rcParams.update({"figure.dpi": 110, "savefig.dpi": 130, "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False})


def load():
    f = pd.read_csv(sl.LIST_OUT, low_memory=False)
    f["tbin"] = pd.cut(f.Tmag, TBINS, labels=TLAB, right=False)
    f["nbin"] = pd.cut(f.n_sectors_used, NBINS, labels=NLAB)
    return f


def wilson(k, n, z=1.96):
    if n == 0:
        return np.nan, np.nan
    p, d = k / n, 1 + z * z / n
    c, h = (p + z * z / (2 * n)) / d, z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return min(c - h, p), max(c + h, p)


def table(f, by):
    t = pd.crosstab(f[by], f.lc_class).reindex(columns=CLS, fill_value=0)
    t.insert(0, "stars", t.sum(axis=1))
    t.insert(1, "passed", f.groupby(by, observed=False).passed.sum())
    t.insert(2, "pass_rate", (t.passed / t.stars).round(3))
    t["in_pool"] = f.groupby(by, observed=False).in_pool.sum()
    return t


def fig_pass(f):
    """Pass rate by Tmag, SPOC sectors and coverage stratum; and the same split for the 776 stars P102 had on SPOC."""
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.9), sharey=True, gridspec_kw=dict(width_ratios=[6, 7, 6]))
    old = f[f.pipeline_v3_1.eq("spoc")]
    for ax, by, order, xl in zip(axes, ["tbin", "nbin", "cov_stratum"], [TLAB, NLAB, STRATA],
                                 ["Tmag", "SPOC sectors", "coverage class (SPOC sectors)"]):
        for g, c, off, lab, y in ((f, "#1c1c1c", -0.12, "all, SPOC-only recheck", "passed"),
                                  (old, "#e08214", 0.12, "the 776 already on SPOC in P102 (v3.1 result)", "old")):
            g = g.assign(old=g.class_v3_1.isin(KEEP))
            for i, o in enumerate(order):
                m = g[g[by].eq(o)]
                if len(m) < 5:
                    continue
                p = m[y].mean()
                lo, hi = wilson(m[y].sum(), len(m))
                ax.errorbar(i + off, p, [[p - lo], [hi - p]], fmt="o", ms=5, color=c, lw=1.4, label=lab if i == 0 else None)
        for i, o in enumerate(order):
            ax.text(i, 0.02, f"{f[by].eq(o).sum()}", ha="center", fontsize=7.5, color="#555")
        ax.axhline(P102_SPOC_PASS, color="#e08214", lw=0.8, ls=":")
        ax.set_xticks(range(len(order)), [o.replace("_", "\n") for o in order], fontsize=7.5)
        ax.set_xlabel(xl)
    axes[0].set_ylim(0, 1.02)
    axes[0].set_ylabel("fraction passing")
    axes[0].legend(fontsize=7.5, loc="lower left", bbox_to_anchor=(0, 0.06), frameon=False)
    for a, t in zip(axes, "abc"):
        a.set_title(f"({t})", loc="left", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / "fig_pass_rate.png")
    plt.close(fig)


def fig_transitions(f):
    """Class in pool v3.1 against class on SPOC sectors only."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.3))
    for ax, pipe, t in zip(axes, ["qlp", "spoc"], ["on QLP in v3.1, now on SPOC", "on SPOC in v3.1, same light curves now"]):
        g = f[f.pipeline_v3_1.eq(pipe)]
        m = pd.crosstab(g.class_v3_1, g.lc_class).reindex(index=CLS, columns=CLS, fill_value=0)
        fr = m.div(m.sum(axis=1).replace(0, 1), axis=0)
        ax.imshow(fr, cmap="Blues", vmin=0, vmax=1, aspect="auto")
        for i in range(5):
            for j in range(5):
                ax.text(j, i, m.iloc[i, j], ha="center", va="center", color="white" if fr.iloc[i, j] > 0.55 else "#222")
        ax.axhline(1.5, color="#e08214", lw=1)
        ax.axvline(1.5, color="#e08214", lw=1)
        ax.set_xticks(range(5), [LAB[c].replace(" ", "\n", 1) for c in CLS], fontsize=8)
        ax.set_yticks(range(5), [f"{LAB[c]} ({m.loc[c].sum()})" for c in CLS], fontsize=8)
        ax.set_xlabel("class on SPOC sectors only")
        ax.set_ylabel("class in pool v3.1")
        ax.set_title(f"{t} ({len(g)} stars)", fontsize=9, loc="left")
        ax.spines[:].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIG / "fig_transitions.png")
    plt.close(fig)


def share(f):
    """Fraction of a star's segments (sectors) that reach S/N 12 at its persistent period."""
    return f.n_seg_above / f.n_segments


def fig_chance(f):
    """Periodicity rejections against the number of sectors, with the chance rate from mixed stars."""
    d = pd.read_csv(DAT / "chance_persistence.csv")
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    g = f.assign(rej=f.lc_class.eq("periodic_low_amplitude"), n=f.n_sectors_used)
    g["rej30"] = g.rej & (share(g) >= 0.3)
    for col, c, lab, dx in (("rej", "#b5527a", "rejected as periodic (now)", 0.97),
                            ("rej30", "#2a78b5", "same, if 30% of sectors had to show it", 1.03)):
        for i, (_, m) in enumerate(g.groupby("nbin", observed=True)):
            q, (lo, hi) = m[col].mean(), wilson(m[col].sum(), len(m))
            ax[0].errorbar(m.n.median() * dx, q, [[q - lo], [hi - q]], fmt="o", color=c, label=lab if i == 0 else None)
    r = d.groupby("n_sectors").persistent.agg(["sum", "size"])
    ax[0].plot(r.index, r["sum"] / r["size"], "k--s", ms=4, lw=1, label="chance: sectors of unrelated stars")
    ax[0].set_xscale("log")
    ax[0].set_xticks([1, 2, 3, 5, 9, 16, 32], [1, 2, 3, 5, 9, 16, 32])
    ax[0].minorticks_off()
    ax[0].set_ylim(-0.02, 1)
    ax[0].set_xlabel("SPOC sectors")
    ax[0].set_ylabel("fraction of stars")
    ax[0].legend(fontsize=7.5, frameon=False, loc="upper left")
    m = g[g.rej & g.n_segments.ge(7)]
    ax[1].hist([share(m)[m.n < 13], share(m)[m.n >= 13]], bins=np.linspace(0, 1, 21), stacked=True,
               color=["#d9a3bd", "#b5527a"], label=["7-12 sectors", "13+ sectors"])
    ax[1].axvline(0.3, color="k", ls="--", lw=1)
    ax[1].set_xlabel("share of sectors at S/N 12 (rejected, 7+ sectors)")
    ax[1].set_ylabel("stars")
    ax[1].legend(fontsize=8, frameon=False)
    for lo, hi, c, lab in ((1, 3, "#999999", "1-3 sectors"), (4, 12, "#d9a3bd", "4-12"), (13, 60, "#b5527a", "13+")):
        m = g[g.rej & g.n.between(lo, hi)]
        ax[2].plot(m.P_persist, m.amp_persist * 1e6, "o", ms=3.2, alpha=0.7, color=c, label=lab, mec="none")
    ax[2].set_xscale("log")
    ax[2].set_yscale("log")
    ax[2].set_xlabel("persistent period (d), rejected stars")
    ax[2].set_ylabel("semi-amplitude (ppm)")
    ax[2].legend(fontsize=8, frameon=False)
    for a, t in zip(ax, "abc"):
        a.set_title(f"({t})", loc="left", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / "fig_chance.png")
    plt.close(fig)


def fig_neighbours(f):
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.6))
    b = np.arange(0, 24)
    mix = f.cm_nb_source.ne("spoc")
    ax[0].hist([f.n_nb_spoc[~mix], f.n_nb_spoc[mix]], bins=b - 0.5, stacked=True, color=["#2a78b5", "#e08214"],
               label=[f"SPOC neighbours only ({(~mix).sum()})", f"fallback: SPOC + QLP ({mix.sum()})"])
    ax[0].set_xlabel("SPOC neighbours sharing a sector")
    ax[0].set_ylabel("stars")
    ax[0].legend(fontsize=8, frameon=False)
    g = f.assign(mix=mix).groupby("nbin", observed=False).mix.mean()
    ax[1].bar(range(len(g)), g, color="#e08214", width=0.65)
    ax[1].set_xticks(range(len(g)), g.index)
    ax[1].set_xlabel("SPOC sectors")
    ax[1].set_ylabel("fraction needing the fallback")
    for i, (src, c) in enumerate((("spoc", "#2a78b5"), ("mixed", "#e08214"))):
        m = f[f.cm_nb_source.eq(src)]
        for j, q in enumerate(("common_mode", "passed")):
            p, (lo, hi) = m[q].mean(), wilson(m[q].sum(), len(m))
            ax[2].errorbar(j + (i - 0.5) * 0.2, p, [[p - lo], [hi - p]], fmt="o", color=c,
                           label=("SPOC neighbours" if src == "spoc" else "fallback") if j == 0 else None)
    ax[2].set_xticks([0, 1], ["common mode", "passed"])
    ax[2].set_xlim(-0.5, 1.5)
    ax[2].set_ylim(0, 1)
    ax[2].set_ylabel("fraction of stars")
    ax[2].legend(fontsize=8, frameon=False, loc="upper left")
    for a, t in zip(ax, "abc"):
        a.set_title(f"({t})", loc="left", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / "fig_neighbours.png")
    plt.close(fig)


def fig_thresholds(f):
    """Where the stars sit against each threshold."""
    fig, ax = plt.subplots(1, 4, figsize=(13, 3.4))
    s = f[f.n_sectors_used.gt(0)]
    items = [("snr_persist", np.geomspace(2, 2000, 45), 12, "joint S/N of the persistent period", True),
             ("excess_rms", np.geomspace(0.3, 30, 45), 3, "1-h noise / peers of the same Tmag", True),
             ("bls_dip_to_bump", np.geomspace(0.5, 20, 45), 2, "box dip S/N / bump S/N", True),
             ("flare_rate_per_day", np.linspace(0, 0.4, 41), 0.15, "flares per day", False)]
    for a, (c, b, th, xl, lg) in zip(ax, items):
        v = s[c].clip(b[0], b[-1])
        a.hist([v[s.passed], v[~s.passed]], bins=b, stacked=True, color=["#2a78b5", "#c23b22"], label=["passed", "rejected"])
        a.axvline(th, color="k", ls="--", lw=1)
        if lg:
            a.set_xscale("log")
        a.set_yscale("log")
        a.set_xlabel(xl)
        near = s[c].between(th / 1.25, th * 1.25).sum()
        a.set_title(f"{near} stars within 25% of {th:g}", fontsize=8.5, loc="left")
    ax[0].set_ylabel("stars")
    ax[0].legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(FIG / "fig_thresholds.png")
    plt.close(fig)


# --- example light curves -----------------------------------------------------------------------------------------
def pick_examples(f):
    """Rejected: the median-significance star of each reason. Borderline: closest to the persistence threshold on either
    side, and closest to the noise threshold. Then stars that pass on SPOC but fail on QLP with a period seen there."""
    old = pd.read_csv(sl.PROPOSED / "p102_noise_pool_v3_1.csv.gz", low_memory=False).set_index("tic")
    has = lambda r: f.lc_reasons.fillna("").str.contains(r)  # noqa: E731
    mid = lambda d, c: d.iloc[(d[c] - d[c].median()).abs().argsort()].iloc[0]  # noqa: E731
    one = lambda d: d[d.lc_reasons.fillna("").str.count("lc_").eq(1)]  # noqa: E731
    out = []
    add = lambda kind, r: out.append(dict(kind=kind, tic=int(r.tic)))  # noqa: E731
    add("rejected: periodic, low amplitude", mid(f[f.lc_class.eq("periodic_low_amplitude")], "snr_persist"))
    add("rejected: strong periodic", mid(f[has("lc_strong_periodic")], "snr_persist"))
    add("rejected: box dips", mid(one(f[has("lc_box_dips")]), "bls_depth_snr"))
    add("rejected: flares", mid(one(f[has("lc_flaring")]), "flare_rate_per_day"))
    add("rejected: neighbour leak", mid(f[f.lc_class.eq("contaminated_neighbour")], "nb_leak_frac"))
    b = f[f.lc_class.eq("quiet") & f.snr_persist.lt(12)].sort_values("snr_persist").iloc[-1]
    add("borderline pass: just under S/N 12", b)
    b = f[f.lc_class.eq("periodic_low_amplitude")].sort_values("snr_persist").iloc[0]
    add("borderline reject: just over S/N 12", b)
    b = one(f[has("lc_excess_rms")]).sort_values("excess_rms").iloc[0]
    add("borderline reject: noise just over 3x", b)
    b = f[f.lc_class.eq("periodic_low_amplitude") & f.n_sectors_used.ge(13) & (share(f) < 0.3)]
    add("borderline reject: in few of many sectors", mid(b, "snr_persist"))
    g = f[f.passed & f.class_v3_1.eq("periodic_low_amplitude")].copy()
    g["qsnr"] = g.tic.map(old.snr_persist)
    add("passes on SPOC, periodic on QLP", mid(g, "qsnr"))
    add("passes on SPOC, periodic on QLP (strongest)", g.sort_values("qsnr").iloc[-1])
    return pd.DataFrame(out), old


def export_examples(f):
    from bulk_checks import QLP_KEY, SPOC_KEY
    from lc_checks import load_star
    from pilot import BULK_ROOT
    ex, old = pick_examples(f)
    idx = pd.read_csv(BULK_ROOT / "files_index.csv")
    F, store = f.set_index("tic"), {}
    fr = np.arange(1 / 13, 20, 0.007)  # regular, ~5 points per 1/27 d
    for i, e in ex.iterrows():
        L = load_star(idx[idx.tic.eq(e.tic)], BULK_ROOT)
        secs = L[SPOC_KEY]
        r = F.loc[e.tic]
        P = r.P_persist
        if "box" in e.kind:
            P = r.bls_period
        elif "leak" in e.kind:
            P = r.nb_leak_period
        elif "QLP" in e.kind:
            P = old.P_persist[e.tic]
        best = max(secs, key=lambda x: x[1].size if "leak" not in e.kind else npl.snr_at(x[1], x[2], P))
        t, y = best[1], best[2]
        b = np.floor((t - t[0]) * 48).astype(int)  # 30-min means, to keep the file small
        _, inv = np.unique(b, return_inverse=True)
        n = np.bincount(inv)
        store[f"{i}_t"], store[f"{i}_y"] = (np.bincount(inv, t) / n).astype("f4"), (np.bincount(inv, y) / n * 1e3).astype("f4")
        for k, key in (("spoc", SPOC_KEY), ("qlp", QLP_KEY)):
            if key in L:
                S = [npl.snr_spectrum(a, c, fr)[0] for _, a, c, _ in L[key] if a.size > 50]
                store[f"{i}_{k}"] = np.median(S, axis=0).astype("f4")
        ex.loc[i, ["sector", "P", "Tmag"]] = best[0], P, r.Tmag
        ex.loc[i, "note"] = (f"{len(secs)} SPOC / {len(L.get(QLP_KEY, []))} QLP sectors; joint S/N {r.snr_persist:.1f}, "
                             f"noise {r.excess_rms:.2f}x")
    store["f"] = fr
    ex.to_csv(DAT / "examples.csv", index=False)
    np.savez_compressed(DAT / "examples.npz", **store)


def fig_examples(which, name):
    ex, z = pd.read_csv(DAT / "examples.csv"), np.load(DAT / "examples.npz")
    ex = ex[ex.kind.str.startswith(which)]
    fig, axes = plt.subplots(len(ex), 2, figsize=(12.5, 1.75 * len(ex)), gridspec_kw=dict(width_ratios=[2.2, 1]), squeeze=False)
    for (a, p), (i, e) in zip(axes, ex.iterrows()):
        t, y = z[f"{i}_t"], z[f"{i}_y"]
        a.plot(t - t[0], y, ".", ms=2, color="#1c1c1c")
        lo, hi = np.percentile(y, [0.3, 99.7])
        a.set_ylim(min(lo, y.min() if "dips" in e.kind else lo) - 0.2 * (hi - lo), hi + 0.25 * (hi - lo))
        a.set_ylabel("ppt")
        a.set_title(f"{e.kind}: TIC {e.tic}, Tmag {e.Tmag:.1f}, SPOC S{int(e.sector)}; {e.note}", fontsize=8, loc="left")
        per = 1 / z["f"]
        for k, c in (("qlp", "#e08214"), ("spoc", "#2a78b5")):
            if f"{i}_{k}" in z.files and (k == "spoc" or "QLP" in e.kind):
                p.plot(per, z[f"{i}_{k}"], lw=0.8, color=c, label=k.upper())
        p.axvline(e.P, color="#c23b22", lw=1, ls=":", label=f"{e.P:.3g} d")
        p.axhline(12, color="k", lw=0.7, ls="--")
        p.set_xscale("log")
        p.set_yscale("log")
        p.set_ylim(0.3, None)
        p.set_ylabel("median S/N")
        p.legend(fontsize=7, loc="lower left", framealpha=0.9, edgecolor="none")
    axes[-1][0].set_xlabel("days from the start of the sector")
    axes[-1][1].set_xlabel("period (d)")
    fig.tight_layout()
    fig.savefig(FIG / name)
    plt.close(fig)


def fig_topup(f):
    """Stars per number of SPOC sectors: list now, with the top-up, and the size of each cut."""
    t = pd.read_csv(sl.TOPUP_OUT)
    t["nbin"] = pd.cut(t.n_spoc, NBINS, labels=NLAB)
    pas = f.groupby("nbin", observed=False).passed.mean()
    add = t.groupby("nbin", observed=False).size() * pas
    now = f[f.passed].groupby("nbin", observed=False).size()
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.7), gridspec_kw=dict(width_ratios=[1.3, 1, 1]))
    x = np.arange(len(NLAB))
    ax[0].bar(x, now, color="#2a78b5", label="pass now", width=0.7)
    ax[0].bar(x, add, bottom=now, color="#e08214", label="expected from the top-up", width=0.7)
    for i in x:
        ax[0].text(i, now.iloc[i] + add.iloc[i] + 8, f"{now.iloc[i]}" + (f"+{add.iloc[i]:.0f}" if add.iloc[i] >= 1 else ""),
                   ha="center", fontsize=8)
    ax[0].set_xticks(x, NLAB)
    ax[0].set_ylim(0, (now + add).max() * 1.12)
    ax[0].set_xlabel("SPOC sectors")
    ax[0].set_ylabel("stars")
    ax[0].legend(fontsize=8, frameon=False)
    s = pd.read_csv(DAT / "topup_sizes.csv")
    ax[1].bar(range(len(s)), s.GB, color="#e08214", width=0.6)
    for i, r in s.iterrows():
        ax[1].text(i, r.GB + 0.1, f"{int(r.stars)} stars\n{r.hours:.1f} h", ha="center", fontsize=8)
    ax[1].set_xticks(range(len(s)), [f"{int(v)}+" for v in s.min_spoc_sectors])
    ax[1].set_ylim(0, s.GB.max() * 1.25)
    ax[1].set_xlabel("top-up cut: minimum SPOC sectors")
    ax[1].set_ylabel("download (GB)")
    bins = np.arange(8, 15.5, 0.5)
    ax[2].hist(f.Tmag[f.passed & f.n_sectors_used.ge(4)], bins, histtype="step", color="#2a78b5", lw=1.6, label="4+ sectors, pass now")
    ax[2].hist(t.Tmag, bins, histtype="step", color="#e08214", lw=1.6, label="top-up candidates")
    ax[2].set_xlabel("Tmag")
    ax[2].set_ylabel("stars")
    ax[2].legend(fontsize=8, frameon=False, loc="upper left")
    for a, k in zip(ax, "abc"):
        a.set_title(f"({k})", loc="left", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / "fig_topup.png")
    plt.close(fig)


def main():
    FIG.mkdir(exist_ok=True)
    DAT.mkdir(exist_ok=True)
    f = load()
    if "export" in sys.argv[1:]:
        export_examples(f)
    for by, n in (("tbin", "tmag"), ("nbin", "sectors"), ("cov_stratum", "coverage")):
        table(f, by).to_csv(DAT / f"pass_by_{n}.csv")
    fig_pass(f)
    fig_transitions(f)
    fig_chance(f)
    fig_neighbours(f)
    fig_thresholds(f)
    fig_topup(f)
    for w, n in (("rejected", "fig_rejected.png"), ("borderline", "fig_borderline.png"), ("passes", "fig_qlp_periodic.png")):
        fig_examples(w, n)


if __name__ == "__main__":
    main()
