"""Figures and derived tables for the P107 phase-1 report. Reads only report data/ (no network, no drive)."""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")
FIG = os.path.join(HERE, "..", "figures")

# One fixed colour per product, used in every figure (validated default categorical order; CDIPS in neutral grey).
COL = {"TARS": "#257de0", "TESS-SPOC": "#f47230", "QLP": "#00b894", "SPOC": "#f2a600", "TGLC": "#ee7fac",
       "GSFC-ELEANOR-LITE": "#008a17", "T16": "#6a4ce2", "TASOC": "#ec4647", "CDIPS": "#7a7a7a"}
LABEL = {"SPOC": "SPOC 2-min", "GSFC-ELEANOR-LITE": "eleanor-lite"}
SERIES_COL = {"TARS FLUX": COL["TARS"], "TESS-SPOC SAP": COL["TESS-SPOC"], "TESS-SPOC PDCSAP": "#a8481a",
              "QLP SAP": COL["QLP"]}
ERAS = ["S1-26 (30 min)", "S27-55 (10 min)", "S56+ (200 s)"]

plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e6e6e6",
                     "grid.linewidth": 0.6, "axes.edgecolor": "#888888", "font.size": 9, "legend.frameon": False,
                     "lines.linewidth": 2})


def lab(p):
    return LABEL.get(p, p)


def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, name), dpi=150, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- item 1: census
def coverage_vs_tmag():
    b = pd.read_csv(os.path.join(DATA, "census_by_bin.csv"))
    groups = [["TARS", "QLP", "TESS-SPOC", "SPOC"], ["TGLC", "GSFC-ELEANOR-LITE", "T16", "TASOC", "CDIPS"]]
    fig, ax = plt.subplots(3, 2, figsize=(10, 9.5), sharex="col")
    for col, (axis, xl) in enumerate([("Tmag", "TESS magnitude"), ("dist_pc", "distance (pc, 1/parallax)")]):
        x = b[b.axis == axis]
        xc = (x.lo + x.hi) / 2
        for row, (what, yl) in enumerate([("frac_ge1", "fraction of TARS targets\nwith >= 1 sector"),
                                          ("frac_ge4", "fraction with >= 4 sectors"),
                                          ("star_sectors_est", "star-sectors per bin\n(scaled to 7.48M targets)")]):
            a = ax[row, col]
            for g, ls in zip(groups, ["-", "--"]):
                for p in g:
                    y = x[x["product"] == p]
                    a.plot((y.lo + y.hi) / 2, y[what], ls, color=COL[p], marker="o", ms=4, label=lab(p))
            if what == "star_sectors_est":
                a.set_yscale("log")
                a.set_ylim(1e3, None)
            else:
                a.set_ylim(-0.02, 1.02)
            a.set_ylabel(yl)
            if row == 2:
                a.set_xlabel(xl)
    n = b[(b.axis == "Tmag") & (b["product"] == "TARS")].n_stars.sum()
    ax[0, 0].set_title(f"Coverage of the TARS target population vs Tmag\n(random-cone sample, n = {n} stars, S1-96)")
    ax[0, 1].set_title("... and vs distance")
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=9, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    save(fig, "fig1_coverage_vs_tmag.png")


def coverage_table():
    f = pd.read_csv(os.path.join(DATA, "census_coverage_fractions.csv"))
    t = f.pivot_table(index="product", columns=["sample", "min_sectors"], values="frac")
    tot = pd.read_csv(os.path.join(DATA, "census_totals_in_tars_population.csv")).set_index("product")
    t[("in TARS population", "stars (est.)")] = tot.stars_est
    t[("in TARS population", "star-sectors (est.)")] = tot.star_sectors_est
    order = ["TARS", "QLP", "TESS-SPOC", "SPOC", "TGLC", "GSFC-ELEANOR-LITE", "T16", "TASOC", "CDIPS"]
    return t.loc[order]


# ---------------------------------------------------------------- item 2: TARS light curves
def same_star(tic=188767865, sectors=None, period=10.059):
    z = np.load(os.path.join(DATA, f"display_star_tic{tic}.npz"))
    keys = sorted({k.rsplit("|", 2)[1] for k in z.files}, key=int)
    if sectors is None:
        sectors = [s for s in keys if 47 <= int(s) <= 54][:5]
    series = ["TARS FLUX", "TESS-SPOC SAP", "TESS-SPOC PDCSAP", "QLP SAP"]
    fig, ax = plt.subplots(len(series), 1, figsize=(11, 8), sharex=True, sharey=True)
    for a, s in zip(ax, series):
        for sec in sectors:
            k = f"{s}|{sec}"
            if f"{k}|t" not in z.files:
                continue
            a.plot(z[f"{k}|t"], z[f"{k}|f"] * 1e3, ".", ms=2.5, color=SERIES_COL[s])
            if s == series[0]:
                a.annotate(f"S{sec}", (z[f"{k}|t"][0], 12), fontsize=8, color="#555555")
        a.set_ylabel(f"{s}\nrel. flux - 1 (ppt)")
        a.axhline(0, color="#999999", lw=0.8)
    ax[0].set_ylim(-15, 15)
    ax[0].set_title(f"One non-validation TARS-catalog star (TIC {tic}, T = 11.6, TARS adopted P = {period:.2f} d) in each "
                    "product,\neach sector median-normalised on its own as our stitcher does; 2-h bins")
    ax[-1].set_xlabel("BTJD (d)")
    fig.tight_layout()
    save(fig, "fig2_same_star_each_pipeline.png")


def offsets():
    j = pd.read_csv(os.path.join(DATA, "junction_jumps.csv"))
    j["series"] = j.prov.map({"TARS": "TARS FLUX", "QLP": "QLP SAP"}).fillna("") + np.where(
        j.prov == "TESS-SPOC", np.where(j.col == "pdc", "TESS-SPOC PDCSAP", "TESS-SPOC SAP"), "")
    j = j[j.series.isin(SERIES_COL)]
    j["ajump"] = j.jump_ppt.abs()
    fig, ax = plt.subplots(1, 3, figsize=(12, 4), sharey=True)
    for a, (title, sel) in zip(ax, [("quiet stars: sector-to-sector", (j.cls == "quiet") & (j.kind == "sector")),
                                    ("quiet stars: orbit-to-orbit (within a sector)", (j.cls == "quiet") & (j.kind == "orbit")),
                                    ("rotators: all junctions", j.cls == "rotator")]):
        for i, s in enumerate(SERIES_COL):
            v = np.sort(j.loc[sel & (j.series == s), "ajump"].values)
            if v.size == 0:
                continue
            a.plot(v, np.arange(1, v.size + 1) / v.size, color=SERIES_COL[s], label=f"{s} (n={v.size}, median {np.median(v):.2f})")
        a.set_xscale("log")
        a.set_xlim(0.01, 50)
        a.set_title(title)
        a.set_xlabel("|jump| at the junction (ppt)")
        a.legend(fontsize=7, loc="lower right")
    ax[0].set_ylabel("cumulative fraction of junctions")
    fig.suptitle("What our per-sector stitching sees: jump between the last day of one stretch and the first day of the next "
                 "(5 validation + 3 public stars)", fontsize=9)
    fig.tight_layout()
    save(fig, "fig3_sector_offsets_tars_vs_spoc.png")
    return j.groupby(["cls", "kind", "series"]).ajump.agg(["count", "median", lambda x: np.quantile(x, 0.9)]).round(2).rename(
        columns={"<lambda_0>": "p90"})


BIT_NAMES = {1: "attitude tweak", 4: "coarse point", 8: "Earth point", 32: "momentum dump", 128: "manual exclude",
             512: "impulsive outlier", 4096: "scattered light", 8192: "planet-search exclude", 16384: "bad calibration",
             32768: "insufficient targets"}


def masking():
    t = pd.read_csv(os.path.join(DATA, "tars_masking_vs_spoc.csv"))
    b = t[t.what.str.startswith("SPOC bit")].copy()
    b["bit"] = b.what.str.split().str[-1].astype(int)
    g = b.groupby("bit")[["present_in_tars", "n_spoc"]].sum()
    g["frac"] = g.present_in_tars / g.n_spoc
    g = g[g.n_spoc >= 20]
    fig, ax = plt.subplots(figsize=(8, 4))
    y = np.arange(len(g))
    ax.barh(y, g.frac, color=COL["TARS"], height=0.6)
    ax.set_yticks(y, [f"{BIT_NAMES.get(k, k)} ({k})" for k in g.index])
    for yi, (f, n) in enumerate(zip(g.frac, g.n_spoc)):
        ax.annotate(f"{f:.0%} of {n:,}", (f + 0.01, yi), va="center", fontsize=8)
    agg = t[t.what.isin(["SPOC unflagged (bitmask 175)", "SPOC flagged (bitmask 175)"])].groupby("what")[["present_in_tars", "n_spoc"]].sum()
    ax.set_xlim(0, 1.25)
    ax.set_xlabel("fraction of these SPOC cadences that are present in the TARS file")
    ax.set_title("TARS has no QUALITY column: which SPOC-flagged cadences did TARS keep?\n"
                 f"(8 stars, 166 star-sectors; unflagged cadences kept: "
                 f"{agg.loc['SPOC unflagged (bitmask 175)'].present_in_tars / agg.loc['SPOC unflagged (bitmask 175)'].n_spoc:.1%}; "
                 f"default-bitmask cadences kept: "
                 f"{agg.loc['SPOC flagged (bitmask 175)'].present_in_tars / agg.loc['SPOC flagged (bitmask 175)'].n_spoc:.1%})")
    ax.invert_yaxis()
    fig.tight_layout()
    save(fig, "fig4_tars_masking_vs_spoc_flags.png")
    return g


def periodograms():
    z = np.load(os.path.join(DATA, "quiet_periodograms.npz"))
    P = z["periods"]
    pubs = sorted({k.split("|")[1] for k in z.files if k.startswith("pub|")})
    fig, ax = plt.subplots(1, 1 + len(pubs), figsize=(13, 4), sharey=True)
    panels = [("stack", f"median of {int(z['n_stack'])} quiet stars\n(2 validation + 2 public)")] + [(p, f"public quiet star TIC {p}") for p in pubs]
    for a, (key, title) in zip(ax, panels):
        for s, c in SERIES_COL.items():
            k = f"stack|{s}" if key == "stack" else f"pub|{key}|{s}"
            if k in z.files:
                a.plot(P, z[k], color=c, lw=1.2, label=s)
        for x in (13.7, 27.4):
            a.axvline(x, color="#bbbbbb", lw=0.8, ls=":")
        a.set_xscale("log")
        a.set_yscale("log")
        a.set_ylim(1e-5, 1)
        a.set_title(title, fontsize=9)
        a.set_xlabel("period (d)")
    ax[0].set_ylabel("Lomb-Scargle power (stitched, 30-min grid)")
    ax[0].legend(fontsize=7, loc="upper left")
    fig.suptitle("Periodograms of quiet stars by pipeline (dotted: 13.7 d orbit, 27.4 d sector)", fontsize=9)
    fig.tight_layout()
    save(fig, "fig5_quiet_periodograms.png")


def p2p_table():
    p = pd.read_csv(os.path.join(DATA, "p2p_noise.csv"))
    return p[p.cls == "quiet"].groupby("series").p2p_ppt.median().round(3)


# ---------------------------------------------------------------- item 3: compute cost
def compute_cost():
    rb = pd.DataFrame(json.load(open(os.path.join(DATA, "reduce_bench.json"))))
    dl = pd.read_json(os.path.join(DATA, "download_times.jsonl"), lines=True)
    rb["era"] = ERAS
    rb["download_s"] = dl.seconds.values
    rb["cutout_mb"] = dl.mb.values
    # TGLC: published ePSF cost (Han & Brandt 2023, Sec. III.4): ~350 CPU-h per primary-mission (30-min) sector for every
    # star on all 16 CCDs; scaled here by frame count (x3 for 10-min, x9 for 200-s) and divided by the TGLC stars per sector
    # in the TARS population is NOT done: it is a whole-FFI cost, shown separately in the extrapolation table.
    fig, ax = plt.subplots(1, 2, figsize=(12, 4))
    comps = [("download_s", "TESScut download (50x50)", "#9c9c9c"), ("t_load", "read cutout", "#c9c9c9"),
             ("cpm_proxy", "CPM proxy, TARS settings", COL["TARS"]), ("ap_pca", "aperture + 3-PC regression", COL["TESS-SPOC"])]
    x = np.arange(len(rb))
    w = 0.2
    for i, (c, l, colr) in enumerate(comps):
        ax[0].bar(x + (i - 1.5) * w, rb[c], w * 0.9, color=colr, label=l)
        for xi, v in zip(x, rb[c]):
            ax[0].annotate(f"{v:.2f}" if v < 10 else f"{v:.0f}", (xi + (i - 1.5) * w, v), ha="center", va="bottom", fontsize=7)
    ax[0].set_yscale("log")
    ax[0].set_xticks(x, [f"{e}\n{n} cadences, {m:.0f} MB" for e, n, m in zip(rb.era, rb.n_cad, rb.cutout_mb)])
    ax[0].set_ylabel("seconds per star-sector (1 core)")
    ax[0].set_title("Measured on one non-validation star (T = 11.6), 3 sectors, nice -n 15, 1 BLAS thread")
    ax[0].legend(fontsize=7, loc="upper left")
    ex = extrapolation(rb)
    for i, (k, colr) in enumerate([("tesscut_download_h_serial", "#9c9c9c"), ("cpm_proxy_cpu_h", COL["TARS"]),
                                   ("ap_pca_cpu_h", COL["TESS-SPOC"])]):
        ax[1].bar(np.arange(len(ex)) + (i - 1) * 0.27, ex[k], 0.25, color=colr,
                  label={"tesscut_download_h_serial": "TESScut download, 1 stream (h)", "cpm_proxy_cpu_h": "CPM proxy CPU (h)",
                         "ap_pca_cpu_h": "aperture+PCA CPU (h)"}[k])
    ax[1].set_yscale("log")
    ax[1].set_xticks(np.arange(len(ex)), [f"{r}\n{n:,.0f} star-sectors" for r, n in zip(ex.index, ex.star_sectors)], fontsize=8)
    ax[1].set_ylabel("hours")
    ax[1].set_title("Extrapolated (TARS-population cadence mix)")
    ax[1].legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    save(fig, "fig6_compute_cost.png")
    return rb, ex


def extrapolation(rb):
    era = pd.read_csv(os.path.join(DATA, "census_star_sectors_by_era.csv"))
    mix = era[era.provenance_name == "TARS"].set_index("era").star_sectors_est.reindex(ERAS)
    mix = mix / mix.sum()
    per = rb.set_index("era")
    avg = {c: float((per[c] * mix).sum()) for c in ["download_s", "cutout_mb", "t_load", "cpm_proxy", "ap_pca"]}
    runs = {"validation set\n(480 stars)": 5548, "quiet-star pool\n(P102, 14,147 stars)": 14147 * 5.45,
            "TARS-sized\n(7.48M stars)": 39_061_674}
    rows = {}
    for k, n in runs.items():
        rows[k] = dict(star_sectors=n, tesscut_TB=n * avg["cutout_mb"] / 1e6,
                       tesscut_download_h_serial=n * avg["download_s"] / 3600,
                       tesscut_download_h_5streams=n * avg["download_s"] / 3600 / 5,
                       read_cpu_h=n * avg["t_load"] / 3600, cpm_proxy_cpu_h=n * avg["cpm_proxy"] / 3600,
                       ap_pca_cpu_h=n * avg["ap_pca"] / 3600)
    ex = pd.DataFrame(rows).T
    ex.attrs["mix"] = mix.round(3).to_dict()
    ex.attrs["avg"] = {k: round(v, 3) for k, v in avg.items()}
    ex.to_csv(os.path.join(DATA, "compute_extrapolation.csv"))
    return ex


def tglc_whole_ffi():
    """Han & Brandt 2023 Sec. III.4: ~350 CPU-h per primary-mission (30-min) sector; scaled linearly by frame count."""
    frames = {"S1-26 (30 min)": (26, 1), "S27-55 (10 min)": (29, 3), "S56+ (200 s)": (41, 9)}
    return pd.Series({k: n * f * 350 for k, (n, f) in frames.items()}, name="TGLC CPU-h (scaled from 350/sector)")


def tars_download_proposal():
    sizes = pd.read_csv(os.path.join(DATA, "file_sizes.csv"))
    kb = sizes[sizes["product"] == "TARS"].set_index("era")["median"].reindex(ERAS)
    files = pd.Series({ERAS[0]: 501, ERAS[1]: 839, ERAS[2]: 967})  # from MAST, provenance 'tars', all 480 validation TICs
    mb = float((files * kb).sum() / 1e3)
    t_file = 0.22    # s per file, measured (25 TARS files, one stream)
    t_query = 6.5    # s per star for query + product list, measured
    minutes = (files.sum() * t_file + 274 * t_query) / 60
    return dict(stars_with_tars=274, of_which_unlocked=195, of_which_holdout=79, files=int(files.sum()),
                volume_mb=round(mb), minutes_one_stream=round(minutes, 1))
