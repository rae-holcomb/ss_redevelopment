"""P102 report figures (and the small aggregate tables behind them).

Inputs: the committed tables (``datasets/proposed/p102_noise_candidates.csv.gz`` and ``data/``), refreshed from the
gitignored ``<main checkout>/data/p102/`` when present; the example light curves and the stacked periodograms (saved as an
aggregate ``data/stacked_periodograms.npz``) need the pilot light curves on the drive. ``--skip-lc`` skips those two. Every figure is written to ``figures/``;
aggregates (counts, stacked periodograms) to ``data/``. Run: python reports/2026-12-16_p102-quiet-stars/make_figures.py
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

D = cat.main_checkout() / "data" / "p102"
FIG, DAT = HERE / "figures", HERE / "data"
FIG.mkdir(exist_ok=True)
DAT.mkdir(exist_ok=True)
CLS_COLORS = {"quiet": "#2a78b5", "systematic_common_mode": "#5fb35a", "contaminated_neighbour": "#e8a33d",
              "periodic_low_amplitude": "#b5527a", "variable": "#c23b22", "no_data": "#999999"}
plt.rcParams.update({"figure.dpi": 110, "savefig.dpi": 130, "font.size": 9})


CAND_OUT = REPO / "datasets" / "proposed" / "p102_noise_candidates.csv.gz"
PILOT_COLS = ["tic", "primary", "lc_class", "lc_reasons", "n_segments", "persistent", "P_persist", "snr_persist",
              "amp_persist", "P_ref", "snr_ref", "amp_ref", "n_neighbours", "n_neighbours_sharing", "frac_sharing",
              "common_mode", "sap_flux", "sap_persistent", "sap_P_persist", "sap_snr_persist", "sap_P_ref", "sap_snr_ref",
              "excess_rms", "rms_1h", "bls_depth_snr", "bls_n_events", "bls_period", "bls_dip_to_bump",
              "flare_rate_per_day", "sectors", "cadences"]


def export_tables():
    """Write the committed copies (catalogue-level values and per-star summary statistics only; no light-curve values):
    the candidate table with flags, classes, coverage, draw and pilot results (``datasets/proposed``), and the small
    tables the notebook needs (``data/``)."""
    parent = pd.read_csv(D / "parent_catalog.csv.gz", low_memory=False)
    parent[["tic", "cone", "cell", "weight", "Tmag", "removed", "catalog_class"]].to_csv(
        DAT / "parent_min.csv.gz", index=False)
    cand = pd.read_csv(D / "candidates.csv.gz", low_memory=False)
    draw = pd.read_csv(D / "draw.csv", usecols=["tic", "cov_stratum", "stratum", "restore_weight"])
    cand = cand.merge(draw.assign(drawn=True), on="tic", how="left")
    cand["drawn"] = cand.drawn.fillna(False).astype(bool)
    pil = pd.read_csv(D / "pilot_classes.csv")
    cand = cand.merge(pil[PILOT_COLS].rename(columns={"sectors": "pilot_sectors_checked"}), on="tic", how="left")
    cand["in_pilot"] = cand.lc_class.notna()
    cand.to_csv(CAND_OUT, index=False)
    pd.read_csv(D / "cones.csv").to_csv(DAT / "cones.csv", index=False)
    pd.read_csv(D / "cone_coverage.csv").to_csv(DAT / "cone_coverage.csv", index=False)
    pil.to_csv(DAT / "pilot_classes.csv", index=False)


def load():
    """Committed tables only, so the notebook runs without the gitignored data or the drive."""
    parent = pd.read_csv(DAT / "parent_min.csv.gz")
    cand = pd.read_csv(CAND_OUT, low_memory=False)
    cones = pd.read_csv(DAT / "cones.csv")
    cc = pd.read_csv(DAT / "cone_coverage.csv")
    pil = pd.read_csv(DAT / "pilot_classes.csv")
    draw = cand[cand.drawn]
    return parent, cand, cones, cc, pil, draw


def allsky_ci(df, cones, n_boot=500, seed=0):
    """All-sky estimate of len(df) with a bootstrap over cones within cells (95% interval)."""
    rng = np.random.default_rng(seed)
    per_cone = df.groupby("cone").weight.sum().reindex(cones.cone, fill_value=0.0)
    by_cell = {c: per_cone[g.cone].values for c, g in cones.groupby("cell")}
    est = per_cone.sum()
    boots = [sum(rng.choice(v, v.size).sum() for v in by_cell.values()) for _ in range(n_boot)]
    return est, np.percentile(boots, 2.5), np.percentile(boots, 97.5)


def fig_funnel(parent, cand, cones, pil):
    kept = parent[parent.removed.isna()]
    stages = [("TIC stars, Tmag 8-15\n(500 sky cones)", parent),
              ("after removals\n(non-stars, TIC dup., TOI/hosts, validation)", kept),
              ("with a SPOC or QLP\nFFI light curve", cand),
              ("catalogue class not\n'variable'", cand[cand.catalog_class.ne("variable")]),
              ("catalogue 'quiet'", cand[cand.catalog_class.eq("quiet")])]
    rows = []
    for name, df in stages:
        e, lo, hi = allsky_ci(df, cones)
        rows.append(dict(stage=name.replace("\n", " "), n_sample=len(df), allsky=e, allsky_lo=lo, allsky_hi=hi))
    if pil is not None:
        kp = pil[pil.lc_class.isin(npl.NOISE_POOL_CLASSES)]
        rows.append(dict(stage="pilot (light curves checked)", n_sample=len(pil)))
        rows.append(dict(stage="pilot noise pool (quiet + common mode)", n_sample=len(kp)))
    t = pd.DataFrame(rows)
    t.to_csv(DAT / "funnel.csv", index=False)
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), gridspec_kw=dict(width_ratios=[1.3, 1]))
    s = t.iloc[:len(stages)]
    y = np.arange(len(s))[::-1]
    ax[0].barh(y, s.allsky / 1e6, xerr=[(s.allsky - s.allsky_lo) / 1e6, (s.allsky_hi - s.allsky) / 1e6], color="#2a78b5")
    ax[0].set_yticks(y, [n for n, _ in stages], fontsize=8)
    for yy, n, a in zip(y, s.n_sample, s.allsky):
        ax[0].text(a / 1e6, yy, f"  {a / 1e6:.1f}M (sample {n:,})", va="center", fontsize=7.5)
    ax[0].set_xlabel("all-sky estimate (millions; 95% cone bootstrap)")
    ax[0].set_xlim(0, s.allsky_hi.max() / 1e6 * 1.6)
    ax[0].set_title("Selection funnel (catalogue stage)")
    if pil is not None:
        ct = pd.crosstab(pil.catalog_class, pil.lc_class)
        ct.plot.barh(stacked=True, ax=ax[1], color=[CLS_COLORS.get(c, "k") for c in ct.columns], width=0.7)
        ax[1].set_xlabel("pilot stars")
        ax[1].set_ylabel("catalogue class")
        ax[1].set_title("Pilot: catalogue -> light-curve class")
        ax[1].legend(fontsize=7, loc="lower right")
    fig.tight_layout()
    fig.savefig(FIG / "fig_funnel.png")
    plt.close(fig)


def fig_noise_level(pil, cand):
    p = pil[pil.lc_class.ne("no_data")].copy()
    nonvar = p[p.catalog_class.ne("variable")]
    kept = p[p.lc_class.isin(npl.NOISE_POOL_CLASSES)]
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.4))
    for prim, mk in (("spoc:PDCSAP_FLUX", "o"), ("qlp:SAP_FLUX", "s")):
        a = nonvar[nonvar.primary.eq(prim)]
        k = kept[kept.primary.eq(prim)]
        ax[0].scatter(a.Tmag, a.rms_1h * 1e6, s=14, marker=mk, facecolor="none", edgecolor="0.5",
                      label=f"non-variable parent ({prim})")
        ax[0].scatter(k.Tmag, k.rms_1h * 1e6, s=9, marker=mk, color="#2a78b5", label=f"kept ({prim})")
    ax[0].set_yscale("log")
    ax[0].set_xlabel("Tmag")
    ax[0].set_ylabel("1-h robust RMS (ppm), primary flux")
    ax[0].legend(fontsize=6)
    ax[0].set_title("Noise vs magnitude")
    bins = np.logspace(-0.6, 1.2, 30)
    ax[1].hist(nonvar.excess_rms, bins, histtype="step", color="0.4", label=f"non-variable parent (n={len(nonvar)})",
               density=True)
    ax[1].hist(kept.excess_rms, bins, histtype="step", color="#2a78b5", lw=1.5, label=f"kept (n={len(kept)})",
               density=True)
    ax[1].set_xscale("log")
    ax[1].axvline(1, color="k", lw=0.5)
    ax[1].set_xlabel("RMS / peer fit (same product and cadence)")
    ax[1].legend(fontsize=7)
    ax[1].set_title("Excess RMS: kept vs parent")
    tb = np.arange(8, 15.01, 0.5)
    c_nv = cand[cand.catalog_class.ne("variable")]
    ax[2].hist(c_nv.Tmag, tb, weights=c_nv.weight / c_nv.weight.sum(), histtype="step", color="0.4",
               label="non-variable candidates (all-sky weighted)")
    ax[2].hist(kept.Tmag, tb, weights=np.ones(len(kept)) / len(kept), histtype="step", color="#2a78b5", lw=1.5,
               label="pilot kept (unweighted)")
    ax[2].set_xlabel("Tmag")
    ax[2].legend(fontsize=7)
    ax[2].set_title("Magnitude mix")
    fig.tight_layout()
    fig.savefig(FIG / "fig_noise_level.png")
    plt.close(fig)
    q = pd.DataFrame(dict(set=["non-variable parent", "kept"],
                          n=[len(nonvar), len(kept)],
                          excess_rms_median=[nonvar.excess_rms.median(), kept.excess_rms.median()],
                          excess_rms_p90=[nonvar.excess_rms.quantile(0.9), kept.excess_rms.quantile(0.9)]))
    q.to_csv(DAT / "noise_level_summary.csv", index=False)


def stacked_periodograms(pil, root):
    """Mean LS power on a log-period grid over every (kept star, sector) for SAP-like and PDC-like fluxes (raw, per-sector
    median normalised, no detrending), and the same for all non-variable pilot stars. Aggregates only."""
    import tess_lc
    from astropy.timeseries import LombScargle
    idx = pd.read_csv(root / "files_index.csv")
    idx = idx[idx.status.isin(["done", "skipped"])]
    P = np.exp(np.linspace(np.log(0.1), np.log(20), 600))
    out = {}
    groups = {"kept": set(pil.loc[pil.lc_class.isin(npl.NOISE_POOL_CLASSES), "tic"]),
              "nonvar": set(pil.loc[pil.catalog_class.ne("variable") & pil.lc_class.ne("no_data"), "tic"])}
    for prod, col in (("spoc", "SAP_FLUX"), ("spoc", "PDCSAP_FLUX"), ("qlp", "SAP_FLUX")):
        for g, tics in groups.items():
            acc, n = np.zeros(P.size), 0
            for r in idx[idx["product"].eq(prod) & idx.tic.isin(tics)].itertuples():
                try:
                    d = tess_lc.load_tess_sector(root / r.relpath, flux_column=col)
                except Exception:  # noqa: BLE001
                    continue
                t, y = d["time"], d["flux"]
                ok = npl.sigma_clip_mask(y, 6)
                if ok.sum() < 200:
                    continue
                pw = LombScargle(t[ok], y[ok]).power(1 / P)
                T = t[ok].max() - t[ok].min()
                pw[P > T / 1.5] = np.nan
                acc = np.nansum([acc, pw / np.nanmedian(pw)], axis=0)
                n += 1
            out[f"{prod}_{col}_{g}"] = acc / max(n, 1)
            out[f"{prod}_{col}_{g}_n"] = n
    out["period"] = P
    np.savez(DAT / "stacked_periodograms.npz", **out)
    return out


def fig_stacked(st):
    P = st["period"]
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.3), sharey=True)
    for a, key, title in zip(ax, ("spoc_SAP_FLUX", "spoc_PDCSAP_FLUX", "qlp_SAP_FLUX"),
                             ("TESS-SPOC SAP_FLUX", "TESS-SPOC PDCSAP_FLUX", "QLP SAP_FLUX")):
        for g, c in (("nonvar", "0.6"), ("kept", "#2a78b5")):
            a.plot(P, st[f"{key}_{g}"], color=c, lw=1.2 if g == "kept" else 0.9,
                   label=f"{g} (n={int(st[f'{key}_{g}_n'])} star-sectors)")
        for x in (13.7, 13.7 / 2, 2.74):
            a.axvline(x, color="k", ls=":", lw=0.6)
        a.set_xscale("log")
        a.set_yscale("log")
        a.set_xlabel("period (d)")
        a.set_title(title, fontsize=9)
        a.legend(fontsize=6.5)
    ax[0].set_ylabel("mean LS power / median (per sector)")
    fig.suptitle("Stacked periodograms of the pilot noise pool (dotted: 13.7 d orbit, 6.85 d, 2.74 d)", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / "fig_stacked_periodograms.png")
    plt.close(fig)


def fig_coverage(parent, cand, cones, cc, draw):
    par = parent[parent.removed.isna()].merge(cc, on="cone", how="left")
    sets = [("catalogue parent (geometric, TESScut)", par, "geom_", par.weight),
            ("candidates (product sectors)", cand, "", cand.weight)]
    if draw is not None:
        sets.append(("draw, unweighted", draw, "", pd.Series(np.ones(len(draw)))))
        sets.append(("draw x restore weight", draw, "", draw.restore_weight))
    fig, ax = plt.subplots(1, 4, figsize=(13, 3.4))
    colors = ["0.4", "#2a78b5", "#e8a33d", "#c23b22"]
    rows = []
    for (name, df, pre, w), col in zip(sets, colors):
        w = np.asarray(w, float) / np.nansum(w)
        ns = df[f"{pre}n_sectors"].values
        ax[0].hist(np.clip(ns, 0, 45), np.arange(-0.5, 46.5, 1), weights=w, histtype="step", color=col, label=name)
        ax[1].hist(df[f"{pre}n_years"].values, np.arange(-0.5, 9.5, 1), weights=w, histtype="step", color=col)
        ax[2].hist(np.clip(df[f"{pre}longest_run"].values, 0, 30), np.arange(-0.5, 31.5, 1), weights=w,
                   histtype="step", color=col)
        mix = pd.Series(w, index=df[f"{pre}cadence_mix"].fillna("").astype(str).values).groupby(level=0).sum()
        rows.append(mix.rename(name))
    mixes = pd.concat(rows, axis=1).fillna(0)
    mixes = mixes.loc[mixes.max(axis=1).sort_values(ascending=False).index[:8]]
    mixes.plot.bar(ax=ax[3], color=colors[:mixes.shape[1]], legend=False, width=0.8)
    mixes.to_csv(DAT / "coverage_cadence_mix.csv")
    ax[0].set_xlabel("sectors")
    ax[1].set_xlabel("years (cycles)")
    ax[2].set_xlabel("longest unbroken run (sectors)")
    ax[3].set_xlabel("cadence mix (s)")
    ax[0].set_ylabel("fraction")
    ax[0].legend(fontsize=6.5)
    ax[3].tick_params(axis="x", labelsize=7)
    fig.suptitle("Coverage signatures: catalogue parent vs candidates vs draw", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / "fig_coverage.png")
    plt.close(fig)


def export_pipeline():
    """One pipeline per star (``noise_pool.choose_pipeline``) for every drawn star of the bulk download, from its file
    index (which sectors have SPOC and QLP files): ``data/pipeline_per_star.csv`` and ``data/pipeline_counts.csv``."""
    root = Path("/Volumes/Data_Vault/p102_quiet_noise")
    ix = pd.read_csv(root / "files_index.csv")
    ix = ix[ix.status.isin(["done", "skipped"])]
    st = pd.read_csv(root / "stars.csv", low_memory=False)
    sigs = st[["n_sectors", "n_years", "longest_run", "cadence_mix"]].to_dict("records")
    st["cov_stratum"] = [npl.coverage_stratum(x) for x in sigs]
    by = {t: {p: sorted(g.sector[g["product"].eq(p)].unique().tolist()) for p in ("spoc", "qlp")}
          for t, g in ix.groupby("tic")}
    rows = []
    for t, d in by.items():
        pipe = npl.choose_pipeline(d)
        allsec = set(d["spoc"]) | set(d["qlp"])
        rows.append(dict(tic=t, pipeline=pipe, n_sectors_any=len(allsec), n_spoc=len(d["spoc"]), n_qlp=len(d["qlp"]),
                         has_spoc=bool(d["spoc"]), switched_to_qlp=bool(d["spoc"]) and pipe == "qlp",
                         n_sectors_dropped=len(allsec - set(d[pipe]))))
    pp = st[["tic", "Tmag", "cov_stratum", "catalog_class", "restore_weight"]].merge(pd.DataFrame(rows), on="tic")
    pp.to_csv(DAT / "pipeline_per_star.csv", index=False)
    pp["Tmag_bin"] = pd.cut(pp.Tmag, [8, 10, 11, 12, 13, 13.5, 14, 15], include_lowest=True).astype(str)
    out = []
    for by_col in ("Tmag_bin", "cov_stratum"):
        g = pp.groupby(by_col)
        out.append(pd.DataFrame({"by": by_col, "value": g.size().index, "n": g.size().values,
                                 "spoc": g.pipeline.apply(lambda x: (x == "spoc").sum()).values,
                                 "qlp": g.pipeline.apply(lambda x: (x == "qlp").sum()).values,
                                 "has_some_spoc": g.has_spoc.sum().values,
                                 "switched_spoc_to_qlp": g.switched_to_qlp.sum().values,
                                 "stars_losing_sectors": g.n_sectors_dropped.apply(lambda x: (x > 0).sum()).values}))
    c = pd.concat(out, ignore_index=True)
    c.to_csv(DAT / "pipeline_counts.csv", index=False)
    return pp, c


def fig_pipeline(pp):
    """Pipeline per star (one per star) by Tmag and by coverage stratum, all 14,147 drawn stars."""
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
    cols = {"SPOC (every sector)": "#2a78b5", "QLP, switched from SPOC": "#e8a33d", "QLP (no SPOC)": "#bbbbbb"}
    lab = np.where(pp.pipeline.eq("spoc"), "SPOC (every sector)",
                   np.where(pp.switched_to_qlp, "QLP, switched from SPOC", "QLP (no SPOC)"))
    for a, (col, bins) in zip(ax, (("Tmag", np.arange(8, 15.01, 0.5)), ("cov_stratum", None))):
        if bins is not None:
            a.hist([pp.Tmag[lab == k] for k in cols], bins=bins, stacked=True, color=list(cols.values()),
                   label=list(cols))
            a.set_xlabel("Tmag")
            a.axvline(13.5, color="k", ls=":", lw=1)
            a.text(13.55, a.get_ylim()[1] * 0.6, "QLP's T = 13.5\nlimit before\nCycle 4", fontsize=7)
        else:
            ct = pd.crosstab(pp.cov_stratum, lab)[list(cols)]
            ct.plot.barh(stacked=True, ax=a, color=list(cols.values()), legend=False)
            a.set_xscale("log")
            a.set_ylabel("")
            for i, (st, r) in enumerate(ct.iterrows()):
                a.text(r.sum() * 1.05, i, f"SPOC {r.iloc[0]}, switched {r.iloc[1]}", va="center", fontsize=7)
            a.set_xlim(right=a.get_xlim()[1] * 8)
        a.set_ylabel("stars" if bins is not None else "")
    ax[0].legend(fontsize=7)
    ax[0].set_title("One pipeline per star, by Tmag (all drawn stars)", fontsize=9)
    ax[1].set_title("by coverage stratum (log scale)", fontsize=9)
    ax[1].set_xlabel("stars")
    fig.tight_layout()
    fig.savefig(FIG / "fig_pipeline.png")
    plt.close(fig)


DG_BINS = [-10, 2, 4, 5.5, 7]
DG_LABELS = ["< 2", "2-4", "4-5.5", "5.5-7"]
SEP_BINS = [0, 14, 28, 42]
SEP_LABELS = ["< 14\"", "14-28\"", "28-42\""]


def export_nb():
    """Copy the variable-neighbour leak test (``nb_variables.py``) into ``data/``."""
    src = cat.main_checkout() / "data" / "p102" / "nb_variables" / "leak_test.csv"
    pd.read_csv(src, dtype={"nb_id": str}).to_csv(DAT / "nb_leak_test.csv", index=False)


def wilson(k, n, z=1.0):
    n = np.maximum(n, 1)
    p = k / n
    d = 1 + z ** 2 / n
    c = (p + z ** 2 / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2)) / d
    return c - h, c + h


def fig_nb_leak(lk):
    """Share of stars whose light curve shows the variable neighbour's period, vs dG and separation, with the control."""
    d = lk[lk.dG.notna() & lk.n_sectors_tested.gt(0)].copy()
    d["dG_bin"] = pd.cut(d.dG, DG_BINS, labels=DG_LABELS)
    d["sep_bin"] = pd.cut(d.sep_arcsec, SEP_BINS, labels=SEP_LABELS)
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.8), gridspec_kw=dict(width_ratios=[1.2, 1.2, 1]))
    for a, col, title in ((ax[0], "leaks", "(a) neighbour's period found in the star"),
                          (ax[1], "ctrl_leaks", "(b) control: a random other pair's period")):
        g = d.groupby(["dG_bin", "sep_bin"], observed=False)[col]
        frac, n = g.mean().unstack(), g.size().unstack()
        im = a.imshow(frac.values, vmin=0, vmax=0.85, cmap="viridis", origin="lower", aspect="auto")
        for i in range(frac.shape[0]):
            for j in range(frac.shape[1]):
                v, m = frac.values[i, j], n.values[i, j]
                a.text(j, i, f"{v:.0%}\nn={m}" if m else "-", ha="center", va="center", fontsize=8,
                       color="w" if (not np.isfinite(v) or v < 0.5) else "k")
        a.set_xticks(range(3), SEP_LABELS)
        a.set_yticks(range(4), DG_LABELS)
        a.axhline(1.5, color="r", lw=1.5)
        a.text(2.45, 1.55, "current cut dG < 4", color="r", fontsize=7, ha="right", va="bottom")
        a.set_xlabel("separation")
        a.set_ylabel("dG = G(neighbour) - G(star)")
        a.set_title(title, fontsize=9)
    fig.colorbar(im, ax=ax[:2], orientation="horizontal", fraction=0.05, pad=0.2,
                 label="share of pairs with S/N >= 8 at the period in >= 30% of the star's sectors")
    a = ax[2]
    xs = np.arange(4)
    for (lab, m), dx, c in zip((("eclipsing", d.nb_class.str.upper().str.match(r"^(ECL|EA|EB|EW|ELL|E$)")),
                                ("other periodic", ~d.nb_class.str.upper().str.match(r"^(ECL|EA|EB|EW|ELL|E$)"))),
                               (-0.1, 0.1), ("#c23b22", "#2a78b5")):
        g = d[m].groupby("dG_bin", observed=False)
        k, n = g.leaks.sum().values, g.size().values
        lo, hi = wilson(k, n)
        fr = k / np.maximum(n, 1)
        a.errorbar(xs + dx, fr, yerr=[fr - lo, hi - fr], fmt="o-", color=c, label=f"{lab} ({m.sum()} pairs)", capsize=2)
    g = d.groupby("dG_bin", observed=False)
    a.plot(xs, g.ctrl_leaks.mean().values, "k:", label="control (all)")
    a.axvline(1.5, color="r", lw=1)
    a.set_xticks(xs, DG_LABELS)
    a.set_xlabel("dG")
    a.set_ylabel("share found (1-sigma Wilson errors)")
    a.set_ylim(0, None)
    a.legend(fontsize=7)
    a.set_title("(c) by neighbour type", fontsize=9)
    fig.savefig(FIG / "fig_nb_leak.png", bbox_inches="tight")
    plt.close(fig)


def gallery_pick(lk, seed=7):
    """~12 pairs inside the cut spread over dG and separation (one found, one not, where possible) + 4 just outside."""
    rng = np.random.default_rng(seed)
    d = lk[lk.dG.notna() & lk.n_sectors_tested.gt(0)].copy()
    d["dG_bin"] = pd.cut(d.dG, DG_BINS, labels=DG_LABELS)
    d["sep_bin"] = pd.cut(d.sep_arcsec, SEP_BINS, labels=SEP_LABELS)
    pick = []
    for dgb in ("< 2", "2-4"):
        for sb in SEP_LABELS:
            cell = d[d.dG_bin.eq(dgb) & d.sep_bin.eq(sb)]
            for lk_val in (True, False):
                c = cell[cell.leaks.eq(lk_val)]
                if len(c):
                    pick.append(c.iloc[int(rng.integers(len(c)))])
    # just outside: stars the catalogue calls quiet, with a Gaia variable at dG 4-5.5 (VSX dG uses mixed bands)
    out = d[d.dG_bin.eq("4-5.5") & d.source.eq("gaia") & d.catalog_class.eq("quiet")]
    for lk_val in (True, True, False, False):
        c = out[out.leaks.eq(lk_val) & ~out.tic.isin([p.tic for p in pick])]
        if len(c):
            pick.append(c.iloc[int(rng.integers(len(c)))])
    return pd.DataFrame(pick).drop_duplicates(["tic", "nb_id"])


def fig_nb_gallery(lk, root=Path("/Volumes/Data_Vault/p102_quiet_noise")):
    sys.path.insert(0, str(REPO / "tools" / "quiet_stars"))
    from lc_checks import load_star
    from bulk_checks import pipeline_keys
    sel = gallery_pick(lk)
    ix = pd.read_csv(root / "files_index.csv")
    ix = ix[ix.status.isin(["done", "skipped"])]
    n = len(sel)
    fig, axes = plt.subplots(n, 2, figsize=(12, 1.55 * n), gridspec_kw=dict(width_ratios=[2.2, 1]))
    for (_, r), (a1, a2) in zip(sel.iterrows(), axes):
        L = load_star(ix[ix.tic.eq(r.tic)], root)
        pipe, key, _, _ = pipeline_keys(L)
        sec, t, y, _ = max(L[key], key=lambda x: x[1].size)
        b = np.floor((t - t[0]) * 48).astype(int)
        c = np.bincount(b)
        m = c > 0
        tb, yb = np.bincount(b, t)[m] / c[m], np.bincount(b, y)[m] / c[m]
        a1.plot(tb - tb[0], (yb - np.median(yb)) * 1e3, ".", ms=1.5, color="k")
        a1.set_ylabel("ppt", fontsize=7)
        out = "OUTSIDE cut" if r.dG >= 4 else "inside cut"
        a1.set_title(f"TIC {r.tic} (Tmag {r.Tmag:.1f}, {pipe.upper()} S{sec}, {r.catalog_class}) | neighbour "
                     f"{r.source} {r.nb_class}, P = {r.nb_period:.3f} d, dG = {r.dG:.1f}, sep = {r.sep_arcsec:.0f}\" | "
                     f"{out}; found in {r.frac_sectors_peak:.0%} of {r.n_sectors_tested} sectors",
                     fontsize=7, loc="left")
        T = t.max() - t.min()
        f = np.arange(2 / T, 25, 1 / (5 * T))
        snr, _ = npl.snr_spectrum(t, y, f)
        a2.plot(1 / f, snr, color="0.3", lw=0.6)
        eb = str(r.nb_class).upper().startswith(("ECL", "EA", "EB", "EW", "ELL")) or str(r.nb_class).upper() == "E"
        for q, ls in ((r.nb_period, "-"),) + (((r.nb_period / 2, "--"),) if eb else ()):
            a2.axvline(q, color="#c23b22", ls=ls, lw=1)
        a2.axhline(8, color="0.6", ls=":", lw=0.8)
        a2.set_xscale("log")
        a2.set_xlim(0.04, T / 2)
        a2.set_ylabel("S/N", fontsize=7)
        a1.tick_params(labelsize=6)
        a2.tick_params(labelsize=6)
    axes[-1, 0].set_xlabel("days since sector start (30-min bins)")
    axes[-1, 1].set_xlabel("period (d); red: neighbour P\n(dashed: P/2 for EBs); dotted: S/N 8")
    fig.tight_layout()
    fig.savefig(FIG / "fig_nb_gallery.png", dpi=120)
    plt.close(fig)


KEPT = ["quiet", "systematic_common_mode", "contaminated_neighbour"]


def export_batch1():
    """First bulk batch (``bulk_checks.py --batch 1000``, one pipeline per star = v2) into ``data/``: per-star classes,
    the v1 classes (pilot flux rule) for comparison, and the excess-noise sharing as aggregate counts only."""
    src = cat.main_checkout() / "data" / "p102" / "bulk_checks"
    b = pd.read_csv(src / "classes_batch1_v2.csv")
    s = pd.read_csv(src / "lc_sectors_batch1_v2.csv.gz")
    prim = b.set_index("tic").primary.str.split(":", expand=True).rename(columns={0: "pp", 1: "pc"})
    s = s.merge(prim, left_on="tic", right_index=True)
    s = s[(s["product"] == s.pp) & (s.flux_column == s.pc)].copy()
    g = s.groupby(["cone", "sector"])
    # share of the star's same-cone neighbours, same sector, whose 1-h noise is also >= 2x their peers'
    s["nb_frac_ex2"] = g.excess_rms.transform(lambda x: ((x >= 2).sum() - (x >= 2)) / np.maximum(len(x) - 1, 1))
    s["shared"] = s.nb_frac_ex2 >= 0.5
    b["excess_rms_unshared"] = b.tic.map(s[~s.shared].groupby("tic").excess_rms.median())
    b["n_sectors_noise_shared"] = b.tic.map(s.groupby("tic").shared.sum()).fillna(0).astype(int)
    b.drop(columns=[c for c in ("catalog_reasons",) if c in b]).to_csv(DAT / "batch1_classes.csv", index=False)
    v1 = pd.read_csv(src / "classes_batch1_v1.csv")[["tic", "primary", "lc_class"]]
    v1.to_csv(DAT / "batch1_classes_v1.csv", index=False)
    s["grp"] = s["product"].str.upper() + " " + s.cadence_s.astype(str) + " s"
    s["ex_bin"] = pd.cut(s.excess_rms, [0, 1.5, 3, np.inf], labels=["< 1.5", "1.5-3", ">= 3"], right=False)
    s["nb_bin"] = pd.cut(s.nb_frac_ex2, np.linspace(0, 1, 11), include_lowest=True).astype(str)
    agg = s.groupby(["grp", "ex_bin", "nb_bin"], observed=True).size().rename("n_sectors").reset_index()
    agg.to_csv(DAT / "batch1_noise_sharing.csv", index=False)
    (DAT / "batch1_meta.json").write_text((src / "meta_batch1_v2.json").read_text())


def fig_batch1_noise(b1, agg):
    """Excess 1-h noise: how often each product/cadence is >= 3x its peers, and whether the cone's other stars are
    noisy in the same sector (then it is a sector/CCD systematic, not the star)."""
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
    a = ax[0]
    t = agg.groupby(["grp", "ex_bin"]).n_sectors.sum().unstack()
    frac = (t[">= 3"] / t.sum(axis=1)).sort_values()
    a.barh(frac.index, frac.values, color=["#2a78b5" if g.startswith("SPOC") else "#e8a33d" for g in frac.index])
    for k, (g, v) in enumerate(frac.items()):
        a.text(v + 0.003, k, f"{v:.0%} of {int(t.loc[g].sum())}", va="center", fontsize=7)
    a.set_xlabel("share of sectors with 1-h noise >= 3x the Tmag peers (primary flux)")
    a.set_title("(a) excess noise by pipeline and cadence (batch 1)", fontsize=9)
    a = ax[1]
    for ex, col in ((">= 3", "#c23b22"), ("< 1.5", "0.5")):
        d = agg[agg.ex_bin.eq(ex)].groupby("nb_bin").n_sectors.sum()
        d = d / d.sum()
        a.step(range(len(d)), d.values, where="mid", color=col, lw=1.6, label=f"sectors with excess {ex}")
        a.set_xticks(range(len(d)), [f"{max(0.0, float(x.split(',')[0].strip('(['))):.1f}" for x in d.index], fontsize=7)
    a.axvline(4.5, color="k", ls=":", lw=1)
    a.set_xlabel("share of same-cone neighbours in that sector\nwith excess >= 2 (bin lower edge; dotted: 0.5)")
    a.set_ylabel("fraction of sectors")
    a.legend(fontsize=7)
    n_only = int((b1.lc_class.eq("variable") & b1.catalog_class.ne("variable")
                  & b1.lc_reasons.fillna("").str.contains("lc_excess_rms")
                  & ~b1.lc_reasons.fillna("").str.contains("lc_box_dips|lc_flaring|lc_strong_periodic")).sum())
    n_back = int((b1.lc_class.eq("variable") & b1.catalog_class.ne("variable")
                  & b1.lc_reasons.fillna("").str.contains("lc_excess_rms")
                  & ~b1.lc_reasons.fillna("").str.contains("lc_box_dips|lc_flaring|lc_strong_periodic")
                  & ~(b1.excess_rms_unshared >= 3)).sum())
    a.set_title(f"(b) is the excess shared by the cone? {n_back} of the {n_only} stars that are\n'variable' only "
                f"through excess noise fall below 3x without the shared sectors", fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "fig_batch1_noise.png")
    plt.close(fig)


def seg_bin(n):
    return pd.cut(n, [0, 2, 3, 5, 12, 99], labels=["2", "3", "4-5", "6-12", "13+"])


def fig_batch1(pil, b1):
    """First bulk batch vs the pilot: class mix, kept fraction vs number of segments, how many segments agree, periods."""
    fig, ax = plt.subplots(2, 2, figsize=(11, 7.5))
    # (a) class mix of catalogue-quiet stars
    a = ax[0, 0]
    sets = [("pilot\n(<=3 sectors)", pil[pil.catalog_class.eq("quiet")], None),
            ("batch 1\n(all sectors)", b1[b1.catalog_class.eq("quiet")], None),
            ("batch 1,\nrestore-weighted", b1[b1.catalog_class.eq("quiet")], "restore_weight")]
    for k, (lab, d, w) in enumerate(sets):
        ww = d[w] if w else pd.Series(1.0, index=d.index)
        frac = ww.groupby(d.lc_class).sum() / ww.sum()
        bottom = 0
        for c, col in CLS_COLORS.items():
            v = float(frac.get(c, 0))
            if v > 0:
                a.bar(k, v, bottom=bottom, color=col, label=c if k == 0 or c not in pil.lc_class.values else None)
                if v > 0.04:
                    a.text(k, bottom + v / 2, f"{v:.0%}", ha="center", va="center", fontsize=8, color="w")
                bottom += v
        a.text(k, 1.01, f"n={len(d)}", ha="center", fontsize=8)
    a.set_xticks(range(3), [x[0] for x in sets])
    a.set_ylabel("fraction of catalogue-quiet stars")
    a.set_ylim(0, 1.08)
    a.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.0, 1.0))
    a.set_title("(a) light-curve classes of catalogue-quiet stars", fontsize=9)
    # (b) kept fraction vs number of segments
    a = ax[0, 1]
    for d, lab, col, dx in ((pil, "pilot", "0.5", -0.15), (b1, "batch 1", "k", 0.15)):
        e = d[d.catalog_class.isin(["quiet", "contaminated_neighbour"]) & d.n_segments.ge(2)]
        g = e.groupby(seg_bin(e.n_segments), observed=False).lc_class
        kept = g.apply(lambda x: x.isin(KEPT).mean())
        n = g.size()
        kept[n < 5] = np.nan  # too few stars to show
        x = np.arange(len(kept))
        se = np.sqrt(kept * (1 - kept) / n.replace(0, np.nan))
        a.errorbar(x + dx, kept, yerr=se, fmt="o", color=col, label=lab, capsize=2)
        for xi, (v, m) in enumerate(zip(kept, n)):
            if m:
                if np.isfinite(v):
                    a.text(xi + dx, v + 0.06, str(m), ha="center", fontsize=7, color=col)
    a.set_xticks(range(5), ["2", "3", "4-5", "6-12", "13+"])
    a.set_xlabel("segments in the persistence test\n(sectors; a single sector = its 2 orbits)")
    a.set_ylabel("kept in the noise pool")
    a.set_ylim(0, 1.05)
    a.legend(fontsize=8)
    a.set_title("(b) kept fraction vs number of segments\n(numbers = stars; bins with < 5 stars hidden)", fontsize=9)
    # (c) how many segments agree, persistent stars
    a = ax[1, 0]
    p = b1[b1.persistent.astype(bool) & b1.n_segments.ge(3)]
    fr = p.n_seg_above / p.n_segments
    bins = np.linspace(0, 1, 11)
    for c in ("systematic_common_mode", "periodic_low_amplitude", "variable"):
        m = p.lc_class.eq(c)
        a.hist(fr[m], bins=bins, histtype="step", lw=1.6, color=CLS_COLORS[c], label=f"{c} ({m.sum()})")
    a.set_xlabel("fraction of segments with S/N >= 12 at P_persist")
    a.set_ylabel("stars (batch 1, persistent, >= 3 segments)")
    a.legend(fontsize=7)
    a.set_title("(c) how many segments agree (the test needs only 2)", fontsize=9)
    # (d) persistent periods
    a = ax[1, 1]
    q = b1[b1.persistent.astype(bool)]
    bins = np.logspace(np.log10(0.04), np.log10(15), 40)
    for c in ("systematic_common_mode", "periodic_low_amplitude", "variable", "contaminated_neighbour"):
        m = q.lc_class.eq(c)
        a.hist(q.P_persist[m], bins=bins, histtype="step", lw=1.6, color=CLS_COLORS[c], label=f"{c} ({m.sum()})")
    for P, lab in ((13.7, "orbit"), (13.7 / 2, "orbit/2")):
        a.axvline(P, color="0.4", ls=":", lw=1)
        a.text(P, a.get_ylim()[1] * 0.95, lab, rotation=90, fontsize=7, ha="right", va="top")
    a.set_xscale("log")
    a.set_xlabel("P_persist (d)")
    a.set_ylabel("stars (batch 1, persistent)")
    a.legend(fontsize=7)
    a.set_title("(d) persistent periods by class", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / "fig_batch1.png")
    plt.close(fig)


def fig_sky_cells(cones):
    """The 28 sky cells of the parent sample (ecliptic band x hemisphere x galactic band) and the 500 cone centres,
    in ecliptic coordinates."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from matplotlib.colors import ListedColormap, to_rgb
    from matplotlib.patches import Patch
    lon = np.linspace(-180, 180, 721)
    lat = np.linspace(-90, 90, 361)
    L, B = np.meshgrid(lon, lat)
    c = SkyCoord(lon=L.ravel() * u.deg, lat=B.ravel() * u.deg, frame="barycentrictrueecliptic")
    gb = c.galactic.b.deg.reshape(L.shape)
    ie = np.clip(np.searchsorted(npl.ECL_EDGES, np.abs(B), side="right") - 1, 0, len(npl.ECL_LABELS) - 1)
    ig = np.clip(np.searchsorted(npl.GAL_EDGES, np.abs(gb), side="right") - 1, 0, len(npl.GAL_LABELS) - 1)
    hues = ["#4c72b0", "#55a868", "#c4a000", "#dd8452", "#c44e52"]  # one per ecliptic band
    cols = []
    for h in hues:
        r = np.array(to_rgb(h))
        cols += [tuple(r * 0.6), tuple(r), tuple(1 - (1 - r) * 0.35)]  # plane darkened, mid as is, high blended to white
    cols = [tuple(np.clip(x, 0, 1)) for x in cols]
    cmap = ListedColormap(cols)
    code = ie * 3 + ig
    fig = plt.figure(figsize=(11, 5.6))
    ax = fig.add_subplot(111, projection="mollweide")
    # Mollweide x runs right-to-left in longitude here, as in fig_sky
    ax.pcolormesh(-np.radians(L), np.radians(B), code, cmap=cmap, vmin=-0.5, vmax=14.5, shading="auto", rasterized=True)
    ax.contour(-np.radians(L), np.radians(B), np.abs(gb), levels=[10, 30], colors="k", linewidths=[1.0, 0.6], linestyles=["-", "--"])
    ax.plot(np.radians([-180, 180]), [0, 0], color="k", lw=0.8, ls=":")
    cc = SkyCoord(np.asarray(cones.ra) * u.deg, np.asarray(cones.dec) * u.deg).barycentrictrueecliptic
    x = -np.radians(((cc.lon.deg + 180) % 360) - 180)
    ax.scatter(x, np.radians(cc.lat.deg), s=5, color="k", zorder=3, label=f"cone centres ({len(cones)})")
    ax.grid(alpha=0.25)
    ax.set_xticklabels([])
    ax.set_title("Parent-sample sky cells in ecliptic coordinates. Colour = ecliptic-latitude band; shade = galactic band\n"
                 "(dark = plane, |b| < 10; mid = 10-30; light = |b| > 30). Solid / dashed lines: |b| = 10 / 30 deg; dotted: "
                 "ecliptic equator (N/S split).\n5 bands x 2 hemispheres x 3 galactic bands = 30 combinations, 28 non-empty "
                 "(the CVZs never reach the plane). Dots: the 500 cone centres.", fontsize=8.5)
    handles = [Patch(color=cols[3 * k + 1], label=f"|beta| {npl.ECL_EDGES[k]:g}-{min(npl.ECL_EDGES[k + 1], 90):.0f} deg"
                     + (" (CVZ)" if k == 4 else "")) for k in range(5)]
    handles += [Patch(color=cols[3 * 1 + g], label=f"galactic {npl.GAL_LABELS[g]} (|b| {npl.GAL_EDGES[g]:g}-{min(npl.GAL_EDGES[g + 1], 90):.0f})") for g in range(3)]
    ax.legend(handles=handles + [ax.collections[-1]], fontsize=7, loc="lower right", bbox_to_anchor=(1.16, -0.08))
    fig.tight_layout()
    fig.savefig(FIG / "fig_sky_cells.png", dpi=130)
    plt.close(fig)


def fig_sky(cand, pil):
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    def xy(ra, dec):
        c = SkyCoord(np.asarray(ra) * u.deg, np.asarray(dec) * u.deg).barycentrictrueecliptic
        lon = -np.radians(((c.lon.deg + 180) % 360) - 180)
        return lon, np.radians(c.lat.deg)
    fig = plt.figure(figsize=(10, 5))
    ax = fig.add_subplot(111, projection="mollweide")
    x, y = xy(cand.ra, cand.dec)
    ax.scatter(x, y, s=1, color="0.8", label="candidates (cones)")
    if pil is not None:
        # the 5 stars of a cone sit within 0.2 deg: spread them in a short row (by class) around the cone so all show
        order = {c: k for k, c in enumerate(CLS_COLORS)}
        pp = pil.merge(cand[["tic", "ra", "dec"]], on="tic")
        pp["k"] = pp.groupby("cone").cumcount()
        x0, y0 = xy(pp.ra, pp.dec)
        pp["x"] = x0 + np.radians(3.2) * (pp.k - 2) / np.maximum(np.cos(y0), 0.3)
        pp["y"] = y0
        for c, col in CLS_COLORS.items():
            m = pp.lc_class.eq(c)
            if m.any():
                ax.scatter(pp.x[m], pp.y[m], s=13, color=col, edgecolor="k", lw=0.3, label=f"{c} ({m.sum()})",
                           zorder=3 + order[c])
    ax.grid(alpha=0.3)
    ax.set_xticklabels([])
    ax.set_title("Pilot classes on the sky (ecliptic coordinates; CVZs at the poles; each cone's 5 stars in a row)", fontsize=9)
    ax.legend(fontsize=7, loc="lower right", bbox_to_anchor=(1.12, -0.05))
    fig.tight_layout()
    fig.savefig(FIG / "fig_sky.png")
    plt.close(fig)


def fig_examples(pil, root):
    import tess_lc
    idx = pd.read_csv(root / "files_index.csv")
    idx = idx[idx.status.isin(["done", "skipped"])]
    classes = [c for c in npl.CLASSES if (pil.lc_class == c).any()]
    fig, axes = plt.subplots(len(classes), 1, figsize=(10, 1.9 * len(classes)))
    axes = np.atleast_1d(axes)
    for a, c in zip(axes, classes):
        sub = pil[pil.lc_class.eq(c)]
        sub = sub.iloc[(sub.snr_persist - sub.snr_persist.median()).abs().argsort()] if c != "variable" else \
            sub.sort_values("snr_ref", ascending=False)
        r = sub.iloc[0]
        prod, col = r.primary.split(":")
        f = idx[idx.tic.eq(r.tic) & idx["product"].eq(prod)].sort_values("sector").iloc[0]
        d = tess_lc.load_tess_sector(root / f.relpath, flux_column=col)
        a.plot(d["time"], d["flux"] * 1e3, ",", color=CLS_COLORS[c])
        a.set_ylabel("ppt")
        a.set_title(f"{c}: TIC {r.tic}, T={r.Tmag:.1f}, {prod} {col}, S{f.sector}; "
                    f"{r.lc_reasons if isinstance(r.lc_reasons, str) else ''}", fontsize=7.5, loc="left")
        lo, hi = np.nanpercentile(d["flux"] * 1e3, [0.5, 99.5])
        a.set_ylim(lo - 0.2 * (hi - lo), hi + 0.2 * (hi - lo))
    axes[-1].set_xlabel("BTJD")
    fig.tight_layout()
    fig.savefig(FIG / "fig_examples.png")
    plt.close(fig)


def fig_calibration():
    d = pd.read_csv(DAT / "periodicity_calibration.csv")
    thr = np.arange(6, 31)
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.3), sharey=True)
    lab = {"periodic_low_amplitude": "34 coherent quiet (T20 misses)", "quiet": "T20 quiet",
           "contamination_known_variable": "known-variable contaminated",
           "contamination_candidate_crowded": "crowded", "source_specific_unexplained": "unexplained"}
    rows = []
    for a, tag, title in zip(ax, ("multi", "single"), ("3 sectors (S1, S5, S9)", "1 sector, two orbits")):
        for c, name in lab.items():
            m = d.classification.eq(c)
            fr = [((d[f"{tag}_snr_persist"] >= x) & (d[f"{tag}_P_persist"] < 3))[m].mean() for x in thr]
            a.plot(thr, fr, label=f"{name} (n={m.sum()})", lw=1.8 if c == "periodic_low_amplitude" else 1)
            rows += [dict(segments=tag, cls=c, thr=x, frac=f) for x, f in zip(thr, fr)]
        a.axvline(12, color="k", ls=":", lw=0.8)
        a.set_xlabel("persistence threshold (joint S/N)")
        a.set_title(title, fontsize=9)
    ax[0].set_ylabel("fraction flagged persistent at P < 3 d")
    ax[0].legend(fontsize=6.5)
    fig.suptitle("Calibration on the T20 SMARTS noise stacks (diagnostic only)", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / "fig_calibration.png")
    plt.close(fig)
    pd.DataFrame(rows).to_csv(DAT / "calibration_curves.csv", index=False)


def fig_sizing():
    """Download size and drive time for several noise-pool targets, stacked by coverage stratum, uncapped vs capped."""
    t = pd.read_csv(DAT / "sizing_by_target.csv")
    t = t[t.cov_stratum.ne("TOTAL")]
    capc = [c for c in t.columns if c.startswith("gb_cap")][0]
    strata = list(t.groupby("cov_stratum").gb_uncapped.sum().sort_values(ascending=False).index)
    cols = plt.cm.tab10(np.arange(len(strata)))
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
    for a, col, title in zip(ax, ("gb_uncapped", capc), ("uncapped", f"capped at {capc[6:]} sectors per star")):
        piv = t.pivot(index="target_pool", columns="cov_stratum", values=col)[strata]
        bottom = np.zeros(len(piv))
        for k, st in enumerate(strata):
            a.bar(piv.index.astype(str), piv[st], bottom=bottom, color=cols[k], label=st)
            bottom += piv[st].values
        hrs = t.groupby("target_pool")[col.replace("gb_", "hours_")].sum()
        n = t.groupby("target_pool").n_draw.first()
        for x, (tg, b) in enumerate(zip(piv.index, bottom)):
            a.text(x, b, f"{b:.1f} GB\n{hrs[tg]:.1f} h\n(draw {n[tg]:,})", ha="center", va="bottom", fontsize=7)
        a.set_title(title, fontsize=9)
        a.set_xlabel("noise-pool stars wanted after the light-curve checks")
        a.set_ylim(0, bottom.max() * 1.35)
    ax[0].set_ylabel("download (GB), SPOC + QLP every sector")
    ax[1].legend(fontsize=7, loc="upper left")
    fig.suptitle("Bulk-download sizing by coverage stratum (draw = target / pilot survival 0.71; time at the pilot's 1.7 MB/s)",
                 fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / "fig_sizing.png")
    plt.close(fig)


POOL_OUT = REPO / "datasets" / "proposed" / "p102_noise_pool_v3.csv.gz"
#: v3.1 (2026-12-20): the 14 cones whose Gaia/VSX queries had cached VizieR error pages, re-vetted (``revet_pool.py``)
POOL_V31 = REPO / "datasets" / "proposed" / "p102_noise_pool_v3_1.csv.gz"
POOL_COLS = ["tic", "cone", "cell", "cov_stratum", "Tmag", "restore_weight", "catalog_class", "catalog_reasons",
             "pipeline", "primary", "n_sectors_available", "n_sectors_used", "sectors", "cadences", "lc_class",
             "lc_reasons", "persistent", "P_persist", "snr_persist", "nb_leak", "nb_leak_id", "nb_leak_period",
             "nb_leak_frac", "common_mode", "noise_common_mode", "n_sectors_noise_shared", "excess_rms"]
KEEP_CLS = ("quiet", "systematic_common_mode")
# Rae, 2026-12-17: common mode <= 1/3 of each coverage stratum's pool, <= 1/2 in the two strata with few quiet stars; no floor
CM_MAX_SHARE = {"default": 1 / 3, "cvz_multiyear": 0.5, "single_year_multi_200s": 0.5}
CM_FLOOR, CM_SEED = 0, 102


def add_pool(f):
    """``in_pool``: kept stars after the common-mode cap per coverage stratum; ``pool_weight``: restore weight rescaled
    per coverage stratum so the pool carries the same total weight as the kept stars it stands for."""
    f = f.copy()
    f["in_pool"] = npl.cap_class_share(f.cov_stratum, f.lc_class, "systematic_common_mode", KEEP_CLS,
                                       CM_MAX_SHARE, CM_FLOOR, CM_SEED)
    kept = f.lc_class.isin(KEEP_CLS)
    wk = f.restore_weight.where(kept, 0).groupby(f.cov_stratum).transform("sum")
    wp = f.restore_weight.where(f.in_pool, 0).groupby(f.cov_stratum).transform("sum")
    f["pool_weight"] = np.where(f.in_pool, f.restore_weight * wk / wp.replace(0, np.nan), 0.0)
    return f


def export_full():
    """Full run (``bulk_checks.py --all``, v3 rules) -> the per-star noise-pool table (classes and summary statistics,
    no light-curve values) in ``datasets/proposed/``, and the batch-1 v2 -> v3 class transitions in ``data/``."""
    src = cat.main_checkout() / "data" / "p102" / "bulk_checks"
    f = pd.read_csv(src / "classes_all_v3.csv")
    add_pool(f)[POOL_COLS + ["in_pool", "pool_weight"]].to_csv(POOL_OUT, index=False)
    (DAT / "full_meta.json").write_text((src / "meta_all_v3.json").read_text())
    b2 = pd.read_csv(src / "classes_batch1_v2.csv")[["tic", "lc_class"]].rename(columns={"lc_class": "v2"})
    t = b2.merge(f[["tic", "lc_class"]].rename(columns={"lc_class": "v3"}), on="tic")
    t.groupby(["v2", "v3"]).size().rename("n").reset_index().to_csv(DAT / "batch1_v2_to_v3.csv", index=False)


def export_v31():
    """Pool v3.1 (``revet_pool.py``): v3 with the re-vetted cones; adds ``revetted`` and ``nb_leak_pending``.

    Membership is v3's, minus stars that are no longer eligible (class changed or leak test pending), so the
    re-vet does not reshuffle the seeded common-mode draw; the cap is checked to still hold. ``pool_weight`` is
    recomputed as in ``add_pool``."""
    f = pd.read_csv(cat.main_checkout() / "data" / "p102" / "bulk_checks" / "classes_all_v3_1.csv", low_memory=False)
    v3 = pd.read_csv(POOL_OUT, usecols=["tic", "in_pool"]).set_index("tic").in_pool
    elig = f.lc_class.isin(KEEP_CLS) & ~f.nb_leak_pending.astype(bool)
    f["in_pool"] = f.tic.map(v3).fillna(False).astype(bool) & elig
    for st, g in f[f.in_pool].groupby("cov_stratum"):  # the cap still holds after removals
        share = CM_MAX_SHARE.get(st, CM_MAX_SHARE["default"])
        n_q, n_cm = int(g.lc_class.eq("quiet").sum()), int(g.lc_class.eq("systematic_common_mode").sum())
        assert n_cm <= np.floor(share / (1 - share) * n_q + 1e-9), st
    kept = f.lc_class.isin(KEEP_CLS)
    wk = f.restore_weight.where(kept, 0).groupby(f.cov_stratum).transform("sum")
    wp = f.restore_weight.where(f.in_pool, 0).groupby(f.cov_stratum).transform("sum")
    f["pool_weight"] = np.where(f.in_pool, f.restore_weight * wk / wp.replace(0, np.nan), 0.0)
    f[POOL_COLS + ["revetted", "nb_leak_pending", "in_pool", "pool_weight"]].to_csv(POOL_V31, index=False)


def fig_full(f, tr):
    """(a) classes by coverage stratum, (b) kept fraction vs Tmag by pipeline, (c) batch 1 under v2 vs v3 rules."""
    f = f.copy()
    f["kept"] = f.lc_class.isin(KEEP_CLS)
    order = list(CLS_COLORS)
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.2), gridspec_kw={"width_ratios": [1.3, 1, 1]})
    a = ax[0]
    ct = pd.crosstab(f.cov_stratum, f.lc_class).reindex(columns=[c for c in order if c in set(f.lc_class)])
    frac = ct.div(ct.sum(axis=1), axis=0)
    left = np.zeros(len(frac))
    for c in frac.columns:
        a.barh(frac.index, frac[c], left=left, color=CLS_COLORS[c], label=c.replace("_", " "))
        left += frac[c].values
    for k, st in enumerate(frac.index):
        a.text(1.01, k, f"n={ct.loc[st].sum()}", va="center", fontsize=7)
    a.set_xlim(0, 1.15)
    a.set_xlabel("fraction of stars")
    a.set_title(f"(a) classes by coverage (kept = quiet + common mode: {f.kept.sum():,} of {len(f):,})", fontsize=9)
    a.legend(fontsize=6.5, loc="lower center", bbox_to_anchor=(0.5, -0.42), ncol=3)
    a = ax[1]
    bins = [8, 10, 11, 12, 13, 14, 15.01]
    mid = 0.5 * (np.array(bins[:-1]) + np.array(bins[1:]))
    for pl, col in (("qlp", "#e8a33d"), ("spoc", "#2a78b5")):
        g = f[f.pipeline.eq(pl)].groupby(pd.cut(f.Tmag, bins), observed=False).kept
        k, n = g.sum().values, g.size().values
        lo, hi = zip(*[wilson(ki, ni) if ni else (np.nan, np.nan) for ki, ni in zip(k, n)])
        p = np.where(n > 0, k / np.maximum(n, 1), np.nan)
        a.errorbar(mid, p, yerr=[p - np.array(lo), np.array(hi) - p], marker="o", color=col, capsize=2,
                   label=f"{pl.upper()} (n={int(n.sum()):,})")
    a.set_ylim(0, 1)
    a.set_xlabel("Tmag")
    a.set_ylabel("kept fraction (1-sigma Wilson)")
    a.legend(fontsize=7)
    a.set_title("(b) kept fraction vs Tmag, by the star's pipeline", fontsize=9)
    a = ax[2]
    m = tr.pivot(index="v2", columns="v3", values="n").fillna(0).astype(int)
    lab = [c for c in order if c in set(m.index) | set(m.columns)]
    m = m.reindex(index=lab, columns=lab, fill_value=0)
    a.imshow(np.log10(m.values + 1), cmap="Blues")
    for i in range(len(lab)):
        for j in range(len(lab)):
            if m.values[i, j]:
                a.text(j, i, m.values[i, j], ha="center", va="center", fontsize=8,
                       color="w" if m.values[i, j] > 100 else "k")
    short = [c.replace("systematic_common_mode", "sys. CM").replace("periodic_low_amplitude", "PLA")
             .replace("contaminated_neighbour", "contam.") for c in lab]
    a.set_xticks(range(len(lab)), short, fontsize=7, rotation=30)
    a.set_yticks(range(len(lab)), short, fontsize=7)
    a.set_xlabel("v3 (Rae's 2026-12-16 rules)")
    a.set_ylabel("v2")
    a.set_title("(c) batch 1 (1,002 stars): class under v2 vs v3", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / "fig_full.png")
    plt.close(fig)


def fig_pool_cap(f):
    """Kept stars vs the capped pool, per coverage stratum and by class; and the pool's pipeline mix."""
    order = ["quiet", "systematic_common_mode"]
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6), gridspec_kw={"width_ratios": [1.6, 1]})
    a = ax[0]
    st = sorted(f.cov_stratum.unique())
    y = np.arange(len(st))
    for off, sel, lab in ((0.2, f.lc_class.isin(KEEP_CLS), "kept (v3)"), (-0.2, f.in_pool, "pool (capped)")):
        ct = pd.crosstab(f.cov_stratum[sel], f.lc_class[sel]).reindex(index=st, columns=order, fill_value=0)
        left = np.zeros(len(st))
        for c in order:
            a.barh(y + off, ct[c], left=left, height=0.38, color=CLS_COLORS[c], alpha=1 if off < 0 else 0.45,
                   label=f"{c.replace('_', ' ')}, {lab}")
            left += ct[c].values
        for k in range(len(st)):
            a.text(left[k] * 1.05 + 5, y[k] + off, f"{int(left[k]):,}", va="center", fontsize=7)
    a.set_xscale("symlog", linthresh=100)
    a.set_yticks(y, st, fontsize=8)
    a.set_xlabel("stars (symlog)")
    a.legend(fontsize=6.5, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)
    a.set_title("(a) common mode <= 1/3 per stratum (1/2 in CVZ and single-year 200 s): "
                f"{int(f.lc_class.isin(KEEP_CLS).sum()):,} kept -> {int(f.in_pool.sum()):,} in pool", fontsize=9)
    a = ax[1]
    ct = pd.crosstab(f.pipeline[f.in_pool], f.lc_class[f.in_pool]).reindex(columns=order, fill_value=0)
    left = np.zeros(len(ct))
    for c in order:
        a.barh(ct.index.str.upper(), ct[c], left=left, color=CLS_COLORS[c])
        left += ct[c].values
    for k, v in enumerate(left):
        a.text(v + 30, k, f"{int(v):,}", va="center", fontsize=8)
    a.set_xlim(0, left.max() * 1.15)
    a.set_xlabel("stars in pool")
    a.set_title("(b) pool by pipeline", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / "fig_pool_cap.png")
    plt.close(fig)


ROBBY = REPO / "datasets" / "proposed" / "p110_robby_tic_list.csv"


def fig_robby(lst, pool, mix=None):
    """P110 list for Robby: Tmag bins (checked vs not), coverage mix vs the passed stars, sector counts vs the uniform
    draw, and the sky map."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    fig = plt.figure(figsize=(16, 8.6))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.15])
    a = fig.add_subplot(gs[0, 0])
    bins = sorted(lst.tmag_bin.unique(), key=lambda x: float(x.split("-")[0]))
    ck = lst[lst.lc_checked].tmag_bin.value_counts().reindex(bins, fill_value=0)
    un = lst[~lst.lc_checked].tmag_bin.value_counts().reindex(bins, fill_value=0)
    a.bar(bins, ck, color="#2a78b5", label="light curve checked (P102)")
    a.bar(bins, un, bottom=ck, color="#bbbbbb", label="catalogue only (lc_checked False)")
    for k, b in enumerate(bins):
        a.text(k, ck[b] + un[b] + 2, str(ck[b] + un[b]), ha="center", fontsize=8)
    a.axhline(132, color="k", ls=":", lw=1)
    a.set_ylim(0, 145)
    a.set_xlabel("Tmag bin")
    a.set_ylabel("stars")
    a.legend(fontsize=7, loc="lower center")
    a.set_title(f"(a) {len(lst):,} stars by Tmag (dotted: 132 per bin)", fontsize=9)
    if mix is not None:
        a = fig.add_subplot(gs[0, 2])
        sb = ["1", "2-3", "4-12", "13-26", "27+"]
        cols = ["#d9d9d9", "#a6bddb", "#74a9cf", "#2b8cbe", "#045a8d"]
        tb = sorted(mix.tmag_bin.unique(), key=lambda x: float(x.split("-")[0]))
        for j, (dr, off, hatch) in enumerate((("uniform", -0.2, "//"), ("sector_weighted", 0.2, None))):
            t = mix[mix.draw.eq(dr)].pivot_table(index="tmag_bin", columns="sectors", values="n", aggfunc="sum",
                                                fill_value=0).reindex(index=tb, columns=sb, fill_value=0)
            t = t.div(t.sum(axis=1), axis=0)
            left = np.zeros(len(tb))
            for c, col in zip(sb, cols):
                a.barh(np.arange(len(tb)) + off, t[c], left=left, height=0.38, color=col, hatch=hatch,
                       edgecolor="w" if hatch else None, lw=0, label=c if j else None)
                left += t[c].values
        a.set_yticks(np.arange(len(tb)), tb, fontsize=8)
        a.set_xlabel("fraction of the bin's stars")
        a.set_ylabel("Tmag bin")
        a.legend(title="sectors", fontsize=7, title_fontsize=7, loc="lower right", ncol=5, bbox_to_anchor=(1, -0.32))
        a.set_title("(c) sectors per star: hatched = uniform spread draw,\nsolid = list (13+ first, then prop. to sectors)",
                    fontsize=9)
    a = fig.add_subplot(gs[1, :], projection="mollweide")
    lon = np.linspace(-180, 180, 361)
    for bb, ls in ((10, "-"), (-10, "-"), (30, "--"), (-30, "--")):
        g = SkyCoord(l=lon * u.deg, b=np.full_like(lon, bb) * u.deg, frame="galactic").barycentrictrueecliptic
        x = -np.radians(((g.lon.deg + 180) % 360) - 180)
        o = np.argsort(x)
        a.plot(x[o], np.radians(g.lat.deg[o]), color="0.5", lw=0.7, ls=ls)
    for blat in (-78, -54, -30, -6, 6, 30, 54, 78):
        a.plot(np.radians([-180, 180]), np.radians([blat, blat]), color="0.8", lw=0.6)
    c = SkyCoord(lst.ra.values * u.deg, lst.dec.values * u.deg).barycentrictrueecliptic
    x = -np.radians(((c.lon.deg + 180) % 360) - 180)
    sc = a.scatter(x, np.radians(c.lat.deg), c=lst.Tmag, cmap="viridis", s=7, vmin=8, vmax=16)
    fig.colorbar(sc, ax=a, shrink=0.6, pad=0.02, label="Tmag")
    a.grid(alpha=0.2)
    a.set_xticklabels([])
    a.set_title(f"(d) sky map, ecliptic coordinates: {lst.sky_cell.nunique()} of 28 sky cells, {lst.cone.nunique()} cones, "
                f"at most {lst.groupby('cone').size().max()} per cone. Grey lines: ecliptic bands; galactic |b| = 10 (solid), "
                "30 (dashed)", fontsize=9)
    a = fig.add_subplot(gs[0, 1])
    order = ["single_sector", "single_sector_200s", "single_year_multi", "single_year_multi_200s", "multiyear",
             "cvz_multiyear"]
    passed = pool[pool.lc_class.isin(KEEP_CLS)]
    f_list = lst.coverage_group.value_counts(normalize=True).reindex(order, fill_value=0)
    f_pass = passed.cov_stratum.value_counts(normalize=True).reindex(order, fill_value=0)
    y = np.arange(len(order))
    a.barh(y + 0.2, f_pass, height=0.38, color="0.7", label=f"passed P102 checks (n={len(passed):,})")
    a.barh(y - 0.2, f_list, height=0.38, color="#2a78b5", label=f"P110 list (n={len(lst):,})")
    for k, o in enumerate(order):
        a.text(f_list[o] + 0.005, k - 0.2, str(int((lst.coverage_group == o).sum())), va="center", fontsize=7)
    a.set_yticks(y, order, fontsize=8)
    a.set_xlabel("fraction of stars")
    a.legend(fontsize=7)
    a.set_title(f"(b) coverage group (recorded, not targeted); within 500 pc: {lst.within_500pc.mean():.0%}", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / "fig_robby_list.png")
    plt.close(fig)


def fig_robby_balance(lst, v1_ref="a00ce18"):
    """P110 v2: Teff against Tmag before and after balancing, and the expected neighbour light."""
    import io
    import subprocess
    raw = subprocess.run(["git", "show", f"{v1_ref}:datasets/proposed/p110_robby_tic_list.csv"], cwd=REPO, capture_output=True,
                         text=True, check=True).stdout
    teff = pd.concat([pd.read_csv(cat.main_checkout() / "data" / "p102" / f, usecols=["tic", "Teff", "Rad"], low_memory=False)
                      for f in ("parent_catalog.csv.gz", "faint_15_16.csv.gz")]).drop_duplicates("tic")
    v1 = pd.read_csv(io.StringIO(raw)).merge(teff, on="tic", how="left").rename(columns={"Rad": "rad_rsun"})
    fig, axes = plt.subplots(2, 2, figsize=(13, 9.5))
    for a, d, name in ((axes[0, 0], v1, "(a) Old list"), (axes[0, 1], lst, "(b) New list")):
        d = d[d.Teff.notna()]
        big = d.rad_rsun > 4
        for m, c, lab in ((~big, "#257de0", "radius up to 4 Rsun, or unknown"), (big, "#f47230", "radius above 4 Rsun (evolved)")):
            a.plot(d.Teff[m], d.Tmag[m], "o", ms=4.5, mfc=c, mec="w", mew=0.4, label=f"{lab}: {int(m.sum())}")
        for x in (4000, 5000, 6000, 7000):
            a.axvline(x, color="0.85", lw=0.8, zorder=0)
        a.set(xlim=(8600, 2700), ylim=(16.1, 7.9), xlabel="TIC Teff (K)", ylabel="Tmag")
        a.set_title(f"{name}: {len(d)} stars with a Teff ({int((d.Teff > 8600).sum())} hotter ones off the plot)", fontsize=10, loc="left")
        a.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=2, frameon=False)
    bins = sorted(lst.tmag_bin.unique(), key=lambda x: float(x.split("-")[0]))
    teffs = ["<4000", "4000-5000", "5000-6000", "6000-7000", ">7000"]
    a = axes[1, 0]
    t = pd.crosstab(lst.tmag_bin, lst.teff_bin).reindex(index=bins, columns=teffs, fill_value=0)
    a.imshow(t.values, cmap="Blues", vmin=0, vmax=60, aspect="auto")
    for i in range(len(bins)):
        for j in range(len(teffs)):
            a.text(j, i, t.values[i, j], ha="center", va="center", fontsize=9)
    a.set_xticks(range(len(teffs)), teffs)
    a.set_yticks(range(len(bins)), bins)
    a.set(xlabel="TIC Teff (K)", ylabel="Tmag bin")
    a.set_title("(c) New list: stars per bin", fontsize=10, loc="left")
    a = axes[1, 1]
    labs, cols = ["< 5%", "5-20%", "20-50%", "> 50%"], ["#dce9fa", "#93c0f2", "#257de0", "#0b3f7d"]
    f = pd.crosstab(lst.tmag_bin, pd.cut(lst.neighbour_light, [0, 0.05, 0.2, 0.5, 1.01], labels=labs, right=False)).reindex(bins)
    f = f.div(f.sum(axis=1), axis=0)
    left = np.zeros(len(bins))
    for lab, c in zip(labs, cols):
        a.barh(bins, f[lab], left=left, color=c, edgecolor="w", height=0.78, label=lab)
        for i, v in enumerate(f[lab]):
            if v >= 0.08:
                a.text(left[i] + v / 2, i, f"{v:.0%}", ha="center", va="center", fontsize=8, color="w" if c in cols[2:] else "k")
        left += f[lab].values
    a.invert_yaxis()
    a.set(xlim=(0, 1), xlabel="fraction of the bin's stars", ylabel="Tmag bin")
    a.set_title("(d) New list: expected neighbour light in a 3 x 3 px aperture", fontsize=10, loc="left")
    a.legend(fontsize=8, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.11), frameon=False)
    fig.tight_layout()
    fig.savefig(FIG / "fig_robby_balance.png", dpi=120)
    plt.close(fig)


def main(skip_lc: bool = False):
    if (D / "pilot_classes.csv").exists():
        export_tables()
    parent, cand, cones, cc, pil, draw = load()
    sys.path.insert(0, str(REPO / "tools" / "quiet_stars"))
    from pilot import resolve_root
    root = resolve_root(None)
    fig_calibration()
    fig_sizing()
    fig_funnel(parent, cand, cones, pil)
    fig_coverage(parent, cand, cones, cc, draw)
    fig_sky_cells(cones)
    fig_sky(cand, pil)
    if (DAT / "batch1_classes.csv").exists():
        b1 = pd.read_csv(DAT / "batch1_classes.csv")
        fig_batch1(pil, b1)
        fig_batch1_noise(b1, pd.read_csv(DAT / "batch1_noise_sharing.csv"))
    if (cat.main_checkout() / "data" / "p102" / "bulk_checks" / "classes_all_v3.csv").exists():
        export_full()
    if (cat.main_checkout() / "data" / "p102" / "bulk_checks" / "classes_all_v3_1.csv").exists():
        export_v31()
    if POOL_OUT.exists():
        pool = pd.read_csv(POOL_V31 if POOL_V31.exists() else POOL_OUT)
        fig_full(pool, pd.read_csv(DAT / "batch1_v2_to_v3.csv"))
        fig_pool_cap(pool)
        if ROBBY.exists():
            fig_robby(pd.read_csv(ROBBY), pool, pd.read_csv(DAT / "p110_sector_mix.csv"))
            fig_robby_balance(pd.read_csv(ROBBY))
    if (DAT / "pipeline_per_star.csv").exists():
        fig_pipeline(pd.read_csv(DAT / "pipeline_per_star.csv"))
    if (DAT / "nb_leak_test.csv").exists():
        lk = pd.read_csv(DAT / "nb_leak_test.csv", dtype={"nb_id": str})
        fig_nb_leak(lk)
        if not skip_lc:
            fig_nb_gallery(lk)
    if pil is not None:
        fig_noise_level(pil, cand)
        if not skip_lc:  # these read the pilot light curves on the drive
            fig_examples(pil, root)
            stacked_periodograms(pil, root)
        fig_stacked(dict(np.load(DAT / "stacked_periodograms.npz")))
    print("figures written")


if __name__ == "__main__":
    main(skip_lc="--skip-lc" in sys.argv)
