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
    if pil is not None:
        fig_noise_level(pil, cand)
        if not skip_lc:  # these read the pilot light curves on the drive
            fig_examples(pil, root)
            stacked_periodograms(pil, root)
        fig_stacked(dict(np.load(DAT / "stacked_periodograms.npz")))
    print("figures written")


if __name__ == "__main__":
    main(skip_lc="--skip-lc" in sys.argv)
