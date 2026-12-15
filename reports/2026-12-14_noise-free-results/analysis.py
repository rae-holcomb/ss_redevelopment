"""P77 full-run analysis: tables and figures from runs/p77_full/per_run.csv. ~2 min.

    nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-14_noise-free-results/analysis.py [runs/p77_full]

Step 1 writes data/per_run_slim.csv.gz (the columns the figures need). Step 2 re-simulates a handful of example stars
(data/examples.npz). Step 3 draws every figure from those two files, so the notebook can redraw them without the run.
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "claude_files"), str(ROOT / "reports" / "2026-12-14_noise-free-build")]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

FIG, DATA = HERE / "figures", HERE / "data"
SLIM, EXAMPLES = DATA / "per_run_slim.csv.gz", DATA / "examples.npz"
METHODS = ["acf_fft", "acf_fft_highpass", "acf_fft_short", "lombscargle", "lombscargle_short", "pairwise_histogram", "wavelet"]
OUTCOMES = ["correct", "diffrot", "half", "double", "wrong", "none"]
COLORS = {"correct": "#2a6f97", "diffrot": "#61a5c2", "half": "#e9c46a", "double": "#f4a261", "wrong": "#c2571a", "none": "#9a9a9a"}
PCOL = {0.3: "#264653", 1.0: "#2a9d8f", 5.0: "#8ab17d", 15.0: "#e9c46a", 40.0: "#e76f51"}
GOOD = ("correct", "diffrot")
KEEP = (["sim_id", "model", "setting", "period", "seed", "decay_rot", "shear", "incl_deg", "spots_at_once", "minlat_deg",
         "maxlat_deg", "stage", "view", "view_name", "noise", "limb_darkening", "detrend", "p_visible", "p_visible_lo",
         "p_visible_hi", "covering_pct", "amplitude", "reach", "final_period", "decline_gates", "outcome_eq",
         "outcome_visible", "harmonic", "err_eq_pct", "err_visible_pct", "err_range_pct", "oracle_passed",
         "oracle_failed_gates", "ls_top10_spp1", "ls_top10_spp5", "ls_power_rank_spp1", "ls_power_rank_spp5",
         "ls_power_P_spp1", "ls_power_P_spp5"] + [f"hit_{m}" for m in METHODS] + [f"rank_{m}" for m in METHODS]
        + [f"drift_{n}" for n in range(1, 9)])
GATE_NAMES = {"half_lag_consistency": "half-lag check", "frac_vertex_tol": "peak-position check",
              "mean_height_snr": "mean peak height / noise", "frac_positive_heights": "fraction of positive peaks",
              "n_peaks": "number of peaks", "few_peaks_height": "few-peaks height"}
# Example stars for the gallery and the failure figure: (sim_id, stage, view, label)
B_PATTERNS = ["one_spot", "two_opposite", "two_at_90", "three_even", "six_even", "polar", "two_latitudes_shear",
              "one_long_many_short", "one_dying", "same_longitude"]


def ok(s):
    return s.isin(GOOD)


def load():
    return pd.read_csv(SLIM, low_memory=False)


# ---------------------------------------------------------------- step 1 and 2: data

def make_slim(run_dir: Path):
    d = pd.read_csv(run_dir / "per_run.csv", low_memory=False)
    d[KEEP].to_csv(SLIM, index=False, float_format="%.6g")
    return d[KEEP]


def pick_failures(d):
    """One representative failing star per kind of failure (first by seed, so the choice is not cherry-picked)."""
    A = d[d.stage == "A"].sort_values("sim_id")
    pick = {
        "spots live 1 rotation (declined)": A[(A.setting == "decay_rot=1") & (A.period == 5) & (A.outcome_visible == "none")],
        "40 d standard star (declined)": A[(A.setting == "standard") & (A.period == 40) & (A.outcome_visible == "none")],
        "inclination 10 deg (declined)": A[(A.setting == "incl_deg=10") & (A.period == 5) & (A.outcome_visible == "none")],
        "strong shear 0.6 (declined)": A[(A.setting == "shear=0.6") & (A.period == 15) & (A.outcome_visible == "none")],
        "three even spots (P/3)": d[(d.stage == "B") & (d.setting == "three_even") & (d.outcome_visible == "wrong")],
        "many small spots, 40 d (declined)": d[(d.stage == "G") & (d.setting == "many_small") & (d.period == 40)
                                                & (d.outcome_visible == "none")],
    }
    return {k: v.iloc[0] for k, v in pick.items() if len(v)}


def lc_and_diagnostics(row):
    """Re-simulate one run: time, flux, ACF, LS periodogram (all as in the experiment)."""
    import run_noise_free as rnf
    star = next(s for s in rnf.build_design() if s["sim_id"] == row["sim_id"])
    run = next(r for r in star["runs"] if r["stage"] == row["stage"] and r["view"] == row["view"])
    time, valid, orbits, spots, incl = rnf.simulate(star)
    t, f = rnf.observe(star, run, time, valid, orbits, spots, incl)
    lags, acf = rnf.compute_acf(t, f)
    g = rnf.guess_lombscargle(t, f, lags, acf, n_guesses=1)
    per, pw = g[0].info["periodogram"] if g else (np.array([1.0]), np.array([0.0]))
    P = star["period"]
    m = np.isfinite(f)
    t0 = t[m][0] if star["setting"] != "one_dying" else 0.4 * t[m][-1] - 6 * P  # that spot peaks at 0.4 x span
    keep = (t <= t0 + 12 * P) & (t >= t0)  # only what the figures draw, to keep the file small
    k, j = lags <= 10 * P, (per >= 0.2 * P) & (per <= 5 * P)
    f32 = np.float32
    return dict(t=t[keep].astype(f32), f=f[keep].astype(f32), lags=lags[k].astype(f32), acf=acf[k].astype(f32),
                per=per[j].astype(f32), pw=pw[j].astype(f32))


def make_examples(d):
    rows = {f"B:{p}": d[(d.stage == "B") & (d.setting == p) & (d.period == 5)].sort_values("sim_id").iloc[0]
            for p in B_PATTERNS}
    rows.update({f"F:{k}": v for k, v in pick_failures(d).items()})
    out = {}
    for key, row in rows.items():
        for name, arr in lc_and_diagnostics(row).items():
            out[f"{key}|{name}"] = arr
        out[f"{key}|meta"] = np.array([row["sim_id"], row["period"], row["p_visible"], row["final_period"]
                                       if pd.notna(row["final_period"]) else np.nan, row["outcome_visible"],
                                       row["stage"], row["view"]], dtype=object)
    np.savez_compressed(EXAMPLES, **out, allow_pickle=True)


# ---------------------------------------------------------------- step 3: figures

def knob_of(setting):
    return "standard" if setting == "standard" else setting.split("=")[0]


def knob_value(row):
    s = row["setting"]
    return "standard" if s == "standard" else s.split("=")[1]


def fig_outcomes(d):
    """Overview: outcome mix per stage and period."""
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.2), gridspec_kw=dict(width_ratios=[1, 1.3]))
    tab = pd.crosstab(d.stage, d.outcome_visible, normalize="index").reindex(columns=OUTCOMES, fill_value=0)
    n = d.stage.value_counts()
    bottom = np.zeros(len(tab))
    for o in OUTCOMES:
        axes[0].barh(range(len(tab)), tab[o], left=bottom, color=COLORS[o], label=o)
        bottom += tab[o].values
    axes[0].set_yticks(range(len(tab)), [f"{s} (n={n[s]})" for s in tab.index])
    axes[0].invert_yaxis()
    axes[0].set_xlabel("fraction of runs")
    axes[0].set_title("outcome against the visible-spot period, by stage")
    axes[0].legend(ncol=6, fontsize=8, loc="lower center", bbox_to_anchor=(0.5, -0.32))
    full = d[d.stage.isin(["A", "G"]) | ((d.stage == "C") & False)]
    tab = pd.crosstab([full.stage, full.period], full.outcome_visible, normalize="index").reindex(columns=OUTCOMES, fill_value=0)
    bottom = np.zeros(len(tab))
    for o in OUTCOMES:
        axes[1].bar(range(len(tab)), tab[o], bottom=bottom, color=COLORS[o])
        bottom += tab[o].values
    axes[1].set_xticks(range(len(tab)), [f"{s}\n{p:g} d" for s, p in tab.index], fontsize=8)
    axes[1].set_title("stages A (all knobs pooled) and G (M-dwarf-like), full year, by period")
    fig.tight_layout()
    fig.savefig(FIG / "fig_outcomes.png", dpi=110)


def fig_declines(d):
    """Why stars are declined: the true period is almost always proposed, but the pipeline's checks reject it."""
    dec = d[d.stage.isin(["A", "D", "G"]) & (d.outcome_visible == "none")]
    proposed = dec[[f"hit_{m}" for m in METHODS]].apply(ok).any(axis=1)
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.6), gridspec_kw=dict(width_ratios=[1.25, 1]))
    gates = dec.decline_gates.fillna("").str.split(";").explode()
    oracle = dec.oracle_failed_gates.fillna("").str.split(";").explode()
    names = list(GATE_NAMES)
    y = np.arange(len(names))
    axes[0].barh(y - 0.2, [100 * (gates == g).sum() / len(dec) for g in names], 0.4, color="#c2571a",
                 label="(a) the pipeline's own candidates: check failed by any of\n     the 3 best-fitting candidate periods")
    axes[0].barh(y + 0.2, [100 * (oracle == g).sum() / len(dec) for g in names], 0.4, color="#2a6f97",
                 label="(b) a test fit given only the true period as its\n     starting point: check failed by that fit")
    axes[0].set_yticks(y, [GATE_NAMES[g] for g in names])
    axes[0].invert_yaxis()
    axes[0].set_xlabel("% of declined runs in which the check failed (a run can fail several)")
    axes[0].legend(fontsize=8, loc="lower right")
    axes[0].set_title(f"Which checks reject the {len(dec)} declined runs (stages A, D, G)\n"
                      f"true period among the candidates: {100 * proposed.mean():.0f}%;  "
                      f"test fit at the true period passes all checks: {100 * dec.oracle_passed.mean():.0f}%", fontsize=10)
    A = d[(d.stage == "A") & (d.period >= 5) & d.setting.str.match(r"(standard|decay_rot)")]
    g = A.groupby("decay_rot")
    both = g.decline_gates.apply(lambda v: (v.fillna("").str.contains("half_lag") & v.fillna("").str.contains("vertex")).mean())
    axes[1].plot(g.size().index, 100 * g.outcome_visible.apply(lambda v: ok(v).mean()), "s-", color="#2a6f97",
                 label="period recovered")
    axes[1].plot(g.size().index, 100 * g.outcome_visible.apply(lambda v: (v == "none").mean()), "o-", color="#c2571a",
                 label=f"declined ({100 * both.sum() / g.outcome_visible.apply(lambda v: (v == 'none').mean()).sum():.0f}% of these\n"
                       "fail both the half-lag and peak-position checks)")
    axes[1].set_xscale("log")
    axes[1].set_xticks([0.5, 1, 2, 3, 5, 10], ["0.5", "1", "2", "3", "5", "10"])
    axes[1].set_xlabel("spot decay time (in rotations)")
    axes[1].set_ylabel("% of runs (60 per point)")
    axes[1].legend(fontsize=8)
    axes[1].set_title("Stage A, P = 5, 15, 40 d: outcome against spot lifetime", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / "fig_declines.png", dpi=110)


def fig_drift(d):
    """Plan figure 1: how far ACF peak n sits from n x P_visible, by decay time and by shear."""
    A = d[(d.stage == "A") & (d.period >= 5)]
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.8), sharey=True)
    n = np.arange(1, 9)
    for ax, key, subset, cmap, unit in ((axes[0], "decay_rot", A.setting.str.match(r"(standard|decay_rot)"), plt.cm.viridis,
                                         " rotations"),
                                        (axes[1], "shear", A.setting.str.match(r"(standard|shear)"), plt.cm.plasma, "")):
        sub = A[subset]
        vals = sorted(sub[key].unique())
        for i, v in enumerate(vals):
            s = sub[sub[key] == v]
            med = [np.nanmedian(np.abs(s[f"drift_{k}"] / s.p_visible)) * 100 for k in n]
            ax.plot(n, med, "o-", color=cmap(i / max(1, len(vals) - 1) * 0.9),
                    label=f"{'decay' if key == 'decay_rot' else 'shear'} {v:g}{unit}")
        ax.plot(n, 5 * np.sqrt(n), "k--", lw=1, label="peak-position check tolerance, 5% x sqrt(n)")
        ax.axhline(22.5, color="k", ls=":", lw=1, label="no peak to find: median of a random\nposition in the +/-45% search window")
        ax.set_yscale("log")
        ax.set_xlabel("ACF peak number n (peak n is expected at a lag of n x P)")
        ax.legend(fontsize=7, loc="lower right")
    axes[0].set_ylabel("how far peak n is from n x P\n(median over stars, % of one rotation)")
    axes[0].set_title("by spot decay time (shear 0.1)", fontsize=10)
    axes[1].set_title("by shear (decay 5 rotations)", fontsize=10)
    fig.suptitle("ACF peak drift, stage A stars at P = 5, 15 and 40 d (P = the visible-spot period)", y=1.0)
    fig.tight_layout()
    fig.savefig(FIG / "fig_drift.png", dpi=110, bbox_inches="tight")


def _setting_label(s):
    return "standard" if "=" not in s else s.split("=")[1]


def _setting_key(v):
    return (v == "standard", float(re.match(r"-?[\d.]+", v).group()) if v != "standard" else 0)


def fig_errors(d):
    """Plan figure 2: period error of the successful runs against each stage A knob."""
    A = d[(d.stage == "A") & ok(d.outcome_visible)].copy()
    A["knob"] = A.setting.map(knob_of)
    knobs = [("decay_rot", "spot decay time (rotations), P = 5-40 d"), ("decay_days", "spot decay time (days), P = 0.3 and 1 d"),
             ("shear", "shear"), ("incl_deg", "inclination (deg)"), ("spots_at_once", "spots present at once"),
             ("lat_band", "latitude band (deg)")]
    fig, axes = plt.subplots(2, 3, figsize=(17, 9.5), sharey=True)
    for ax, (knob, title) in zip(axes.flat, knobs):
        sub = A[(A.knob == knob) | (A.knob == "standard")]
        sub = sub[sub.period > 1] if knob == "decay_rot" else sub[sub.period <= 1] if knob == "decay_days" else sub
        labels = sorted(sub.setting.map(_setting_label).unique(), key=_setting_key)
        periods = sorted(sub.period.unique())
        for j, lab in enumerate(labels):
            for k, P in enumerate(periods):
                s = sub[(sub.setting.map(_setting_label) == lab) & (sub.period == P)]
                if s.empty:
                    continue
                x = j + (k - (len(periods) - 1) / 2) * 0.16
                lo = np.median(100 * (s.p_visible_lo / s.p_visible - 1))
                hi = np.median(100 * (s.p_visible_hi / s.p_visible - 1))
                ax.add_patch(plt.Rectangle((x - 0.07, lo), 0.14, hi - lo, color="#d9d9d9", zorder=1))
                q16, q50, q84 = np.percentile(s.err_visible_pct, [16, 50, 84])
                ax.plot([x, x], [q16, q84], color=PCOL[P], lw=2, zorder=3)
                ax.plot(x, q50, "o", color=PCOL[P], ms=5, zorder=4)
                ax.plot(x, np.median(s.err_eq_pct), "D", mfc="none", mec="#555555", ms=4, zorder=4)
        ax.axhline(0, color="k", lw=0.6)
        ax.axhspan(-10, 10, color="#2a6f97", alpha=0.06, zorder=0)
        ax.set_xticks(range(len(labels)), labels, fontsize=9)
        ax.set_title(title, fontsize=10)
        ax.set_ylim(-14, 14)
    for ax in axes[:, 0]:
        ax.set_ylabel("period error, % (answer / true period - 1)")
    handles = [plt.Line2D([], [], marker="o", color=c, lw=2, label=f"{P:g} d") for P, c in PCOL.items()]
    handles += [plt.Line2D([], [], marker="D", ls="", mfc="none", mec="#555555", label="median error vs the equatorial period"),
                plt.Rectangle((0, 0), 1, 1, color="#d9d9d9", label="spread of the spots' own periods (90% range)"),
                plt.Rectangle((0, 0), 1, 1, color="#2a6f97", alpha=0.15, label="+/-10%: counts as correct")]
    fig.legend(handles=handles, loc="lower center", ncol=8, fontsize=9, bbox_to_anchor=(0.5, -0.02))
    fig.suptitle("Stage A, successful runs only. Dot = median error against the visible-spot period; coloured bar = middle "
                 "68% of runs (16th-84th percentile)", y=1.0)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(FIG / "fig_errors_by_knob.png", dpi=100, bbox_inches="tight")


def precision_table(d):
    """Spread of the period error against spot lifetime in rotations (stage A, standard star with only the lifetime changed)."""
    A = d[(d.stage == "A") & ok(d.outcome_visible) & d.setting.str.match(r"(standard|decay_)")]
    rows = []
    rng = np.random.default_rng(0)
    for (P, rot), s in A.groupby(["period", "decay_rot"]):
        e = s.err_visible_pct.to_numpy()
        n_all = ((d.stage == "A") & (d.period == P) & d.setting.str.match(r"(standard|decay_)")
                 & np.isclose(d.decay_rot, rot)).sum()
        sig = 1.4826 * np.median(np.abs(e - np.median(e)))
        boot = [1.4826 * np.median(np.abs(b - np.median(b))) for b in (rng.choice(e, len(e)) for _ in range(500))] \
            if len(e) >= 3 else [np.nan]
        rows.append(dict(period=P, decay_rotations=rot, decay_days=P * rot, n_runs=n_all, n_recovered=len(e),
                         median_error_pct=np.median(e), sigma_mad_pct=sig, sigma_lo=np.percentile(boot, 16),
                         sigma_hi=np.percentile(boot, 84)))
    t = pd.DataFrame(rows)
    t.round(3).to_csv(DATA / "precision_vs_lifetime.csv", index=False)
    return t


def fig_precision(d):
    """Spread of the period error against spot lifetime in rotations, and against the number of rotations observed."""
    t = precision_table(d)
    t["n_rotations"] = 356.0 / t.period  # rotations in the year of data
    t = t[t.n_recovered >= 5]
    fig, axes = plt.subplots(1, 2, figsize=(14, 5), sharey=True)
    yerr = lambda s: [(s.sigma_mad_pct - s.sigma_lo).clip(0), (s.sigma_hi - s.sigma_mad_pct).clip(0)]  # noqa: E731
    for P, s in t.groupby("period"):
        axes[0].errorbar(s.decay_rotations, s.sigma_mad_pct, yerr=yerr(s), fmt="o-", color=PCOL[P], capsize=3, label=f"P = {P:g} d")
    for i, rot in enumerate((2.0, 3.0, 5.0, 10.0)):
        s = t[np.isclose(t.decay_rotations, rot)].sort_values("n_rotations")
        axes[1].errorbar(s.n_rotations, s.sigma_mad_pct, yerr=yerr(s), fmt="s-", color=plt.cm.viridis(0.15 + 0.23 * i),
                         capsize=3, label=f"spots decay in {rot:g} rotations")
        for _, r in s.iterrows():
            axes[1].annotate(f"{r.period:g} d", (r.n_rotations, r.sigma_mad_pct), fontsize=7, xytext=(4, 3),
                             textcoords="offset points", color="#555")
    for ax, xlabel in ((axes[0], "spot decay time, in rotations (decay time / P)"),
                       (axes[1], "rotations in the year of data (356 d / P)")):
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel(xlabel)
        ax.grid(alpha=0.3, which="both")
        ax.legend(fontsize=8)
    axes[0].set_ylabel("spread of the period error, sigma_MAD (%)")
    axes[0].set_title("(a) at each period, longer-lived spots give a smaller spread", fontsize=10)
    axes[1].set_title("(b) at a fixed lifetime in rotations, more rotations observed give a smaller spread", fontsize=10)
    fig.suptitle("Precision of a single period measurement (stage A, recovered runs; points with >= 5 runs; "
                 "bars: 68% bootstrap interval)", y=1.0)
    fig.tight_layout()
    fig.savefig(FIG / "fig_precision.png", dpi=110, bbox_inches="tight")


def fig_methods(d):
    """Plan figure 3: how often each method proposes the visible-spot period (any rank), by knob setting and period."""
    A = d[d.stage == "A"]
    order = sorted(A.setting.unique(), key=lambda s: (knob_of(s), s))
    fig, axes = plt.subplots(1, 2, figsize=(16, 7.5), gridspec_kw=dict(width_ratios=[1.4, 1]))
    m = np.array([[100 * ok(A[A.setting == s][f"hit_{k}"]).mean() for k in METHODS] for s in order])
    im = axes[0].imshow(m, cmap="viridis", vmin=0, vmax=100, aspect="auto")
    for (i, j), v in np.ndenumerate(m):
        axes[0].text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=7, color="w" if v < 60 else "k")
    axes[0].set_xticks(range(len(METHODS)), METHODS, rotation=30, ha="right", fontsize=8)
    axes[0].set_yticks(range(len(order)), order, fontsize=8)
    axes[0].set_title("stage A, all periods pooled: % of runs where the method proposes it")
    D = d[d.stage.isin(["A", "D"])]
    bins = pd.cut(D.period, [0, 0.7, 3, 10, 25, 90], labels=["<0.7", "0.7-3", "3-10", "10-25", "25-90"])
    m2 = np.array([[100 * ok(D[bins == b][f"hit_{k}"]).mean() for k in METHODS] + [100 * ok(D[bins == b].outcome_visible).mean()]
                   for b in bins.cat.categories])
    axes[1].imshow(m2, cmap="viridis", vmin=0, vmax=100, aspect="auto")
    for (i, j), v in np.ndenumerate(m2):
        axes[1].text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=8, color="w" if v < 60 else "k")
    axes[1].set_xticks(range(len(METHODS) + 1), METHODS + ["FINAL answer"], rotation=30, ha="right", fontsize=8)
    axes[1].set_yticks(range(5), [f"{b} d" for b in bins.cat.categories])
    axes[1].set_title("stages A + D by period: methods, and the final answer")
    fig.colorbar(im, ax=axes, shrink=0.6, label="%")
    fig.savefig(FIG / "fig_methods.png", dpi=100, bbox_inches="tight")


def _panel_row(axes, ex, key, title):
    t, f = ex[f"{key}|t"], ex[f"{key}|f"]
    sim_id, P, pvis, pfin, outcome, stage, view = ex[f"{key}|meta"]
    P, pvis, pfin = float(P), float(pvis), float(pfin)
    m = np.isfinite(f)
    sel = m
    axes[0].plot(t[sel], 1e3 * f[sel], "-", lw=0.7, color="#2a6f97")
    axes[0].set_title(title, fontsize=9, loc="left")
    axes[0].set_ylabel("ppt", fontsize=8)
    lags, acf = ex[f"{key}|lags"], ex[f"{key}|acf"]
    k = lags <= 10 * P
    axes[1].plot(lags[k], acf[k], color="k", lw=0.8)
    for n in range(1, 11):
        axes[1].axvline(n * pvis, color="#2a6f97", lw=0.5, alpha=0.6)
    if np.isfinite(pfin):
        axes[1].axvline(pfin, color="#c2571a", lw=1.5, ls="--")
    axes[1].set_title(f"ACF; blue = n x P_vis, orange = answer ({outcome})", fontsize=8)
    per, pw = ex[f"{key}|per"], ex[f"{key}|pw"]
    axes[2].plot(per, pw, color="k", lw=0.8)
    axes[2].set_xscale("log")
    axes[2].axvline(pvis, color="#2a6f97")
    if np.isfinite(pfin):
        axes[2].axvline(pfin, color="#c2571a", ls="--")
    axes[2].set_title("Lomb-Scargle", fontsize=8)
    for a in axes:
        a.tick_params(labelsize=7)


def fig_gallery(ex):
    """Plan figure 4: stage B gallery at P = 5 d (light curve, ACF, periodogram for every pattern)."""
    fig, axes = plt.subplots(len(B_PATTERNS), 3, figsize=(16, 2.1 * len(B_PATTERNS)),
                             gridspec_kw=dict(width_ratios=[2.2, 1.6, 1]))
    for row, p in zip(axes, B_PATTERNS):
        meta = ex[f"B:{p}|meta"]
        _panel_row(row, ex, f"B:{p}", f"{p}  (P = {float(meta[1]):g} d)")
    fig.tight_layout()
    fig.savefig(FIG / "fig_gallery_B.png", dpi=90)


def fig_reach(d):
    """Plan figure 5: success against ACF reach / P and decay time / P."""
    x = d[d.stage.isin(["A", "C"]) & (d.period > 1)].copy()
    x["reach_rot"] = x.reach / x.period
    rb = [0, 1.5, 2.5, 3.5, 5, 8, 15, 40, 400]
    db = [0, 0.75, 1.5, 2.5, 4, 7.5, 15]
    x["rb"], x["db"] = pd.cut(x.reach_rot, rb), pd.cut(x.decay_rot, db)
    g = x.groupby(["db", "rb"], observed=False)
    succ = g.outcome_visible.apply(lambda v: 100 * ok(v).mean() if len(v) else np.nan).unstack()
    cnt = g.size().unstack()
    fig, ax = plt.subplots(figsize=(10, 5))
    im = ax.imshow(succ.values, origin="lower", cmap="viridis", vmin=0, vmax=100, aspect="auto")
    for (i, j), v in np.ndenumerate(succ.values):
        if cnt.values[i, j] >= 5:
            ax.text(j, i, f"{v:.0f}\nn={cnt.values[i, j]}", ha="center", va="center", fontsize=7, color="w" if v < 60 else "k")
    ax.set_xticks(range(len(rb) - 1), [f"{a:g}-{b:g}" for a, b in zip(rb[:-1], rb[1:])])
    ax.set_yticks(range(len(db) - 1), [f"{a:g}-{b:g}" for a, b in zip(db[:-1], db[1:])])
    ax.set_xlabel("ACF reach / P (rotations the ACF can see)")
    ax.set_ylabel("spot decay time / P (rotations)")
    ax.set_title("success (%), stages A and C at P = 5, 15, 40 d (cells with n >= 5)")
    fig.colorbar(im, label="% success")
    fig.tight_layout()
    fig.savefig(FIG / "fig_reach_lifetime.png", dpi=110)


def fig_coverage(d):
    """Plan figure 6: reported against true period for each coverage pattern, with alias lines."""
    C = d[(d.stage == "C") & d.view.str.startswith("sectors") & (d.decay_rot >= 5)]  # long-lived spots only
    views = list(dict.fromkeys(C.view_name))
    fig, axes = plt.subplots(3, 3, figsize=(15, 12), sharex=True, sharey=True)
    xs = np.logspace(np.log10(0.2), np.log10(100), 50)
    for ax, v in zip(axes.flat, views):
        s = C[C.view_name == v]
        for r, ls in ((1, "-"), (0.5, ":"), (2, ":")):
            ax.plot(xs, r * xs, color="k", lw=0.6, ls=ls)
        ax.axhline(13.7, color="#c2571a", lw=0.6, ls="--")
        good = s[s.final_period.notna()]
        ax.scatter(good.p_visible * np.exp(np.random.default_rng(0).normal(0, 0.03, len(good))), good.final_period, s=8,
                   c=[COLORS[o] for o in good.outcome_visible])
        dec = s.groupby("period").outcome_visible.apply(lambda q: (q == "none").mean())
        for P, frac in dec.items():
            ax.text(P, 0.25, f"{100 * frac:.0f}%", ha="center", fontsize=7, color="#555")
        ax.set_title(f"{v}", fontsize=9)
        ax.set_xscale("log")
        ax.set_yscale("log")
    axes.flat[-1].axis("off")
    axes.flat[-1].text(0.05, 0.5, "black: answer = P, P/2, 2P\norange dashed: 13.7 d orbit\n"
                       "numbers at bottom: % declined\ncolour = outcome (blue correct,\norange wrong, yellow half)",
                       transform=axes.flat[-1].transAxes, fontsize=10)
    for ax in axes[:, 0]:
        ax.set_ylabel("reported period (d)")
    for ax in axes[2]:
        ax.set_xlabel("visible-spot period (d)")
    fig.suptitle("Stage C: real TESS sector patterns, stage A stars whose spots live >= 5 rotations", y=1.0)
    fig.tight_layout()
    fig.savefig(FIG / "fig_coverage.png", dpi=100, bbox_inches="tight")


def fig_ls_grid(d):
    """Plan figure 7: LS coarse grid against 5x finer grid."""
    x = d[d.stage.isin(["A", "D"])].copy()
    bins = pd.cut(x.period, [0, 3, 10, 25, 90], labels=["<3", "3-10", "10-25", "25-90"])
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.2))
    w = 0.38
    for k, (col, lab, c) in enumerate((("ls_top10_spp1", "current grid", "#9a9a9a"), ("ls_top10_spp5", "5x finer", "#2a6f97"))):
        axes[0].bar(np.arange(4) + (k - 0.5) * w, [100 * ok(x[bins == b][col]).mean() for b in bins.cat.categories], w,
                    color=c, label=lab)
        r1 = col.replace("top10", "power_rank")
        axes[1].bar(np.arange(4) + (k - 0.5) * w, [100 * (x[bins == b][r1] == 1).mean() for b in bins.cat.categories], w,
                    color=c, label=lab)
    for a, t in ((axes[0], "true period among LS's 10 candidates (%)"), (axes[1], "true period is the highest LS peak (%)")):
        a.set_xticks(range(4), [f"{b} d" for b in bins.cat.categories])
        a.set_title(t, fontsize=10)
        a.legend(fontsize=8)
    ratio = (x.ls_power_P_spp5 / x.ls_power_P_spp1).dropna()
    axes[2].hist(np.clip(ratio, 1, 3), bins=40, color="#2a6f97")
    axes[2].set_xlabel("peak power at P: fine grid / current grid (clipped at 3)")
    axes[2].set_title(f"median gain {np.median(ratio):.2f}x; stages A + D", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / "fig_ls_grid.png", dpi=110)


def fig_failures(ex):
    """Plan figure 8: example light curves of each kind of failure."""
    keys = [k[:-5] for k in ex.files if k.startswith("F:") and k.endswith("|meta")]
    fig, axes = plt.subplots(len(keys), 3, figsize=(16, 2.3 * len(keys)), gridspec_kw=dict(width_ratios=[2.2, 1.6, 1]))
    for row, key in zip(axes, keys):
        meta = ex[f"{key}|meta"]
        _panel_row(row, ex, key, f"{key[2:]}: {meta[0]}, P_vis = {float(meta[2]):.3g} d")
    fig.tight_layout()
    fig.savefig(FIG / "fig_failures.png", dpi=90)


def fig_detrend_noise_ld(d):
    """Stages F, E and 0: trend removal at 15 and 40 d, white noise, limb darkening."""
    fig, axes = plt.subplots(1, 3, figsize=(17, 4.3))
    A = d[d.stage == "A"].set_index("sim_id").outcome_visible
    F = d[d.stage == "F"].copy()
    F["before"] = F.sim_id.map(A)
    for k, P in enumerate((15.0, 40.0)):
        s = F[F.period == P]
        for j, (lab, col) in enumerate((("as is", "before"), ("cubic removed", "outcome_visible"))):
            frac = s[col].value_counts(normalize=True).reindex(OUTCOMES, fill_value=0)
            x = k * 2.6 + j
            bottom = 0
            for o in OUTCOMES:
                axes[0].bar(x, frac[o], bottom=bottom, color=COLORS[o], label=o if (k, j) == (0, 0) else None)
                bottom += frac[o]
            axes[0].text(x, 1.02, f"{P:g} d\n{lab}", ha="center", fontsize=8)
    axes[0].set_xticks([])
    axes[0].set_ylim(0, 1.15)
    axes[0].legend(fontsize=7, ncol=3, loc="lower center", bbox_to_anchor=(0.5, -0.25))
    axes[0].set_title("stage F: removing a cubic trend (same stars)", fontsize=10)
    E = d[d.stage == "E"]
    for P in sorted(E.period.unique()):
        s = E[E.period == P]
        base = d[(d.stage == "A") & d.sim_id.isin(s.sim_id)]
        xs = [0] + list(sorted(s.noise.unique()))
        ys = [100 * ok(base.outcome_visible).mean()] + [100 * ok(s[s.noise == n].outcome_visible).mean() for n in xs[1:]]
        axes[1].plot(range(len(xs)), ys, "o-", color=PCOL[P], label=f"{P:g} d")
    axes[1].set_xticks(range(4), ["none", "0.01", "0.1", "0.5"])
    axes[1].set_xlabel("white noise per 30-min point / peak-to-peak signal")
    axes[1].set_ylabel("% success")
    axes[1].legend(fontsize=8)
    axes[1].set_title("stage E: white noise, same stars", fontsize=10)
    z = d[d.stage == "0"].merge(d[d.stage == "A"][["sim_id", "final_period"]], on="sim_id", suffixes=("", "_A"))
    axes[2].scatter(z.final_period_A, z.final_period, c=[PCOL[p] for p in z.period], s=25)
    lim = [0.2, 60]
    axes[2].plot(lim, lim, color="k", lw=0.6)
    axes[2].set_xscale("log")
    axes[2].set_yscale("log")
    axes[2].set_xlabel("answer without limb darkening (d)")
    axes[2].set_ylabel("answer with limb darkening (d)")
    agree = (np.abs(z.final_period / z.final_period_A - 1) < 0.05) | (z.final_period.isna() & z.final_period_A.isna())
    axes[2].set_title(f"stage 0: limb darkening; {agree.sum()} of {len(z)} answers agree within 5%", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / "fig_detrend_noise_ld.png", dpi=110)


def fig_mdwarf(d):
    """Stage G: success by pattern, period and inclination."""
    G = d[d.stage == "G"]
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.2))
    for pat, c in zip(sorted(G.setting.unique()), ("#c2571a", "#e9c46a", "#2a6f97")):
        s = G[G.setting == pat]
        axes[0].plot(sorted(s.period.unique()), [100 * ok(s[s.period == P].outcome_visible).mean() for P in sorted(s.period.unique())],
                     "o-", color=c, label=pat)
        axes[1].scatter(s.incl_deg, s.amplitude * 1e3, s=14, c=[COLORS[o] for o in s.outcome_visible], marker="o"
                        if pat == "many_small" else "s" if pat == "giant_polar" else "^", label=pat)
    A = d[(d.stage == "A") & (d.setting == "standard")]
    axes[0].plot(sorted(A.period.unique()), [100 * ok(A[A.period == P].outcome_visible).mean() for P in sorted(A.period.unique())],
                 "k--", label="standard star (stage A)")
    axes[0].set_xscale("log")
    axes[0].set_xlabel("period (d)")
    axes[0].set_ylabel("% success")
    axes[0].legend(fontsize=8)
    axes[0].set_title("stage G success (25 stars per point)", fontsize=10)
    axes[1].set_yscale("log")
    axes[1].set_xlabel("inclination (deg)")
    axes[1].set_ylabel("peak-to-peak amplitude (ppt)")
    axes[1].set_title("colour = outcome (blue correct, grey declined); marker = pattern", fontsize=10)
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "fig_mdwarf.png", dpi=110)


def tables(d):
    """Small summary tables printed and saved for the README."""
    out = {}
    A = d[d.stage == "A"]
    out["stageA_success"] = (A.pivot_table(index="setting", columns="period", values="outcome_visible",
                                           aggfunc=lambda v: round(100 * ok(v).mean()))).fillna("")
    out["outcomes_by_stage"] = pd.crosstab(d.stage, d.outcome_visible).reindex(columns=OUTCOMES, fill_value=0)
    G = d[d.stage == "G"]
    out["stageG_success"] = G.pivot_table(index="setting", columns="period", values="outcome_visible",
                                          aggfunc=lambda v: round(100 * ok(v).mean()))
    for k, v in out.items():
        v.to_csv(DATA / f"{k}.csv")
        print(f"\n== {k}\n{v.to_string()}")
    return out


def draw_all():
    d = load()
    ex = np.load(EXAMPLES, allow_pickle=True)
    tables(d)
    for f in (fig_outcomes, fig_declines, fig_drift, fig_errors, fig_precision, fig_methods, fig_reach, fig_coverage, fig_ls_grid,
              fig_detrend_noise_ld, fig_mdwarf):
        f(d)
    fig_gallery(ex)
    fig_failures(ex)


if __name__ == "__main__":
    run_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "runs" / "p77_full"
    if (run_dir / "per_run.csv").exists():
        d = make_slim(run_dir)
        make_examples(d)
    draw_all()
