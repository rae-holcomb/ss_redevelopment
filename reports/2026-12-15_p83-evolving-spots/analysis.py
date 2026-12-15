"""P83 report: collect before/after tables into data/ and draw every figure.

    python analysis.py collect   # reads runs/ (needs the v9 runs in the main checkout and runs/p83_*); writes data/
    python analysis.py figures   # reads data/ only; writes figures/ (the notebook calls this part)

Before = the v9 runs behind the _v9 baselines (main checkout runs/v9_*, default comb variant local_tol_trim_l0x),
restricted to the clean manifests' stars. After = runs/p83_* (SS_COMB_VARIANT=local_evo_l0x).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA, FIG = HERE / "data", HERE / "figures"
MAIN_RUNS = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs")
RUNS = {  # key: (label, manifest, before run, after run)
    "B_fy": ("dev_medium_b_clean, full-year (tuning)", "datasets/dev_medium_b_clean.csv", "v9_bfy", "p83_bfy"),
    "B_as": ("dev_medium_b_clean, assigned (tuning)", "datasets/dev_medium_b_clean.csv", "v9_bas", "p83_bas"),
    "A_fy": ("dev_medium_clean_v2, full-year (judging)", "datasets/dev_medium_clean_v2.csv", "v9_dmfy", "p83_afy"),
    "A_as": ("dev_medium_clean_v2, assigned (judging)", "datasets/dev_medium_clean_v2.csv", "v9_dmas", "p83_aas"),
}
GATES = ["n_peaks", "frac_positive_heights", "mean_height_snr", "half_lag_consistency", "few_peaks_height",
         "frac_vertex_tol"]
BINS = ["<1d", "1-3d", "3-10d", "10-30d", ">30d"]
STAR_COLS = ["star_id", "true_period", "period_bin", "final_period", "final_outcome", "decline_kind", "decline_gates",
             "noise_P_ref"]


def collect():
    """Slim per-star tables and per-candidate gate-pass summaries, before and after."""
    DATA.mkdir(exist_ok=True)
    stars, gates = [], []
    for key, (_, man, before, after) in RUNS.items():
        ids = set(pd.read_csv(ROOT / man).star_id)
        for when, run in (("before", MAIN_RUNS / before), ("after", ROOT / "runs" / after)):
            s = pd.read_csv(run / "per_star.csv")
            s = s[s.star_id.isin(ids)][STAR_COLS].assign(set=key, when=when)
            stars.append(s)
            c = pd.read_csv(run / "per_candidate.csv")
            c = c[c.star_id.isin(ids) & c.error.isna() & c.P_fit.notna()]
            good = c.outcome.isin(["correct", "diffrot"])
            for grp, sub in (("all", c), ("correct", c[good]), ("not correct", c[~good])):
                row = dict(set=key, when=when, cands=grp, n=len(sub), passed_gates=sub.passed_gates.mean())
                for g in GATES:
                    col = f"{g}_pass"
                    en = sub[f"{g}_enabled"].astype(bool) if f"{g}_enabled" in sub else True
                    row[g] = sub.loc[en, col].astype(bool).mean() if col in sub else np.nan
                gates.append(row)
    pd.concat(stars).to_csv(DATA / "per_star_before_after.csv.gz", index=False)
    pd.DataFrame(gates).to_csv(DATA / "gate_pass_rates.csv", index=False)
    print("wrote", DATA / "per_star_before_after.csv.gz", DATA / "gate_pass_rates.csv")


def _outcome(s):
    return s.replace({"diffrot": "correct", "half": "alias", "double": "alias"})


def outcome_table():
    d = pd.read_csv(DATA / "per_star_before_after.csv.gz")
    d["o"] = _outcome(d.final_outcome)
    t = d.groupby(["set", "when"]).o.value_counts(normalize=True).unstack(fill_value=0)
    return t[["correct", "wrong", "alias", "none"]].round(4)


def fig_declines_by_check():
    import matplotlib.pyplot as plt
    d = pd.read_csv(DATA / "per_star_before_after.csv.gz")
    fig, axes = plt.subplots(1, 4, figsize=(15, 3.6), sharey=True)
    for ax, key in zip(axes, RUNS):
        y = np.arange(len(GATES))
        for i, (when, col) in enumerate((("before", "0.6"), ("after", "C0"))):
            s = d[(d.set == key) & (d.when == when) & (d.decline_kind == "gates")]
            frac = [s.decline_gates.fillna("").str.contains(g).sum() for g in GATES]
            ax.barh(y + (0.2 if i == 0 else -0.2), frac, height=0.4, color=col,
                    label=f"{when} ({len(s)} declined by the checks)")
        ax.set_yticks(y, GATES); ax.invert_yaxis()
        ax.set_title(RUNS[key][0], fontsize=9); ax.set_xlabel("declined stars failing this check")
        ax.legend(fontsize=7, loc="lower right")
    fig.suptitle("Why stars are declined, before (grey) and after (blue): a star counts under every check that its "
                 "3 best-fitting candidates failed", fontsize=10)
    fig.tight_layout(); fig.savefig(FIG / "fig_declines_by_check.png", dpi=130); plt.close(fig)


def fig_outcomes_by_bin():
    import matplotlib.pyplot as plt
    d = pd.read_csv(DATA / "per_star_before_after.csv.gz")
    d["o"] = _outcome(d.final_outcome)
    fig, axes = plt.subplots(3, 4, figsize=(15, 8), sharex=True)
    for j, key in enumerate(RUNS):
        for i, (o, col) in enumerate((("correct", "C2"), ("wrong", "C3"), ("none", "0.5"))):
            ax = axes[i, j]
            for when, ls, mk in (("before", "--", "o"), ("after", "-", "s")):
                s = d[(d.set == key) & (d.when == when)]
                f = s.groupby("period_bin").o.apply(lambda x: (x == o).mean()).reindex(BINS)
                ax.plot(BINS, 100 * f.values, ls, marker=mk, color=col, label=when)
            if i == 0:
                ax.set_title(RUNS[key][0], fontsize=9)
            if j == 0:
                ax.set_ylabel({"correct": "success %", "wrong": "wrong %", "none": "declined %"}[o])
            ax.legend(fontsize=7)
    fig.suptitle("Outcome by true-period bin, before (dashed) and after (solid)", fontsize=10)
    fig.tight_layout(); fig.savefig(FIG / "fig_outcomes_by_bin.png", dpi=130); plt.close(fig)


def fig_gate_pass_rates():
    import matplotlib.pyplot as plt
    g = pd.read_csv(DATA / "gate_pass_rates.csv")
    cols = ["half_lag_consistency", "frac_vertex_tol", "passed_gates"]
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.6), sharey=True)
    for ax, grp in zip(axes, ("all", "correct", "not correct")):
        x = np.arange(len(RUNS))
        for k, c in enumerate(cols):
            b = g[(g.cands == grp) & (g.when == "before")].set_index("set").reindex(list(RUNS))[c]
            a = g[(g.cands == grp) & (g.when == "after")].set_index("set").reindex(list(RUNS))[c]
            ax.bar(x + (k - 1) * 0.27, 100 * (a - b).values, width=0.27, label=c)
        ax.axhline(0, color="k", lw=0.5)
        ax.set_xticks(x, list(RUNS)); ax.set_title(f"{grp} candidates", fontsize=9)
        ax.set_ylabel("pass-rate change (points)")
    axes[0].legend(fontsize=7)
    fig.suptitle("Change in per-candidate pass rates (after - before); the ranker sees these flags", fontsize=10)
    fig.tight_layout(); fig.savefig(FIG / "fig_gate_pass_rates.png", dpi=130); plt.close(fig)


def fig_noise_free():
    import matplotlib.pyplot as plt
    f = DATA / "noise_free_check.csv"
    if not f.exists():
        return
    d = pd.read_csv(f)
    fig, ax = plt.subplots(figsize=(6, 4))
    for P, col in zip((5.0, 15.0, 40.0), ("C0", "C1", "C3")):
        s = d[d.period == P]
        for tag, ls in (("old", "--"), ("new", "-")):
            r = s.groupby("decay_rot")[f"out_{tag}"].apply(lambda x: (x == "hit").mean())
            ax.plot(r.index, 100 * r.values, ls, marker="o", color=col, label=f"{P:g} d, {tag}")
    ax.set_xscale("log"); ax.set_xlabel("spot decay time (rotations)"); ax.set_ylabel("recovered %")
    ax.set_title("Noise-free stage A stars (diagnosis only): old (dashed) vs new (solid)", fontsize=9)
    ax.legend(fontsize=7, ncol=2); fig.tight_layout(); fig.savefig(FIG / "fig_noise_free.png", dpi=130); plt.close(fig)


def _terms(lags, acf, P, kmax=6):
    sys.path.insert(0, str(ROOT / "claude_files"))
    from alias_metrics import acf_window_max
    return [(k, acf_window_max(lags, acf, k * P, 0.1 * P), acf_window_max(lags, acf, (k - 0.5) * P, 0.1 * P))
            for k in range(1, kmax + 1)]


def fig_example_acfs():
    import matplotlib.pyplot as plt
    f = DATA / "nf_examples.npz"
    if not f.exists():
        return
    z = np.load(f)
    keys = sorted({k.split("|")[0] for k in z.files}, key=lambda k: (float(k.split("_d")[0][1:]), float(k.split("_d")[1])))
    keys = keys[:6]
    fig, axes = plt.subplots(len(keys), 1, figsize=(11, 2.3 * len(keys)), squeeze=False)
    for ax, k in zip(axes[:, 0], keys):
        lags, acf, P = z[f"{k}|lags"], z[f"{k}|acf"], float(z[f"{k}|P_new"])
        pv = float(z[f"{k}|p_visible"])
        m = lags <= 6.6 * P
        ax.plot(lags[m] / P, acf[m], color="k", lw=0.8)
        for kk, hk, hh in _terms(lags, acf, P):
            used = kk <= 2
            col = "C2" if hk - hh > 0 else "C3"
            ax.axvspan(kk - 0.1, kk + 0.1, color=col, alpha=0.25 if used else 0.1)
            ax.axvspan(kk - 0.6, kk - 0.4, color="0.6", alpha=0.25 if used else 0.1)
            ax.text(kk, ax.get_ylim()[1] if False else 0.95, f"{hk - hh:+.2f}", transform=ax.get_xaxis_transform(),
                    ha="center", va="top", fontsize=7, color=col, fontweight="bold" if used else "normal")
        for n in range(1, 7):
            tol = 0.05 * np.sqrt(n)
            ax.plot([n - tol, n + tol], [ax.get_ylim()[0]] * 2, color="C0" if n <= 4 else "C0", lw=4 if n <= 4 else 1.5,
                    alpha=0.8 if n <= 4 else 0.3, solid_capstyle="butt")
        ax.set_xlim(0, 6.6)
        ax.set_ylabel("ACF")
        ax.set_title(f"P = {float(z[f'{k}|period']):g} d, spots decay in {float(z[f'{k}|decay_rot']):g} rotations: "
                     f"declined before, P = {P:.2f} d after (visible-spot P {pv:.2f} d)", fontsize=9)
    axes[-1, 0].set_xlabel("lag / P")
    fig.suptitle("Noise-free ACFs. Shaded: windows at k P (green/red = half-lag term > 0 / <= 0, its value on top) and at "
                 "(k - 1/2) P (grey);\nbold = the 2 terms the new route uses. Blue bars at the bottom: the vertex "
                 "tolerance 0.05 P sqrt(n); thick = the first 4 teeth the new route judges.", fontsize=8)
    fig.tight_layout(); fig.savefig(FIG / "fig_example_acfs.png", dpi=130); plt.close(fig)


def fig_first_failing_peak():
    """Where the half-lag check first fails, for candidates that failed it (v9 candidates, re-fit)."""
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.6), sharey=True)
    for ax, SET in zip(axes, ("B_fy", "B_as")):
        c = pd.read_csv(DATA / f"cands_{SET}.csv.gz")
        c = c[c.failed.fillna("").str.contains("half_lag") & (c.k_first_fail > 0)]
        good = c.outcome.isin(["correct", "diffrot"])
        k = np.arange(1, 7)
        for lab, sub, col, off in (("true-period candidates", c[good], "C2", -0.2),
                                   ("wrong / alias candidates", c[~good], "C3", 0.2)):
            frac = sub.k_first_fail.value_counts(normalize=True).reindex(k, fill_value=0)
            ax.bar(k + off, 100 * frac.values, width=0.4, color=col, label=f"{lab} (n = {len(sub)})")
        ax.set_xlabel("first peak k with h(kP) <= h((k - 1/2) P)"); ax.set_title(RUNS[SET][0], fontsize=9)
        ax.legend(fontsize=7)
    axes[0].set_ylabel("% of candidates failing the half-lag check")
    fig.suptitle("Wrong candidates fail the half-lag check at the first peak; true-period ones mostly later",
                 fontsize=10)
    fig.tight_layout(); fig.savefig(FIG / "fig_first_failing_peak.png", dpi=130); plt.close(fig)


def fig_tune_sweep():
    import matplotlib.pyplot as plt
    t = pd.read_csv(DATA / "tune_sweep.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for ax, SET in zip(axes, ("B_fy", "B_as")):
        s = t[t.set == SET]
        for (kv, fr), g in s.groupby(["kv", "fr"]):
            ax.plot(g.d_wrong, g.d_correct, "-", color="0.8", lw=0.8)
        for d, col in zip(sorted(s.d.unique()), plt.cm.viridis(np.linspace(0, 0.9, s.d.nunique()))):
            g = s[s.d == d]
            ax.scatter(g.d_wrong, g.d_correct, color=col, s=18, label=f"margin {d:g}")
        pick = s[(s.d == 0.04) & (s.kv == 4) & (s.fr == 0.6)]
        ax.scatter(pick.d_wrong, pick.d_correct, s=140, facecolor="none", edgecolor="r", lw=1.5, label="pick")
        ax.axvline(0, color="k", lw=0.5)
        ax.set_xlabel("change in wrong stars"); ax.set_title(RUNS[SET][0], fontsize=9)
    axes[0].set_ylabel("change in correct stars"); axes[1].legend(fontsize=7)
    fig.suptitle("Tuning sweep (simulated on re-fit v9 candidates): early half-lag margin x first-K-teeth vertex "
                 "test (K 3-5, fraction 0.6-1)", fontsize=10)
    fig.tight_layout(); fig.savefig(FIG / "fig_tune_sweep.png", dpi=130); plt.close(fig)


def fig_nf_probe():
    """Noise-free declines (5 and 15 d, spots decaying in 1-3 rotations): which part of the early route fails."""
    import matplotlib.pyplot as plt
    f = DATA / "nf_route_probe.csv"
    if not f.exists():
        return
    d = pd.read_csv(f)
    d["min2"] = d[["t1", "t2"]].min(axis=1)
    other = d.failed.str.contains("mean_height_snr|frac_positive_heights")
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    for m, lab, col in ((other, "also fails mean_height_snr / frac_positive_heights", "C3"),
                        (~other, "fails only half-lag / peak-position", "C0")):
        ax.scatter(d.min2[m], d.first4[m] + np.random.default_rng(0).uniform(-0.02, 0.02, m.sum()), color=col, label=lab)
    ax.axvline(0.04, color="k", ls="--", lw=0.8); ax.axhline(0.6, color="k", ls="--", lw=0.8)
    ax.text(0.05, 0.95, "route open", transform=ax.transAxes, ha="left", va="top", fontsize=8) if False else None
    ax.set_xlabel("min of the first 2 half-lag terms (route needs > 0.04)")
    ax.set_ylabel("frac_vertex_tol over first 4 teeth (needs >= 0.6)")
    ax.set_title(f"Noise-free declines, candidate nearest the true period (n = {len(d)})", fontsize=9)
    ax.legend(fontsize=7, loc="lower right"); fig.tight_layout()
    fig.savefig(FIG / "fig_nf_probe.png", dpi=130); plt.close(fig)


def figures():
    FIG.mkdir(exist_ok=True)
    fig_nf_probe()
    fig_first_failing_peak(); fig_tune_sweep()
    fig_declines_by_check(); fig_outcomes_by_bin(); fig_gate_pass_rates(); fig_noise_free(); fig_example_acfs()
    print(outcome_table())


if __name__ == "__main__":
    {"collect": collect, "figures": figures}[sys.argv[1]]()
