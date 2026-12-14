"""P62 report figures. Reads only `data/` (written by analysis.py); writes `figures/`."""
from __future__ import annotations

import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
FIG = os.path.join(HERE, "figures")
BINS = ["<1d", "1-3d", "3-10d", "10-30d", ">30d"]
SETS = [("dev_medium", "fullyear"), ("dev_medium", "assigned"), ("dev_medium_b", "fullyear"),
        ("dev_medium_b", "assigned")]
# categorical slots of the dataviz reference palette, fixed order
COL = {"hand": "#2a78d6", "v1": "#eda100", "p62": "#1baf7a", "p62_keeppers": "#8a8984"}
INK, MUTED = "#0b0b0b", "#8a8984"
picks = json.load(open(os.path.join(DATA, "picks.json")))
OP = {k: v["operating_point"] for k, v in picks["picks"].items()}
LAB = {"hand": "hand arbitration", "v1": f"ranker v1 (p = {OP['v1']:.2f})",
       "p62": f"P62 retrain (p = {OP['p62']:.2f})",
       "p62_keeppers": f"P62, no persistent cut (p = {OP['p62_keeppers']:.2f})"}
TITLE = {("dev_medium", "fullyear"): "dev_medium full-year", ("dev_medium", "assigned"): "dev_medium assigned",
         ("dev_medium_b", "fullyear"): "dev_medium_b full-year", ("dev_medium_b", "assigned"): "dev_medium_b assigned",
         ("train_oof", "assigned"): "train OOF assigned", ("train_oof", "fullyear"): "train OOF full-year"}


def _style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(alpha=0.25, lw=0.6)
    ax.set_axisbelow(True)


def _save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, name), dpi=130, bbox_inches="tight")
    return fig


def purity_completeness():
    """Precision vs rotator answer rate as the decline threshold drops: v1 vs P62, picks and hand marked."""
    cv = pd.read_csv(os.path.join(DATA, "curves.csv"))
    cuts = pd.read_csv(os.path.join(DATA, "cutoffs.csv"))
    panels = [("train_oof", "assigned"), ("train_oof", "fullyear")] + SETS
    fig, axes = plt.subplots(2, 3, figsize=(15, 8.4), sharey=True)
    for ax, (s, m) in zip(axes.ravel(), panels):
        for run, ls, lw in (("v1", "-", 2), ("p62", "-", 2), ("p62_keeppers", "--", 1.2)):
            c = cv[(cv.run == run) & (cv.set == s) & (cv["mode"] == m)]
            ax.plot(c.answer_rate, c.precision, ls, color=COL[run], lw=lw, label=LAB[run])
            k = cuts[(cuts.run == run) & (cuts.set == s) & (cuts["mode"] == m)]
            if run != "p62_keeppers":
                ax.plot(k.answer_rate, k.precision, "D", ms=8, color=COL[run], mec="white", mew=1.5, zorder=5)
        k = cuts[(cuts.run == "hand") & (cuts.set == s) & (cuts["mode"] == m)]
        if len(k):
            ax.plot(k.answer_rate, k.precision, "*", ms=13, color=COL["hand"], mec="white", mew=1.2, zorder=6,
                    label=LAB["hand"])
        neg = "rotators only" if s == "dev_medium_b" else "negatives at 1:1"
        ax.set_title(f"{TITLE[(s, m)]}\n({neg})", fontsize=10)
        ax.set_xlim(0, 0.6)
        ax.set_ylim(0.4, 1.0)
        ax.set_xlabel("rotator answer rate")
        _style(ax)
    for ax in axes[:, 0]:
        ax.set_ylabel("precision")
    h, l_ = axes[1, 0].get_legend_handles_labels()
    fig.legend(h, l_, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.03))
    fig.suptitle("Purity–completeness: decline-score sweep (diamonds = each run's operating point)", y=1.0)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    return _save(fig, "fig_purity_completeness.png")


def per_bin():
    """Per true-period bin success / wrong / declined: hand, v1, P62 at their picks, four dev tables."""
    pb = pd.read_csv(os.path.join(DATA, "perbin.csv"))
    systems = ["hand", "v1", "p62"]
    fig, axes = plt.subplots(3, 4, figsize=(17, 9.5), sharex=True)
    x = np.arange(len(BINS))
    wdt = 0.27
    for j, (s, m) in enumerate(SETS):
        for i, met in enumerate(("success", "wrong", "declined")):
            ax = axes[i, j]
            for q, sysn in enumerate(systems):
                d = pb[(pb.system == sysn) & (pb.set == s) & (pb["mode"] == m)].set_index("bin").reindex(BINS)
                ax.bar(x + (q - 1) * wdt, d[met], wdt, color=COL[sysn], label=LAB[sysn])
            ax.set_xticks(x, BINS)
            _style(ax)
            if j == 0:
                ax.set_ylabel(f"{met} rate")
            if i == 0:
                ax.set_title(TITLE[(s, m)], fontsize=10)
    h, l_ = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l_, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    return _save(fig, "fig_per_bin.png")


def declined_right():
    """Rotators whose top-1 is right but are declined, per true-period bin: v1 vs P62."""
    d = pd.read_csv(os.path.join(DATA, "declined_right.csv"))
    panels = SETS + [("train_oof", "fullyear"), ("train_oof", "assigned")]
    fig, axes = plt.subplots(1, 6, figsize=(21, 3.9))
    x = np.arange(len(BINS))
    for ax, (s, m) in zip(axes, panels):
        for q, run in enumerate(("v1", "p62")):
            r = d[(d.run == run) & (d.set == s) & (d["mode"] == m)].set_index("bin").reindex(BINS)
            b = ax.bar(x + (q - 0.5) * 0.4, r.declined_right, 0.4, color=COL[run], label=LAB[run])
            ax.bar_label(b, fontsize=7, color=MUTED)
        ax.set_xticks(x, BINS)
        ax.set_title(TITLE[(s, m)] + ("\n(OOF)" if s == "train_oof" else ""), fontsize=10)
        _style(ax)
    axes[0].set_ylabel("declined, top-1 right (stars)")
    h, l_ = axes[0].get_legend_handles_labels()
    fig.legend(h, l_, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, -0.08))
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    return _save(fig, "fig_declined_right.png")


def fp_by_mode():
    """Non-rotator FP rate by coverage mode: dev_medium negatives and train-pool negatives (OOF)."""
    fp = pd.read_csv(os.path.join(DATA, "fp.csv"))
    panels = [("dev_medium", "fullyear"), ("dev_medium", "assigned"), ("train_oof", "fullyear"),
              ("train_oof", "assigned")]
    runs = ["hand", "v1", "p62", "p62_keeppers"]
    fig, ax = plt.subplots(figsize=(11, 4.2))
    x = np.arange(len(panels))
    wdt = 0.2
    for q, run in enumerate(runs):
        vals, labs = [], []
        for s, m in panels:
            r = fp[(fp.run == run) & (fp.set == s) & (fp["mode"] == m)]
            vals.append(r.fp_rate.iloc[0] if len(r) else np.nan)
            labs.append(f"{int(r.n_answered.iloc[0])}/{int(r.n_neg.iloc[0])}" if len(r) else "")
        b = ax.bar(x + (q - 1.5) * wdt, vals, wdt, color=COL[run], label=LAB[run])
        ax.bar_label(b, labels=labs, fontsize=7, color=INK, rotation=90, padding=2)
    ax.set_xticks(x, [TITLE[p] for p in panels])
    ax.set_ylabel("non-rotators answered (FP rate)")
    ax.set_ylim(0, max(0.05, np.nanmax(fp.fp_rate) * 1.35))
    ax.legend(frameon=False, fontsize=8, ncol=2)
    ax.set_title("Non-rotator false-positive rate by coverage mode (labels: answered / non-rotators)\n"
                 "train OOF: hand not shown (train negatives were scored by the pipeline only on their own draws)",
                 fontsize=9)
    _style(ax)
    fig.tight_layout()
    return _save(fig, "fig_fp_by_mode.png")


def tuning():
    """Wrong and success rate vs per-bin precision target, v1 and P62, with hand's lines."""
    s_ = pd.read_csv(os.path.join(DATA, "summary_all.csv"))
    a = s_[(s_.bin == "all")]
    fig, axes = plt.subplots(2, 4, figsize=(17, 7), sharex=True)
    for j, (s, m) in enumerate(SETS):
        hand = a[(a.run == "v1") & (a.rule == "hand") & (a.set == s) & (a["mode"] == m)].iloc[0]
        for i, met in enumerate(("success", "wrong")):
            ax = axes[i, j]
            for run in ("v1", "p62", "p62_keeppers"):
                g = a[(a.run == run) & a.rule.str.startswith("head_perbin_p") & (a.set == s) & (a["mode"] == m)].copy()
                g["p"] = g.rule.str[len("head_perbin_p"):].astype(float)
                g = g.sort_values("p")
                ax.plot(g.p, g[met], "-o" if run != "p62_keeppers" else "--", ms=3, color=COL[run],
                        lw=2 if run != "p62_keeppers" else 1.2, label=LAB[run])
                ax.axvline(OP[run], color=COL[run], lw=0.8, ls=":")
            ax.axhline(hand[met], color=COL["hand"], ls="--", lw=1.2, label="hand")
            _style(ax)
            if i == 0:
                ax.set_title(TITLE[(s, m)], fontsize=10)
            if j == 0:
                ax.set_ylabel(f"{met} rate")
            if i == 1:
                ax.set_xlabel("per-bin precision target (train OOF)")
    h, l_ = axes[1, 0].get_legend_handles_labels()
    fig.legend(h, l_, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.03))
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    return _save(fig, "fig_tuning.png")


def long_period_scores():
    """Failure mode: decline scores of > 30 d full-year rotators with a right top-1, v1 vs P62."""
    f = pd.read_csv(os.path.join(DATA, "v1_vs_p62.csv"))
    thr = picks["thresholds"]
    fig, axes = plt.subplots(1, 2, figsize=(12, 4))
    for ax, s in zip(axes, ("dev_medium", "dev_medium_b")):
        d = f[(f.set == s) & (f["mode"] == "fullyear") & (f.period_bin == ">30d") & f.is_rotator.astype(bool)]
        for run, col_s, col_t, tb in (("v1", "score_v1run", "top_v1", "top_bin_v1"),
                                      ("p62", "score_p62", "top_p62", "top_bin_p62")):
            ok = d[col_t].isin(["correct", "diffrot"])  # evaluation.SUCCESS_OUTCOMES
            bins = np.linspace(0, 1, 26)
            ax.hist(d.loc[ok, col_s], bins=bins, histtype="step", lw=2, color=COL[run],
                    label=f"{LAB[run]}: top-1 right (n={ok.sum()})")
            ax.hist(d.loc[~ok, col_s], bins=bins, histtype="step", lw=1, ls="--", color=COL[run],
                    label=f"{LAB[run]}: top-1 not right (n={(~ok).sum()})")
            ax.axvline(thr[run]["pick"][">30d"], color=COL[run], lw=1.5, ls=":")
        ax.set_title(f"{s} full-year, true P > 30 d (dotted: each run's > 30 d threshold)", fontsize=9)
        ax.set_xlabel("decline-model score")
        _style(ax)
    axes[0].set_ylabel("stars")
    axes[0].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    return _save(fig, "fig_long_period_scores.png")


def main():
    purity_completeness()
    per_bin()
    declined_right()
    fp_by_mode()
    tuning()
    long_period_scores()


if __name__ == "__main__":
    main()
