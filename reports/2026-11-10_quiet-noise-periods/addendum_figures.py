"""Addendum (2026-11-11) figure: half_snr_min by candidate group on dev_medium T10 candidates. Run from repo root."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

R = Path(__file__).resolve().parent
c = pd.read_csv(R / "data/half_coherence_candidates.csv.gz")
fig, ax = plt.subplots(figsize=(7, 4))
bins = np.logspace(-2, 3, 60)
for g, col in (("success", "C0"), ("noise_lure", "C3"), ("wrong_other", "0.5"), ("alias", "C1")):
    x = c.loc[c.group == g, "half_snr_min"].dropna()
    auc = "" if g == "success" else f", AUC vs success {roc_auc_score(np.r_[np.ones(len(c[(c.group=='success')].half_snr_min.dropna())), np.zeros(len(x))], np.r_[c[c.group=='success'].half_snr_min.dropna(), x]):.2f}"
    ax.hist(x, bins=bins, histtype="step", density=True, color=col, lw=1.5, label=f"{g} (n={len(x)}{auc})")
ax.set(xscale="log", xlabel="half_snr_min at the candidate period", ylabel="density",
       title="Coherence-across-halves feature, dev_medium full-year T10 candidates")
ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(R / "figures/half_coherence_feature.png", dpi=120)

# --- common-mode relabel: cm_retained vs P_ref with the cut
import json
s = pd.read_csv(R.parents[1] / "reports/2026-10-21_t20-noise-sources-phase2/data/sources.csv")
fig, ax = plt.subplots(figsize=(7, 4.5))
for cls, col in (("quiet", "0.6"), ("systematic_common_mode", "C4"), ("periodic_low_amplitude", "C0")):
    d = s[(s.classification == cls) & ~s.periodic.astype(bool) | ((s.classification == cls) & (cls == "periodic_low_amplitude"))]
    ax.scatter(d.P_ref, d.cm_retained, s=5, c=col, label=f"{cls} (n={len(d)})")
ax.axhline(0.5, c="k", ls="--", lw=1); ax.axvline(5, c="k", ls="--", lw=1)
ax.text(6, 0.02, "relabelled: P_ref >= 5 d & cm_retained < 0.5", fontsize=8)
ax.set(xscale="log", yscale="log", xlabel="P_ref (d)", ylabel="cm_retained", title="Non-periodic noise sources: common-mode retention at P_ref")
ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(R / "figures/common_mode_relabel.png", dpi=120); plt.close(fig)

# --- v5 key changes before/after
keys = [("quiet_noise", "success"), ("quiet_noise", "wrong"), ("quiet_noise_strict", "success"), ("quiet_noise_strict", "wrong"),
        ("periodic_noise", "success"), ("periodic_noise", "wrong")]
fig, axs = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for ax, c in zip(axs, ("fullyear", "assigned")):
    b = json.loads((R / f"data/v5_before_{c}.json").read_text())["final"]
    a = json.loads((R.parents[1] / f"benchmarks/baselines/dev_medium_{c}_v5.json").read_text())["final"]
    r = json.loads((R / f"data/v5_{c}_after_relabel.json").read_text())["final"]
    lab = [f"{k}.{m}" for k, m in keys]
    x = np.arange(len(keys))
    for off, d, l, col in ((-0.27, b, "before (5893f34)", "0.6"), (0, r, "after relabel (892e266)", "C4"),
                           (0.27, a, "after (b): common-mode counts as quiet", "C0")):
        ax.bar(x + off, [d[k]["overall"][m] for k, m in keys], 0.27, label=l, color=col)
    for i, (k, m) in enumerate(keys):
        ax.text(i, max(d[k]["overall"][m] for d in (b, r, a)) + 0.01,
                f"n {b[k]['overall']['n']}→{r[k]['overall']['n']}→{a[k]['overall']['n']}", ha="center", fontsize=5.5)
    ax.set_xticks(x); ax.set_xticklabels(lab, rotation=45, ha="right", fontsize=7); ax.set_title(f"dev_medium {c} v5")
axs[0].set_ylabel("fraction"); axs[0].legend(fontsize=8)
fig.tight_layout(); fig.savefig(R / "figures/v5_rescore_before_after.png", dpi=120); plt.close(fig)
