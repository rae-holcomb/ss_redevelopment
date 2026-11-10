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
