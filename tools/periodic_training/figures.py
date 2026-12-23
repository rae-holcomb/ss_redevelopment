"""P142: the figures and small tables of the draft report, from the committed list and plan (offline).  Usage: python tools/periodic_training/figures.py <report folder>"""
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
PROP = REPO / "datasets/proposed"
EB = {"EB_unequal": ("unequal eclipses", "#4269d0", "o"), "EB_near_equal": ("near-equal eclipses", "#efb118", "s"), "EB_contact": ("contact / ellipsoidal", "#ff725c", "^")}
PU = {"GDOR": ("gamma Dor", "#6cc5b0", "o"), "SPB": ("SPB (hot)", "#3b7dd8", "D"), "DSCT": ("delta Sct", "#a463f2", "s"), "RR": ("RR Lyrae", "#e15759", "^"),
      "CEP": ("Cepheids", "#9c6b4e", "v"), "SR": ("red giants", "#555555", "P")}
RED = {"RRab": "RR", "RRc": "RR", "DCEP": "CEP", "T2CEP": "CEP"}


def main(rep: Path) -> None:
    s, q = pd.read_csv(PROP / "p142_training_vars.csv"), pd.read_csv(REPO / "tools/spoc_training/step2_stars.csv")
    f = pd.read_csv(PROP / "p142_files_plan.csv.gz")
    m = s[s.role == "main"].copy()
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.8), sharex=True)
    for a, groups, title in ((ax[0], EB, "Eclipsing binaries"), (ax[1], PU, "Pulsators")):
        for k, (name, col, mk) in groups.items():
            d = m[m.cls.replace(RED) == k]
            a.scatter(d.label_period, 100 * d.strength.clip(1e-4, 1), s=20, c=col, marker=mk, alpha=0.75, label=f"{name} ({len(d)})", lw=0)
        a.set(xscale="log", yscale="log", xlabel="label period (d)", title=title)
        a.legend(fontsize=8, loc="lower right")
        a.grid(alpha=0.25)
    ax[0].set_ylabel("catalogue eclipse depth (%)")
    ax[1].set_ylabel("catalogue amplitude (%, Gaia G or TESS)")
    fig.tight_layout()
    fig.savefig(rep / "figures/period_strength.png", dpi=140)
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
    is_eb = m.cls.str.startswith("EB_")
    b = np.arange(4, 16.5, 0.75)
    for d, name, col in ((m.Tmag[is_eb], "eclipsing binaries", "#4269d0"), (m.Tmag[~is_eb], "pulsators", "#ff725c"), (q.Tmag, "our quiet stars (1,494)", "0.4")):
        ax[0].hist(d, b, weights=np.full(len(d), 1 / len(d)), histtype="step", lw=2, color=col, label=f"{name}, median {d.median():.1f}")
    ax[0].set(xlabel="TESS magnitude", ylabel="share of stars")
    ax[0].legend(fontsize=8, loc="upper left")
    n = f[f.role == "main"].groupby("tic").size()
    b = np.arange(0.5, 15.5)
    for d, name, col in ((m.tic[is_eb].map(n), "eclipsing binaries", "#4269d0"), (m.tic[~is_eb].map(n), "pulsators", "#ff725c"), (q.n_sectors_used.clip(upper=14), "our quiet stars (14 = 14 or more)", "0.4")):
        ax[1].hist(d, b, weights=np.full(len(d), 1 / len(d)), histtype="step", lw=2, color=col, label=name)
    ax[1].set(xlabel="sectors per star (after the cap)", ylabel="share of stars")
    ax[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(rep / "figures/brightness_sectors.png", dpi=140)
    fig, ax = plt.subplots(figsize=(7, 4.2))
    r = (m.P2 / m.P_cat - 1).abs().clip(1e-7, 1)
    b = np.geomspace(1e-7, 1, 36)
    for d, name, col in ((r[is_eb], "eclipsing binaries", "#4269d0"), (r[m.cls.isin(["GDOR", "SPB", "DSCT"])], "gamma Dor, SPB, delta Sct", "#6cc5b0"),
                         (r[m.cls.isin(["RRab", "RRc", "DCEP", "T2CEP"])], "RR Lyrae, Cepheids", "#e15759"), (r[m.cls == "SR"], "red giants", "0.4")):
        ax.hist(d, b, histtype="step", lw=2, color=col, label=name)
    ax.axvline(0.01, color="0.3", ls=":", label="1% limit (3% gamma Dor etc., 15% red giants)")
    ax.set(xscale="log", xlabel="difference between the two catalogue periods (fraction)", ylabel="stars")
    ax.set_ylim(0, 58)
    ax.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(rep / "figures/period_agreement.png", dpi=140)
    t = m.groupby(["cls", "bin"]).agg(stars=("tic", "size"), quota=("quota", "first"), pool=("pool_n", "first"), median_Tmag=("Tmag", "median"), median_strength_pct=("strength", lambda x: 100 * x.median()),
                                      weak=("strength", lambda x: int((x < 0.01).sum()))).round(2).reset_index()
    t["spare"] = [int(((s.role == "spare") & (s.cls == a) & (s.bin == b)).sum()) for a, b in zip(t.cls, t.bin)]
    t.to_csv(rep / "data/mix.csv", index=False)
    print(t.to_string())


if __name__ == "__main__":
    main(Path(sys.argv[1]))
