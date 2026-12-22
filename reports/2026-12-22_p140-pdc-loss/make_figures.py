"""Figures of the Kepler-star PDC-loss test. Usage: python make_figures.py (light curves from data/p140 in the main checkout)."""
import pickle, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools" / "spoc_training"))
import kepler_measure as km
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
C = {"sap": "#7f7f7f", "pdcsap": "#c1272d"}; N = {"sap": "SAP", "pdcsap": "PDCSAP"}
d, k = pd.read_csv(HERE / "data/amplitudes.csv.gz"), pd.read_csv(HERE / "data/kept.csv")
med = d.groupby("pbin").Prot.median().to_numpy()
x = {f: np.sqrt(np.maximum(d[f"A2_{f}"] - d[f"A02_{f}"], 0)) / (d.Rper * 1e-6) for f in C}
fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.6))
for f, o in (("sap", .97), ("pdcsap", 1.03)):
    g = k[k.flux == f]; ax[0].errorbar(med * o, g.kept, yerr=[g.kept - g.lo, g.hi - g.kept], fmt="o", color=C[f], capsize=3, ms=7, label=f"{N[f]} (95% intervals)")
ax[0].plot([3, 5, 7, 10, 13.7, 20, 30], [.95, .91, .78, .72, .41, .41, .28], "k--", label="design's supposed worst case, PDCSAP (8 trends)"); ax[0].axhline(1, color="k", lw=.6)
ax[0].set(xscale="log", ylim=(0, 2), xlabel="Kepler rotation period (d)", ylabel="signal kept, relative to 3-5 d", title="Signal kept"); ax[0].legend(fontsize=8)
for f in C: ax[1].plot(d.Prot, np.maximum(x[f], .012), ".", color=C[f], alpha=.6, label=N[f]); ax[1].plot(med, k[k.flux == f].median_ratio.clip(lower=.012), "-", color=C[f], lw=2)
ax[1].set(xscale="log", yscale="log", xlabel="Kepler rotation period (d)", ylabel="TESS amplitude / Kepler amplitude", title="Star by star (lines: medians; 0.012 = nothing left after\nsubtracting the quiet-star level)"); ax[1].legend(fontsize=8)
for a in ax: a.set_xticks([1, 2, 5, 10, 20, 40], ["1", "2", "5", "10", "20", "40"])
fig.tight_layout(); fig.savefig(HERE / "figures/fig_kept.png", dpi=150); plt.close(fig)
# examples: in each of four period ranges, the star whose PDCSAP ratio is closest to its bin median (at least 2 sectors)
fig, ax = plt.subplots(4, 1, figsize=(12, 9))
for a, b in zip(ax, (2, 3, 4, 5)):
    g = d[d.pbin == b]; i = (x["pdcsap"][g.index] - x["pdcsap"][g.index].median()).abs().idxmin(); r = d.loc[i]
    P = pickle.load(open(km.OUT / "lc" / f"{int(r.tic)}.pkl", "rb"))
    start = {s["sector"]: (n, s["t"][0]) for n, s in enumerate(P["sap"][:3])}
    for f in C:
        used = [s for s in P[f] if s["sector"] in start]
        for s, (t, y) in zip(used, km.sectors({f: used}, f)): n, t0 = start[s["sector"]]; a.plot(t + s["t"][0] - t0 + 30 * n, 100 * y, ".", ms=2, color=C[f], label=N[f] if n == 0 else None)
    a.set(ylabel="flux (%)", title=f"TIC {int(r.tic)}: Kepler period {r.Prot:.1f} d, Kepler amplitude {r.Rper / 1e4:.2f}%, PDCSAP / Kepler amplitude {x['pdcsap'][i]:.2f}, SAP {x['sap'][i]:.2f}"); a.title.set_fontsize(9)
    lim = np.nanpercentile(np.abs(np.concatenate([100 * y for _, y in km.sectors(P, "sap")[:3]])), 90) * 2; a.set_ylim(-lim, lim)
ax[0].legend(fontsize=8, markerscale=4); ax[-1].set_xlabel("days within sector, sectors placed side by side (30 d apart)"); fig.tight_layout(); fig.savefig(HERE / "figures/fig_examples.png", dpi=150)
