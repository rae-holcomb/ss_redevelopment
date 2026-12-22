"""P109: collect the timings, compare the light curves with published ones, and make the figures.

Reads data/p109 (bench outputs) and data/p107 (published light curves) in the main checkout; writes this report's data/ and figures/.
"""
import glob, json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))
REP, ROOT = os.path.dirname(HERE), os.path.abspath(os.path.join(HERE, "..", "..", ".."))
B, LC = f"{ROOT}/data/p109", f"{ROOT}/data/p107/lc/188767865"
SECS = [24, 40, 57]
os.makedirs(f"{REP}/figures", exist_ok=True)


def rel(t, f, ok=None):
    """Finite, unflagged cadences as relative flux - 1 (median-normalised over the sector)."""
    t, f = np.asarray(t, float), np.asarray(f, float)
    ok = np.isfinite(t) & np.isfinite(f) & (True if ok is None else ok)
    return t[ok], f[ok] / np.median(f[ok]) - 1


def series(sec):
    """{name: (time, flux)} for one sector: our reductions, then the published ones."""
    u = np.load(f"{B}/unpopular_s{sec}.npz")
    out = {"unpopular, 1 pixel": rel(u["time"], u["tars1px"]), "unpopular, 3x3": rel(u["time"], u["ap3x3"])}
    g = [p for p in sorted(glob.glob(f"{B}/tglc_s{sec}/lc/**/*.fits", recursive=True))]
    if g:
        d = fits.getdata(g[0], 1)
        ok = (d["TESS_flags"] == 0) & (d["TGLC_flags"] == 0)
        out["TGLC aperture"], out["TGLC PSF"] = rel(d["time"], d["aperture_flux"], ok), rel(d["time"], d["psf_flux"], ok)
    d = fits.getdata(glob.glob(f"{LC}/TARS/*s00{sec}*")[0], "LIGHTCURVE"); out["TARS (published)"] = rel(d["TIME"], d["FLUX"])
    d = fits.getdata(glob.glob(f"{LC}/TESS-SPOC/*s00{sec}*")[0], 1); out["SPOC SAP (published)"] = rel(d["TIME"], d["SAP_FLUX"], d["QUALITY"] == 0)
    d = fits.getdata(glob.glob(f"{LC}/QLP/*s00{sec}*")[0], 1); out["QLP SAP (published)"] = rel(d["TIME"], d["SAP_FLUX"], d["QUALITY"] == 0)
    return out


def binned(t, f, h=2.0):
    """Medians in h-hour bins on a grid shared by every series."""
    k = np.floor(t * 24 / h).astype(int)
    s = pd.Series(f).groupby(k).median()
    return (s.index.values + 0.5) * h / 24, s.values


# timings
rows = []
for s in SECS:
    u, g = json.load(open(f"{B}/unpopular_s{s}.json")), json.load(open(f"{B}/tglc_s{s}.json"))
    rows.append(dict(sector=s, n_cad=u["n_cad"], unpopular_load=u["t_load"], unpopular_1px=u["tars1px"], unpopular_3x3=u["ap3x3"],
                     unpopular_rss_mb=u["maxrss_mb"], tglc_catalogs=g["t_catalogs"], tglc_psf_fits=g["t_psf_fits"], n_fits=g["n_psf_fits"],
                     tglc_ms_per_cadence=1000 * g["t_psf_fits"] / g["n_psf_fits"], tglc_rss_mb=g["maxrss_mb"], tglc_wall_6w=g.get("wall_parallel_fits")))
T = pd.DataFrame(rows); T.to_csv(f"{REP}/data/timings.csv", index=False); print(T.round(3).to_string())

fig, ax = plt.subplots(figsize=(6.4, 4))
for c, lab, col in [("tglc_psf_fits", "TGLC, 50x50 field (shared by all its stars)", "#ee7fac"), ("unpopular_3x3", "unpopular, 3x3 pixels, 256 predictors", "#257de0"),
                    ("unpopular_1px", "unpopular, 1 pixel, 100 predictors", "#8fc1f5")]:
    ax.loglog(T.n_cad, T[c], "o-", color=col, label=lab)
    for x, y in zip(T.n_cad, T[c]):
        ax.annotate(f"{y:,.0f} s" if y >= 10 else f"{y:.2g} s", (x, y), xytext=(0, 7), textcoords="offset points", ha="center", fontsize=8)
ax.set(xlabel="cadences in the sector (30 min, 10 min, 200 s)", ylabel="CPU seconds, one core", ylim=(0.01, 8000), xlim=(900, 15000))
ax.plot(T.n_cad, T.n_cad * T.tglc_ms_per_cadence[0] / 1000, ":", color="#ee7fac", label="TGLC, if every image cost what sector 24's did (run alone)")
ax.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, 1.3), frameon=False)
fig.tight_layout(); fig.savefig(f"{REP}/figures/cost.png", dpi=150)

# light curves
S = {s: series(s) for s in SECS}
names = list(S[24])
fig, axs = plt.subplots(len(names), 3, figsize=(12, 1.5 * len(names)), sharex="col", sharey=True)
q = []
for j, s in enumerate(SECS):
    ref = pd.Series(*binned(*S[s]["TARS (published)"])[::-1])
    for i, n in enumerate(names):
        if n not in S[s]:
            continue
        t, f = S[s][n]
        bt, bf = binned(t, f)
        axs[i, j].plot(bt, 1000 * bf, ".", ms=2.5, color="#257de0" if "published" not in n else "#777777")
        x = pd.Series(bf, bt); both = x.index.intersection(ref.index)
        q.append(dict(sector=s, series=n, n=len(t), p2p_ppt=1000 * 1.4826 * np.median(np.abs(np.diff(f))) / np.sqrt(2),
                      range_ppt=1000 * float(np.subtract(*np.percentile(bf, [95, 5]))), r_with_TARS=float(np.corrcoef(x[both], ref[both])[0, 1])))
        if j == 0:
            axs[i, j].set_ylabel(n.replace(" (", "\n(").replace(", ", ",\n"), fontsize=8)
    axs[0, j].set_title(f"Sector {s}"); axs[-1, j].set_xlabel("time (BTJD)")
lim = 1000 * np.percentile(np.abs(np.concatenate([binned(*v)[1] for d in S.values() for v in d.values()])), 99.5)
axs[0, 0].set_ylim(-lim, lim)
fig.suptitle("Same star (P = 10.06 d): our reductions (blue) and published ones (grey); 2-h medians, ppt", y=1)
fig.tight_layout(); fig.savefig(f"{REP}/figures/light_curves.png", dpi=130)
Q = pd.DataFrame(q); Q.to_csv(f"{REP}/data/lc_quality.csv", index=False)
for c in ["p2p_ppt", "range_ppt", "r_with_TARS"]:
    print(c); print(Q.pivot(index="series", columns="sector", values=c).loc[names].round(2).to_string())
