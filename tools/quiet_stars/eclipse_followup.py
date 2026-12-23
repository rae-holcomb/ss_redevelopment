#!/usr/bin/env python3
"""P138 step 5b: closer checks of the suspects that could be real.

  events  -> data/p138/followup_events.csv + pages/followup_*.png: each single dip with SPOC's background and the star's measured position.
             An asteroid or scattered light changes the background at the same moment; an eclipse of the star does not.
  repeat  -> data/p138/followup_repeat.csv: is the dip there at the predicted times in the sectors that were NOT used to find the period?
  catalog -> data/p138/followup_catalog.csv: VSX, Gaia DR3 eclipsing binaries, TESS EB catalogue (Prsa+ 2022) via VizieR and the TESS planet-candidate list
             (NASA Exoplanet Archive), all flagged stars, within 63 arcsec (3 TESS pixels). Small queries by position only.

Usage: nice -n 15 python tools/quiet_stars/eclipse_followup.py events|repeat|catalog
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(REPO / "claude_files"), str(HERE)]
import determinism  # noqa: E402

determinism.pin_blas_threads()

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import eclipse_review as rv  # noqa: E402
import eclipse_screen as es  # noqa: E402

WORK = rv.WORK
#: single dips worth a closer look: (tic, sector, time)
EVENTS = [(85790810, 59, 2914.86), (85790810, 73, 3310.87), (164451679, 67, 3128.67), (164451679, 27, 2041.5), (164405990, 67, 3129.15), (192295951, 18, 1810.82),
          (352380786, 17, 1780.57), (16327737, 46, 2574.5), (292516922, 18, 1806.86), (266658981, 34, 2230.68), (219394049, 13, 1662.66), (219394049, 13, 1677.27),
          (298734389, 40, 2399.89), (298734389, 40, 2414.37), (202506992, 75, 3340.32)]
#: folds worth a closer look
FOLDS = [185014825, 33831432, 349373467, 219394049, 298734389, 167698504, 419993848, 370039641]


def raw(path) -> dict:
    from astropy.io import fits
    with fits.open(path) as h:
        d = h[1].data
        q = np.asarray(d["QUALITY"])
        return dict(q=q) | {k: np.asarray(d[k], float) for k in ("TIME", "SAP_FLUX", "PDCSAP_FLUX", "SAP_BKG", "MOM_CENTR1", "MOM_CENTR2")}


def events() -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from eclipse_recheck import paths
    p = paths()
    rows = []
    fig, axs = plt.subplots(len(EVENTS), 3, figsize=(13, 1.9 * len(EVENTS)))
    for (tic, sec, t0), ax in zip(EVENTS, axs):
        d = raw([f for f in p[tic] if f"-s{sec:04d}" in f][0])
        m = np.abs(d["TIME"] - t0) < 1.3
        x = d["TIME"][m] - t0
        for k, c in (("SAP_FLUX", rv.COL["sap"]), ("PDCSAP_FLUX", rv.COL["pdcsap"])):
            y = d[k][m]
            ax[0].plot(x, 100 * (y / np.nanmedian(y) - 1), ".", ms=2, color=c)
        ref = np.nanmedian(d["SAP_FLUX"][m])
        ax[1].plot(x, 100 * (d["SAP_BKG"][m] - np.nanmedian(d["SAP_BKG"][m])) / ref, "k.", ms=2)
        for k, c in (("MOM_CENTR1", "C2"), ("MOM_CENTR2", "C3")):
            ax[2].plot(x, 1000 * (d[k][m] - np.nanmedian(d[k][m])), ".", ms=2, color=c)
        ax[0].set_title(f"TIC {tic} S{sec} t={t0}: flux (%)", fontsize=7)
        ax[1].set_title("background in the aperture (% of the star's flux)", fontsize=7)
        ax[2].set_title("position on the detector (milli-pixel)", fontsize=7)
        inn, out = np.abs(x) < 0.08, (np.abs(x) > 0.5)
        f = d["SAP_FLUX"][m]
        row = dict(tic=tic, sector=sec, t=t0, dip_pct=100 * (1 - np.nanmedian(f[inn]) / np.nanmedian(f[out])), bkg_change_pct=100 * (np.nanmedian(d["SAP_BKG"][m][inn]) - np.nanmedian(d["SAP_BKG"][m][out])) / ref)
        for k in ("MOM_CENTR1", "MOM_CENTR2"):
            z = d[k][m]
            row[k.lower() + "_mpix"] = 1000 * (np.nanmedian(z[inn]) - np.nanmedian(z[out]))
        rows.append(row)
        for a in ax:
            a.tick_params(labelsize=6)
    fig.tight_layout()
    fig.savefig(rv.PAGES / "followup_events.png", dpi=90)
    pd.DataFrame(rows).round(3).to_csv(WORK / "followup_events.csv", index=False)
    print(pd.DataFrame(rows).round(2).to_string())


def box_z(t, y, P, t0, dur, sig) -> tuple:
    """(depth / its white-noise error, depth, dips with data) of the box at one period and phase; flux outside is zero after flattening."""
    n = np.round((t - t0) / P)
    m = np.abs(t - t0 - n * P) < dur / 2
    if m.sum() < 3:
        return 0.0, np.nan, 0
    d = -float(y[m].mean())
    return d * np.sqrt(m.sum()) / sig, d, int(np.unique(n[m]).size)


def repeat() -> pd.DataFrame:
    """Refit the period on all other sectors near the found one (wide enough for its error: one dip width over the sectors it came from). The null is
    the same search started at 40 other phases, so it has the same number of trials."""
    rows = []
    for tic in FOLDS:
        f, d = rv.passing_fold(tic), rv.load(tic)
        dur = min(f["dur"], 0.12)

        def binned(secs):
            t, y = rv.flat_all(secs)
            return tuple(z[np.isfinite(b)] for b in [es.regular(t, y, es.FOLD_BIN)[1]] for z in (es.regular(t, y, es.FOLD_BIN)[0], b)) if t.size else (t, y)

        t, y = binned([x for x in d["pdcsap"] if x[0] not in f["sectors"]])
        r = dict(tic=tic, P=f["period"], depth=f["depth"], sectors=str(f["sectors"]), n_other=len(d["pdcsap"]) - len(f["sectors"]))
        if t.size > 100:
            sig, y = es.robust_std(y), np.clip(y, -8 * es.robust_std(y), 8 * es.robust_std(y))
            t = t - f["t0"]
            cyc = np.abs(t).max() / f["period"]
            half = dur / max(1.0, (f["n_events"] - 1))
            grid = np.arange(f["period"] - half, f["period"] + half, 0.3 * dur / cyc)

            def best(ph):
                z = [box_z(t, y, q, ph, dur, sig) for q in grid]
                k = int(np.argmax([a[0] for a in z]))
                return grid[k], *z[k]

            r["P_all"], r["z_other"], r["depth_other"], r["n_dips_other"] = best(0.0)
            null = [best(ph)[1] for ph in np.linspace(0.1, 0.9, 40) * f["period"]]
            r.update(n_trials=grid.size, null_max=float(np.max(null)), null_median=float(np.median(null)))
            r["runs"] = "; ".join(f"S{c[0]}-{c[-1]}: {100 * q[1]:.2f}% ({q[2]})" for c in [[x[0] for x in d["pdcsap"]][i[0]:i[-1] + 1] for i in es.chunks([x[0] for x in d["pdcsap"]])]
                                  for q in [box_z(*(lambda u: (u[0] - f["t0"], u[1]))(binned([x for x in d["pdcsap"] if x[0] in c])), r["P_all"], 0.0, dur, sig)] if q[2])
        rows.append(r)
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
    o = pd.DataFrame(rows)
    o.to_csv(WORK / "followup_repeat.csv", index=False, float_format="%.6g")
    return o


def catalog() -> pd.DataFrame:
    import catalogs as cat
    s = rv.suspects()
    c = pd.concat([pd.read_csv(rv.DATA / "p102" / "candidates.csv.gz", usecols=["tic", "ra", "dec", "ruwe", "contratio", "f_giant", "Teff"], low_memory=False)]).drop_duplicates("tic").set_index("tic")
    toi = cat.exoarchive("select tid,toi,tfopwg_disp,pl_orbper,ra,dec from toi")
    eb = cat.prsa_eb_tics()
    rows = []
    for t in s.tic:
        x = c.loc[t]
        r = dict(tic=t, ra=x.ra, dec=x.dec, ruwe=x.ruwe, contratio=x.contratio, giant=x.f_giant, Teff=x.Teff, prsa=t in eb)
        d = cat.angsep_deg(x.ra, x.dec, toi.ra.values, toi.dec.values) * 3600
        near = toi[d < 63]
        r["toi"] = "; ".join(f"TOI {a.toi} {a.tfopwg_disp} P={a.pl_orbper} TIC {a.tid}" for a in near.itertuples())
        v = cat.vsx_cone(x.ra, x.dec, 63 / 3600)
        r["vsx"] = "; ".join(f"{a.Name} {a.Type} P={a.Period} {cat.angsep_deg(x.ra, x.dec, float(a.ra), float(a.dec)) * 3600:.0f}as" for a in v.itertuples()) if len(v) else ""
        g = cat.asu_cone("I/358/veb", x.ra, x.dec, 63 / 3600, "Source,Freq,RA_ICRS,DE_ICRS")
        r["gaia_eb"] = "; ".join(f"{a.Source} P={1 / float(a.Freq):.4f} {cat.angsep_deg(x.ra, x.dec, float(a.RA_ICRS), float(a.DE_ICRS)) * 3600:.0f}as" for a in g.itertuples()) if len(g) else ""
        rows.append(r)
    o = pd.DataFrame(rows)
    o.to_csv(WORK / "followup_catalog.csv", index=False)
    print(len(o), "stars;", o[(o.toi != "") | (o.vsx != "") | (o.gaia_eb != "") | o.prsa].to_string())
    return o


if __name__ == "__main__":
    {"events": events, "repeat": repeat, "catalog": catalog}[sys.argv[1]]()
