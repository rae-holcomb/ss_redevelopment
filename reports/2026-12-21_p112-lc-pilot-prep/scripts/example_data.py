"""Measure the published light curves of the example stars (fetch_published.py) and save small tables and binned curves for the notebook.

Writes data/examples_metrics.csv, data/examples_levels.csv, data/examples_curves.npz and data/tmag_check.csv. Needs data/p112/ in the main checkout.
"""
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "tools" / "lc_pilot"), str(ROOT / "claude_files")]
import select_stars as S  # noqa: E402  (pins BLAS)
import measure as M  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import readers as RD  # noqa: E402
import tess_lc  # noqa: E402

LC = S.K.OUT.parent / "lc"
FILES = {"TESS-SPOC": ("spoc_sap", "spoc_pdcsap"), "QLP": ("qlp",), "TARS": ("tars",), "TGLC": ("tglc_psf", "tglc_aper"),
         "CDIPS": ("cdips_raw", "cdips_pca")}
man = pd.read_csv(S.OUTFILE).set_index("tic")
rows, levels, curves = [], [], {}
for d in sorted(LC.iterdir()):
    tic = int(d.name)
    if tic not in man.index:
        continue
    s = man.loc[tic]
    g = S.ground_lc(tic, s.ra, s.dec) if s.group == "lpv" else None
    if g is not None:
        g = g[g.time.between(s.btjd_start - 20, s.btjd_end + 20)]
        inside = g[g.time.between(s.btjd_start, s.btjd_end)]
        gf = 10 ** (-0.4 * (g.mag - inside.mag.median())) - 1
        curves[f"{tic}|ground|t"], curves[f"{tic}|ground|f"] = g.time.to_numpy(), gf.to_numpy()
    for prov, pipes in FILES.items():
        fs = sorted((d / prov).glob("*.fits")) if (d / prov).exists() else []
        for pipe in pipes if fs else ():
            for keep in (False, True):
                try:
                    lc = RD.read_star(fs, pipe, keep_levels=keep)
                except (RD.LevelsNotAvailable, ValueError) as e:
                    print(tic, pipe, keep, type(e).__name__, str(e)[:90])
                    continue
                j, n = M.joins(lc), M.p2p_noise(lc)
                sec = [x for x in j if x["kind"] == "sector"]
                r = dict(tic=tic, group=s.group, era=s.era, pipeline=pipe, keep_levels=keep, n_sectors=len(lc),
                         jump_sector=np.median([abs(x["jump_slope"]) for x in sec]) if sec else np.nan, n_sector_joins=len(sec),
                         jump_orbit=np.median([abs(x["jump_slope"]) for x in j if x["kind"] == "orbit"] or [np.nan]),
                         p2p_30min_ppt=1e3 * np.median([x["p2p_30min"] for x in n]))
                if g is not None:
                    a = M.ground_agreement(lc, g.time, gf)
                    r |= {f"ground_{k}": a[k] for k in ("slope", "slope_err", "level_error", "scatter", "corr", "n_bins")}
                if s.group == "rotator":
                    r |= {k: v for k, v in M.recovery(lc, s.truth_period).items() if np.isscalar(v)}
                rows.append(r)
                for i, x in enumerate(lc):
                    t, f, _ = M.bin_mean(x["time"], x["flux"], 0.25)
                    curves[f"{tic}|{pipe}|{int(keep)}|{i}|t"], curves[f"{tic}|{pipe}|{int(keep)}|{i}|f"] = t, f
        if prov == "TESS-SPOC" and fs:
            for col, corr, name in (("SAP_FLUX", False, "SAP, as stored"), ("SAP_FLUX", True, "SAP, aperture corrected"), ("PDCSAP_FLUX", True, "PDCSAP")):
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    k = tess_lc.load_tess_star(fs, flux_column=col, keep_levels=True, aperture_correct=corr)
                v = np.array([q["level"] for q in k.meta["per_sector"].values() if "level" in q])
                levels.append(dict(tic=tic, group=s.group, version=name, n=len(v), scatter=v.std(ddof=1) / v.mean(), max_over_min=v.max() / v.min()))
        if prov in ("CDIPS", "TGLC", "QLP", "TARS") and fs:
            for pipe in pipes:
                for f in fs:
                    x = RD.read_sector(f, pipe)
                    m = np.median(x["flux"])
                    levels.append(dict(tic=tic, group=s.group, version=f"{pipe} sector median", n=1, sector=x["sector"], median=m,
                                       scatter=np.nan, max_over_min=np.nan))
pd.DataFrame(rows).to_csv(HERE / "data" / "examples_metrics.csv", index=False, float_format="%.6g")
pd.DataFrame(levels).to_csv(HERE / "data" / "examples_levels.csv", index=False, float_format="%.6g")
np.savez_compressed(HERE / "data" / "examples_curves.npz", **curves)
print(len(rows), "rows")
