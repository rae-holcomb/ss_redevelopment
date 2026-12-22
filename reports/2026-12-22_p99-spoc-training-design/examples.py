#!/usr/bin/env python3
"""24 example injected SPOC light curves, and what the unchanged pipeline does with them (P99 design; no training data is built).

Each star: a quiet star of the P113 list, one signal drawn from the proposed ranges, injected per sector at native cadence by
multiplication, in SAP (diluted by CROWDSAP) and in PDCSAP (undiluted, added after the correction). Uses the feature-table code for timing.
Usage: examples.py <P113 list csv.gz>    (reads ~200 files from Data_Vault, 2 workers, a few minutes)
"""
import os, sys, time, pickle, tempfile, warnings
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.join(HERE, "..", "..")
for p in ("claude_files", "tools", "benchmarks"): sys.path.insert(0, os.path.join(TOP, p))
import determinism
determinism.pin_blas_threads()
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
from astropy.io import fits
import spot_sim as ss, tess_lc, evaluation as ev
warnings.filterwarnings("ignore")
ROOT = "/Volumes/Data_Vault/p102_quiet_noise/"


def draw(rng, n):
    """Proposed parameter draws (README table). Period stratified in log P."""
    logp = np.log10(.125) + (rng.permutation(n) + rng.uniform(0, 1, n)) / n * (2 - np.log10(.125))
    P = 10 ** logp
    dec = np.where(P < 10, 10 ** rng.uniform(np.log10(3), np.log10(300), n), P * 10 ** rng.uniform(np.log10(.3), np.log10(30), n))
    e = np.sort(rng.uniform(0, 80, (n, 2)), 1); e[:, 1] = np.maximum(e[:, 1], e[:, 0] + 5)
    return pd.DataFrame(dict(P=P, rvar_pct=10 ** rng.uniform(np.log10(.03), np.log10(20), n), decay_d=dec, shear=rng.uniform(-.3, .6, n), minlat=e[:, 0], maxlat=e[:, 1],
                             n_spots=10 ** rng.uniform(np.log10(3), 2, n), incl=np.degrees(np.arccos(rng.uniform(0, 1, n))), seed=rng.integers(1, 2**31, n)))


def signal(r, tobs):
    """Relative flux (mean 0) at tobs (days from the first cadence); amplitude = 5-95% range over the observed times. Returns (s, p_visible, coverage)."""
    sp = ss.random_spots(r.P, tobs[-1] + 1, int(r.seed), r.shear, r.decay_d, r.n_spots, 3e-4, r.minlat, r.maxlat)
    g = np.unique(np.round(tobs * 144)) / 144  # 10-min grid, observed stretches only
    f = ss.spot_flux(sp, g, r.P, r.shear, r.incl)
    f = f - np.median(f); lo, hi = np.percentile(f, [5, 95]); k = r.rvar_pct / 100 / max(hi - lo, 1e-12)
    k = min(k, 0.5 / max(float(ss.covering_fraction(sp, g[::50]).max()), 1e-12))  # at most half the star covered (the build redraws instead of clipping)
    vis = ss.visible_spot_period(sp, g[::3], r.P, r.shear, r.incl)
    return np.interp(tobs, g, f * k), vis, float(np.median(ss.covering_fraction(sp, g[::50])) * k)


def one(job):
    r, paths, tic, tmag = job
    out = []; secs = []; secnums = sorted(int(p.split('-s')[-1][:4]) for p in paths)
    for p in sorted(paths):
        with fits.open(p) as h:
            d = h[1].data; q = (d["QUALITY"] & 175) == 0
            secs.append(dict(t=d["TIME"][q].astype(float), SAP_FLUX=d["SAP_FLUX"][q].astype(float), PDCSAP_FLUX=d["PDCSAP_FLUX"][q].astype(float), crowd=h[1].header.get("CROWDSAP") or 1.0))
    t0 = min(np.nanmin(s["t"]) for s in secs); tall = np.concatenate([s["t"][np.isfinite(s["t"])] - t0 for s in secs])
    t1 = time.perf_counter(); s_all, vis, cov = signal(r, np.sort(tall)); t_sig = time.perf_counter() - t1
    order = np.sort(tall)
    import build_feature_tables as bft, scorecard as sc
    for col in ("SAP_FLUX", "PDCSAP_FLUX"):
        T, F, N = [], [], []
        for s in secs:
            ok = np.isfinite(s["t"]) & np.isfinite(s[col]); t = s["t"][ok] - t0; x = s[col][ok] / np.median(s[col][ok])
            y = x * (1 + np.interp(t, order, s_all) * (s["crowd"] if col == "SAP_FLUX" else 1.0))
            T.append(t); F.append(y / np.median(y) - 1); N.append(x - 1)
        T = np.concatenate(T); te, fe = tess_lc._regrid_mean(T, np.concatenate(F), 1800); _, fn = tess_lc._regrid_mean(T, np.concatenate(N), 1800)
        t_first = te[0]; te = te - te[0]; pr = ev.active_band_period_range(r.P, r.shear, r.minlat, r.maxlat)
        sid = f"ex{int(r.name):02d}_{col[:3]}"
        sc._load = lambda task: (sid, te, fe, float(r.P), pr, dict(mission="TESS"), secnums)
        with tempfile.TemporaryDirectory() as td:
            bft.build_one_star(dict(star_id=sid), td, sc.PIPELINE_METHODS if hasattr(sc, "PIPELINE_METHODS") else ("acf_fft", "lombscargle", "pairwise_histogram"), ev.REL_TOL)
            z = pickle.load(open(f"{td}/{sid}.pkl", "rb"))
        st = z["star"]; c = z["candidates"]
        out.append(dict(ex=int(r.name), tic=tic, Tmag=tmag, flux=col, n_sectors=len(secs), P=r.P, rvar_pct=r.rvar_pct, decay_d=r.decay_d, shear=r.shear, coverage=cov, p_visible=vis["p_visible"],
                        noise_rvar_pct=100 * np.subtract(*np.nanpercentile(fn, [95, 5])), final_period=st["final_period"], outcome=st["final_outcome"], error=st["error"], reach=st.get("acf_reach"),
                        best_cand=int(c.relevance.max()) if len(c) else 0, seconds=st["seconds"], t_signal=t_sig, n_rows=len(c), kb=len(pickle.dumps(c, protocol=5)) / 1024))
        out[-1]["lc"] = (te.astype("f4"), fe.astype("f4"))
        out[-1]["sig"] = np.where(np.isfinite(fe), np.interp(te + t_first, order, s_all), np.nan).astype("f4")
    return out


if __name__ == "__main__":
    q = pd.read_csv(sys.argv[1], low_memory=False); q = q[q.passed].sample(frac=1, random_state=7)
    pick = pd.concat([q[q.n_sectors_used.between(a, b)].head(k) for a, b, k in ((1, 1, 5), (2, 2, 5), (3, 3, 3), (4, 6, 4), (7, 12, 3), (13, 25, 2), (26, 99, 2))])
    pars = draw(np.random.default_rng(99), len(pick)); idx = pd.read_csv(ROOT + "files_index.csv"); idx = idx[(idx["product"] == "spoc") & idx.relpath.str.endswith("lc.fits")]
    jobs = [(pars.iloc[i], [ROOT + p for p in idx[idx.tic == t].relpath], int(t), m) for i, (t, m) in enumerate(zip(pick.tic, pick.Tmag))]
    with ProcessPoolExecutor(2, initializer=determinism.init_worker) as ex: res = sum(ex.map(one, jobs[::-1]), [])
    np.savez_compressed(HERE + "/data/example_lcs.npz", **{f"{r['ex']}_{r['flux']}": np.array([a[r["lc"][0] < 60] for a in (*r["lc"], r["sig"])]) for r in res if r["ex"] in (1, 3, 4, 5, 7, 12, 14)})
    d = pd.DataFrame([{k: v for k, v in r.items() if k not in ("lc", "sig")} for r in res]); d.to_csv(HERE + "/data/examples.csv", index=False, float_format="%.5g")
    pd.set_option("display.width", 250, "display.max_columns", 40); print(d.error.dropna().unique()); print(d.drop(columns=["tic","error","shear","t_signal","coverage"]).round(3).to_string())
