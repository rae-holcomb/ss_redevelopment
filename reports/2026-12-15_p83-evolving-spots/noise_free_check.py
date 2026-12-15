"""P83 diagnosis on noise-free stars (P77 simulator): the stage A spot-lifetime sweep, old vs new comb variant.

Stars: stage A at 5, 15 and 40 d, every spot-lifetime setting, 20 repeats (360 stars, the right panel of P77's
fig_declines). Stage 1 runs once per star; the comb fit runs under local_tol_trim_l0x (default) and local_evo_l0x.
Outcome is scored against the visible-spot period (P77's truth): hit = within 10% of p_visible or its 90% range.
Diagnosis only: nothing is tuned on these stars. Writes data/noise_free_check.csv and data/nf_examples.npz.
Usage: nice -n 15 python noise_free_check.py [--n-workers 3]
"""
import sys, argparse, warnings
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "claude_files"), str(ROOT / "benchmarks"), str(ROOT / "tools")]
import determinism
determinism.pin_blas_threads()
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
import run_noise_free as nf
import scorecard as sc
import spot_sim as ss
from acf_utils import STAGE1_MAX_LAG_FRAC, compute_acf
from comb_fit import fit_rotation_period, failed_gate_names
from guesses import two_view_guesses

VARIANTS = ("local_tol_trim_l0x", "local_evo_l0x")


def hit(P, pv, lo, hi):
    if P is None or not np.isfinite(pv):
        return "none" if P is None else "miss"
    return "hit" if (abs(P / pv - 1) <= 0.1 or (lo * 0.9 <= P <= hi * 1.1)) else "miss"


def one(star):
    warnings.simplefilter("ignore")
    time, valid, orbits, spots, incl = nf.simulate(star)
    run = star["runs"][0]
    t, f = nf.observe(star, run, time, valid, orbits, spots, incl)
    vis = ss.visible_spot_period(spots, t[np.isfinite(f)], star["period"], star["shear"], incl)
    lags, acf, counts = compute_acf(t, f, return_counts=True)
    l1, a1 = compute_acf(t, f, max_lag_frac=STAGE1_MAX_LAG_FRAC)
    pooled = []
    for name, fn in sc.discover_guess_functions().items():
        if name in sc.DEFAULT_PIPELINE_METHODS:
            pooled += two_view_guesses(fn, t, f, (l1, a1), (lags, acf), n_guesses=sc.N_GUESSES.get(name, sc.N_GUESSES_DEFAULT))
    rec = dict(sim_id=star["sim_id"], period=star["period"], decay_rot=star["decay_rot"], p_visible=vis["p_visible"])
    for v in VARIANTS:
        res = fit_rotation_period(lags, acf, pooled, acf_counts=counts, comb_variant=v)
        P = float(res.best_fit.P) if res.success else None
        tag = "old" if v == VARIANTS[0] else "new"
        rec[f"P_{tag}"] = P
        rec[f"out_{tag}"] = hit(P, vis["p_visible"], vis["p_visible_lo"], vis["p_visible_hi"])
        rec[f"gates_{tag}"] = ";".join((res.decline_reason or {}).get("gates", []))
        if res.success:
            best = res.candidates[0]
            rec[f"early_{tag}"] = bool(best.diagnostics.get("passes_early_peaks_route", False))
    return rec, (lags, acf)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--n-workers", type=int, default=3); ap.add_argument("--limit", type=int); a = ap.parse_args()
    stars = [s for s in nf.build_design() if s["sim_id"].startswith("A_")
             and s["period"] in (5.0, 15.0, 40.0) and s["setting"].startswith("decay_rot=")]
    for s in stars:
        s["runs"] = [r for r in s["runs"] if r["stage"] == "A"]
    stars = stars[: a.limit] if a.limit else stars
    print(len(stars), "stars", flush=True)
    recs, ex = [], {}
    with ProcessPoolExecutor(a.n_workers, initializer=determinism.init_worker) as pool:
        for (rec, (lags, acf)) in pool.map(one, stars, chunksize=2):
            recs.append(rec)
            key = f"P{rec['period']:g}_d{rec['decay_rot']:g}"
            if rec["out_old"] == "none" and rec["out_new"] == "hit" and key not in ex:
                ex[key] = dict(rec, lags=lags[::4], acf=acf[::4])
    out = Path(__file__).parent / "data"
    pd.DataFrame(recs).to_csv(out / "noise_free_check.csv", index=False)
    np.savez_compressed(out / "nf_examples.npz", **{f"{k}|{f}": np.asarray(v[f]) for k, v in ex.items()
                                                   for f in ("lags", "acf", "P_new", "p_visible", "period", "decay_rot")})
    print(pd.crosstab([pd.DataFrame(recs).period, pd.DataFrame(recs).decay_rot],
                      [pd.DataFrame(recs).out_old, pd.DataFrame(recs).out_new]))
