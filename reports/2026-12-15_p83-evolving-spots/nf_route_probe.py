"""P83: why the early-peaks route stays shut on noise-free declines. For declined stage A stars (5 and 15 d, spots
decaying in 1-3 rotations) whose new-variant decline is only half-lag + vertex, print the candidate nearest the
visible-spot period: its first half-lag terms, frac_vertex_tol over the first 4 teeth, and the other gates.
Writes data/nf_route_probe.csv. Usage: nice -n 15 python nf_route_probe.py"""
import warnings
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
import noise_free_check as N
from noise_free_check import nf, ss, sc, compute_acf, STAGE1_MAX_LAG_FRAC, two_view_guesses, fit_rotation_period, determinism
from alias_metrics import half_lag_contrast_terms

def probe(star):
    warnings.simplefilter("ignore")
    time, valid, orbits, spots, incl = nf.simulate(star)
    t, f = nf.observe(star, star["runs"][0], time, valid, orbits, spots, incl)
    pv = ss.visible_spot_period(spots, t[np.isfinite(f)], star["period"], star["shear"], incl)["p_visible"]
    lags, acf, counts = compute_acf(t, f, return_counts=True)
    l1, a1 = compute_acf(t, f, max_lag_frac=STAGE1_MAX_LAG_FRAC)
    pooled = []
    for name, fn in sc.discover_guess_functions().items():
        if name in sc.DEFAULT_PIPELINE_METHODS:
            pooled += two_view_guesses(fn, t, f, (l1, a1), (lags, acf), n_guesses=sc.N_GUESSES.get(name, sc.N_GUESSES_DEFAULT))
    res = fit_rotation_period(lags, acf, pooled, acf_counts=counts, comb_variant="local_evo_l0x")
    if res.success:
        return None
    c = min(res.candidates, key=lambda c: abs(c.fit.P / pv - 1))
    terms = half_lag_contrast_terms(lags, acf, c.fit.P)
    d = c.diagnostics
    return dict(sim_id=star["sim_id"], period=star["period"], decay_rot=star["decay_rot"], P_fit=c.fit.P, p_visible=pv,
                t1=terms[0], t2=terms[1], t3=terms[2] if terms.size > 2 else np.nan,
                first4=d.get("frac_vertex_tol_first"), frac_tol=d.get("frac_vertex_tol"),
                failed=";".join(k for k, g in c.gate_results.items() if g.get("enabled", True) and not g["passed"]))

if __name__ == "__main__":
    stars = [s for s in nf.build_design() if s["sim_id"].startswith("A_") and s["period"] in (5.0, 15.0)
             and s["setting"] in ("decay_rot=1", "decay_rot=2", "decay_rot=3")]
    for s in stars:
        s["runs"] = [r for r in s["runs"] if r["stage"] == "A"]
    stars = [s for s in stars if int(s["sim_id"][-2:]) < 8]
    with ProcessPoolExecutor(3, initializer=determinism.init_worker) as pool:
        rows = [r for r in pool.map(probe, stars) if r]
    df = pd.DataFrame(rows); df.to_csv("data/nf_route_probe.csv", index=False)
    pd.set_option("display.width", 200); print(df.round(3).to_string())
