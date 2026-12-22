#!/usr/bin/env python3
"""Tables behind the design figures (P99): SPOC catalogue coverage, longest searchable period, proposed draws, TARS histogram.
Usage: summaries.py <main checkout> . Reads data/p102, data/p113, data/p107 there; writes small tables to data/."""
import os, sys, re
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "claude_files")); sys.path.insert(0, HERE)
import determinism
determinism.pin_blas_threads()
import numpy as np, pandas as pd
import coverage as cov
from examples import draw
M = sys.argv[1] + "/data/"; D = HERE + "/data/"
secs = lambda s: tuple(sorted({int(x) for x in re.findall(r"\d+", str(s)) if int(x) < 1000}))
_c = {}
def pmax(sec):
    """Longest period the pipeline searches (R/2) for idealised 27.4-d sectors with 12.3 d of data per orbit; only the gaps matter."""
    if not sec: return np.nan
    key = tuple(s - sec[0] for s in sec)
    if key not in _c:
        t = np.arange(0, (key[-1] + 1) * 27.4, 1 / 24); s = np.floor(t / 27.4).astype(int); ph = (t % 27.4) % 13.7
        _c[key] = cov.searchable_range(t, np.where(np.isin(s, key) & (ph < 12.3), 0.0, np.nan))["p_max"]
    return _c[key]
q = pd.read_csv(D + "pool_snapshot_9c63225.csv.gz", low_memory=False); q["sec"] = q.sectors.map(secs)
c = pd.read_csv(M + "p102/candidates.csv.gz", low_memory=False); c = c[c.n_spoc > 0].copy(); c["sec"] = c.sectors_spoc.map(secs)
top = pd.read_csv(M + "p113/topup/stars.csv", low_memory=False); top["sec"] = top.sectors_spoc.map(secs)
for d in (q, c, top): d["n_sec"] = d.sec.map(len); d["p_max"] = d.sec.map(pmax)
p = q[q.passed]
keep = pd.concat([c.assign(set="catalogue", w=c.weight), p.assign(set="pool", w=1.0), top.assign(set="topup", w=1.0)])[["set", "w", "Tmag", "n_sec", "p_max"]]
keep.to_csv(D + "coverage.csv.gz", index=False, float_format="%.4g")
for k, g in keep.groupby("set"):
    print(k, len(g), "| P_max >= 10,13.7,15,20,30,50:", [round(float((g.w * (g.p_max >= x)).sum() / g.w.sum()), 3) for x in (10, 13.7, 15, 20, 30, 50)], "| >=4 sec", round(float((g.w * (g.n_sec >= 4)).sum() / g.w.sum()), 3), "Tmag<10", round(float((g.w * (g.Tmag < 10)).sum() / g.w.sum()), 3))
# proposed draw: 2 signals per star, 6 where 13.7 d is searchable (pool + 400 of the 522 top-up stars, the pass count P113 expects); 85% log-uniform inside the star's own searchable range, 15% from there to 100 d
rng = np.random.default_rng(2026); s = pd.concat([p, top.sample(400, random_state=1)], ignore_index=True)[['Tmag', 'p_max']]; k = np.where(s.p_max >= 13.7, 6, 2); s = s.loc[s.index.repeat(k)].reset_index(drop=True); print('stars with 6:', int((k == 6).sum()), 'with 2:', int((k == 2).sum())); d = draw(rng, len(s)).drop(columns="P")
inside = rng.uniform(size=len(s)) < .85; lo = np.where(inside, .125, s.p_max); hi = np.where(inside, s.p_max, 100.0)
d.insert(0, "P", 10 ** rng.uniform(np.log10(lo), np.log10(np.maximum(hi, lo))))
d["decay_d"] = np.where(d.P < 10, 10 ** rng.uniform(np.log10(3), np.log10(300), len(d)), d.P * 10 ** rng.uniform(np.log10(.3), np.log10(30), len(d)))
d["inside"] = inside; d["Tmag"] = s.Tmag; d["p_max"] = s.p_max
d.to_csv(D + "proposed_draws.csv.gz", index=False, float_format="%.4g")
print("draws", len(d), "per bin", np.histogram(d.P, [.125, 1, 3, 10, 12.33, 15.07, 20, 30, 100])[0], "in-range 12.33-15.07:", int((d.inside & d.P.between(12.33, 15.07)).sum()))
t = pd.read_csv(M + "p107/tars_table_2.csv.zip", usecols=["Tmag", "adopted_period", "median_amplitude"]); t = t[t.Tmag < 13.5]
rv = 1.975 * t.median_amplitude  # 5-95% range of a sinusoid of that amplitude
H, _, _ = np.histogram2d(np.log10(t.adopted_period), np.log10(rv), [np.linspace(-1, 2, 61), np.linspace(-2, 1.5, 71)])
np.savez_compressed(D + "tars_hist.npz", H=H.astype(int)); print("TARS Tmag<13.5", len(t), "Rvar 1,5,50,95,99%", np.round(np.percentile(rv, [1, 5, 50, 95, 99]), 3), "in Rvar range", round(float(rv.between(.03, 20).mean()), 4))
