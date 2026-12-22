"""Small tables and example curves for the notebook, from the pilot's outputs. Run after evaluate.py and recover_injected.py."""
import sys
from pathlib import Path
import json
H = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(H.parents[1] / "tools" / "lc_pilot"))
import evaluate as E  # noqa: E402
import measure as M  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

D = H / "data"
m, k = pd.read_csv(D / "metrics.csv"), pd.read_csv(D / "kept.csv")
stars = pd.read_csv(E.S.OUTFILE).set_index("tic")

# verdict per star, setting and period: worst phase, sector and orbit joins both no rougher than the plain 3x3 aperture (sector medians divided out)
n = m[~m.keep_levels].set_index(["tic", "pipeline"])
rows = []
for (tic, pipe, P), g in k[k.pipeline.isin(["cpm1", "cpm3", "poly3", "tglc_aper_ours", "tglc_psf_ours"])].groupby(["tic", "pipeline", "period"]):
    a, b, kept = n.loc[(tic, pipe)], n.loc[(tic, "raw3")], g.kept_within.min()
    ratio = max(a[c] / b[c] for c in ("jump_sector", "jump_orbit") if np.isfinite(a[c]) and np.isfinite(b[c]))
    rows.append(dict(tic=tic, group=stars.loc[tic, "group"], pipeline=pipe, period=P, kept_min=kept, jump_ratio=ratio, verdict=M.verdict(ratio, 1.0, kept)))
pd.DataFrame(rows).to_csv(D / "verdicts.csv", index=False, float_format="%.5g")

# costs
c = pd.read_json(E.BASE / "cutouts" / "log.jsonl", lines=True).drop_duplicates(["tic", "sector", "size"], keep="last")
u = pd.read_json(E.BASE / "pilot" / "unpopular" / "log.jsonl", lines=True)
t = pd.read_json(E.BASE / "pilot" / "tglc" / "log.jsonl", lines=True).drop_duplicates(["tic", "sector", "variant"], keep="last")
t1 = t[t.variant == "none"]
json.dump(dict(cutouts=len(c), download_gb=c.mb.sum() / 1e3, unpopular_runs=int(u.runs.sum()), unpopular_cpu_h=u.cpu_s.sum() / 3600,
               unpopular_cpu_s_per_star_sector=float(u.cpu_s.sum() / u.runs.sum()), tglc_runs=len(t), tglc_cpu_h=t.fits_cpu_s.sum() / 3600,
               tglc_cpu_s_per_star_sector=float(t1.fits_cpu_s.mean()), cost_ratio=float(t1.fits_cpu_s.mean() / (u.cpu_s.sum() / u.runs.sum()))),
          open(D / "costs.json", "w"), indent=1)

# examples: injected 15-d signal on two quiet stars
ex = {}
for tic in (219394076, 202354345):
    secs = list(map(int, stars.loc[tic, "sectors"].split()))
    for pipe in ("raw3", "cpm3", "poly3"):
        lc = M.normalise(E.ours(tic, secs, pipe, "P15_ph0"), False)
        b = [M.bin_mean(x["time"], x["flux"], 0.25) for x in lc]
        ex[f"{tic}|{pipe}|t"], ex[f"{tic}|{pipe}|f"] = (np.concatenate([x[i] for x in b]).astype(np.float32) for i in (0, 1))
        ex[f"{tic}|{pipe}|s"] = np.repeat([x["sector"] for x in lc], [len(x[0]) for x in b])
    t = ex[f"{tic}|raw3|t"]
    ex[f"{tic}|signal"] = M.slow_signal(t.astype(float), 15.0, 0.02, 0.0).astype(np.float32)
np.savez_compressed(D / "injected_examples.npz", **ex)
print(open(D / "costs.json").read())
v = pd.DataFrame(rows)
print(v.groupby(["pipeline", "period"]).verdict.value_counts().unstack().fillna(0).astype(int))
