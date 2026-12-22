"""Extra numbers for the report (not part of the fixed verdicts). Usage: python diagnose_test2.py -> data/test2/checks.json

1. Test 2, paired over stars: new ranker (mean of 3 seeds) minus the current one, at its own and at the quiet-star limit.
2. Exploratory, chosen after seeing test 1: keep a PDCSAP period only if SAP's best candidate agrees within 10%, or if SAP gives the same answer.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

D = Path(__file__).resolve().parent / "data"
S2 = D.parents[1] / "2026-12-22_p139-spoc-step2" / "data"
GOOD = ["correct", "diffrot"]
right, wrong = (lambda o: o.isin(GOOD).to_numpy(float)), (lambda o: (~o.isin([*GOOD, "none"])).to_numpy(float))


def real(f):
    d = pd.read_csv(f, low_memory=False)
    d = d[d.set == "real"].reset_index(drop=True)
    o = [c for c in d if c.endswith("_outcome")]
    d[o] = d[o].fillna("none")
    return d


rng, out = np.random.default_rng(0), {}
for name in ("real130", "kepler195", "kepler195_full_strength"):
    d = real(D / "test2" / name / "per_star_pdcsap.csv.gz")
    ix = rng.integers(0, len(d), (10000, len(d)))
    for ref in ("current", "same"):
        x = {k: sum(f(d[f"new{s}_outcome"]) for s in range(3)) / 3 - f(d[f"{ref}_outcome"]) for k, f in (("right", right), ("wrong", wrong))}
        x["net"] = x["right"] - x["wrong"]
        out[f"{name}: new minus current at {'its own' if ref == 'current' else 'the quiet-star'} limit"] = {k: [round(v.sum(), 1), *np.percentile(v[ix].sum(1), [2.5, 97.5]).round(1).tolist()] for k, v in x.items()}

k = pd.read_csv(D / "test1" / "per_star.csv.gz")
a, b = real(S2 / "per_star_sap.csv.gz"), real(S2 / "per_star_pdcsap.csv.gz")
assert np.allclose(a.true_period, b.true_period)  # same stars, same order
sets = dict(kepler195={w: (k.true_period, k[f"sap_{w}_period"], k[f"pdcsap_{w}_period"], k[f"sap_{w}_outcome"].fillna("none"), k[f"pdcsap_{w}_outcome"].fillna("none")) for w in ("own", "quiet")},
            real130={w: (a.true_period, a[f"{c}_period"], b[f"{c}_period"], a[f"{c}_outcome"], b[f"{c}_outcome"]) for w, c in (("own", "current"), ("quiet", "same"))})
out["exploratory"] = {}
for n, v in sets.items():
    for w, (T, ps, pp, os_, op) in v.items():
        same = (ps / pp - 1).abs() < 0.1
        clash = ps.notna() & pp.notna() & ~same
        r = {}
        for lab, o, m in (("SAP", os_, ps.notna()), ("PDCSAP", op, pp.notna()), ("both agree", op, same), ("PDCSAP unless SAP disagrees", op, pp.notna() & ~clash)):
            r[lab] = [int(right(o[m]).sum()), int(wrong(o[m]).sum())]
            if lab != "SAP":
                q = m & (pp < 10)
                r[lab + ", reported below 10 d"] = [int(right(o[q]).sum()), int(wrong(o[q]).sum())]
        out["exploratory"][f"{n}, {w} limit"] = r
(D / "test2" / "checks.json").write_text(json.dumps(out, indent=1))
for x, y in out.items():
    if x != "exploratory":
        print(x, y)
for x, y in out["exploratory"].items():
    print(x, y)
