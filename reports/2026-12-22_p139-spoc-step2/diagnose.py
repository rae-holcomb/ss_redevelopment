"""Numbers behind the step 2 report, from data/. Usage: python diagnose.py -> data/checks.json, data/strict.csv"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

D = Path(__file__).resolve().parent / "data"
GOOD, W = ("correct", "diffrot"), ("hand", "current", "same", "new0", "new1", "new2")
right, wrong = (lambda o: o.isin(GOOD)), (lambda o: ~o.isin([*GOOD, "none"]))
out, strict = {}, []
for fl in ("sap", "pdcsap"):
    d = pd.read_csv(D / f"per_star_{fl}.csv.gz", low_memory=False)
    d[[f"{w}_outcome" for w in W]] = d[[f"{w}_outcome" for w in W]].fillna("none")
    A, T = d[d.set == "real"].reset_index(drop=True), d[d.set == "train"]
    q, inj = T[~T.is_rotator.astype(bool)], T[T.is_rotator.astype(bool)]
    # paired bootstrap over real rotators: new (mean of seeds) minus the current ranker
    s = {n: (sum(f(A[f"new{k}_outcome"]).astype(float) for k in range(3)) / 3, f) for n, f in (("right", right), ("wrong", wrong))}
    rng = np.random.default_rng(0); I = rng.integers(0, len(A), (10000, len(A)))
    o = {}
    for ref in ("current", "same"):
        x = {n: (v - f(A[f"{ref}_outcome"])).to_numpy(float) for n, (v, f) in s.items()}
        x["net"] = x["right"] - x["wrong"]
        o[f"new_minus_{ref}"] = {n: [round(float(v.sum()), 1), *np.percentile(v[I].sum(1), [2.5, 97.5]).round(1).tolist()] for n, v in x.items()}
    b = pd.cut(A.true_period, [0, 5, 10, 1e3], labels=["<5", "5-10", ">10"])
    o["by_period"] = {str(k): {w: [int(right(g[f"{w}_outcome"]).sum()), int(wrong(g[f"{w}_outcome"]).sum()), len(g)] for w in W} for k, g in A.groupby(b, observed=True)}
    o["wrong_kinds"] = {w: A[f"{w}_outcome"][wrong(A[f"{w}_outcome"])].value_counts().to_dict() for w in W}
    # answers near 13.7 d or its fractions
    near = lambda p, c: (p / c - 1).abs() < 0.1
    ok = q.p_max >= 13.7 * 1.1
    o["quiet"] = {w: dict(answered=int(q[f"{w}_period"].notna().sum()), near13p7=int(near(q[f"{w}_period"], 13.7).sum()), near13p7_searchable=int((near(q[f"{w}_period"], 13.7) & ok).sum()), over10=int((q[f"{w}_period"] > 10).sum()), under1=int((q[f"{w}_period"] < 1).sum())) for w in W}
    o["n_searchable"] = int(ok.sum())
    ib = pd.cut(inj.true_period, [0, 1, 5, 10, 13, 20, 100])
    o["injected"] = {str(k): dict(n=len(g), current=[round(float(f(g.same_outcome).mean()), 3) for f in (right, wrong)], new=[round(float(np.mean([f(g[f"new{j}_outcome"]).mean() for j in range(3)])), 3) for f in (right, wrong)]) for k, g in inj.groupby(ib, observed=True)}
    t = pd.read_csv(D / f"tradeoff_{fl}.csv")
    for n in (20, 30, 40, 50, 60, 70, 80):
        g = t[t.answered == n]; a = g[g.who == "current"].iloc[0]; m = g[g.who != "current"]
        strict.append(dict(flux=fl, answered=n, current_right=int(a.right), current_share=round(a.right / n, 2), new_right=round(m.right.mean(), 1), new_share=round(m.right.mean() / n, 2)))
    out[fl] = o
(D / "checks.json").write_text(json.dumps(out, indent=1))
pd.DataFrame(strict).to_csv(D / "strict.csv", index=False)
if __name__ == "__main__":
    print(json.dumps(out)); print(pd.DataFrame(strict).to_string())
