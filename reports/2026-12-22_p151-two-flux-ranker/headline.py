"""Headline numbers of the README, recomputed from data/per_star_*.csv.gz alone and compared with the summary tables."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

D = Path(__file__).resolve().parent / "data"
GOOD = ["correct", "diffrot"]
M = ["SAP", "PDCSAP", "both agree", "either one", "agree or strong", "new, full", "new, compact", "either, saved limits, flagged", "SMARTS-trained, SAP", "SMARTS-trained, PDCSAP"]


def right(d, m):
    return (d[f"{m}|period"] / d.true_period - 1).abs().le(.1)  # straight from the periods, not from the stored outcome


S = {w: pd.read_csv(D / f"per_star_{w}.csv.gz") for w in ("dev", "judge")}
out = {}
for w, d in S.items():
    s = pd.read_csv(D / f"summary_{w}.csv").query("limit in ['21', 'own']").set_index("method")
    for m in M:
        r, a = right(d, m), d[f"{m}|period"].notna()
        assert (r.sum(), (a & ~r).sum()) == (s.right[m], s.wrong[m]), (w, m)
        out[f"{w}: {m}"] = f"{int(r.sum())} right / {int((a & ~r).sum())} wrong ({int(d[f'{m}|wrong_both'].sum())} in both)"
d = pd.concat(S.values())
e = "either, saved limits, flagged"
r, P = right(d, e), d[f"{e}|period"]
for g in ("both agree", "SAP only", "PDCSAP only", "disagree"):
    i = d.flag.eq(g)
    out[f"570: {g}"] = f"{int(r[i].sum())} of {int(i.sum())}"
b = d.flag.eq("both agree")
for lab, i in (("both agree, 1 d or longer", b & (P >= 1)), ("both agree, below 1 d, cluster stars", b & (P < 1) & d.source.ne("Kepler")), ("both agree, below 1 d, Kepler stars", b & (P < 1) & d.source.eq("Kepler"))):
    out[f"570: {lab}"] = f"{int(r[i].sum())} of {int(i.sum())}"
p, q = d.pdcsap_first_period, d.pdcsap_reported
for lab, i in (("PDCSAP 7 d or longer, SAP agrees", b), ("PDCSAP 7 d or longer, SAP does not agree", ~b)):
    x = d[q & (p >= 7) & i]
    o = x.pdcsap_first_outcome
    out[f"570: {lab}"] = f"{int(o.isin(GOOD).sum())} of {len(x)} right, {int(o.eq('half').sum())} half, {int(o.eq('double').sum())} double"
out["570: half periods among reported PDCSAP periods"] = f"{int((q & d.pdcsap_first_outcome.eq('half')).sum())} of {int(q.sum())}"
for w, d1 in S.items():
    out[f"{w}: SMARTS-trained PDCSAP half periods"] = int(d1["SMARTS-trained, PDCSAP|outcome"].eq("half").sum())
wb = pd.read_csv(D / "wrong_in_both.csv")
out["570: wrong in both"] = f"{len(wb)}, of them {int((wb.reported < 1).sum())} below 1 d; TARS: {wb.tars_says.value_counts().to_dict()}"
out["seeds alone, mean right minus wrong (judge)"] = pd.read_csv(D / "seeds_judge.csv").groupby("method").net.mean().round(1).to_dict()
(D / "headline.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
