"""Extra numbers for the report, from data/test1/per_star.csv.gz (not part of the fixed verdict). Usage: python diagnose.py -> data/test1/checks.json"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

D = Path(__file__).resolve().parent / "data" / "test1"
GOOD = ("correct", "diffrot")
d = pd.read_csv(D / "per_star.csv.gz")
out = {}
for f in ("sap", "pdcsap"):
    o, P, T = d[f"{f}_quiet_outcome"].fillna("none"), d[f"{f}_quiet_period"], d.true_period
    bad = ~o.isin([*GOOD, "none"])
    r = {}
    for name, m in (("true<10", T < 10), ("true>=10", T >= 10)):
        r[name] = dict(n=int(m.sum()), right=int((m & o.isin(GOOD)).sum()), wrong=int((m & bad).sum()), half=int((m & o.eq("half")).sum()))
    a = P.notna()
    for name, m in (("answer<5", P < 5), ("answer5-10", P.between(5, 10)), ("answer>10", P > 10)):  # what a catalogue user sees: reliability by REPORTED period
        r[name] = dict(n=int(m.sum()), right=int((m & o.isin(GOOD)).sum()), wrong=int((m & bad).sum()))
    b = d[bad]
    r["wrong_ratio_to_true"] = (P[bad] / T[bad]).round(2).sort_values().tolist()
    r["wrong_near_13.7"] = int((P[bad] / 13.7 - 1).abs().lt(.1).sum())
    r["wrong_reported_shorter"] = int((P[bad] < T[bad]).sum())
    r["share_right"] = round(r["true<10"]["right"] / max((a & (T < 10)).sum(), 1), 2), round(r["true>=10"]["right"] / max((a & (T >= 10)).sum(), 1), 2)
    out[f] = r
# does PDCSAP's cap at 10 d of REPORTED period help? stars whose true period is above 10 d but reported below it
out["slow_reported_fast"] = {f: int(((d.true_period >= 10) & (d[f"{f}_quiet_period"] < 10)).sum()) for f in ("sap", "pdcsap")}
out["both_right"] = int((d.sap_quiet_outcome.isin(GOOD) & d.pdcsap_quiet_outcome.isin(GOOD)).sum())
sp, pp = d.sap_quiet_period, d.pdcsap_quiet_period
ag = (sp / pp - 1).abs() < .1
out["fluxes_agree"] = dict(n=int(ag.sum()), right=int((ag & d.pdcsap_quiet_outcome.isin(GOOD)).sum()))
(D / "checks.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out))
t = pd.read_csv(D / "tradeoff.csv")
print(t[t.answered.isin([20, 40, 60, 70, 80, 90, 100])].assign(share=lambda x: (x.right / x.answered).round(2)).pivot(index="answered", columns="flux", values="share"))
