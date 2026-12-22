"""Star-by-star proof that changes 3 and 4 moved nothing: every value in rows.jsonl and metrics.json, base vs c34."""
import sys; from collections import Counter; from pathlib import Path; import json
sys.path.insert(0,'tools'); import compare_runs_exact as c
for s in ("a_fy","a_as","b_fy","b_as","synth"):
    r=c.compare_scorecards(Path(f"runs/v10/base_{s}"),Path(f"runs/v10/c34_{s}")) 
    # recount without the 500 cap
    st,d=Counter(),[]
    A,B=(c._rows(Path(f"runs/v10/{t}_{s}")) for t in ("base","c34"))
    for k in A: c.walk(A[k],B[k],"r",st,d)
    a,b=(json.loads(Path(f"runs/v10/{t}_{s}/metrics.json").read_text()) for t in ("base","c34"))
    c.walk(a,b,"",st,d,skip_top=("config","runtime"))
    new=[x for x in d if x.endswith("only in B")]; other=[x for x in d if x not in new]
    print(s,"stars",r["n_stars"],"values",r["values_compared"],"changed/removed",len(other),"added",Counter(x.split(":")[0].split(".")[-1] for x in new))
