"""Light curves of failures on the held-out stars, for the notebook. Writes data/examples.npz and data/examples.csv."""
import json
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools" / "lc_pilot"))
import tune_unpopular as T  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pick_unpopular as K  # noqa: E402

m = pd.read_csv(T.E.S.OUTFILE).set_index("tic", drop=False)
cfg = {T.F.name(c): c for c in json.load(open(K.D / "judge.json"))}
A, B = "n100_r1_k200_nopoly", "n25_r1_k5_t5_p10"
l = pd.read_csv(K.D / "judge_answers_by_option.csv")
p = l[l.option == f"{A} + {B} | strongest"]
miss = p[(p.period == 30) & (p.outcome == "none")].sort_values("amp", ascending=False).iloc[0]
bad = p[(p.period >= 7) & ~p.outcome.isin(["correct", "none"])].sort_values("amp", ascending=False).iloc[0]
cases = [("false period, nothing injected", 441715453, 0.0, 0.0, 0.0, [K.NP, K.PO]), ("wrong period", int(bad.tic), bad.period, bad.phase, bad.amp, [A, B]),
         ("missed", int(miss.tic), 30.0, miss.phase, miss.amp, [A, B])]
out, rows, ans = {}, [], pd.concat([K.read("judge")[0]])
for i, (what, tic, P, ph, amp, settings) in enumerate(cases):
    s = m.loc[tic]
    sol = [(k, *T.solved(s, k, [cfg[x] for x in settings], [(P or 1.0, ph)])) for k in map(int, s.sectors.split())]
    for x in settings:
        lc = T.M.normalise([dict(sector=k, camera=0, ccd=0, time=t, flux=T.F.version(q, x, 0 if P else None, amp)) for k, t, q in sol], False)
        b = [T.M.bin_mean(z["time"], z["flux"], 0.25) for z in lc]
        out[f"{i}|{x}|t"], out[f"{i}|{x}|f"] = (np.concatenate([z[j] for z in b]).astype(np.float32) for j in (0, 1))
        q = ans[(ans.tic == tic) & (ans.setting == x) & (ans.period == P) & (ans.amp == amp) & ((ans.phase == ph) | (P == 0))]
        rows.append(dict(case=i, what=what, tic=tic, period=P, phase=ph, amp=amp, setting=x, found=q.found.iloc[0]))
np.savez_compressed(K.D / "examples.npz", **out)
pd.DataFrame(rows).to_csv(K.D / "examples.csv", index=False, float_format="%.5g")
print(pd.DataFrame(rows).to_string())
