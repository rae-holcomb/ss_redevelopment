"""Differences between the judged options (held-out stars, resampling stars), rotators and false periods. Writes data/pairwise.csv and data/rotator_options.csv."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools" / "lc_pilot"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pick_unpopular as K  # noqa: E402

j = pd.read_csv(K.D / "judge_table.csv")
role = dict(zip(j.option, j.role))
l = pd.read_csv(K.D / "judge_answers_by_option.csv")
l["role"] = l.option.map(role)
s = l[l.period >= 7]
good = (s.outcome == "correct").groupby([s.role, s.tic]).sum().unstack()
draws = np.random.default_rng(0).integers(0, good.shape[1], (4000, good.shape[1]))
rows = []
for a, b in [("single", "current, no polynomial"), ("single_amended, single_net", "current, no polynomial"), ("both current", "current, no polynomial"), ("pair", "single"),
             ("pair", "both current"), ("triple", "pair"), ("triple", "both current"), ("pair_amended", "single_amended, single_net"), ("triple_amended", "pair_amended"),
             ("pair_net", "single_amended, single_net"), ("triple_net", "pair_net"), ("pair_net", "triple")]:
    d = (good.loc[a] - good.loc[b]).to_numpy()
    rows.append(dict(option=a, minus=b, correct_diff=d.sum(), lo=np.percentile(d[draws].sum(1), 2.5), hi=np.percentile(d[draws].sum(1), 97.5)))
pd.DataFrame(rows).to_csv(K.D / "pairwise.csv", index=False)
print(pd.DataFrame(rows).to_string())

r, true, out = pd.read_csv(K.D / "rotator_answers.csv"), pd.read_csv(K.D.parents[2] / "datasets" / "proposed" / "p112_pilot_stars.csv").set_index("tic").truth_period, []
for o in j.option:
    v, _, rule = o.partition(" | ")
    x = K.combined(r, tuple(v.split(" + ")), rule) if rule else r[r.setting == o]
    out += [dict(role=role[o], tic=t, true=true[t], found=p, outcome=K.outcome(p, true[t])) for t, p in zip(x.tic, x.found)]
out = pd.DataFrame(out)
out.to_csv(K.D / "rotator_options.csv", index=False, float_format="%.5g")
print(out[out.outcome != "correct"])
for n in (("stage1", "stage2"), ("judge",)):
    a, _ = K.read(*n)
    f = a[(a.period == 0) & a.found.notna()]
    print(n, "false periods:", f[["tic", "setting", "found", "contrast"]].to_string())
