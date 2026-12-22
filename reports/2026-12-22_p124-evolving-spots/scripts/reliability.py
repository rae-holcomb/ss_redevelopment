"""How often an option is right when it answers, and how it does on signals the reference could recover; 95% ranges from resampling stars. Writes data/reliability.csv."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools" / "lc_pilot"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import spots_compare as C  # noqa: E402

o = pd.read_csv(C.D / "options.csv.gz")
q = o[(o.kind == "spots") & (o.period >= 7)].copy()
q["ok"], q["ans"] = q.result == "success", q.result != "none"
K = ["tic", "period", "life", "pattern", "amp"]
ref = q[q.option == "reference"].set_index(K).ok.rename("ref")
q = q.join(ref, on=K)
tics = sorted(q.tic.unique())
draws = np.random.default_rng(0).integers(0, len(tics), (4000, len(tics)))


def ratio(top, bottom):
    """Pooled ratio per option and its bootstrap draws."""
    a, b = (x.groupby([q.option, q.tic]).sum().unstack()[tics] for x in (top, bottom))
    return 100 * a.sum(1) / b.sum(1), {k: 100 * a.loc[k].to_numpy()[draws].sum(1) / b.loc[k].to_numpy()[draws].sum(1) for k in a.index}


rows = []
for name, top, bottom in (("right_when_answering", q.ok, q.ans), ("found_of_recoverable", q.ok & q.ref, q.ref), ("half_or_double", q.result == "alias", q.ok | True)):
    v, d = ratio(top.astype(float), bottom.astype(float))
    for k in v.index:
        x = d[k] - d["current"]
        rows.append(dict(measure=name, option=k, value=v[k], minus_current=v[k] - v["current"], lo=np.percentile(x, 2.5), hi=np.percentile(x, 97.5)))
t = pd.DataFrame(rows)
t.to_csv(C.D / "reliability.csv", index=False, float_format="%.4g")
print(t.round(1).to_string())
