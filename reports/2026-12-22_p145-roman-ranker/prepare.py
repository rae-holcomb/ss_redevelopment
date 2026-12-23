"""Copies the validation tables next to the report and computes feature importance (mean |SHAP| on validation stars). Needs runs/roman_ranker_v0/."""
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools" / "roman_ranker"))
import train as tr  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

for f in ("label_rules.csv", "sizes.csv", "choice.json", "overlap.json"):
    shutil.copy(tr.OUT / f, HERE / "data" / f)
T = tr.training_tables()
c, s = T["validation"]
rule = tr.json.loads((tr.OUT / "choice.json").read_text())["chosen"]
X = tr.rm.feature_matrix(c, T["columns"])[0]
parts = []
for k in tr.SEEDS:
    m = tr.load_models(rule, 2000, k)
    H = tr.rm.head_features(c, tr.rm.predict(m["ranker"], X), X)
    for kind, M in (("ranker", X), ("head", tr.rm._head_X(H))):
        v = tr.rm.shap_contributions(m[kind], M).drop(columns="bias").abs().mean()
        parts.append(pd.DataFrame(dict(model=kind, seed=k, feature=v.index, share=(v / v.sum()).to_numpy())))
g = pd.concat(parts).groupby(["model", "feature"]).share
pd.DataFrame(dict(share=g.mean(), lo=g.min(), hi=g.max())).reset_index().sort_values(["model", "share"], ascending=[True, False]).to_csv(HERE / "data" / "importance.csv", index=False)
