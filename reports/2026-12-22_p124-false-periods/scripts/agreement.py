"""Exploratory, thought of after the results: the triple when a period needs two of its three versions to agree. Writes data/agreement.csv."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools" / "lc_pilot"))
import false_rates as FR  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import evaluation as ev  # noqa: E402
import pick_unpopular as K  # noqa: E402

V, SHEAR, LATS = ["NP", "PO", "C"], 0.2, (10.0, 40.0)


def two_agree(ans):
    g = [h for h in K.groups(ans) if len(h) >= 2]
    return max(g, key=len)[0][0] if g else np.nan


RULES = {"current": lambda a: a[0][0], "triple": lambda a: K.combine(a, "vote"), "triple, two must agree": two_agree,
         "current, else two agree": lambda a: a[0][0] if np.isfinite(a[0][0]) else two_agree(a)}
KEY = ["tic", "period", "life", "pattern", "amp"]
s = pd.read_csv(FR.P124.parent / "spots_answers.csv.gz")
s = s[(s.kind == "spots") & s.setting.isin(V)].set_index([*KEY, "setting"])[["found", "contrast"]].unstack("setting")
q = pd.read_csv(FR.FP.D / "answers.csv").set_index(["tic", "setting"])[["found", "contrast"]].unstack("setting")
P = s.index.get_level_values("period").to_numpy()
rows = []
for name, f in RULES.items():
    x = np.array([f(list(zip(a, b))) for a, b in zip(s["found"][V].to_numpy(), s["contrast"][V].to_numpy())])
    c = np.array([ev.classify_period(None if np.isnan(a) else a, b, period_range=ev.active_band_period_range(b, SHEAR, *LATS)) for a, b in zip(x, P)])
    ok, bad = np.isin(c, ["correct", "diffrot"]), np.isin(c, ["half", "double", "wrong"])
    fp = np.array([f(list(zip(a, b))) for a, b in zip(q["found"][V].to_numpy(), q["contrast"][V].to_numpy())])
    k = int(np.isfinite(fp).sum())
    slow = P >= 7
    rows.append(dict(rule=name, success_slow=100 * ok[slow].mean(), bad_slow=100 * bad[slow].mean(), success_fast=100 * ok[~slow].mean(), bad_fast=100 * bad[~slow].mean(), reported_quiet=k, n_quiet=len(fp),
                     lo=100 * FR.binom_range(k, len(fp))[0], hi=100 * FR.binom_range(k, len(fp))[1]))
t = pd.DataFrame(rows)
t.to_csv(FR.FP.D / "agreement.csv", index=False, float_format="%.4g")
print(t.round(1).to_string())
