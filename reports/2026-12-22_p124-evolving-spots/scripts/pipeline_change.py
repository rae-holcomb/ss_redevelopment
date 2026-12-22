"""The tuning's sinusoids scored with the older comb check (P122 tables) and with the current pipeline default, same light curves. Writes data/pipeline_change.csv."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools" / "lc_pilot"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pick_unpopular as K  # noqa: E402
import spots_compare as C  # noqa: E402
from spots_unpopular import F, SETTINGS  # noqa: E402

old = pd.concat([pd.read_csv(K.D / f"{n}_answers.csv") for n in ("stage1", "stage2", "judge")]).drop_duplicates(["setting", *K.KEY])
old = old[old.setting.isin([F.name(c) for c in SETTINGS.values()])]
old["setting"] = old.setting.map({F.name(c): k for k, c in SETTINGS.items()})
new = pd.read_csv(C.D / "sinusoids_answers.csv").rename(columns={"pattern": "phase"})
new = new[new.setting.isin(list(SETTINGS)) & new.period.isin(old.period.unique())]
new.loc[new.period == 0, "phase"] = np.nan
split, rows = pd.read_csv(K.D / "split.csv").set_index("tic").part, []
for tag, a in (("older comb check", old), ("current default", new)):
    a = a.assign(kept=1.0, phase=a.phase.fillna(-1))
    for name, (v, rule) in C.OPTIONS.items():
        if v[0].startswith("ref"):
            continue
        x = K.combined(a, v, rule or "strongest")
        for part in ("tune", "judge"):
            s = K.score(x[x.tic.map(split) == part])
            rows.append(dict(pipeline=tag, part=part, option=name, **{k: s[k] for k in ("correct", "bad", "false", "n", "n_none", "day_correct")}))
t = pd.DataFrame(rows)
t.to_csv(C.D / "pipeline_change.csv", index=False)
print(t.pivot(index=["part", "option"], columns="pipeline", values=["correct", "bad", "false", "day_correct"]).to_string())
