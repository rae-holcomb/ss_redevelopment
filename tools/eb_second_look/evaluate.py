#!/usr/bin/env python3
"""P136: stage-by-stage outcomes of the P135 stars, before and after the second look, and the tuning of its two free limits.

Outcome of a period against the label period (10% tolerance, evaluation.REL_TOL): right / x2 (the other factor of two) / wrong / none.
`tune` prints a grid over min_snr and max_depth_scatter on the tuning half. Rule fixed before looking: fewest wrong new periods (EBs and pulsators),
then most EBs at the right period, then the strictest limits.
Usage: evaluate.py tune rows.jsonl | table rows.jsonl [limits.json]
"""
from __future__ import annotations

import itertools
import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "claude_files"))
import eclipse_look as el  # noqa: E402
from evaluation import REL_TOL  # noqa: E402

ERRORS: dict = {}
SNR, SCATTER = (8, 10, 12, 15, 20, 30), (0.15, 0.25, 0.35, 0.5)


def outcome(P, label) -> str:
    if P is None or not np.isfinite(P):
        return "none"
    for k, n in ((1, "right"), (0.5, "x2"), (2, "x2")):
        if abs(P / (k * label) - 1) <= REL_TOL:
            return n
    return "wrong"


def near(ps, label) -> bool:
    return any(outcome(p, label) == "right" for p in ps)


def load(path) -> tuple:
    rows = [json.loads(x) for x in Path(path).read_text().splitlines()]
    s = pd.read_csv(REPO / "datasets" / "proposed" / "p135_periodic_vars.csv").set_index("star_id")
    return rows, s


def table(rows, s, lim, label="label_period") -> pd.DataFrame:
    out = []
    for r in rows:
        if r["error"]:
            ERRORS[r["star_id"]] = r["error"]
            continue
        q = s.loc[r["star_id"]]
        L = q[label]
        P2, m = el.decide(r["looks"], r["p_max"], lim) if r["final_period"] is None else (None, None)
        final = r["final_period"] if r["final_period"] is not None else P2
        out.append(dict(star_id=r["star_id"], cls=q.cls, split=q.split, label=L, p_orb=q.p_orb, depth=q.depth1, check=q.period_check, Tmag=q.Tmag,
                        contratio=q.contratio, weight=q.stratum_weight, n_sectors=r["n_sectors"], in_reach=r["p_min"] <= L <= r["p_max"],
                        proposed=near(r["proposed"], L), passes=near([c["P"] for c in r["candidates"] if c["passed"]], L),
                        before=outcome(r["final_period"], L), after=outcome(final, L), P_before=r["final_period"], P_look=P2,
                        width=None if m is None else m["width"], look_s=r["look_s"]))
    return pd.DataFrame(out)


def tune(rows, s) -> pd.DataFrame:
    res = []
    for a, b in itertools.product(SNR, SCATTER):
        t = table(rows, s, replace(el.Limits(), min_snr=a, max_depth_scatter=b))
        n = t[t.P_look.notna()]
        eb = n.cls.str.startswith("EB_")
        res.append(dict(min_snr=a, max_depth_scatter=b, new=len(n), eb_right=int((n.after[eb] == "right").sum()), eb_x2=int((n.after[eb] == "x2").sum()),
                        eb_wrong=int((n.after[eb] == "wrong").sum()), puls_right=int((n.after[~eb] == "right").sum()), puls_not=int((n.after[~eb] != "right").sum())))
    r = pd.DataFrame(res)
    r["wrong"] = r.eb_wrong + r.puls_not
    return r.sort_values(["wrong", "eb_right", "min_snr", "max_depth_scatter"], ascending=[True, False, False, True])


def main() -> None:
    rows, s = load(sys.argv[2])
    if sys.argv[1] == "tune":
        assert {s.split[r["star_id"]] for r in rows} == {"tune"}, "tuning may only see the tuning half"
        print(tune(rows, s).to_string(index=False))
        return
    lim = el.Limits(**json.loads(Path(sys.argv[3]).read_text())) if len(sys.argv) > 3 else el.Limits()
    t = table(rows, s, lim)
    print(t.groupby("cls")[["in_reach", "proposed", "passes"]].sum().assign(n=t.groupby("cls").size()))
    print(pd.crosstab(t.cls, [t.before]), pd.crosstab(t.cls, [t.after]), sep="\n")


if __name__ == "__main__":
    main()
