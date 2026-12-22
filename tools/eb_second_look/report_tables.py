#!/usr/bin/env python3
"""P136: tables behind the report, from finished runs only. Usage: report_tables.py <data/p114> <runs/p136> <report data dir>

Writes eb_outcomes.csv (one row per star of the P135 sample), eb_recovery.csv (counts and 95% Wilson intervals by split, class, period, depth and
label choice), detections.csv (tests' measurements for every period the second look gave: EB sample and dev sets) and folds.npz (examples).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / "claude_files"), str(REPO / "tools" / "eb_second_look")]
import eclipse_look as el  # noqa: E402
from evaluate import load, table  # noqa: E402

KEYS = ("period", "depth", "snr", "single_snr", "n_eclipses", "present", "depth_scatter", "width", "bump_ratio", "edge_frac", "odd_even_ratio", "sigma")
DEV = {"A full-year": "a_fy", "A assigned": "a_as", "B full-year": "b_fy", "B assigned": "b_as"}


def wilson(k, n, z=1.96):
    if n == 0:
        return np.nan, np.nan
    p, d = k / n, 1 + z * z / n
    c, h = (p + z * z / 2 / n) / d, z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / d
    return max(0, c - h), min(1, c + h)


def recovery(t, **tag) -> list:
    out = []
    for name, g in t:
        for col in ("before", "after"):
            k = int((g[col] == "right").sum())
            lo, hi = wilson(k, len(g))
            w = g.weight.fillna(0)
            out.append(dict(tag, group=name, when=col, n=len(g), right=k, x2=int((g[col] == "x2").sum()), wrong=int((g[col] == "wrong").sum()),
                            none=int((g[col] == "none").sum()), frac=k / len(g), lo=lo, hi=hi, frac_weighted=float(w[g[col] == "right"].sum() / w.sum()) if w.sum() else np.nan))
    return out


def main(p114: str, runs: str, out: str) -> None:
    out = Path(out)
    lim, parts, det, looks, s = el.Limits(), [], [], {}, None
    for f in ("tune", "judge"):
        rows, s = load(f"{p114}/runs/{f}.jsonl")
        looks.update({r["star_id"]: r for r in rows})
        s["label_alt"] = s.label_period_alt.fillna(s.label_period)
        a, b = table(rows, s, lim), table(rows, s, lim, label="label_alt").set_index("star_id")
        parts.append(a.assign(before_alt=b.before.reindex(a.star_id).values, after_alt=b.after.reindex(a.star_id).values))
    t = pd.concat(parts, ignore_index=True)
    t.to_csv(out / "eb_outcomes.csv", index=False)
    for r in t[t.P_look.notna()].itertuples():
        m = el.decide(looks[r.star_id]["looks"], looks[r.star_id]["p_max"], lim)[1]
        det.append(dict(source="EB sample, " + r.split, star_id=r.star_id, outcome=r.after, reported=r.P_look, truth=r.label, **{k: m[k] for k in KEYS}))
    new = pd.read_csv(out / "dev_new_periods.csv")
    for run, k in DEV.items():
        rows = {q["star_id"]: q for q in map(json.loads, open(f"{runs}/{k}/rows.jsonl"))}
        for r in new[new.run == run].itertuples():
            q = rows[r.star_id]["second_look"]
            m = el.decide(q["measurements"] if isinstance(q, dict) else q, np.inf, lim)[1]
            det.append(dict(source="dev " + run, star_id=r.star_id, outcome=r.final_outcome, reported=r.final_period, truth=r.true_period, **{x: m[x] for x in KEYS}))
    pd.DataFrame(det).to_csv(out / "detections.csv", index=False)

    e = t[t.cls.str.startswith("EB_")].copy()
    e["pbin"] = pd.cut(e.p_orb, [0, 1, 3, 10, 1e4], labels=["<1 d", "1-3 d", "3-10 d", ">10 d"]).astype(str)
    e["dbin"] = pd.cut(e.depth, [0, .01, .05, .2, 1e9], labels=["<1%", "1-5%", "5-20%", ">20%"]).astype(str)
    alt = e.assign(before=e.before_alt, after=e.after_alt)
    disputed = e.check.astype(str).str.contains("factor|other|2|differ", case=False)
    rec = []
    for split, q in (("judge", e[e.split == "judge"]), ("tune", e[e.split == "tune"]), ("both", e)):
        d = disputed[q.index]
        for by, g in (("all", [("all EBs", q)]), ("class", q.groupby("cls")), ("period", q.groupby("pbin")), ("depth", q.groupby("dbin")),
                      ("unequal by period", q[q.cls == "EB_unequal"].groupby("pbin")), ("without disputed", q[~d].groupby("cls")),
                      ("label P_orb", alt.loc[q.index].groupby("cls"))):
            rec += recovery(g, split=split, by=by)
    r = pd.DataFrame(rec)
    r.to_csv(out / "eb_recovery.csv", index=False)
    print(e.check.value_counts(), int(disputed.sum()), "disputed EBs")
    pd.set_option("display.width", 220)
    print(r[r.split != "tune"].round(3).to_string(index=False))
    left = e[(e.after == "none")]
    print("EBs still declined", len(left), "beyond reach", int((~left.in_reach).sum()), "in reach, not proposed", int((left.in_reach & ~left.proposed).sum()))
    print("unequal proposed/pass/n", e[e.cls == "EB_unequal"][["proposed", "passes"]].sum().to_dict(), (e.cls == "EB_unequal").sum())


if __name__ == "__main__":
    main(*sys.argv[1:4])
