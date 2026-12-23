#!/usr/bin/env python3
"""P138 step 6: what removing the suspects would change. Reads only; writes data/p138/impact.json (main checkout). Nothing is removed.

Usage: python tools/quiet_stars/eclipse_impact.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(REPO / "claude_files"), str(HERE)]

import pandas as pd  # noqa: E402

import catalogs as cat  # noqa: E402
import spoc_list as sl  # noqa: E402

MAIN = cat.main_checkout()
VERDICTS = REPO / "tools" / "quiet_stars" / "eclipse_verdicts.csv"
TABLE = dict(sap="p139b_sap", pdcsap="p139c_pdcsap")


def main() -> dict:
    v = pd.read_csv(VERDICTS)
    sets = dict(clear=set(v.tic[v.verdict.eq("clear")]), clear_and_doubtful=set(v.tic[v.verdict.isin(["clear", "doubtful"])]))
    q = pd.read_csv(sl.LIST_OUT, low_memory=False)
    out = dict(pool=dict(now=int(q.in_pool.sum())), rankers={})
    for name, drop in sets.items():
        f = q.copy()
        f["drop_reason"] = f.drop_reason.where(~f.tic.isin(drop), "eclipsing_binary")
        f = sl.add_pool(f)
        a, b = q.set_index("tic").pool_weight, f.set_index("tic").pool_weight
        keep = q.tic[q.in_pool & ~q.tic.isin(drop)]
        out["pool"][name] = dict(n_removed=len(drop), n_pool=int(f.in_pool.sum()), other_stars_leaving=int((q.in_pool.values & ~f.in_pool.values & ~q.tic.isin(drop).values).sum()),
                                 weight_share_removed=float(a[list(drop)].sum() / a.sum()), max_weight_change=float((b[keep] / a[keep] - 1).abs().max()),
                                 strata={k: [int(x), int((f.in_pool & f.cov_stratum.eq(k)).sum())] for k, x in q[q.in_pool & q.cov_stratum.isin(set(q.cov_stratum[q.tic.isin(drop)]))].cov_stratum.value_counts().items()})
    for flux, tab in TABLE.items():
        o = pd.read_csv(MAIN / "runs" / "own_ranker_v0" / flux / "oof_stars.csv.gz")
        s = pd.read_csv(MAIN / "runs" / tab / "stars.csv.gz", low_memory=False).set_index("star_id")
        o["tic"], o["k"] = o.star_id.str.extract(r"q(\d+)_")[0].astype(int), o.star_id.str.extract(r"_s(\d+)")[0].astype(int)
        lim = json.loads((MAIN / "runs" / "own_ranker_v0" / flux / "model.json").read_text())["limits"]
        quiet = o[o.k.eq(0)]
        r = dict(signals_all=int(o.k.gt(0).sum()))
        for name, drop in dict(all={}, **sets).items():
            g = quiet[~quiet.tic.isin(drop)]
            hand = s.final_outcome[g.star_id]
            r[name] = dict(n_quiet=len(g), hand_rules_report=int(hand.ne("none").sum()), **{f"reported_at_{k}": int((g.conf > x).sum()) for k, x in lim.items()})
        d = o[o.tic.isin(sets["clear_and_doubtful"])]
        r["suspects_used"] = {str(t): dict(quiet_conf=float(g.conf[g.k.eq(0)].iloc[0]), n_signals=int(g.k.gt(0).sum()), hand_outcome=str(s.final_outcome.get(f"q{t}_s0"))) for t, g in d.groupby("tic")}
        out["rankers"][flux] = r
    (MAIN / "data" / "p138" / "impact.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    main()
