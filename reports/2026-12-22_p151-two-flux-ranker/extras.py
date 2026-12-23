"""Flag details over both fresh sets, flags on the answers of the rule and of the new ranker, and what the wrong-in-both answers are. Flags were defined beforehand; the 2P test and the TARS look-up are after the fact.

Usage: python reports/2026-12-22_p151-two-flux-ranker/extras.py
"""
import json

import analyze as an  # sets the paths and pins BLAS threads
import numpy as np
import pandas as pd

tc, tf, DATA = an.tc, an.tf, an.DATA
FZ = json.loads(tf.tm.FROZEN.read_text())
START = FZ["half_flag_start_d"]


def rel(k, n) -> dict:
    lo, hi = tc.wilson(int(k), int(n))
    return dict(n=int(n), right=int(k), share=round(k / n, 3) if n else None, lo=round(lo, 3), hi=round(hi, 3))


def main() -> None:
    D, rows, two, P2 = {}, [], [], []
    for which in ("dev", "judge"):
        d, F, tr, x = an.per_star(which)
        w = x["wide"]
        D[which] = d.assign(set=which)
        for m in (FZ["simple_rule"], FZ["design_name"], "either, saved limits, flagged"):
            a = F[m]
            g = pd.Series(tf.group_of(a.period, w), index=w.index)
            for k in ("both agree", "SAP only", "PDCSAP only", "new"):
                i = g.eq(k)
                rows.append(dict(set=which, method=m, flag=k, **rel(a.right[i].sum(), i.sum()), half=int(a.half[i].sum()), wrong_both=int(a.wrong_both[i].sum())))
        r = d[d.pdcsap_reported]
        ok, hf = r.pdcsap_first_outcome.isin(tc.GOOD), r.pdcsap_first_outcome.eq("half")
        for lab, i in (("PDCSAP below the start", r.pdcsap_first_period < START), ("PDCSAP at or above the start", r.pdcsap_first_period >= START), ("at or above, SAP agrees", (r.pdcsap_first_period >= START) & r.flag.eq("both agree")), ("at or above, SAP does not agree", (r.pdcsap_first_period >= START) & r.flag.ne("both agree"))):
            two.append(dict(set=which, group=lab, **rel(ok[i].sum(), i.sum()), half=int(hf[i].sum()), double=int(r.pdcsap_first_outcome[i].eq("double").sum())))
        m = x["measured"]  # is twice the period stronger in SAP?
        m = m[m.flux.eq("pdcsap")].merge(r[["pdcsap_first_period", "pdcsap_first_outcome"]].reset_index(), on="star_id")
        m = m[m.P_eval.eq(m.pdcsap_first_period)].drop_duplicates("star_id")
        P2.append(m[["star_id", "P_eval", "pdcsap_first_outcome", "sap_2P_over_P", "pdcsap_2P_over_P"]].assign(set=which))
    d = pd.concat(D.values())
    pd.DataFrame(rows).to_csv(DATA / "flags_by_method.csv", index=False)
    pd.DataFrame(two).to_csv(DATA / "half_flag.csv", index=False)
    p = pd.concat(P2)
    p.to_csv(DATA / "twice_the_period.csv", index=False, float_format="%.4g")
    b = d[d["either, saved limits, flagged|wrong_both"]].copy()
    b["reported"] = b["either, saved limits, flagged|period"]
    z = pd.concat(c[c.TICID.isin(set(b.tic))] for c in pd.read_csv(tf.tm.pl.MAIN / "data/p107/tars_table_2.csv.zip", usecols=["TICID", "adopted_period"], chunksize=200000))
    b["tars"] = b.tic.map(z.drop_duplicates("TICID").set_index("TICID").adopted_period)
    b["tars_says"] = np.select([b.tars.isna(), tf.near(b.tars, b.reported), tf.near(b.tars, b.true_period)], ["not in TARS", "our period", "known period"], "another")
    b["contratio"] = b.tic.map(pd.read_csv(tf.tm.HERE / "fresh_stars.csv").set_index("tic").contratio)
    b[["set", "source", "tic", "true_period", "reported", "strength", "contratio", "tars", "tars_says"]].sort_values("true_period").to_csv(DATA / "wrong_in_both.csv", index=False, float_format="%.4g")
    # what a reader needs in one place, straight from the per-star tables
    j = D["judge"]
    slow = {k: int(j[f"{k}|outcome"].isin(tc.GOOD)[j.true_period >= 10].sum()) for k in (*tf.RULES, *tc.NEW)}
    o = dict(searchable={k: int(v.searchable.sum()) for k, v in D.items()}, right_of_searchable={k: int(j[f"{k}|outcome"].isin(tc.GOOD)[j.searchable].sum()) for k in slow}, right_10d_or_more=slow, n_10d_or_more=int((j.true_period >= 10).sum()))
    (DATA / "extras.json").write_text(json.dumps(o, indent=1))
    pd.set_option("display.width", 220)
    print(pd.DataFrame(rows).to_string(), "\n", pd.DataFrame(two).to_string(), "\n", pd.read_csv(DATA / "wrong_in_both.csv").to_string(), "\n", o)
    p["o"] = np.where(p.pdcsap_first_outcome.isin(tc.GOOD), "right", p.pdcsap_first_outcome)
    q = p[p.P_eval >= 5]
    print(q.assign(sap2=q.sap_2P_over_P > 0).groupby("o").sap2.agg(["sum", "size"]))


if __name__ == "__main__":
    main()
