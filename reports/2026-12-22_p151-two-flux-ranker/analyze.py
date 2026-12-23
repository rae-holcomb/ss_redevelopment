"""Tables for the report, from runs/p151/scored_{train,dev,judge}.pkl (tools/own_ranker/two_flux.py). The fresh stars are public and listed in the repository; no validation star is used.

Usage: python reports/2026-12-22_p151-two-flux-ranker/analyze.py dev|judge
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools" / "own_ranker"))
import two_flux_compare as tc  # noqa: E402  pins BLAS threads before numpy
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

tf = tc.tf
DATA = HERE / "data"
PBIN = dict(edges=[0, 1, 5, 10, 20, 100], labels=["<1", "1-5", "5-10", "10-20", ">20"])
ABIN = dict(edges=[0, 1000, 3000, 1e9], labels=["Kepler <0.1%", "Kepler 0.1-0.3%", "Kepler >0.3%"])


def per_star(which: str) -> tuple:
    """(one row per star, {method: answers}) with every method's answer at the main limit."""
    tr, x = tc.load(which)
    w, s = x["wide"], x["stars"].assign(star_id=lambda d: "TIC" + d.tic.astype(str)).set_index("star_id")
    s = s.loc[w.index]
    A = {**tc.all_answers(tr, x, tf.LIMITS["main"]), **tc.saved_limit_answers(x)}
    for fl, n in zip(tf.FL, ("SAP", "PDCSAP")):
        t = x[f"smarts_{fl}"].reindex(w.index)
        A[f"SMARTS-trained, {n}"] = pd.DataFrame(dict(period=t.period, outcome=t.outcome.fillna(tf.ev.NONE)))
    d = s[["tic", "source", "period", "amp_ppm", "Tmag", "n_sectors"]].rename(columns=dict(period="true_period"))
    d["period_bin"] = pd.cut(d.true_period, PBIN["edges"], labels=PBIN["labels"], right=False).astype(str)
    d["strength"] = pd.cut(d.amp_ppm, ABIN["edges"], labels=ABIN["labels"], right=False).astype(object).fillna("cluster star")
    d["searchable"] = (x["stars_sap"].set_index("star_id").searchable.astype(bool) | x["stars_pdcsap"].set_index("star_id").searchable.astype(bool)).loc[w.index]
    d["flag"] = tf.group(w)
    for c in ("period", "outcome", "conf", "q", "reported"):
        for fl in tf.FL:
            d[f"{fl}_first_{c}" if c != "reported" else f"{fl}_reported"] = w[f"{fl}_{c}"]
    F = {k: tc.facts(a, w) for k, a in A.items()}
    for k, f in F.items():
        d[f"{k}|period"], d[f"{k}|outcome"], d[f"{k}|wrong_both"] = f.period, f.outcome, f.wrong_both
    return d, F, tr, x


def curves(tr: dict, x: dict) -> pd.DataFrame:
    rows, w = [], x["wide"]
    for n in range(0, 151, 1):
        for k, a in tc.all_answers(tr, x, n).items():
            rows.append(dict(quiet=n, method=k, **tc.count(tc.facts(a, w))))
    return pd.DataFrame(rows)


def main(which: str) -> None:
    DATA.mkdir(exist_ok=True)
    d, F, tr, x = per_star(which)
    d.to_csv(DATA / f"per_star_{which}.csv.gz", index_label="star_id", float_format="%.6g")
    w = x["wide"]
    rows = [dict(limit="own", method=k, **tc.count(f)) for k, f in F.items() if "saved" in k or "SMARTS" in k]
    for name, n in tf.LIMITS.items():
        held = tc.held_out_quiet(tr, n)
        rows += [dict(limit=n, method=k, **tc.count(tc.facts(a, w)), quiet_held_out=held[k]) for k, a in tc.all_answers(tr, x, n).items()]
    pd.DataFrame(rows).to_csv(DATA / f"summary_{which}.csv", index=False)
    pd.DataFrame([dict(seed=q, method=k, **tc.count(tc.facts(a, w))) for q in tf.j.SEEDS for k, a in tc.all_answers(tr, x, tf.LIMITS["main"], q).items()]).to_csv(DATA / f"seeds_{which}.csv", index=False)
    main_methods = tf.RULES + list(tc.NEW)
    pd.DataFrame([dict(method=a, against=b, **tc.paired(F[a], F[b])) for a in main_methods + ["either, saved limits, flagged"] for b in main_methods if a != b]).to_csv(DATA / f"paired_{which}.csv", index=False)
    cells = []
    for col in ("period_bin", "strength"):
        for v, i in d.groupby(col).groups.items():
            cells += [dict(split=col, cell=v, method=k, **tc.count(f.loc[i])) for k, f in F.items()]
    pd.DataFrame(cells).to_csv(DATA / f"cells_{which}.csv", index=False)
    curves(tr, x).to_csv(DATA / f"curves_{which}.csv", index=False)
    f = tc.flags(x)
    f["pdcsap_bin"] = pd.cut(f.pdcsap_period, [0, 8, 10, 100], labels=["<8 d", "8-10 d", ">=10 d"], right=False)
    r = [tc.reliability(f).assign(split="group", period="all")]
    g = f[f.pdcsap_period.notna()].assign(right=lambda z: z.pdcsap_right, half=lambda z: z.pdcsap_outcome.eq("half"), double=lambda z: z.pdcsap_outcome.eq("double"))
    r += [tc.reliability(g.assign(group=g.pdcsap_bin.astype(str))).assign(split="PDCSAP period", period="all")]
    r += [tc.reliability(g[g.group == k].assign(group=lambda z: z.pdcsap_bin.astype(str))).assign(split=f"PDCSAP period, {k}", period="all") for k in ("both agree", "PDCSAP only", "disagree")]
    pd.concat(r).to_csv(DATA / f"flags_{which}.csv", index=False, float_format="%.4g")
    if which == "dev":
        q = tr["wide"][tc.quiet_of(tr)]
        qg = pd.Series(tf.group(q)).value_counts()
        z = tr["wide"][~tc.quiet_of(tr)]
        fk = tc.half_starts(z.pdcsap_period.where(z.pdcsap_reported), z.pdcsap_outcome)
        fk.assign(on="fake signals").pipe(lambda a: pd.concat([a, tc.half_starts(f.pdcsap_period, f.pdcsap_outcome).assign(on="development stars")])).to_csv(DATA / "half_starts.csv", index=False)
        (DATA / "quiet_flags.json").write_text(json.dumps({**{k: int(v) for k, v in qg.items()}, "n": len(q)}, indent=1))
    print(pd.read_csv(DATA / f"summary_{which}.csv").to_string())


if __name__ == "__main__":
    main(sys.argv[1])
