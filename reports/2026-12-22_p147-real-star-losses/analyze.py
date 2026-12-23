"""Counts for the report, all from runs/p147/trace.pkl (tools/own_ranker/trace_loss.py). Writes data/*.csv; no validation star IDs.

Usage: python reports/2026-12-22_p147-real-star-losses/analyze.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools" / "own_ranker"))
import trace_loss as tl  # noqa: E402  pins BLAS threads before numpy
import match as mt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import visible as vi  # noqa: E402

DATA = HERE / "data"
ANSWERS = ["correct", "diffrot", "half", "double", "wrong", "none"]
GOOD = ["correct", "diffrot"]
F2 = ("sap", "pdcsap")


def near(a, b, tol=0.1):
    return (np.abs(np.asarray(a, float) / np.asarray(b, float) - 1) <= tol)


def tars(r: pd.DataFrame) -> pd.Series:
    """TARS Table 2 adopted period (another pipeline's answer from the same TESS data)."""
    f, tic = vi.RUN / "tars_ours.pkl", r.star_id.str.extract(r"(\d+)$")[0].astype("int64")
    if not f.exists():
        z = pd.read_csv(tl.vi.pl.MAIN / "data/p107/tars_table_2.csv.zip", usecols=["TICID", "adopted_period"], chunksize=200000)
        pd.concat(x[x.TICID.isin(set(tic))] for x in z).to_pickle(f)
    return tic.map(pd.read_pickle(f).set_index("TICID").adopted_period)


def stages(d: pd.DataFrame) -> None:
    rows = []
    for pct in vi.PCT:  # how the counts move with the strictness of "visible"
        x = d.assign(visible=d.C > d[f"C{pct}"])
        x["stage"] = tl.stage(x)
        for (st, fl), g in x.groupby(["set", "flux"]):
            rows += [dict(percentile=pct, set=st, flux=fl, stage=s, n=int((g.stage == s).sum()), of=len(g)) for s in tl.STAGES]
    pd.DataFrame(rows).to_csv(DATA / "stages.csv", index=False)
    r = d[d.set != "fake"]
    r.groupby(["set", "flux", "stage", "answer"]).size().rename("n").reset_index().to_csv(DATA / "stage_by_answer.csv", index=False)
    r.groupby(["set", "flux", "hand_stage", "hand_answer"]).size().rename("n").reset_index().to_csv(DATA / "stage_hand_rules.csv", index=False)
    b = pd.cut(r.true_period, [0, 1, 5, 10, 20, 100], labels=["<1", "1-5", "5-10", "10-20", ">20"], right=False)
    r.groupby(["flux", b, "stage"], observed=True).size().rename("n").reset_index().to_csv(DATA / "stage_by_period.csv", index=False)


def fakes(d: pd.DataFrame) -> dict:
    k = pd.read_csv(tl.tr.ROOT / "tools/spoc_training/kepler_stars.csv")
    k = k.set_index("TIC" + k.tic.astype(str)).Rper / 1e4  # per cent, 5-95% range, as inj_rvar_pct
    d["true_amp"] = d.inj_rvar_pct.fillna(d.star_id.map(k))
    d["brightness"] = 10 ** (0.4 * d.Tmag)  # a factor 2.512 is one magnitude
    rows, bal = [], []
    base = dict(mt.FACTORS)
    for fl in F2:
        f = d[(d.set == "fake") & (d.flux == fl)]
        real = d[(d.set != "fake") & (d.flux == fl)]
        tests = [("both", real, f, base), ("real130", real[real.set == "real130"], f, base), ("kepler195", real[real.set == "kepler195"], f, base),
                 ("both, long enough only", real[~real.too_short], f[~f.too_short], base), ("kepler195, Kepler's amplitude", real[real.set == "kepler195"], f, dict(true_period=1.4, true_amp=1.4, n_sectors=1.6)),
                 ("kepler195, Kepler's amplitude and brightness", real[real.set == "kepler195"], f, dict(true_period=1.4, true_amp=1.4, n_sectors=1.6, brightness=2.512))]
        for name, a, b, fac in tests:
            mt.FACTORS = fac
            m = mt.match(a, b)
            u, w = a.loc[m.r.unique()], m.groupby("f").w.sum()
            for col, lev in (("stage", tl.STAGES), ("answer", ANSWERS)):
                rows.append(mt.shares(a, b, m, col, lev).assign(test=name, flux=fl, kind=col))
            q = b.loc[w.index]
            bal.append(dict(test=name, flux=fl, n_real=len(a), n_matched=len(u), n_fake=len(q), **{f"{c}_{s}": round(float(v), 4) for c in ("true_period", "B", "n_sectors", "Tmag", "noise") for s, v in (("real", u[c].median()), ("fake", np.interp(.5, (np.cumsum(w[q[c].sort_values().index]) / w.sum()), q[c].sort_values())))}))
        mt.FACTORS = base
        rows.append(pd.DataFrame(dict(level=ANSWERS, real=[real.answer.eq(a).mean() for a in ANSWERS], fake=[f.answer.eq(a).mean() for a in ANSWERS])).assign(test="all stars, not matched", flux=fl, kind="answer"))
    pd.concat(rows).to_csv(DATA / "matched.csv", index=False, float_format="%.4g")
    pd.DataFrame(bal).to_csv(DATA / "matched_balance.csv", index=False)


def wide(d: pd.DataFrame) -> pd.DataFrame:
    """One row per real star with both fluxes."""
    r = d[d.set != "fake"].copy()
    r["tars"] = tars(r)
    keep = ["answer", "answer_period", "first", "first_period", "conf", "stage", "visible", "too_short", "in_table", "proposed", "best_place", "has_half", "has_double", "right", "hand_answer", "strict_answer", "other_method", "C", "C95", "C99", "B"]
    w = r.pivot(index=["set", "star_id", "true_period", "n_sectors", "tars"], columns="flux", values=keep)
    w.columns = [f"{f}_{a}" for a, f in w.columns]
    w = w.reset_index().infer_objects()
    for c in w:
        if c.endswith(("_visible", "_right", "_too_short", "_in_table", "_proposed", "_has_half", "_has_double", "_other_method")):
            w[c] = w[c].astype(bool)
    p, a = w[["sap_answer_period", "pdcsap_answer_period"]].astype(float), w[["sap_answer", "pdcsap_answer"]]
    w["same_period"] = near(p.sap_answer_period, p.pdcsap_answer_period)
    w["reported"] = np.select([w.same_period, p.notna().all(axis=1), p.pdcsap_answer_period.notna(), p.sap_answer_period.notna()], ["both, same", "both, different", "PDCSAP only", "SAP only"], "neither")
    w["right_either"] = w.sap_right | w.pdcsap_right
    w["wrong_any"] = (~a.isin([*GOOD, "none"])).any(axis=1)
    order = {s: i for i, s in enumerate(["too short", "not visible", "never proposed", "lost in the comb fit", "ranked too low", "declined", "right"])}
    w["furthest"] = [max(x, y, key=order.get) for x, y in zip(w.sap_stage, w.pdcsap_stage)]
    return w


def wrong(w: pd.DataFrame) -> pd.DataFrame:
    """Every star with a wrong period in either flux: is the reported period what TESS shows?"""
    x = w[w.wrong_any].copy()
    bad = {f: ~x[f"{f}_answer"].isin([*GOOD, "none"]) for f in F2}
    rep = np.where(bad["pdcsap"], x.pdcsap_answer_period, x.sap_answer_period).astype(float)
    t_ours, t_known = near(x.tars, rep), near(x.tars, x.true_period)
    x["same_wrong_both"] = x.same_period & bad["sap"] & bad["pdcsap"]
    x["right_in_other"] = x.right_either
    x["tars_says"] = np.select([x.tars.isna(), t_ours, t_known], ["not in TARS", "our period", "known period"], "neither")
    x["short_signal"] = (rep < 1) & (x.true_period > 3)
    return x


def gains(d: pd.DataFrame, w: pd.DataFrame) -> dict:
    n = w[~w.right_either]
    o = dict(n=len(w), right_pdcsap=int(w.pdcsap_right.sum()), right_sap=int(w.sap_right.sum()), right_either=int(w.right_either.sum()), furthest=n.furthest.value_counts().to_dict())
    ts = n[n.furthest.eq("too short")]
    vis = ts.sap_visible | ts.pdcsap_visible
    cyc = ts.n_sectors * 25 / ts.true_period
    o["too_short"] = dict(n=len(ts), visible=int(vis.sum()), visible_3cycles=int((vis & (cyc >= 3)).sum()), visible_3cycles_below_27d=int((vis & (cyc >= 3) & (ts.true_period < 27)).sum()), already_proposed=int((ts.sap_proposed | ts.pdcsap_proposed).sum()),
                          visible_and_proposed=int((vis & (ts.sap_proposed | ts.pdcsap_proposed)).sum()), expected_by_chance=round(len(ts) * (1 - .95**2), 1))
    strict = (ts.sap_C > ts.sap_C99) | (ts.pdcsap_C > ts.pdcsap_C99)
    o["too_short"].update(clear=int(strict.sum()), clear_3cycles=int((strict & (cyc >= 3)).sum()), clear_3cycles_pdcsap=int(((ts.pdcsap_C > ts.pdcsap_C99) & (cyc >= 3)).sum()), chance_99=round(len(ts) * (1 - .99**2), 1),
                          wrong_now={f: int((w[f"{f}_too_short"] & ~w[f"{f}_answer"].isin([*GOOD, "none"])).sum()) for f in F2})
    later = n[~n.furthest.isin(["too short", "not visible"])]
    o["a_pretreatment"] = int(n.furthest.eq("not visible").sum())
    o["b_features"] = int(n.furthest.isin(["ranked too low", "declined"]).sum())
    o["c_candidates"] = int(n.furthest.isin(["never proposed", "lost in the comb fit"]).sum())
    o["d_two_fluxes_over_pdcsap"], o["d_two_fluxes_over_sap"] = o["right_either"] - o["right_pdcsap"], o["right_either"] - o["right_sap"]
    fac2 = lambda x, f: x[f"{f}_first"].isin(["half", "double"]) & x[f"{f}_in_table"] & ~x[f"{f}_too_short"]  # noqa: E731
    o["d_factor2_first_choice"] = {f: int(fac2(w, f).sum()) for f in F2}
    o["d_factor2_new_stars"] = int((fac2(later, "sap") | fac2(later, "pdcsap")).sum())
    o["d_right_in_places_2_3"] = {f: int((w[f"{f}_stage"].eq("ranked too low") & w[f"{f}_best_place"].le(3)).sum()) for f in F2}
    o["risk_right_answers_with_half_or_double_candidate"] = {f: [int((w[f"{f}_right"] & (w[f"{f}_has_half"] | w[f"{f}_has_double"])).sum()), int(w[f"{f}_right"].sum())] for f in F2}
    return o


def limit_curve(d: pd.DataFrame) -> None:
    """Right, wrong and quiet stars given a period as the decline limit is lowered: what the declined stars would cost."""
    rows = []
    for fl in F2:
        q = pd.read_csv(vi.RUN / f"quiet_{fl}.csv").conf.fillna(-1)
        r = d[(d.set != "fake") & (d.flux == fl)]
        for t in np.round(np.arange(0, 1, 0.02), 2):
            a = r.conf > t
            rows.append(dict(flux=fl, limit=t, right=int((a & r.first_right).sum()), wrong=int((a & ~r.first_right).sum()), quiet=int((q > t).sum()), n_quiet=len(q)))
    pd.DataFrame(rows).to_csv(DATA / "limit_curve.csv", index=False)


def main() -> None:
    DATA.mkdir(exist_ok=True)
    d = pd.read_pickle(vi.RUN / "trace.pkl")
    d["noise"] = d.B * np.sqrt((1 - d.C) / d.C)  # scatter left at other periods, in units of the amplitude
    stages(d), fakes(d), limit_curve(d)
    w = wide(d)
    x = wrong(w)
    g = gains(d, w)
    g["models"] = {f: json.loads((tl.tr.OUT / f / "model.json").read_text())["limits"] for f in F2}
    g["strict_1pct"] = {f"{s} {f}": [int(w[w.set == s][f"{f}_strict_answer"].isin(GOOD).sum()), int((~w[w.set == s][f"{f}_strict_answer"].isin([*GOOD, "none"])).sum())] for s in ("real130", "kepler195") for f in F2}
    g["wrong"] = dict(stars=len(x), same_wrong_both=int(x.same_wrong_both.sum()), right_in_other=int(x.right_in_other.sum()), tars=x.tars_says.value_counts().to_dict(), tars_when_same_in_both=x[x.same_wrong_both].tars_says.value_counts().to_dict(),
                      confirmed_by_other_flux_or_tars=int((x.same_wrong_both | x.tars_says.eq("our period")).sum()), within_20pct_same_in_both=int((x.same_wrong_both & near(x.pdcsap_answer_period, x.true_period, .2)).sum()), by_answer={f: x[f"{f}_answer"].value_counts().to_dict() for f in F2}, short_signal=int(x.short_signal.sum()), short_signal_both=int((x.short_signal & x.same_wrong_both).sum()))
    q = {f: pd.read_csv(vi.RUN / f"quiet_{f}.csv").set_index("star_id").answer_period for f in F2}
    q = pd.DataFrame(q)
    p_max = pd.read_csv(tl.j.RUNS / "p139b_sap/stars.csv.gz", low_memory=False).set_index("star_id").p_max.reindex(q.index)
    g["quiet"] = dict(n=len(q), sap=int(q.sap.notna().sum()), pdcsap=int(q.pdcsap.notna().sum()), either=int(q.notna().any(axis=1).sum()), both_same=int(near(q.sap, q.pdcsap).sum()), not_searched_to_27d=int((p_max < 27).sum()))
    pdc = d[(d.set != "fake") & (d.flux == "pdcsap") & (d.stage == "declined")]
    g["declined_pdcsap"] = dict(n=len(pdc), above_99=int((pdc.C > pdc.C99).sum()), right_candidate_failed_a_check=int((pdc.right_failed_checks > 0).sum()), period_5_to_16d=int(pdc.true_period.between(5, 16).sum()))
    low = d[(d.set != "fake") & (d.stage == "ranked too low")]
    g["ranked_low"] = {f: dict(n=int((low.flux == f).sum()), **low[low.flux == f].answer.value_counts().to_dict()) for f in F2}
    rel = []
    for s, y in (("both", w), *w.groupby("set")):
        for k, z in y.groupby("reported"):
            rel.append(dict(set=s, reported=k, n=len(z), right_pdcsap=int(z.pdcsap_right.sum()), right_sap=int(z.sap_right.sum()), right_either=int(z.right_either.sum())))
    pd.DataFrame(rel).to_csv(DATA / "agreement.csv", index=False)
    pd.concat([pd.read_csv(vi.RUN / f"seeds_{f}.csv") for f in F2]).to_csv(DATA / "seeds.csv", index=False)
    (DATA / "gains.json").write_text(json.dumps(g, indent=1))
    x.drop(columns=[c for c in x if c.startswith(("sap_C", "pdcsap_C"))]).sort_values("true_period").drop(columns="star_id").to_csv(DATA / "wrong_stars.csv", index=False, float_format="%.5g")
    w.sort_values(["set", "true_period"]).drop(columns="star_id").to_csv(DATA / "per_star_real.csv.gz", index=False, float_format="%.5g")
    d[d.set == "fake"][["star_id", "flux", "true_period", "n_sectors", "Tmag", "B", "C", "C90", "C95", "C99", "inj_rvar_pct", "inj_decay_d", "first_period", "conf", "answer", "stage", "hand_stage"]].to_csv(DATA / "per_star_fake.csv.gz", index=False, float_format="%.5g")
    print(json.dumps(g, indent=1)), print(pd.DataFrame(rel).to_string())


if __name__ == "__main__":
    main()
