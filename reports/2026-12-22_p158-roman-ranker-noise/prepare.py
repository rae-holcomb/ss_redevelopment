"""Per-condition counts and the plan's verdicts from the per-star answers -> data/. Input: runs/roman_ranker_noise_v0/answers_*.csv.gz (stress.py).

    python prepare.py            # writes data/{conditions,no_signal,dev_stars,...} and data/verdicts.json; re-run is safe
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools" / "roman_ranker"))
import stress as st  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

tr, jd, DATA = st.tr, st.jd, HERE / "data"
N = len(st.bd.MAGS)


def counts(t: pd.DataFrame, outcome, period) -> dict:
    """The plan's counts for one set of answers on one condition."""
    s = jd.summary(t, outcome, period)
    n_find = sum(s["n_searchable"].values())
    vis = (t.true_period <= tr.P_MAX) & (t.snr >= tr.NO_SIGNAL)
    nosig = t.snr < tr.NO_SIGNAL
    return dict(right=sum(s["right"].values()), right_pct=100 * sum(s["right"].values()) / n_find, n_find=n_find,
                **{f"right_{m}": s["right"][m] for m in s["right"]}, wrong=s["wrong_all"], bad=s["bad_all"], told=s["told_all"], n=len(t),
                no_signal=s["told_no_signal"], n_no_signal=int(nosig.sum()), beyond=s["beyond_wrong"], n_beyond=s["n_beyond"],
                short=s["short"], n_slow=s["n_slow"], short_worst=max(a / max(b, 1) for a, b in s["short_by_period"].values()),
                in_list_pct=100 * t.right_in_list[vis].mean(), n_visible=int(vis.sum()))


def all_counts(d: pd.DataFrame) -> pd.DataFrame:
    out = []
    for (cond, ranker, who), t in d.groupby(["condition", "ranker", "who"], sort=False):
        if ranker == "frozen" and who == "working":
            out.append(dict(condition=cond, answers="hand", limit="", who=who, **counts(t, t.final_outcome, t.final_period)))
        for lim in ("main", "strict") if ranker == "retrained" else ("main",):
            o = np.where(t[f"told_{lim}"], t.choice_outcome, tr.ev.NONE)
            out.append(dict(condition=cond, answers=ranker, limit=lim, who=who, **counts(t, o, t.choice)))
    return pd.DataFrame(out)


def checks(r, hand, white_list: float) -> dict:
    """Section 2's five tests, plus the candidate-list one."""
    c = dict(no_signal=r.no_signal <= 0.01 * r.n_no_signal, bad=r.bad <= 45, short=r.short <= 0.005 * r.n_slow and r.short_worst <= 0.01,
             beyond=r.beyond <= 0.027 * r.n_beyond, right=r.right >= hand.right, in_list=r.in_list_pct >= white_list - 5)
    return {k: bool(v) for k, v in c.items()}


def main():
    DATA.mkdir(exist_ok=True)
    d = pd.read_csv(st.NEW / "answers_validation.csv.gz")
    c = all_counts(d)
    c.to_csv(DATA / "conditions.csv", index=False, float_format="%.5g")
    w = c[c.who == "working"].set_index(["condition", "answers", "limit"])
    white = w.loc[("white_v0", "frozen", "main")].in_list_pct
    V = {}
    for cond in c.condition.unique():
        V[cond] = {f"{a}_{lim}": checks(w.loc[(cond, a, lim)], w.loc[(cond, "hand", "")], white) for a, lim in (("frozen", "main"), ("retrained", "main"), ("retrained", "strict"))}
        ok = {k: all(v[x] for x in v if x != "in_list") for k, v in V[cond].items()}
        V[cond]["verdict"] = ("pipeline" if not V[cond]["frozen_main"]["in_list"] else "fine" if ok["frozen_main"] else
                              "retrain" if ok["retrained_main"] or ok["retrained_strict"] else "pipeline")
    (DATA / "verdicts.json").write_text(json.dumps(V, indent=1))
    keep = d[d.who == "working"].drop(columns=["who", "base", "decay_rot"])
    keep.to_csv(DATA / "validation_stars.csv.gz", index=False, float_format="%.6g", compression=dict(method="gzip", mtime=0))
    show = w[["right_pct", "right", "bad", "wrong", "no_signal", "short", "beyond", "in_list_pct", "n_no_signal"]]
    print(show.round(1).to_string())
    print({k: v["verdict"] for k, v in V.items()})
    p = st.NEW / "answers_dev.csv.gz"
    if p.exists():
        e = pd.read_csv(p)
        ec = all_counts(e)
        ec.to_csv(DATA / "dev_counts.csv", index=False, float_format="%.5g")
        e[e.who == "working"].drop(columns=["who", "base"]).to_csv(DATA / "dev_stars.csv.gz", index=False, float_format="%.6g", compression=dict(method="gzip", mtime=0))
        print(ec.round(2).to_string())


if __name__ == "__main__":
    main()
