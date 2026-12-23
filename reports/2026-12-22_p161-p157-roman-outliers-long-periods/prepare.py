"""Counts for every arm, ranker and condition, the plan's marks, and small per-star tables -> data/. Input: runs/roman_ranker_fixes_v0/*.csv.gz.

    python prepare.py            # needs the answers files (tools/roman_ranker/fixes.py); then `recount()` works from data/ alone
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools" / "roman_ranker"))
import fixes as fx  # noqa: E402
import judge as jd  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

tr, DATA = fx.tr, HERE / "data"
RIGHT, P_MAX = tr.RIGHT, tr.P_MAX
KEYS = ["condition", "arm", "ranker"]
ARMS = ("none", "near5", "fineref", "near5+fineref")
CONDITIONS = ("white_v0", "outliers_mid", "combined_mid", "red_mid")


def repeats(t, period) -> int:
    """Largest number of different stars that get exactly the same period (to 0.001 d) above 5 d."""
    p = pd.Series(np.round(np.asarray(period, float), 3), index=t.index)
    g = t.base[p > 5].groupby(p[p > 5]).nunique()
    return int(g.max()) if len(g) else 0


def counts(t: pd.DataFrame, outcome, period) -> dict:
    s = jd.summary(t, outcome, period)
    o, find = np.asarray(outcome), t.true_period <= P_MAX
    period = np.where(o != "none", np.asarray(period, float), np.nan)
    vis, long, right = find & (t.snr >= tr.NO_SIGNAL), t.true_period.between(10, P_MAX), np.isin(o, RIGHT)
    err = np.abs(period / t.true_period - 1)[right & long]
    n_find = sum(s["n_searchable"].values())
    return dict(right=sum(s["right"].values()), right_pct=100 * sum(s["right"].values()) / n_find, n_find=n_find, bad=s["bad_all"], wrong=s["wrong_all"], n=len(t),
                no_signal=s["told_no_signal"], n_no_signal=int((t.snr < tr.NO_SIGNAL).sum()), beyond=s["beyond_wrong"], n_beyond=s["n_beyond"],
                beyond_right=int((right & (t.true_period > P_MAX)).sum()), short=s["short"], n_slow=s["n_slow"],
                short_worst=max(a / max(b, 1) for a, b in s["short_by_period"].values()),
                right_long=int((right & long).sum()), wrong_long=int(((o != "none") & ~right & long).sum()), n_long=int(long.sum()),
                correct_long=int(((o == "correct") & long).sum()), err_long=100 * float(np.median(err)) if len(err) else np.nan,
                in_list_pct=100 * t.right_in_list[vis].mean(), in_list_long_pct=100 * t.right_in_list[vis & long].mean(), n_visible=int(vis.sum()),
                repeats=repeats(t, period), at_23665=int((np.abs(period - 23.665) < 0.001).sum()))


def table(d: pd.DataFrame) -> pd.DataFrame:
    out = []
    for (cond, arm, ranker, who), t in d.groupby([*KEYS, "who"], sort=False):
        o = np.where(t.told, t.choice_outcome, "none")
        out.append(dict(condition=cond, arm=arm, ranker=ranker, who=who, **counts(t, o, t.choice)))
        if ranker == "frozen" and who == "working":
            out.append(dict(condition=cond, arm=arm, ranker="hand", who=who, **counts(t, t.final_outcome, t.final_period)))
    return pd.DataFrame(out)


def marks(r, base, test: bool = False) -> dict:
    """Marks 2-6 of FIXES_PLAN.md, section 4, against the working ranker without fixes; mark 7 (time) is measured separately."""
    k = 1 if test else 0
    return {n: bool(v) for n, v in dict(
        bad=r.bad <= base.bad + (5, 12)[k] and r.bad <= (45, 135)[k], no_signal=r.no_signal <= 0.01 * r.n_no_signal and r.no_signal <= base.no_signal + (3, 5)[k],
        short=r.short <= 0.005 * r.n_slow and r.short_worst <= 0.01, beyond=r.beyond <= 0.027 * r.n_beyond and r.beyond <= base.beyond + (4, 10)[k],
        repeats=r.repeats <= 3).items()}


def show(c: pd.DataFrame, test: bool = False) -> dict:
    w = c[c.who == "working"].set_index(KEYS)
    V = {}
    for i, r in w[w.index.get_level_values("ranker") != "hand"].iterrows():
        V["|".join(i)] = marks(r, w.loc[(i[0], "none", "frozen")], test)
    f = w[["right", "right_pct", "bad", "no_signal", "short", "beyond", "beyond_right", "in_list_pct", "right_long", "wrong_long", "in_list_long_pct", "err_long", "repeats", "at_23665"]].round(2)
    f["fails"] = [",".join(k for k, v in V.get("|".join(i), {}).items() if not v) for i in f.index]
    print(f.to_string())
    return V


def slim(d: pd.DataFrame, name: str) -> None:
    """Average rankers only; what the figures and the recount need."""
    d = d[(d.who == "working") & d.arm.isin(ARMS) & d.condition.isin(CONDITIONS)].drop(columns=["who", "decay_rot", "bad_if_told", "hand_bad", "top_cand"])
    d.to_csv(DATA / f"{name}.csv.gz", index=False, float_format="%.6g", compression=dict(method="gzip", mtime=0))


def why():
    """Every 23.665-d Lomb-Scargle candidate on white validation stars: where its first ACF peak is and what the comb fit did."""
    out = []
    for m in fx.bd.MAGS:
        c = pd.read_csv(fx.folder("none", "white_v0", "validation", m) / "candidates.csv.gz", low_memory=False)
        c = c[(c.method == "lombscargle") & (abs(c.period - 23.665) < 0.01)]
        fit = np.where(c.fit_error, "failed", np.where(abs(c.fitted_P - c.period) < 1e-6, "unmoved", "moved"))
        out.append(c.assign(mag=m, fit=fit)[["star_id", "mag", "true_period", "outcome", "strength", "t0", "fitted_P", "fit"]])
    pd.concat(out).to_csv(DATA / "why_23665.csv", index=False, float_format="%.7g")


def recount() -> dict:
    """Headline counts straight from the small per-star tables, written apart from ``counts``; every one must agree with the counts files."""
    out = {}
    for split in ("validation", "ranker_test"):
        if not (DATA / f"{split}_stars.csv.gz").exists():
            continue
        d, c = pd.read_csv(DATA / f"{split}_stars.csv.gz"), pd.read_csv(DATA / f"{split}_counts.csv")
        c = c[(c.who == "working") & (c.ranker != "hand")].set_index(KEYS)
        out[split] = {}
        for k, t in d.groupby(KEYS):
            good = t.told & ((t.choice_outcome == "correct") | (t.choice_outcome == "diffrot"))
            near, hidden, reach = (t.true_period >= 10) & (t.true_period <= 24.847), t.snr < 0.1, t.true_period <= 24.847
            r = dict(n=len(t), n_find=reach.sum(), right=(good & reach).sum(), bad=(t.told & (~good | hidden)).sum(), no_signal=(t.told & hidden).sum(), n_no_signal=hidden.sum(),
                     right_long=(good & near).sum(), wrong_long=(t.told & ~good & near).sum(), n_long=near.sum(), beyond_right=(good & ~reach).sum(), beyond=(t.told & ~good & ~reach).sum(),
                     n_beyond=(~reach).sum(), at_23665=(t.told & ((t.choice - 23.665).abs() < 0.001)).sum(), short=(t.told & ~good & (t.choice < 0.35) & (t.true_period > 1)).sum())
            r = {q: int(v) for q, v in r.items()}
            off = {q: (v, int(c.loc[k, q])) for q, v in r.items() if v != int(c.loc[k, q])}
            assert not off, f"{split} {k}: recount and counts differ: {off}"
            out[split]["|".join(k)] = dict(r, right_pct=round(100 * r["right"] / r["n_find"], 2))
    if "ranker_test" in out:      # worked out after judging: right periods when every ranker may give as many bad answers as the working one without fixes
        for cond in ("combined_mid", "white_v0"):
            allowed = out["ranker_test"][f"{cond}|none|frozen"]["bad"]
            for k, t in d[d.condition == cond].groupby(KEYS):
                t = t.sort_values("conf", ascending=False)
                good = t.choice_outcome.isin(["correct", "diffrot"])
                out["ranker_test"]["|".join(k)]["right_at_equal_bad"] = int((good & (t.true_period <= 24.847))[(~good | (t.snr < 0.1)).cumsum() <= allowed].sum())
    return out


def main():
    DATA.mkdir(exist_ok=True)
    why()
    pd.read_csv(fx.OUT / "shapes.csv").to_csv(DATA / "shapes.csv", index=False)
    out = {}
    for split in ("validation", "ranker_test"):
        p = fx.OUT / f"answers_{split}.csv.gz"
        if not p.exists():
            continue
        d = pd.read_csv(p)
        c = table(d)
        c.to_csv(DATA / f"{split}_counts.csv", index=False, float_format="%.6g")
        print(split)
        out[split] = show(c, split == "ranker_test")
        slim(d, f"{split}_stars")
    (DATA / "marks.json").write_text(json.dumps(out, indent=1))
    (DATA / "summary.json").write_text(json.dumps(recount(), indent=1))
    pd.read_csv(fx.OUT / "answers_unseen.csv.gz").to_csv(DATA / "unseen.csv.gz", index=False, float_format="%.6g", compression=dict(method="gzip", mtime=0))
    for f in ("overlap.json", "seconds.csv"):
        if (fx.OUT / f).exists():
            (DATA / f).write_text((fx.OUT / f).read_text())


if __name__ == "__main__":
    main()
