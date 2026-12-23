"""Compare the methods and the flags on one set of fresh stars (P151; definitions in PROTOCOL_TWO_FLUX.md). Imported by the report's scripts.

Usage: python tools/own_ranker/two_flux_compare.py dev     prints the comparison and the choices of the plan
"""
import pickle
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import two_flux as tf  # noqa: E402  pins BLAS threads before numpy
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ev, rm, j2 = tf.ev, tf.rm, tf.j2
GOOD = tf.j.GOOD
NEW = {"new, full": "A", "new, compact": "B"}
STARTS = np.arange(5, 12.01, 0.5)


def load(which: str) -> tuple:
    tr, x = (pickle.load(open(tf.tm.RUN / f"scored_{x}.pkl", "rb")) for x in ("train", which))
    q = tr["wide"][quiet_of(tr)]
    for w in (tr["wide"], x["wide"]):  # the ranks follow from the saved confidences
        for fl in tf.FL:
            w[f"{fl}_q"] = tf.quiet_rank(w[f"{fl}_conf"], q[f"{fl}_conf"])
    return tr, x


def quiet_of(tr: dict) -> pd.Series:
    return tr["wide"].index.str.endswith("_s0")


def all_answers(tr: dict, x: dict, n: int, seed=None) -> dict:
    """{method: answers} with every limit set at n quiet stars. seed: each ranker trained with one seed only."""
    q = quiet_of(tr)
    if seed is None:
        wq, w = tr["wide"][q], x["wide"]
    else:
        tops = {k: {fl: v[f"{fl}_seed{seed}"].rename(columns=dict(period="first_period", outcome="first")) for fl in tf.FL} for k, v in (("t", tr), ("x", x))}
        qc = {fl: tops["t"][fl].conf[q] for fl in tf.FL}
        wq, w = tf.wide(tr["wide"].index[q], tops["t"], qc, dict.fromkeys(tf.FL, 1.0)), tf.wide(x["wide"].index, tops["x"], qc, dict.fromkeys(tf.FL, 1.0))
    out = tf.rule_answers(w, tf.rule_limits(wq, n))
    for name, k in NEW.items():
        k = k if seed is None else f"{k}_seed{seed}"
        out[name] = tf.new_answers(x[k].reindex(w.index), j2.limit(tr[k].conf[q], n))
    return out


def saved_limit_answers(x: dict) -> dict:
    """What the two saved rankers give at their own limits: each alone, and either one (lower quiet rank where they disagree)."""
    w, out = x["wide"], {}
    for fl, n in zip(tf.FL, ("SAP", "PDCSAP")):
        r = w[f"{fl}_reported"]
        out[f"{n}, saved limit"] = pd.DataFrame(dict(period=w[f"{fl}_period"].where(r), outcome=w[f"{fl}_outcome"].where(r, ev.NONE)))
    s, p = w.sap_reported.to_numpy(), w.pdcsap_reported.to_numpy()
    use = np.where(s & p, w.sap_q < w.pdcsap_q, s)
    out["either, saved limits, flagged"] = pd.DataFrame(dict(period=np.where(s | p, np.where(use, w.sap_period, w.pdcsap_period), np.nan), outcome=np.where(s | p, np.where(use, w.sap_outcome, w.pdcsap_outcome), ev.NONE)), index=w.index)
    return out


def facts(a: pd.DataFrame, w: pd.DataFrame) -> pd.DataFrame:
    """right, wrong, and wrong with the same period as the first choice of both saved rankers."""
    right = a.outcome.isin(GOOD)
    wrong = ~right & a.outcome.ne(ev.NONE)
    both = wrong & tf.near(w.sap_period, a.period) & tf.near(w.pdcsap_period, a.period)
    return a.assign(right=right, wrong=wrong, wrong_both=both, half=a.outcome.eq(ev.HALF), double=a.outcome.eq(ev.DOUBLE))


def count(f: pd.DataFrame) -> dict:
    d = {k: int(f[k].sum()) for k in ("right", "wrong", "half", "double", "wrong_both")}
    return dict(n=len(f), **d, wrong_not_both=d["wrong"] - d["wrong_both"], net=d["right"] - d["wrong"])


def paired(f: pd.DataFrame, g: pd.DataFrame, n: int = 10000) -> dict:
    """f minus g on the same stars, bootstrap over stars."""
    assert f.index.equals(g.index)
    r, w = (f[k].to_numpy(int) - g[k].to_numpy(int) for k in ("right", "wrong"))
    ix = np.random.default_rng(0).integers(0, len(r), (n, len(r)))
    o = {}
    for k, v in (("right", r), ("wrong", w), ("net", r - w)):
        o[k] = int(v.sum())
        o[f"{k}_lo"], o[f"{k}_hi"] = np.percentile(v[ix].sum(1), [2.5, 97.5])
    return dict(o, gained=int((r > 0).sum()), lost=int((r < 0).sum()))


def held_out_quiet(tr: dict, n: int) -> dict:
    """Quiet stars given a period when the limit (and the quiet rank) of each block of sky comes from the other four fifths only."""
    q = quiet_of(tr)
    ids = tr["wide"].index[q]
    s = tf.tr.table("sap")[1].set_index("star_id").loc[ids]
    fold, tot = s.block.map(rm.grouped_folds_by_tic(s.block, 5, 0)).to_numpy(), {}
    for k in range(5):
        a, b = ids[fold != k], ids[fold == k]
        m = int(round(n * len(a) / len(ids)))
        w = tr["wide"]
        qc = {fl: w.loc[a, f"{fl}_conf"] for fl in tf.FL}
        x = {}
        for name, i in (("a", a), ("b", b)):
            z = w.loc[i].copy()
            for fl in tf.FL:
                z[f"{fl}_q"] = tf.quiet_rank(z[f"{fl}_conf"], qc[fl])
            x[name] = z
        ans = tf.rule_answers(x["b"], tf.rule_limits(x["a"], m))
        for name, key in NEW.items():
            ans[name] = tf.new_answers(tr[key].loc[b], j2.limit(tr[key].conf[a], m))
        for name, v in ans.items():
            tot[name] = tot.get(name, 0) + int(v.period.notna().sum())
    return tot


def wilson(k: int, n: int) -> tuple:
    if not n:
        return np.nan, np.nan
    z, p = 1.96, k / n
    c, h = p + z * z / 2 / n, z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n)
    return (c - h) / (1 + z * z / n), (c + h) / (1 + z * z / n)


def flags(x: dict) -> pd.DataFrame:
    """Per star with a period in at least one flux: the flag group and both answers."""
    w = x["wide"]
    a = facts(saved_limit_answers(x)["either, saved limits, flagged"], w)
    return a.assign(group=tf.group(w), sap_right=w.sap_reported & w.sap_outcome.isin(GOOD), pdcsap_right=w.pdcsap_reported & w.pdcsap_outcome.isin(GOOD), sap_period=w.sap_period.where(w.sap_reported),
                    pdcsap_period=w.pdcsap_period.where(w.pdcsap_reported), pdcsap_outcome=w.pdcsap_outcome.where(w.pdcsap_reported, ev.NONE), sap_outcome=w.sap_outcome.where(w.sap_reported, ev.NONE))


def reliability(f: pd.DataFrame, by: str = "group") -> pd.DataFrame:
    rows = []
    for g, d in f[f.group != "none"].groupby(by, observed=True):
        k = int(d.right.sum())
        lo, hi = wilson(k, len(d))
        rows.append(dict(group=g, n=len(d), right=k, half=int(d.half.sum()), double=int(d.double.sum()), wrong_both=int(d.wrong_both.sum()), share=k / len(d), lo=lo, hi=hi))
    return pd.DataFrame(rows)


def half_starts(period, outcome) -> pd.DataFrame:
    """For each start of the half-period flag: share of half-period answers and of right answers at or above it."""
    P, o = np.asarray(period, float), np.asarray(outcome)
    P, o = P[np.isfinite(P)], o[np.isfinite(P)]  # reported periods only
    h, r = P[o == ev.HALF], P[np.isin(o, GOOD)]
    return pd.DataFrame([dict(start=s, n_half=len(h), half_flagged=np.mean(h >= s) if len(h) else np.nan, right_flagged=np.mean(r >= s), diff=(np.mean(h >= s) if len(h) else np.nan) - np.mean(r >= s)) for s in STARTS])


def main(which: str) -> None:
    pd.set_option("display.width", 200)
    tr, x = load(which)
    w = x["wide"]
    for name, n in tf.LIMITS.items():
        F = {k: facts(a, w) for k, a in all_answers(tr, x, n).items()}
        t = pd.DataFrame({k: count(f) for k, f in F.items()}).T
        t["quiet_held_out"] = pd.Series(held_out_quiet(tr, n))
        print(f"\n{name}: {n} of 1,493 quiet stars\n{t.to_string()}")
        if name == "main":
            seeds = pd.DataFrame([{k: count(facts(a, w))["net"] for k, a in all_answers(tr, x, n, q).items()} for q in tf.j.SEEDS])
            print("net of each seed alone\n", seeds.to_string())
            for a in ("new, full", "new, compact"):
                for b in tf.RULES:
                    print(a, "minus", b, paired(F[a], F[b]))
    print("\nsaved limits\n", pd.DataFrame({k: count(facts(a, w)) for k, a in saved_limit_answers(x).items()}).T.to_string())
    f = flags(x)
    print(reliability(f).round(2).to_string())
    print(half_starts(f.pdcsap_period, f.pdcsap_outcome).round(2).to_string())
    print(f[f.pdcsap_outcome.ne("none")].groupby([pd.cut(f.pdcsap_period, [0, 5, 6, 7, 8, 9, 10, 12, 16, 100]), "pdcsap_outcome"], observed=True).size().unstack(fill_value=0).to_string())


if __name__ == "__main__":
    main(sys.argv[1])
