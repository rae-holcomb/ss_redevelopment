"""Roman ranker, step 3: the frozen models on the romrot_v2a dev stars against the installed baseline (PLAN.md, sections 5-7). Run once.

    python tools/roman_ranker/judge.py      # -> <report>/data/{dev_stars,dev_seeds}.csv.gz and verdict.json
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import train as tr  # noqa: E402  pins BLAS threads before numpy
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

bd, ev = tr.bd, tr.ev
REPORT = Path(os.environ.get("ROMAN_REPORT", bd.ROOT / "reports" / "2026-12-22_p145-roman-ranker"))
P_BINS = [0.1, 0.3, 1, 3, 10, tr.P_MAX, 35.5, 200]
SLOW_BINS, SHORT = [1, 3, 10, tr.P_MAX, 35.5, 200], 0.35


def false_short(period, outcome, true_period) -> np.ndarray:
    o = np.asarray(outcome)
    return (o != ev.NONE) & ~np.isin(o, tr.RIGHT) & (np.asarray(period) < SHORT) & (np.asarray(true_period) > 1)


def summary(t: pd.DataFrame, outcome, period) -> dict:
    """Every count the plan asks for, for one set of answers (outcome 'none' = declined) on all dev light curves."""
    o = np.asarray(outcome)
    d = pd.DataFrame(dict(mag=t.mag, P=t.true_period, right=np.isin(o, tr.RIGHT), correct=o == ev.CORRECT, told=o != ev.NONE,
                          bad=tr.bad(o, t.snr), short=false_short(period, o, t.true_period), snr=t.snr))
    d["wrong"] = d.told & ~d.right
    find, beyond, slow = d.P <= tr.P_MAX, d.P > tr.P_MAX, d[d.P > 1]
    g = slow.groupby(pd.cut(slow.P, SLOW_BINS), observed=False).short.agg(["sum", "size"])
    return dict(right={int(m): int(x) for m, x in d[find].groupby("mag").right.sum().items()},
                correct={int(m): int(x) for m, x in d[find].groupby("mag").correct.sum().items()},
                wrong_searchable={int(m): int(x) for m, x in d[find].groupby("mag").wrong.sum().items()},
                n_searchable={int(m): int(x) for m, x in d[find].groupby("mag").size().items()},
                bad={int(m): int(x) for m, x in d.groupby("mag").bad.sum().items()}, bad_all=int(d.bad.sum()), wrong_all=int(d.wrong.sum()),
                told_all=int(d.told.sum()), right_all=int(d.right.sum()),
                told_no_signal=int((d.told & (d.snr < tr.NO_SIGNAL)).sum()), right_no_signal=int((d.right & (d.snr < tr.NO_SIGNAL)).sum()),
                beyond_wrong=int((beyond & d.wrong).sum()), beyond_told=int((beyond & d.told).sum()), n_beyond=int(beyond.sum()),
                short=int(slow.short.sum()), n_slow=len(slow), short_by_mag={int(m): int(x) for m, x in slow.groupby("mag").short.sum().items()},
                short_by_period={f"{i.left:g}-{i.right:g}": [int(a), int(b)] for i, (a, b) in zip(g.index, g.to_numpy())})


def verdict(r: dict, h: dict) -> dict:
    """The plan's tests for one ranker summary against the hand-set checks."""
    gain = {m: 100 * (r["right"][m] - h["right"][m]) / h["n_searchable"][m] for m in h["right"]}
    out = dict(gain_points=gain, mean_gain=float(np.mean(list(gain.values()))), beyond_rate=r["beyond_wrong"] / r["n_beyond"],
               short_rate=r["short"] / r["n_slow"], short_worst_bin=max(a / max(b, 1) for a, b in r["short_by_period"].values()))
    out.update(useful_right=out["mean_gain"] >= 5 and min(gain.values()) >= 0, useful_bad=r["bad_all"] <= 125, useful_beyond=out["beyond_rate"] <= 0.027,
               short_exceeded=out["short_rate"] > 0.005 or out["short_worst_bin"] > 0.01)
    out["useful"] = out["useful_right"] and out["useful_bad"] and out["useful_beyond"]
    return {k: (bool(v) if isinstance(v, (bool, np.bool_)) else v) for k, v in out.items()}


def told(t: pd.DataFrame, limit: float) -> np.ndarray:
    return np.where(t.conf > limit, t.choice_outcome, ev.NONE)


def lucky(t: pd.DataFrame, answered) -> float:
    """Expected right answers by luck: answers in windows of the success window's log-width just below and just above it, halved (P145)."""
    a = t[answered]
    lo, hi = np.log(np.minimum(a.period_lo, a.true_period) * 0.9), np.log(np.maximum(a.period_hi, a.true_period) * 1.1)
    x, w = np.log(a.choice), hi - lo
    return float((((x >= lo - w) & (x < lo)) | ((x > hi) & (x <= hi + w))).sum() / 2)


def mean_summary(d: list) -> dict:
    """Mean over seeds of nested count dicts."""
    if isinstance(d[0], dict):
        return {k: mean_summary([x[k] for x in d]) for k in d[0]}
    if isinstance(d[0], list):
        return np.mean(d, axis=0).tolist()
    return float(np.mean(d))


def check_baseline(t: pd.DataFrame) -> dict:
    """Our hand-set answers against the installed baseline, light curve by light curve."""
    out = {}
    for name in ("romrot_v2a", "romrot_beyond_v2a"):
        for m in bd.MAGS:
            ps = pd.read_csv(bd.ROOT / "benchmarks" / "baselines" / f"{name}_m{m}_v10_tables" / "per_star.csv").set_index("star_id")
            g = t[(t.mag == m) & ((t.true_period > 35.5) == ("beyond" in name))].set_index("base")
            base = json.loads((bd.ROOT / "benchmarks" / "baselines" / f"{name}_m{m}_v10.json").read_text())["final"]["overall"]
            assert set(ps.index) == set(g.index)
            same = np.allclose(ps.final_period, g.final_period.loc[ps.index], rtol=1e-9, atol=0, equal_nan=True) and (ps.final_outcome == g.final_outcome.loc[ps.index]).all()
            rate = max(abs(base[k] - (g.final_outcome == k).mean()) for k in ("correct", "diffrot", "wrong", "none"))
            assert same and rate < 1e-12, (name, m, rate)
            out[f"{name}_m{m}"] = len(g)
    return out


def main() -> int:
    fz = json.loads(tr.FROZEN.read_text())
    files = sorted(f for k in fz["seeds"] for f in tr.folder(fz["rule"], 2000, k).glob("*_f*.json"))
    assert hashlib.sha256(b"".join(f.read_bytes() for f in files)).hexdigest() == fz["models_sha256"], "models differ from the frozen ones"
    rows = bd.v2a.load()
    rows = rows[rows.eval_set == "dev"]
    c, s = tr.load(["romrot_v2a", "romrot_beyond_v2a"], rows)
    assert len(s) == 9000 and set(s.base) == set(rows.star_id)
    models = [tr.load_models(fz["rule"], 2000, k) for k in fz["seeds"]]
    tabs = {"working": tr.answers(models, c, s, fz["columns"]), **{f"seed{k}": tr.answers([m], c, s, fz["columns"]) for k, m in zip(fz["seeds"], models)}}
    t = tabs["working"]
    out = dict(baseline_check=check_baseline(t), rule=fz["rule"], hand=summary(t, t.final_outcome, t.final_period))
    for lim in ("main", "loose"):
        o = {n: summary(x, told(x, fz["limits"][n][lim]), x.choice) for n, x in tabs.items()}
        o["seed_mean"] = mean_summary([o[f"seed{k}"] for k in fz["seeds"]])
        out[lim] = dict(o, verdict={n: verdict(v, out["hand"]) for n, v in o.items()},
                        lucky={int(m): lucky(t, (t.conf > fz["limits"]["working"][lim]) & (t.mag == m) & (t.true_period <= tr.P_MAX)) for m in bd.MAGS})
    # descriptive: limit set on the dev stars themselves to give the baseline's number of bad answers at each magnitude
    same = {}
    for n, x in tabs.items():
        y = pd.concat([x[x.mag == m].assign(out=lambda d: told(d, tr.limit_for_bad(d.conf, d.bad_if_told, int(d.hand_bad.sum())))) for m in bd.MAGS])
        same[n] = summary(y, y.out, y.choice)
    out["same_bad"] = same
    (REPORT / "data").mkdir(parents=True, exist_ok=True)
    t["told_main"], t["told_loose"] = t.conf > fz["limits"]["working"]["main"], t.conf > fz["limits"]["working"]["loose"]
    keep = dict(index=False, float_format="%.7g", compression=dict(method="gzip", mtime=0))
    t.to_csv(REPORT / "data" / "dev_stars.csv.gz", **keep)
    pd.concat([x.assign(seed=n)[["star_id", "seed", "choice", "choice_outcome", "conf"]] for n, x in tabs.items() if n != "working"]).to_csv(REPORT / "data" / "dev_seeds.csv.gz", **keep)
    (REPORT / "data" / "verdict.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(dict(hand=out["hand"], main=out["main"]["working"], main_seed_mean=out["main"]["seed_mean"], verdict=out["main"]["verdict"], lucky=out["main"]["lucky"]), indent=0))
    return 0


if __name__ == "__main__":
    sys.exit(main())
