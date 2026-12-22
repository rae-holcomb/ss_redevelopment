"""P122: the grids, the rules for combining versions and the selection rule. Written and committed before any tuning result existed.

python tools/lc_pilot/pick_unpopular.py split | stage1 | stage2 | select        (files in reports/2026-12-22_p122-unpopular-tuning/data)
"""
from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fast_unpopular import BASE_NOPOLY, BASE_POLY, name  # noqa: E402

D = Path(__file__).resolve().parents[2] / "reports" / "2026-12-22_p122-unpopular-tuning" / "data"
KNOBS = dict(n=[25, 50, 200, 400], reg=[0.001, 0.01, 1.0, 10.0, 100.0], k=[5, 10, 25, 50, 200])
POLY_KNOBS = dict(terms=[2, 3, 5, 6, 8], preg=[0.001, 0.01, 1.0, 10.0])
SAME = 0.15            # two answers within 15% are the same period
RULES = ("strongest", "vote", "alias", "strict")
KEY = ["tic", "period", "phase", "amp"]
NP, PO = name(BASE_NOPOLY), name(BASE_POLY)


def stage1() -> list:
    out = [BASE_NOPOLY, BASE_POLY]
    for base, knobs in ((BASE_NOPOLY, KNOBS), (BASE_POLY, {**KNOBS, **POLY_KNOBS})):
        out += [{**base, k: v} for k, vals in knobs.items() for v in vals]
    return out


def groups(ans: list) -> list:
    """Answers (period, contrast) merged into groups within SAME of each group's strongest member; strongest group first."""
    g: list = []
    for p, q in sorted((a for a in ans if np.isfinite(a[0])), key=lambda a: -a[1]):
        for h in g:
            if abs(p / h[0][0] - 1) <= SAME:
                h.append((p, q))
                break
        else:
            g.append([(p, q)])
    return g


def combine(ans: list, rule: str) -> float:
    """One period (nan = none) from the pooled answers of several versions; the order of the versions never matters.

    strongest : the answer with the highest half-lag contrast.
    vote      : the period most versions agree on; a tie goes to the highest contrast.
    alias     : start from the longest period; if another version answers half of it, take that one. (From the pilot: with the polynomial a 15-d signal came
                out at 30 d, without it a 30-d signal at 9.6 d.)
    strict    : report only if every version that answers agrees.
    """
    g = groups(ans)
    if not g:
        return np.nan
    if rule == "strongest":
        return g[0][0][0]
    if rule == "vote":
        return max(g, key=len)[0][0]                                     # max keeps the first, i.e. strongest, of equals
    if rule == "strict":
        return g[0][0][0] if len(g) == 1 else np.nan
    if rule == "alias":
        p = max(h[0][0] for h in g)
        while True:
            half = [h[0][0] for h in g if abs(2 * h[0][0] / p - 1) <= SAME]
            if not half:
                return p
            p = min(half)
    raise ValueError(rule)


def outcome(p: float, true: float) -> str:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "claude_files"))
    import evaluation as ev
    return ("none" if np.isnan(p) else "false") if true == 0 else ev.classify_period(None if np.isnan(p) else p, true)


def combined(a: pd.DataFrame, versions: tuple, rule: str) -> pd.DataFrame:
    """Answers of a combination, in the same form as a single setting's; ``kept`` is that of the version whose answer is reported."""
    parts = [a[a.setting == v].set_index(KEY).sort_index() for v in versions]
    F, Q, K = (np.column_stack([p[c].to_numpy() for p in parts]) for c in ("found", "contrast", "kept"))
    ix = parts[0].index.to_frame(index=False)
    p = np.array([combine(list(zip(f, q)), rule) for f, q in zip(F, Q)])
    kept = np.array([k[int(np.nanargmin(np.abs(f - x)))] if np.isfinite(x) else np.nan for f, k, x in zip(F, K, p)])
    return ix.assign(setting=" + ".join(versions) + " | " + rule, found=p, kept=kept, outcome=[outcome(x, t) for x, t in zip(p, ix.period)])


def score(a: pd.DataFrame) -> dict:
    """Counts of one setting or combination. ``bad`` = every reported period that is not the injected one (half and double included), 7-30 d."""
    slow, day, none = a[a.period >= 7], a[a.period == 1], a[a.period == 0]
    good = lambda x: int((x.outcome == "correct").sum())  # noqa: E731
    bad = lambda x: int((~x.outcome.isin(["correct", "none"])).sum())  # noqa: E731
    return dict(correct=good(slow), bad=bad(slow), false=bad(none), n=len(slow), n_none=len(none), day_correct=good(day), day_bad=bad(day),
                day_kept=round(float(day.kept.median()), 2), kept_10_30=float(slow[slow.period >= 10].kept.median()))


def allowed(s: dict, b0: dict, b1: dict) -> bool:
    """No more bad or false periods than the better of the two current versions, and nothing lost at 1 d against the current one without polynomial."""
    return (s["bad"] <= min(b0["bad"], b1["bad"]) and s["false"] <= min(b0["false"], b1["false"]) and s["day_correct"] >= b0["day_correct"]
            and s["day_bad"] <= b0["day_bad"] and s["day_kept"] >= b0["day_kept"])


def best(t: pd.DataFrame):
    """Most correct among the allowed; within 1% of the trials of that, fewest bad, then most signal kept at 10-30 d."""
    t = t[t.allowed]
    if t.empty:
        return None
    t = t[t.correct >= t.correct.max() - 0.01 * t.n.iloc[0]]
    return t.sort_values(["bad", "kept_10_30"], ascending=[True, False]).index[0]


def table(a: pd.DataFrame, stars: pd.DataFrame) -> pd.DataFrame:
    t = pd.DataFrame({s: score(g) for s, g in a.groupby("setting")}).T.astype(float)
    t = t.join(stars.groupby("setting")[["noise_ppt", "jump_sector", "jump_orbit"]].median())
    t["allowed"] = [allowed(r, t.loc[NP], t.loc[PO]) for r in t.to_dict("records")]
    t.loc["plain", "allowed"] = False
    t["allowed"] &= t.noise_ppt <= 1.1 * t.noise_ppt[NP]
    return t


def read(*names) -> tuple:
    r = [pd.concat([pd.read_csv(D / f"{n}_{k}.csv") for n in names]) for k in ("answers", "stars")]
    return r[0].drop_duplicates(["setting", *KEY]), r[1].drop_duplicates(["setting", "tic"])


def main(cmd: str) -> None:
    if cmd == "split":
        m = pd.read_csv(D.parents[2] / "datasets" / "proposed" / "p112_pilot_stars.csv")
        q, rng, rows = m[m.group == "quiet"], np.random.default_rng(122), []
        for era, n in (("30min", 3), ("10min", 3), ("200s", 2)):
            t = sorted(q[q.era == era].tic)
            tune = set(rng.choice(t, n, replace=False))
            rows += [dict(tic=x, era=era, part="tune" if x in tune else "judge") for x in t]
        pd.DataFrame(rows).to_csv(D / "split.csv", index=False)
    elif cmd == "stage1":
        json.dump(stage1(), open(D / "stage1.json", "w"), indent=0)
    elif cmd == "stage2":                                               # the two best values of every knob, all combinations
        t = table(*read("stage1"))
        net = t.correct - t.bad - t["false"]
        grid = []
        for base, knobs in ((BASE_NOPOLY, KNOBS), (BASE_POLY, {**KNOBS, **POLY_KNOBS})):
            two = {k: sorted([base[k], *v], key=lambda x: -net[name({**base, k: x})])[:2] for k, v in knobs.items()}
            print(two)
            grid += [{**base, **dict(zip(two, c))} for c in itertools.product(*two.values())]
        done = {name(c) for c in stage1()}
        json.dump([c for c in grid if name(c) not in done], open(D / "stage2.json", "w"), indent=0)
    elif cmd == "select":
        a, st = read("stage1", "stage2")
        t = table(a, st)
        t.to_csv(D / "tuning_table.csv", float_format="%.5g")
        net = (t.correct - t.bad - t["false"]).sort_values(ascending=False)
        pool = [NP, PO] + [s for s in net.index if s.endswith("nopoly") and s != NP][:5] + [s for s in net.index if "_t" in s and s != PO][:5]
        by = {s: a[a.setting == s] for s in pool}
        ref = t.loc[NP].to_dict(), t.loc[PO].to_dict()
        rows = {}
        for size in (2, 3):
            for v in itertools.combinations(pool, size):
                for rule in RULES:
                    c = combined(pd.concat([by[x] for x in v]), v, rule)
                    s = score(c)
                    rows[c.setting.iloc[0]] = {**s, "size": size, "rule": rule, "allowed": allowed(s, *ref)}
        c = pd.DataFrame(rows).T.infer_objects()
        c["allowed"] = c.allowed.astype(bool)
        c.to_csv(D / "combination_table.csv", float_format="%.5g")
        sets = dict(single=t.drop("plain"), pair=c[c["size"] == 2], triple=c[c["size"] == 3])
        pick = {k: best(x) for k, x in sets.items()}
        # shown beside the picks and labelled "outside the limits" if it is: most correct minus bad minus false, whatever the limits say
        pick |= {f"{k}_net": (x.correct - x.bad - x["false"]).astype(float).idxmax() for k, x in sets.items()}
        json.dump(pick, open(D / "picks.json", "w"), indent=1)
        print(json.dumps(pick, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
