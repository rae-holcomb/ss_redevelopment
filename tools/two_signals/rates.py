"""Set the one limit on calibration quiet stars, test it on the check half, then count second signals in the known rotators (PROTOCOL.md).

Usage: python tools/two_signals/rates.py <output folder>   -> limit.json, false_alarms.csv, rates.csv, known_rotators.csv
"""
import json
import sys
from pathlib import Path

import search as s
import numpy as np
import pandas as pd
from scipy.stats import binomtest


def passes(d: pd.DataFrame, k: float, cls="separate") -> pd.Series:
    return d.cls.eq(cls) & (d.S >= k) & (d.n_repeat >= 2) & (d.cycles >= 3)


def rate(label, k, n):
    ci = binomtest(int(k), int(n)).proportion_ci(method="wilson")
    return dict(what=label, k=int(k), n=int(n), rate=k / n, lo=ci.low, hi=ci.high)


def limit(d: pd.DataFrame, target=0.01) -> float:
    """Smallest limit (steps of 0.05) at which at most `target` of the calibration stars pass all rules."""
    c = d[d.set == "calibration"]
    n = c.tic.nunique()
    for k in np.round(np.arange(1, 30, 0.05), 2):
        if c.tic[passes(c, k)].nunique() / n <= target:
            return float(k)
    raise RuntimeError("no limit found")


def main(out: Path):
    out.mkdir(parents=True, exist_ok=True)
    lim, fa, rates, per_star = {}, [], [], s.rotators().drop(columns=["path"])
    for fl in s.FLUXES:
        d = pd.read_csv(s.RUN / f"peaks_{fl}.csv.gz")
        k = lim[fl] = limit(d)
        for h in ("calibration", "check"):
            c = d[d.set == h]
            for cls in ("separate", "close", "harmonic", "instrument", "unresolved"):
                fa.append(dict(flux=fl, half=h, limit=k, **rate(cls, c.tic[passes(c, k, cls)].nunique(), c.tic.nunique())))
        r = d[d.set.isin(["kepler195", "fresh_dev"])].copy()
        g = r.groupby("tic")
        a = g[["n", "p1", "S1", "amp1"]].first()
        a["p1_visible"] = a.S1 >= k
        for cls in ("separate", "close", "harmonic", "instrument", "unresolved"):
            x = r[passes(r, k, cls)].sort_values("S", ascending=False).drop_duplicates("tic").set_index("tic")
            a[cls] = a.index.isin(x.index)
            if cls in ("separate", "close"):
                a = a.join(x[["p2", "S", "amp2", "n_repeat", "it"]].add_suffix(f"_{cls}"))
        for lab, sub in [("all", a), ("main period visible", a[a.p1_visible])] + [(st, a[a.index.isin(per_star.tic[per_star.set == st])]) for st in ("kepler195", "fresh_dev")]:
            for cls in ("separate", "close"):
                rates.append(dict(flux=fl, stars=lab, split=1.3, **rate(cls, sub[cls].sum(), len(sub))))
        for sp in (1.2, 1.45):
            y = r[r.S.ge(k) & r.n_repeat.ge(2) & r.cycles.ge(3)]
            y = y[[s.period_class(p, q, sp, T) == "separate" for p, q, T in zip(y.p2, y.p1, y.span)]]
            rates.append(dict(flux=fl, stars="all", split=sp, **rate("separate", y.tic.nunique(), len(a))))
        for w in (1.5, 3.0):  # width 1.5 is only approximate: the search went on past peaks within 2/T, which is what we want here
            y = r[r.S.ge(k) & r.n_repeat.ge(2) & r.cycles.ge(3)]
            y = y[[s.period_class(p, q, 1.3, T, w) == "separate" for p, q, T in zip(y.p2, y.p1, y.span)]]
            rates.append(dict(flux=fl, stars=f"all, width {w}/T", split=1.3, **rate("separate", y.tic.nunique(), len(a))))
        per_star = per_star.merge(a.add_prefix(f"{fl}_"), left_on="tic", right_index=True, how="left")
    json.dump(lim, open(out / "limit.json", "w"))
    pd.DataFrame(fa).to_csv(out / "false_alarms.csv", index=False, float_format="%.4g")
    pd.DataFrame(rates).to_csv(out / "rates.csv", index=False, float_format="%.4g")
    per_star.to_csv(out / "known_rotators.csv", index=False, float_format="%.6g")
    print(lim)
    print(pd.DataFrame(fa).round(4).to_string(index=False))
    print(pd.DataFrame(rates).round(4).to_string(index=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
