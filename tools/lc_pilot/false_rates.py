"""P124, second half: false-period rates and the comparison fixed in PROTOCOL.md. Writes data/rates.csv, reliability.csv, choice.json, reported.csv."""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import false_periods as FP  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

P124 = FP.ROOT / "reports" / "2026-12-22_p124-evolving-spots" / "data" / "options.csv.gz"
PERIOD_BINS = [(0, 3), (3, 7), (7, 12.5), (12.5, 13), (13, 14), (14, 15), (15, 30), (30, 1e9)]
MARGIN, SHARE = 0.03, 0.5                                                # reliability the triple may lose; share of stars without rotation
COUNTED = {"all reported": ("false", "uncertain", "likely real"), "not likely real": ("false", "uncertain"), "false only": ("false",)}


def binom_range(k: int, n: int) -> tuple:
    from scipy.stats import beta
    return (0.0 if k == 0 else float(beta.ppf(0.025, k, n - k + 1)), 1.0 if k == n else float(beta.ppf(0.975, k + 1, n - k)))


def reliability(success: float, bad: float, false: float, share: float) -> float:
    """Share of reported periods that are right when ``share`` of the stars have no rotation signal."""
    good = (1 - share) * success
    return good / (good + (1 - share) * bad + share * false)


def decide(rec: dict, f_current: float, lo: float, hi: float) -> str:
    """``rec``: {version: (success, bad)}; ``lo``, ``hi``: 95% range of the triple's false rate minus the current version's."""
    base = reliability(*rec["current"], f_current, SHARE)
    ok = [reliability(*rec["triple"], max(0.0, f_current + d), SHARE) >= base - MARGIN for d in (lo, hi)]
    return "worth it" if all(ok) else "not worth it" if not any(ok) else "unclear: more stars needed"


def paired_range(d: np.ndarray, group: np.ndarray, n: int = 10000) -> tuple:
    """95% range of the mean of a per-star difference, resampling sky fields (stars in one field share systematics)."""
    g = [d[group == k] for k in np.unique(group)]
    s, c = np.array([x.sum() for x in g]), np.array([x.size for x in g])
    i = np.random.default_rng(0).integers(0, len(g), (n, len(g)))
    m = s[i].sum(1) / c[i].sum(1)
    return float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def recovery(lo: float, hi: float) -> dict:
    o = pd.read_csv(P124)
    o = o[o.kind.eq("spots") & o.period.between(lo, hi)]
    return {v: (float((g.result == "success").mean()), float(g.result.isin(["alias", "wrong"]).mean())) for v, g in o[o.option.isin(["current", "triple"])].groupby("option")}


def main() -> None:
    m, a, v = (pd.read_csv(FP.D / f"{k}.csv") for k in ("stars", "answers", "verify"))
    r = FP.reported(a).merge(m[["tic", "era", "cone", "Tmag"]], on="tic").merge(v[["tic", "version", "verdict"]], on=["tic", "version"], how="left")
    r.loc[r.found.notna() & r.verdict.isna(), "verdict"] = "not checked"
    r.to_csv(FP.D / "reported.csv", index=False, float_format="%.5g")
    rows = []
    for ver, g in r.groupby("version"):
        for what, kinds in COUNTED.items():
            hit = g.found.notna() if what == "all reported" else g.verdict.isin(kinds)
            cells = [("all", "all", pd.Series(True, g.index), hit)] + [(e, "all", g.era == e, hit) for e in FP.ERAS]
            cells += [("all", f"{lo:g}-{hi:g} d" if hi < 1e9 else f">{lo:g} d", pd.Series(True, g.index), hit & g.found.ge(lo) & g.found.lt(hi)) for lo, hi in PERIOD_BINS]
            for era, per, use, h in cells:
                k, n = int((h & use).sum()), int(use.sum())
                rows.append(dict(version=ver, counted=what, era=era, period=per, k=k, n=n, rate=k / n, **dict(zip(("lo", "hi"), binom_range(k, n)))))
    pd.DataFrame(rows).to_csv(FP.D / "rates.csv", index=False, float_format="%.4g")

    out, rel = {}, []
    rec = {"7-30 d": recovery(7, 30), "1-3 d": recovery(1, 3)}
    for what, kinds in COUNTED.items():
        w = r[r.version.isin(["current", "triple"])]
        w = w.assign(hit=w.found.notna() if what == "all reported" else w.verdict.isin(kinds)).pivot(index="tic", columns="version", values="hit").astype(float)
        cone = m.set_index("tic").cone[w.index].to_numpy()
        d = (w.triple - w.current).to_numpy()
        lo, hi = paired_range(d, cone)
        out[what] = dict(false_current=w.current.mean(), false_triple=w.triple.mean(), only_triple=int((d > 0).sum()), only_current=int((d < 0).sum()), difference=d.mean(), lo=lo, hi=hi,
                         decision=decide(rec["7-30 d"], w.current.mean(), lo, hi))
        for per, q in rec.items():
            rel += [dict(counted=what, signals=per, share_without_rotation=s, version=k, reliability=reliability(*q[k], w[k].mean(), s), right_per_100=100 * (1 - s) * q[k][0],
                         wrong_per_100=100 * ((1 - s) * q[k][1] + s * w[k].mean())) for s in np.round(np.arange(0, 0.96, 0.05), 2) for k in ("current", "triple")]
    pd.DataFrame(rel).to_csv(FP.D / "reliability.csv", index=False, float_format="%.4g")
    json.dump(dict(recovery=rec, **out), open(FP.D / "choice.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
