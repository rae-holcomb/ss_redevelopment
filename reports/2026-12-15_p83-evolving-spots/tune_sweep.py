"""P83 tuning sweep on dev_medium_b_clean (both coverage modes), from the Stage-2 re-fits in data/diag_teeth_<SET>.csv.gz.

Simulates the early-peaks route on every refitted candidate: a candidate whose only failed gates are
half_lag_consistency and/or frac_vertex_tol passes if its first 2 half-lag terms exceed d and >= fr of its first kv
non-lag-0 teeth lie within 0.05 P sqrt(n) of the comb. The star's answer is the lowest-redchi passing candidate
(as fit_rotation_period). Writes data/tune_sweep.csv (change in correct / wrong / alias star counts vs the default).
Run after diag_halflag.py and diag_teeth.py for B_fy and B_as.
"""
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent
OK_GATES = {"half_lag_consistency", "frac_vertex_tol"}


def candidates(SET):
    t = pd.read_csv(HERE / f"data/diag_teeth_{SET}.csv.gz")
    t["failed"] = t.failed.fillna("")
    t = t[t.m >= 0.5 * t.P].sort_values(["star_id", "ci", "n"]).copy()  # lag-0 tooth out, as _vertex_stats
    t["rk"] = t.groupby(["star_id", "ci"]).cumcount()
    t["ok"] = np.isfinite(t.v) & ((t.v - t.m).abs() <= 0.05 * t.P * np.sqrt(np.maximum(t.n, 1)))
    c = t.groupby(["star_id", "ci"]).agg(outcome=("outcome", "first"), passed=("passed", "first"),
                                          failed=("failed", "first"), hl=("hl_terms", "first"),
                                          redchi=("redchi", "first")).reset_index()
    idx = pd.MultiIndex.from_frame(c[["star_id", "ci"]])
    for kv in (3, 4, 5):
        c[f"first{kv}"] = t[t.rk < kv].groupby(["star_id", "ci"]).ok.mean().reindex(idx).values
    terms = c.hl.apply(lambda s: np.array([float(x) for x in str(s).split(";") if x not in ("", "nan")]))
    c["min2"] = terms.apply(lambda v: v[:2].min() if v.size >= 2 else np.nan)
    c["k_first_fail"] = terms.apply(lambda v: int(np.argmax(v <= 0)) + 1 if (v <= 0).any() else 0)
    c["other_ok"] = c.failed.apply(lambda f: {x for x in f.split(";") if x} <= OK_GATES)
    return c


def answers(c, passed):
    sel = c[passed].sort_values("redchi").groupby("star_id").head(1).set_index("star_id")
    res = pd.Series("none", index=c.star_id.unique())
    res[sel.index] = sel.outcome.values
    return res.replace({"diffrot": "correct", "half": "alias", "double": "alias"})


if __name__ == "__main__":
    rows = []
    for SET in ("B_fy", "B_as"):
        c = candidates(SET)
        c[["star_id", "ci", "outcome", "passed", "failed", "min2", "k_first_fail", "first4"]].to_csv(
            HERE / f"data/cands_{SET}.csv.gz", index=False)
        b = answers(c, c.passed)
        for d in (0.0, 0.01, 0.02, 0.03, 0.04, 0.05):
            for kv in (3, 4, 5):
                for fr in (0.6, 0.75, 1.0):
                    n = answers(c, c.passed | (c.other_ok & (c.min2 > d) & (c[f"first{kv}"] >= fr - 1e-9)))
                    rows.append(dict(set=SET, d=d, kv=kv, fr=fr,
                                     d_correct=int((n == "correct").sum() - (b == "correct").sum()),
                                     d_wrong=int((n == "wrong").sum() - (b == "wrong").sum()),
                                     d_alias=int((n == "alias").sum() - (b == "alias").sum()),
                                     none_to_wrong=";".join(n.index[(b == "none") & (n == "wrong")])))
    out = pd.DataFrame(rows)
    out.to_csv(HERE / "data/tune_sweep.csv", index=False)
    print(out[(out.kv == 4) & (out.fr == 0.6)].to_string())
