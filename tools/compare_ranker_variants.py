#!/usr/bin/env python3
"""Compare `train_ranker_v1.py` runs: two-set tuning, per-bin outcomes, P/2-vs-2P asymmetry, check_goals metrics (P81/P91).

Each run directory is a `train_ranker_v1.py --outdir`. Everything is read from its `summary.csv` and
`dev_top1_<set>_<mode>.csv`; nothing is retrained.

**Two-set rule (CLAUDE.md, Rae 2026-11-21), against the shipped ranker.** The reference is the base run at its shipped
per-bin target (0.85). For a variant, each direction tunes on one dev set: the pick is the per-bin target (0.80-0.98
grid) with the most tuning-set success (both modes summed) whose wrong rate is <= the reference's on that set in both
modes. It is then judged on the other set: it passes if wrong <= reference wrong in both modes, and is "no regression"
if, in addition, success >= reference success in both modes.

**Asymmetry.** Among rotators whose reported period is an alias, `half` = reported P/2, `double` = reported 2P.
`asym = (n_double - n_half) / (n_double + n_half)` per true-period bin; positive means the ranker leans to the longer
harmonic. Computed for the ranker alone (top-1 always answered, rule `head_none`) and at the operating point.

Library use: `from compare_ranker_variants import ...`; CLI writes CSVs:
    python tools/compare_ranker_variants.py --runs base=<dir> v1=<dir> ... --out <dir> [--ref base] [--ref-target 0.85]
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
sys.path[:0] = [os.path.join(ROOT, "claude_files"), HERE]

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import evaluation as ev  # noqa: E402
import ranking_model as rm  # noqa: E402

SETS = [("dev_medium", "fullyear"), ("dev_medium", "assigned"), ("dev_medium_b", "fullyear"),
        ("dev_medium_b", "assigned")]
GRID = [round(x, 2) for x in np.arange(0.80, 0.985, 0.01)]
FINE_EDGES = [0.0, 0.2, 1, 3, 10, 30, 60, 90, 120, 180.01]  # P91 bins, with the harmonic-edge octaves split out
FINE_LABELS = ["0.1-0.2d", "0.2-1d", "1-3d", "3-10d", "10-30d", "30-60d", "60-90d", "90-120d", "120-180d"]
BASELINES = {("dev_medium", "fullyear"): "dev_medium_clean_v2_fullyear_v9",
             ("dev_medium", "assigned"): "dev_medium_clean_v2_assigned_v9",
             ("dev_medium_b", "fullyear"): "dev_medium_b_clean_fullyear_v9",
             ("dev_medium_b", "assigned"): "dev_medium_b_clean_assigned_v9"}


def rule(p: float) -> str:
    return f"head_perbin_p{p:.2f}"


def summary(run: str) -> pd.DataFrame:
    return pd.read_csv(os.path.join(run, "summary.csv"))


def dev_top(run: str, s: str, m: str) -> pd.DataFrame:
    return pd.read_csv(os.path.join(run, f"dev_top1_{s}_{m}.csv"))


def thresholds(run: str) -> dict:
    return json.load(open(os.path.join(run, "thresholds.json")))["rules"]


def overall(summ: pd.DataFrame, r: str, s: str, m: str) -> pd.Series:
    a = summ[(summ.bin == "all") & (summ.rule == r) & (summ.set == s) & (summ["mode"] == m)]
    return a.iloc[0]


def two_set(variant: pd.DataFrame, ref: pd.DataFrame, ref_target: float = 0.85) -> pd.DataFrame:
    """Two-set rule rows (one per direction x judged mode) for a variant's summary against the reference."""
    rows = []
    for tune, judge in (("dev_medium", "dev_medium_b"), ("dev_medium_b", "dev_medium")):
        refw = {m: overall(ref, rule(ref_target), tune, m).wrong for m in ("fullyear", "assigned")}
        ok = [p for p in GRID if all(overall(variant, rule(p), tune, m).wrong <= refw[m] + 1e-12
                                     for m in ("fullyear", "assigned"))]
        pick = max(ok, key=lambda p: (sum(overall(variant, rule(p), tune, m).success
                                          for m in ("fullyear", "assigned")), -p)) if ok else np.nan
        judged = {}
        for m in ("fullyear", "assigned"):
            r0 = overall(ref, rule(ref_target), judge, m)
            r1 = overall(variant, rule(pick), judge, m) if np.isfinite(pick) else None
            judged[m] = (r0, r1)
        passes = all(r1 is not None and r1.wrong <= r0.wrong + 1e-12 for r0, r1 in judged.values())
        noreg = passes and all(r1.success >= r0.success - 1e-12 for r0, r1 in judged.values())
        for m, (r0, r1) in judged.items():
            rows.append(dict(tuned_on=tune, judged_on=judge, mode=m, pick=pick,
                             success=np.nan if r1 is None else r1.success, wrong=np.nan if r1 is None else r1.wrong,
                             declined=np.nan if r1 is None else r1.declined,
                             ref_success=r0.success, ref_wrong=r0.wrong, ref_declined=r0.declined,
                             passes_wrong=passes, no_regression=noreg))
    return pd.DataFrame(rows)


def fine_bin(p) -> np.ndarray:
    return pd.cut(np.asarray(p, float), FINE_EDGES, labels=FINE_LABELS, right=False).astype(str)


def decided(run: str, s: str, m: str, target) -> pd.DataFrame:
    """Rotator top-1 rows with the decided outcome at per-bin target `target` (None = always answer)."""
    t = dev_top(run, s, m)
    t = t[t.is_rotator.astype(bool)].reset_index(drop=True)
    thr = -np.inf if target is None else thresholds(run)[rule(target)]
    t["decided"] = rm.decided_outcomes(t, rm.apply_thresholds(t, thr, "score_v1"))
    t["fine_bin"] = fine_bin(t.true_period)
    return t


def perbin(run: str, target, by: str = "fine_bin") -> pd.DataFrame:
    """Per-bin success / wrong / half / double / declined and asymmetry, per set and mode."""
    rows = []
    for s, m in SETS:
        t = decided(run, s, m, target)
        for b, g in list(t.groupby(by, sort=False)) + [("all", t)]:
            o = g.decided
            nh, nd = int((o == ev.HALF).sum()), int((o == ev.DOUBLE).sum())
            rows.append(dict(set=s, mode=m, bin=b, n=len(g), success=float(np.isin(o, ev.SUCCESS_OUTCOMES).mean()),
                             wrong=float((o == ev.WRONG).mean()), half=nh / len(g), double=nd / len(g),
                             declined=float((o == ev.NONE).mean()), n_half=nh, n_double=nd,
                             asym=(nd - nh) / (nd + nh) if nd + nh else np.nan))
    return pd.DataFrame(rows)


def scorecard_metrics(run: str, target: float, out_dir: str, label: str) -> dict:
    """Scorecard-shaped `final` blocks for check_goals.py (one JSON per set/mode); returns {(s, m): path}."""
    commit = subprocess.run(["git", "-C", ROOT, "rev-parse", "--short", "HEAD"], capture_output=True,
                            text=True).stdout.strip()
    paths = {}
    os.makedirs(out_dir, exist_ok=True)
    for s, m in SETS:
        t = decided(run, s, m, target)
        out = t.decided.to_numpy()
        base = json.load(open(os.path.join(ROOT, "benchmarks", "baselines", BASELINES[(s, m)] + ".json")))
        final = dict(overall=ev.outcome_fractions(out),
                     by_bin={b: ev.outcome_fractions(out[t.period_bin == b]) for b in ev.PERIOD_BIN_LABELS})
        doc = dict(final=final, config=dict(base["config"], git_commit=commit, system=f"ranker {label} ({rule(target)})",
                                            run=run))
        p = os.path.join(out_dir, f"ranker_metrics_{label}_{s}_{m}.json")
        with open(p, "w") as fh:
            json.dump(doc, fh, indent=1, default=float)
        paths[(s, m)] = p
    return paths


def check_goals(new: str, old: str) -> str:
    r = subprocess.run([sys.executable, os.path.join(ROOT, "benchmarks", "check_goals.py"), new, "--baseline", old],
                       capture_output=True, text=True)
    return r.stdout + r.stderr


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--runs", nargs="+", required=True, help="name=run_dir ...")
    ap.add_argument("--ref", default="base")
    ap.add_argument("--ref-target", type=float, default=0.85)
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    runs = dict(x.split("=", 1) for x in args.runs)
    os.makedirs(args.out, exist_ok=True)
    ref = summary(runs[args.ref])
    ts, pb, cg = [], [], []
    for name, run in runs.items():
        summ = summary(run)
        t = two_set(summ, ref, args.ref_target).assign(run=name)
        ts.append(t)
        # operating point: the stricter of the two direction picks (P62 convention), else the reference target
        op = args.ref_target if name == args.ref else float(np.nanmax(t.pick)) if t.pick.notna().any() else np.nan
        for target, tag in ((None, "ranker_only"), (op, "operating")):
            if tag == "operating" and not np.isfinite(op):
                continue
            pb.append(perbin(run, target).assign(run=name, point=tag, target=op if tag == "operating" else np.nan))
        if np.isfinite(op):
            new = scorecard_metrics(run, op, os.path.join(args.out, "metrics"), name)
            if name != args.ref:
                old = scorecard_metrics(runs[args.ref], args.ref_target, os.path.join(args.out, "metrics"), args.ref)
                for k in SETS:
                    cg.append(f"== {name} vs {args.ref}: {k[0]} {k[1]}\n" + check_goals(new[k], old[k]))
    pd.concat(ts).to_csv(os.path.join(args.out, "two_set.csv"), index=False)
    pd.concat(pb).to_csv(os.path.join(args.out, "perbin.csv"), index=False)
    with open(os.path.join(args.out, "check_goals.txt"), "w") as fh:
        fh.write("\n".join(cg))
    print(pd.concat(ts).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
