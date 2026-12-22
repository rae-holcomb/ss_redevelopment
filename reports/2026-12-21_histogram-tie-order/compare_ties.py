#!/usr/bin/env python3
"""Compare the histogram tie-order options star by star (reads runs/tie/*, writes data/*.csv).

Variants: base = NumPy's unspecified tie order; short / long = shorter / longer period first among
equal support counts. Sets: a = dev_medium_clean_v2, b = dev_medium_b_clean; modes fy / as.
"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "claude_files"), str(ROOT / "benchmarks")]
import determinism  # noqa: E402
determinism.pin_blas_threads()
import json  # noqa: E402
import pandas as pd  # noqa: E402

RUNS, OUT = ROOT / "runs", Path(__file__).parent / "data"
SUCCESS = {"correct", "diffrot"}


def load(path):
    """rows.jsonl -> {star_id: row}."""
    return {r["star_id"]: r for r in map(json.loads, open(path))}


def run_path(variant, s, m):
    """rows.jsonl of one run (base on set a is the 2026-12-21 rescore)."""
    return RUNS / (f"v9_arm64_dm{m}" if (variant, s) == ("base", "a") else f"tie/{variant}_{s}_{m}") / "rows.jsonl"


def main():
    """Write the summary and changed-star tables and print them."""
    OUT.mkdir(exist_ok=True)
    summ, changes = [], []
    for s in "ab":
        for m in ("fy", "as"):
            R = {v: load(run_path(v, s, m)) for v in ("base", "short", "long")}
            for v, rows in R.items():
                o = [r["final_outcome"] for r in rows.values()]
                h = [r["methods"]["pairwise_histogram"]["outcome"] in SUCCESS for r in rows.values()]
                u = [any(q["outcome"] in SUCCESS for q in r["methods"].values()) for r in rows.values()]
                summ.append(dict(set=s, mode=m, variant=v, n=len(o), success=sum(x in SUCCESS for x in o),
                                 wrong=o.count("wrong"), alias=o.count("half") + o.count("double"), none=o.count("none"),
                                 hist_recall=sum(h), union_recall=sum(u), errors=sum(bool(r["error"]) for r in rows.values())))
                if v != "base":
                    for k, r in rows.items():
                        b = R["base"][k]
                        if b["final_outcome"] != r["final_outcome"]:
                            changes.append(dict(set=s, mode=m, variant=v, star_id=k, P_true=r["true_period"],
                                                base=b["final_outcome"], new=r["final_outcome"],
                                                P_base=b["final_period"], P_new=r["final_period"]))
    S, C = pd.DataFrame(summ), pd.DataFrame(changes)
    S.to_csv(OUT / "summary.csv", index=False)
    C.to_csv(OUT / "changed_stars.csv", index=False)
    print(S.to_string(index=False)); print(C.to_string(index=False))


if __name__ == "__main__":
    main()
