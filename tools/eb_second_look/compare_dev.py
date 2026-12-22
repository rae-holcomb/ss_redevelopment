#!/usr/bin/env python3
"""P136: dev runs with the second look on against the saved _v10 runs. Checks that no existing answer moved, and lists every new period."""
import sys

import pandas as pd

RUNS = {"A full-year": "a_fy", "A assigned": "a_as", "B full-year": "b_fy", "B assigned": "b_as"}


def main(old: str, new: str, out: str) -> None:
    rows, stars = [], []
    for name, k in RUNS.items():
        a = pd.read_csv(f"{old}/c2_{k}/per_star.csv").set_index("star_id")
        b = pd.read_csv(f"{new}/{k}/per_star.csv").set_index("star_id").reindex(a.index)
        had = a.final_period.notna()
        moved = int((a.final_period[had] != b.final_period[had]).sum())
        n = b[~had & b.final_period.notna()]
        o = n.final_outcome.value_counts()
        w = lambda d, c="wrong", col="final_outcome": int((d[col] == c).sum())  # noqa: E731
        rows.append(dict(run=name, n=len(a), answers_moved=moved, wrong_before=w(a), wrong_after=w(b),
                         systematic_before=w(a, "wrong_systematic", "final_outcome_split"), systematic_after=w(b, "wrong_systematic", "final_outcome_split"),
                         other_before=w(a, "wrong_other", "final_outcome_split"), other_after=w(b, "wrong_other", "final_outcome_split"),
                         new_periods=len(n), new_right=int(o.get("correct", 0) + o.get("diffrot", 0)), new_half_double=int(o.get("half", 0) + o.get("double", 0))))
        stars.append(n.reset_index()[["star_id", "true_period", "final_period", "final_outcome", "final_outcome_split", "noise_P_ref"]].assign(run=name))
    t = pd.DataFrame(rows)
    t.to_csv(f"{out}/dev_second_look.csv", index=False)
    s = pd.concat(stars)
    s.to_csv(f"{out}/dev_new_periods.csv", index=False)
    print(t.T.to_string(), s.to_string(index=False), sep="\n")


if __name__ == "__main__":
    main(*sys.argv[1:4])
