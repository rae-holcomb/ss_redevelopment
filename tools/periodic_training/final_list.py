#!/usr/bin/env python3
"""P142: the working list of real EBs and pulsators for training (Rae, 2026-12-22), from the approved download list and the label check.

19 main stars with doubtful labels are replaced by confirmed spares of their class, and the 21 red giants that do not repeat at their label are left out. The download
list `p142_training_vars.csv` stays as it was. `skip_sectors`: files training must leave out.   Usage: python tools/periodic_training/final_list.py
"""
from pathlib import Path

import pandas as pd

P = Path(__file__).resolve().parents[2] / "datasets" / "proposed"
OUT = P / "p142_training_vars_final.csv"
SKIP = {120893542: "81"}  # flux level near zero: scaled values in the thousands


def build() -> pd.DataFrame:
    s, c = pd.read_csv(P / "p142_training_vars.csv"), pd.read_csv(P / "p142_label_check.csv").set_index("tic")
    s.insert(3, "role_downloaded", s.role)
    s["role"] = s.tic.map(c.role_checked)
    s["skip_sectors"] = s.tic.map(SKIP)
    return s[s.role.isin(["main", "spare"])].sort_values(["role", "cls", "tic"]).reset_index(drop=True)


if __name__ == "__main__":
    d = build()
    d.to_csv(OUT, index=False)
    print(d.groupby(["role", "cls"]).size().unstack(0).to_string(), len(d))
