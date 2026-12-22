"""P126 (env ss_arm64): is the pilot's between-sector number reliable? On plain 3x3 sums nothing is removed, so it must equal the within-sector one.
Reads the pilot's saved light curves of its 15 quiet stars. -> ../data/between_check.csv"""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve()
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "claude_files"))
import pixel_injection as P  # noqa: E402

D = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p112/pilot/unpopular")
rows = []
for r in csv.DictReader(open(ROOT / "datasets/proposed/p112_pilot_stars.csv")):
    if r["group"] != "quiet":
        continue
    def lc(k, v):
        out = []
        for s in map(int, r["sectors"].split()):
            with np.load(D / r["tic"] / f"s{s:04d}_{v}.npz") as z:
                out.append(dict(sector=s, time=z["time"], flux=z[k].astype(float)))
        return out
    base = {k: lc(k, "none") for k in ("raw3", "cpm3", "poly3")}
    for per in (15, 30, 60, 120):
        for ph in (0, 0.25):
            sig = P.Sinusoid(per, 0.02, ph)
            for k in base:
                s = P.survival(lc(k, f"P{per}_ph{ph:g}"), base[k], sig)
                rows.append(dict(tic=r["tic"], light_curve=k, period=per, phase=ph, **{x: round(s[x], 4) for x in ("within", "between", "between_paired")}))
with open(HERE.parents[1] / "data" / "between_check.csv", "w", newline="") as f:
    w = csv.DictWriter(f, rows[0].keys())
    w.writeheader()
    w.writerows(rows)
for n in ("between", "between_paired"):
    e = np.array([abs(r[n] / r["within"] - 1) for r in rows if r["light_curve"] == "raw3" and np.isfinite(r["between"]) and np.isfinite(r["between_paired"])])
    print(n, "error on plain sums: median", np.median(e), "max", e.max(), "n", e.size)
