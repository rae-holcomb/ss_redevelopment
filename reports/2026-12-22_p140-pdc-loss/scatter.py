"""How much of the star-to-star scatter in the kept fraction could be PDCSAP's? Usage: python scatter.py -> data/scatter.csv

Below 5 d PDCSAP removes almost nothing, so the scatter there is spot changes since Kepler plus measurement error. The excess over it at longer
periods, in quadrature, is an upper limit on the scatter of the loss itself (slow stars may also have changed more, and are noisier).
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BINS = {"1-5": [0, 1], "5-8": [2], "8-12": [3], "12-16": [4], "16-24": [5], "12-24": [4, 5], "24-40": [6]}


def sigma(v) -> float:
    """Robust scatter of ln(kept): interquartile range / 1.349."""
    return float(np.subtract(*np.percentile(np.log(np.maximum(v, 0.012)), [75, 25])) / 1.349)


d = pd.read_csv(HERE / "data/amplitudes.csv.gz")
x = np.sqrt(np.maximum(d.A2_pdcsap - d.A02_pdcsap, 0)) / (d.Rper * 1e-6)
rng = np.random.default_rng(0)
v = {k: x[d.pbin.isin(b)].to_numpy() for k, b in BINS.items()}
boot = {k: np.array([sigma(rng.choice(a, len(a))) for _ in range(3000)]) for k, a in v.items()}
rows = []
for k, a in v.items():
    e = np.sqrt(np.maximum(boot[k] ** 2 - boot["1-5"] ** 2, 0))
    rows.append(dict(period=k, n=len(a), kept=np.median(a) / np.median(v["1-5"]), sigma=sigma(a), excess=np.sqrt(max(sigma(a) ** 2 - sigma(v["1-5"]) ** 2, 0)), excess_lo=np.percentile(e, 2.5), excess_hi=np.percentile(e, 97.5)))
r = pd.DataFrame(rows).round(2)
r.to_csv(HERE / "data/scatter.csv", index=False)
print(r.to_string())
