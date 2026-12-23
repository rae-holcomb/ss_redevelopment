"""Real rotators against fake signals of the same period, amplitude and number of sectors (P147 step 1; rules in PROTOCOL.md). Used by the report's scripts."""
import numpy as np
import pandas as pd

FACTORS = dict(true_period=1.4, B=1.4, n_sectors=1.6)
N_MAX = 5


def match(real: pd.DataFrame, fake: pd.DataFrame) -> pd.DataFrame:
    """Rows (r, f, w): index of a real star, index of one of its up to N_MAX nearest fakes, weight 1 / number of its fakes. One flux at a time."""
    k, tol = list(FACTORS), np.log(list(FACTORS.values()))
    R, F = np.log(real[k].to_numpy(float)) / tol, np.log(fake[k].to_numpy(float)) / tol
    out = []
    for i, r in zip(real.index, R):
        x = np.abs(F - r)
        ok = np.flatnonzero((x <= 1 + 1e-9).all(1))
        ok = ok[np.argsort((x[ok] ** 2).sum(1), kind="stable")][:N_MAX]
        out += [(i, fake.index[m], 1 / len(ok)) for m in ok]
    return pd.DataFrame(out, columns=["r", "f", "w"])


def shares(real: pd.DataFrame, fake: pd.DataFrame, m: pd.DataFrame, col: str, levels: list, n_boot: int = 4000) -> pd.DataFrame:
    """Share of matched real stars and of their fakes in each level of `col`, with 95% intervals of the difference (bootstrap over real stars)."""
    ids = m.r.unique()
    a = np.array([[real.at[i, col] == v for v in levels] for i in ids], float)
    b = np.array([[(g.w * (fake.loc[g.f, col].to_numpy() == v)).sum() for v in levels] for _, g in m.groupby("r", sort=False)], float)
    ix = np.random.default_rng(0).integers(0, len(ids), (n_boot, len(ids)))
    lo, hi = np.percentile((a - b)[ix].mean(1), [2.5, 97.5], axis=0)
    return pd.DataFrame(dict(level=levels, n=len(ids), real=a.mean(0), fake=b.mean(0), diff=(a - b).mean(0), lo=lo, hi=hi))
