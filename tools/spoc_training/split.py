"""Sky-block split for the SPOC training set (P139): train / tune / judge by position, never by star.

Blocks are about 24 degrees wide (15 ecliptic longitudes x 8 equal-area latitude bands); beyond |ecliptic latitude| 78 deg each cap
is cut into 4 quadrants, because most many-sector stars sit there. The assignment is balanced on star counts only, never on results.
"""
import numpy as np
import pandas as pd

SEED = 139
SHARES = {"train": 0.7, "tune": 0.1, "judge": 0.2}


def block(ecl_lon, ecl_lat) -> np.ndarray:
    """Block name of each position (degrees)."""
    lon, lat = np.asarray(ecl_lon, float) % 360, np.asarray(ecl_lat, float)
    band = np.clip(np.floor((np.sin(np.radians(lat)) + 1) * 4), 0, 7).astype(int)
    cap = np.abs(lat) >= 78
    return np.array([f"{'N' if y > 0 else 'S'}cap{int(x // 90)}" if c else f"b{k}_{int(x // 24)}"
                     for x, y, c, k in zip(lon, lat, cap, band)])


def assign(blocks: pd.Series, many: pd.Series, seed: int = SEED, tries: int = 4000) -> dict:
    """Block -> side. Of `tries` random assignments, the one whose shares of all stars and of many-sector stars are closest to SHARES."""
    rng = np.random.default_rng(seed)
    t = pd.DataFrame(dict(n=blocks.value_counts())).sort_index()
    t["m"] = blocks[many.to_numpy(bool)].value_counts().reindex(t.index).fillna(0)
    sides, want = list(SHARES), np.array(list(SHARES.values()))
    best = (np.inf, None)
    for _ in range(tries):
        a = rng.choice(3, len(t), p=want)
        d = sum(np.abs(np.bincount(a, t[c], 3) / t[c].sum() - want).sum() for c in ("n", "m"))
        if d < best[0]:
            best = (d, a)
    return dict(zip(t.index, np.array(sides)[best[1]]))
