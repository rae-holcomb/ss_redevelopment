"""Find in TESS a period that Kepler gives with two decimals only (P181; FAST_PROTOCOL.md, section 3)."""
import numpy as np

import neighbour_check as nc

WINDOW, N_CONTROL, N_BEAT = 0.05, 40, 38


def refine(S: list, p0: float) -> dict:
    """The highest peak within 5% of Kepler's period, and in how many of 40 other windows the highest peak is lower."""
    parts = []
    for s in S:
        q = nc._basis(nc._slow(s["time"], max(2.0, 2 * p0)))
        y = s["flux"] - q @ (q.T @ s["flux"])
        parts.append((s["time"], q, y / np.sqrt(y @ y)))

    def power(f):
        out = 0.0
        for t, q, y in parts:
            X = nc._waves(t - t[0], 1 / f)
            b = nc._basis(X - q @ (q.T @ X))
            out += np.sum((b.T @ y) ** 2)
        return out
    f0, step = 1 / p0, 1 / 270
    half = WINDOW * f0
    grid = np.arange(-half, half + step, step)
    here = np.array([power(f0 + g) for g in grid])
    centres = [f for f in np.linspace(f0 / 2 + half, 2 * f0 - half, 200) if abs(f - f0) > 2 * half]
    centres = np.array(centres)[np.linspace(0, len(centres) - 1, N_CONTROL).round().astype(int)]
    other = np.array([max(power(f + g) for g in grid) for f in centres])
    fine = f0 + grid[here.argmax()] + np.linspace(-step, step, 21)
    best = fine[np.argmax([power(f) for f in fine])]
    beats = int((here.max() > other).sum())
    return dict(period=1 / best, peak=here.max() / len(S), other_peak=float(np.median(other)) / len(S), beats=beats, seen=beats >= N_BEAT, at_edge=bool(here.argmax() in (0, len(grid) - 1)))
