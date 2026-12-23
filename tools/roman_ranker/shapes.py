"""How many good points each outlier clip removes from real signals (FIXES_PLAN.md, section 1). Simple simulated shapes in white noise;
then real-recipe stars with injected outliers, to see how many are found.

    python tools/roman_ranker/shapes.py      # -> runs/roman_ranker_fixes_v0/shapes.csv; about 1 min, one process
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build as bd  # noqa: E402  pins BLAS threads before numpy
import noise as nz  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from preprocessing import clip_outliers  # noqa: E402

OUT = bd.RUNS / "roman_ranker_fixes_v0"
AMPS, SEEDS = (3, 10, 30, 100, 300), range(5)      # peak-to-peak signal in units of the point noise
ROT_P, DSCT_P, RR_P, ECL_P = (0.05, 0.07, 0.1, 0.15, 0.2, 0.3), (0.05, 0.1, 0.2), (0.25, 0.4, 0.6), (0.4, 1.0, 3.0, 10.0)
HOURS = (0.5, 1.0, 2.0, 4.0)


def rotator(ph):
    """Two unequal spot groups: sharper than a sine."""
    dip = lambda x, w: np.exp(-0.5 * ((np.mod(x + 0.5, 1) - 0.5) / w) ** 2)  # noqa: E731
    y = -dip(ph - 0.3, 0.09) - 0.6 * dip(ph - 0.72, 0.11)
    return y


def pulsator(ph, rise=0.15):
    return np.where(ph < rise, ph / rise, 1 - (ph - rise) / (1 - rise))


def eclipse(ph, width):
    """Trapezoid with ingress and egress a quarter of the width each; secondary 0.4 as deep."""
    d = lambda c: np.clip((0.5 * width - np.abs(np.mod(ph - c + 0.5, 1) - 0.5)) / (0.25 * width), 0, 1)  # noqa: E731
    return d(0.25), 0.4 * d(0.75)


def cases(t):
    """(shape, period or NaN, hours or NaN, unit signal with peak-to-peak 1, mask of the points inside the event or None)."""
    norm = lambda y: y / np.ptp(y)  # noqa: E731
    for P in ROT_P:
        yield "fast rotator", P, np.nan, lambda ph0, P=P: (norm(rotator((t / P + ph0) % 1)), None)
    for P in DSCT_P:
        yield "delta Scuti", P, np.nan, lambda ph0, P=P: (norm(np.sin(2 * np.pi * (t / P + ph0)) + 0.4 * np.sin(2 * np.pi * (t / (0.77 * P) + 2 * ph0))), None)
    for P in RR_P:
        yield "RR Lyrae", P, np.nan, lambda ph0, P=P: (norm(pulsator((t / P + ph0) % 1)), None)
    for P in (0.25, 0.4):
        yield "contact binary", P, np.nan, lambda ph0, P=P: (norm(np.abs(np.sin(np.pi * (t / P + ph0)))), None)
    for h in HOURS:
        for P in ECL_P:
            if h / 24 < 0.25 * P:
                def f(ph0, P=P, h=h):
                    a, b = eclipse((t / P + ph0) % 1, h / 24 / P)
                    return -(a + b), (a + b) > 0
                yield "eclipse", P, h, f

        def flare(ph0, h=h):
            at = np.sort(np.random.default_rng([31, int(1e6 * ph0)]).uniform(t[0], t[-1], 30))
            x = t[:, None] - at
            y = np.where((x >= 0) & (x < h / 24), np.exp(-3 * np.clip(x, 0, None) / (h / 24)), 0).max(axis=1)   # sudden rise, down by e^-3 after h hours
            return y, y > 0
        yield "flare", np.nan, h, flare


def main() -> int:
    t, rows = nz.v2a.season_grid(), []
    for shape, P, h, make in cases(t):
        for amp in AMPS:
            for s in SEEDS:
                rng = np.random.default_rng([30, s])
                y, inside = make(rng.uniform())
                x = amp * y + rng.normal(size=t.size)
                for name, kw in bd.CLIPS.items():
                    gone = clip_outliers(x, **kw)[1]
                    rows.append(dict(shape=shape, P=P, hours=h, amp=amp, seed=s, clip=name, lost=gone.mean(), n_inside=np.nan if inside is None else inside.sum(),
                                     lost_inside=np.nan if inside is None else gone[inside].mean()))
    v = bd.load_stars()
    v = v[v.eval_set == "validation"]
    v = pd.concat([v.assign(m=m, amp=nz.amplitude_over_noise(v, m)) for m in bd.MAGS])
    big, any_ = v.nlargest(150, "amp"), v.sample(150, random_state=0)      # the largest spots, and ordinary stars
    for kind, g in (("large spots", big), ("validation star", any_)):
        for r in g.to_dict("records"):
            x = nz.light_curve(r, r["m"]).flux
            sigma = 0.921e-3 * nz.white_sigma_mmag(r, r["m"])
            for level, share in (("none", 0.0), *zip(nz.LEVEL_NAMES, nz.LEVELS["outliers"])):
                o = nz.extra(r, r["m"], dict(outliers=share)) if share else np.zeros(x.size)
                for name, kw in bd.CLIPS.items():
                    gone = clip_outliers(x + o * sigma, **kw)[1]
                    rows.append(dict(shape=kind, P=r["P_eq"], amp=r["amp"], seed=r["seed"], clip=name, outliers=level, lost=gone[o == 0].mean(),
                                     found=gone[o != 0].mean() if share else np.nan, found_10=gone[np.abs(o) > 10].mean() if share else np.nan))
    d = pd.DataFrame(rows)
    OUT.mkdir(exist_ok=True)
    d.to_csv(OUT / "shapes.csv", index=False, float_format="%.6g")
    return 0


if __name__ == "__main__":
    sys.exit(main())
