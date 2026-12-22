"""Draw spot signals and inject them into quiet light curves (P99 / P139). Works on any list of (time, flux) pieces."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "claude_files"))
import numpy as np

import evaluation as ev
import spot_sim as ss
from coverage import shortest_period
from tess_lc import _regrid_mean

P_MIN = shortest_period(1800 / 86400)  # 0.125 d on the 30-min grid
P_TOP = 100.0
RVAR = (0.03, 20.0)  # per cent, 5-95% range
MAX_COVER = 0.5
LABEL_CLIP = (0.6, 1.7)  # the partly-right range never reaches half or double the label


def _logu(rng, lo, hi):
    return float(10 ** rng.uniform(np.log10(lo), np.log10(hi)))


def draw(rng, p_max: float) -> dict:
    """One signal's parameters: 85% log-uniform inside the star's searchable range, 15% from there to 100 d."""
    inside = bool(rng.uniform() < 0.85) or p_max >= P_TOP
    P = _logu(rng, P_MIN, min(p_max, P_TOP)) if inside else _logu(rng, p_max, P_TOP)
    a, b = sorted(rng.uniform(0, 80, 2))
    return dict(p_eq=P, inside=inside, decay_d=_logu(rng, 3, 300) if P < 10 else P * _logu(rng, 0.3, 30), shear=float(rng.uniform(-0.3, 0.6)), minlat=a,
                maxlat=max(b, a + 5), n_spots=_logu(rng, 3, 100), incl=float(np.degrees(np.arccos(rng.uniform()))), spot_seed=int(rng.integers(1, 2**31)))


def make_signal(rng, p_max: float, t_obs: np.ndarray, max_tries: int = 50) -> tuple:
    """(parameters, grid times, relative signal on that grid). Redraws stars whose spots leave no signal; the amplitude draw is truncated, not clipped, at
    50% coverage. t_obs: observed times, days from the first cadence, sorted."""
    g = np.unique(np.round(t_obs * 144)) / 144  # 10-min grid over the observed stretches
    for _ in range(max_tries):
        d = draw(rng, p_max)
        sp = ss.random_spots(d["p_eq"], g[-1] + 1, d["spot_seed"], d["shear"], d["decay_d"], d["n_spots"], 3e-4, d["minlat"], d["maxlat"])
        f = ss.spot_flux(sp, g, d["p_eq"], d["shear"], d["incl"])
        lo, hi = np.percentile(f, [5, 95])
        cover = float(ss.covering_fraction(sp, g[::50]).max())
        if not (hi - lo > 1e-9 and cover > 0):
            continue
        top = min(RVAR[1], 100 * MAX_COVER / cover * (hi - lo))
        vis = ss.visible_spot_period(sp, g[::3], d["p_eq"], d["shear"], d["incl"])
        if top <= RVAR[0] or not np.isfinite(vis["p_visible"]):
            continue
        d["rvar_pct"] = _logu(rng, RVAR[0], top)
        k = d["rvar_pct"] / 100 / (hi - lo)
        P = vis["p_visible"]
        d.update(label_period=float(P), label_lo=float(max(vis["p_visible_lo"], LABEL_CLIP[0] * P)), label_hi=float(min(vis["p_visible_hi"], LABEL_CLIP[1] * P)), coverage=cover * k)
        return d, g, (f - np.median(f)) * k
    raise RuntimeError("no usable signal")


def light_curve(pieces, grid=None, signal=None, dilute: bool = False) -> tuple:
    """(time, flux) on the 30-min grid, as tess_lc.load_tess_star makes it: each piece divided by its own median, then stitched.

    pieces : list of dict(t, f, share); t in days from a common start, f any units, share = the target's fraction of the light.
    grid, signal : from make_signal, multiplied in before the normalisation. None: no signal.
    dilute : scale the signal by each piece's share (SAP)."""
    T, F = [], []
    for s in pieces:
        f = s["f"]
        if signal is not None:
            f = f * (1 + np.interp(s["t"], grid, signal) * (s["share"] if dilute else 1.0))
        T.append(s["t"])
        F.append(f / np.median(f) - 1)
    t = np.concatenate(T)
    o = np.argsort(t, kind="stable")
    te, fe = _regrid_mean(t[o], np.concatenate(F)[o], 1800)
    return te - te[0], fe


def outcome_at(period, d: dict) -> str:
    """Outcome of a reported period against the visible-spot label."""
    return ev.classify_period(period, d["label_period"], ev.REL_TOL, (d["label_lo"], d["label_hi"]))
