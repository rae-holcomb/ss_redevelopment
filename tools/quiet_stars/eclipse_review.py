#!/usr/bin/env python3
"""P138 step 5: light curves and plots of the flagged stars, for judging by eye.

  read   -> data/p138/lc/<tic>.pkl for every flagged star (drive, one process, resumable)
  period -> data/p138/suspects.csv: a period for each suspect from its dips (``event_period``), and how its dips are shared with neighbours
  plot   -> data/p138/pages/<rank>_<tic>.png, one page per suspect

Usage: nice -n 15 python tools/quiet_stars/eclipse_review.py read|period|plot [--tics ...]
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(REPO / "claude_files"), str(HERE)]
import determinism  # noqa: E402

determinism.pin_blas_threads()
import argparse  # noqa: E402
import pickle  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import eclipse_screen as es  # noqa: E402
from eclipse_calibrate import DATA, save  # noqa: E402

WORK = DATA / "p138"
LC, PAGES = WORK / "lc", WORK / "pages"
COL = {"sap": "#3b6fb6", "pdcsap": "#d9772b"}


def flat_all(secs) -> tuple:
    """All sectors flattened and joined (time, flux)."""
    st = [p for _, t, f in secs for p in es.flatten(t, f)]
    if not st:
        return np.array([]), np.array([])
    t, y = np.concatenate([a for a, _ in st]), np.concatenate([b for _, b in st])
    ok = np.isfinite(y)
    return t[ok], y[ok]


def event_period(ev: pd.DataFrame, t, y, pmin=0.4) -> dict:
    """Period that explains a star's strongest dips: every whole-number fraction of the gap between two of the strongest dips is tried; at each
    predicted time with data the flux must be low. Best = most dips found among those where at least 80% of predicted times show one, then the
    longest period. ``dict(P, t0, n_found, n_predicted)``; P is NaN when nothing repeats."""
    none = dict(P=np.nan, t0=np.nan, n_found=0, n_predicted=0)
    e = ev.sort_values("snr", ascending=False).head(8)
    if len(e) < 2 or not t.size:
        return none
    ref, depth, half = e.t.values[0], e.depth.values[0], e.dur_h.values[0] / 48
    best = none
    for a in e.t.values[1:]:
        gap = abs(a - ref)
        for k in range(1, int(min(gap / pmin, 400)) + 1):
            P = gap / k
            n = np.arange(np.ceil((t[0] - ref) / P), np.floor((t[-1] - ref) / P) + 1)
            tol = max(half, 0.02)
            lo, hi = np.searchsorted(t, ref + n * P - tol), np.searchsorted(t, ref + n * P + tol)
            use = hi - lo >= 2
            if use.sum() < 2:
                continue
            d = np.array([-y[i:j].min() for i, j in zip(lo[use], hi[use])])
            dm = np.array([-y[i:j].mean() for i, j in zip(lo[use], hi[use])])
            hit = (dm > 0.25 * depth) & (d > 0.4 * depth)
            if hit.mean() >= 0.8 and (hit.sum(), P) > (best["n_found"], best["P"] if np.isfinite(best["P"]) else 0):
                best = dict(P=float(P), t0=float(ref), n_found=int(hit.sum()), n_predicted=int(use.sum()))
    return best


def suspects() -> pd.DataFrame:
    d = pd.read_csv(WORK / "pool_stars.csv.gz")
    return d[d.flag].reset_index(drop=True)


def load(tic: int) -> dict:
    return pickle.load(open(LC / f"{tic}.pkl", "rb"))


def read_all(tics) -> None:
    from eclipse_calibrate import load_files
    from eclipse_recheck import paths
    LC.mkdir(parents=True, exist_ok=True)
    p = paths()
    for t in tics:
        if not (LC / f"{t}.pkl").exists():
            save(load_files(p[t]), LC / f"{t}.pkl")
    print("light curves", len(list(LC.glob("*.pkl"))))


def counted(ev: pd.DataFrame, tic: int) -> tuple:
    """(flux with the clearer dips, its counted dips strongest first)."""
    g = ev[ev.tic.eq(tic) & (ev.edge >= es.EDGE_DAYS)].sort_values("snr", ascending=False)
    if not len(g):
        return "sap", g
    k = g.groupby("flux").snr.apply(lambda x: x.head(2).min() if len(x) > 1 else 0.5 * x.max()).idxmax()
    return k, g[g.flux.eq(k)]


def periods() -> pd.DataFrame:
    s, ev = suspects(), pd.read_csv(WORK / "pool_events.csv.gz")
    rows = []
    for x in s.itertuples():
        k, g = counted(ev, x.tic)
        t, y = flat_all(load(x.tic)[k])
        r = event_period(g, t, y)
        top = g.head(max(2, min(6, r["n_found"])))
        rows.append(dict(tic=x.tic, flux=k, **{f"ev_{a}": b for a, b in r.items()}, depth=top.depth.max(), dur_h=top.dur_h.median(), top_snr=top.snr.max(),
                         n_strong=int((g.snr >= 0.4 * g.snr.max()).sum()) if len(g) else 0,
                         shared=float(np.mean(top.n_sharing >= np.maximum(2, 0.1 * top.n_neighbours))) if len(top) else np.nan))
    out = s.merge(pd.DataFrame(rows), on="tic")
    out["rank_snr"] = out[["sap_pair", "pdcsap_pair", "sap_fold", "pdcsap_fold"]].max(axis=1)
    out = out.sort_values("rank_snr", ascending=False).reset_index(drop=True)
    out.to_csv(WORK / "suspects.csv", index=False, float_format="%.6g")
    print(len(out), "suspects;", out.ev_P.notna().sum(), "with a repeating period from their dips")
    return out


def page(row, ev: pd.DataFrame, axs) -> None:
    """Six panels: whole flattened light curve, four strongest dips, folded curve."""
    d = load(row.tic)
    k, g = counted(ev, row.tic)
    fl = {f: flat_all(d[f]) for f in COL}
    lim = 1.4 * 100 * max(row.depth if np.isfinite(row.depth) else 0, 4 * es.robust_std(fl[k][1]))
    for f in COL:
        t, y = fl[f]
        order = np.argsort(t)
        gaps = np.r_[0, np.cumsum(np.minimum(np.diff(t[order]), 2.0))]
        axs[0].plot(gaps, 100 * y[order], ".", ms=1, color=COL[f], alpha=0.6, rasterized=True)
    axs[0].set_title(f"TIC {row.tic}  T={row.Tmag:.1f}  {row.n_sectors} sectors  [{row.routes}]", fontsize=7, loc="left")
    for ax, e in zip(axs[1:5], list(g.head(4).itertuples()) + [None] * 4):
        if e is None:
            ax.set_axis_off()
            continue
        for f in COL:
            for s, t, y in d[f]:
                m = np.abs(t - e.t) < 1.2
                if m.sum() > 5:
                    ax.plot(t[m] - e.t, 100 * (y[m] - np.median(y[m])), ".", ms=2, color=COL[f], rasterized=True)
        ax.set_title(f"S{e.sector} t={e.t:.2f} S/N {e.snr:.0f} shared {e.n_sharing}/{e.n_neighbours}", fontsize=6)
        ax.set_ylim(-lim * 1.3, lim * 0.8)
    P, t0, src = row.ev_P, row.ev_t0, "dips"
    if not np.isfinite(P):
        P, src = row[f"{k}_fold_period"], "fold"
        t0 = fl[k][0][0] if fl[k][0].size else 0
    if np.isfinite(P):
        for f in COL:
            t, y = fl[f]
            axs[5].plot(((t - t0) / P + 0.25) % 1 - 0.25, 100 * y, ".", ms=1, color=COL[f], alpha=0.5, rasterized=True)
        axs[5].set_title(f"P={P:.4f} d ({src}; {row.ev_n_found}/{row.ev_n_predicted} dips)", fontsize=6)
        axs[5].set_ylim(-lim * 1.3, lim * 0.8)
    axs[0].set_ylim(-lim * 1.3, lim * 0.8)
    for ax in axs:
        ax.tick_params(labelsize=5)


def passing_fold(tic: int, flux="pdcsap", lim=es.Limits()) -> dict:
    """The strongest fold that passes the limits, from the star's saved measurements."""
    m = pickle.load(open(WORK / "stars" / f"{tic}.pkl", "rb"))["m"][flux]["folds"]
    ok = [f for f in m if f["snr"] >= lim.fold_snr and f["ratio"] >= lim.fold_ratio and f["present"] >= lim.fold_present and f["n_events"] >= 2]
    return max(ok, key=lambda f: f["snr"], default={})


def fold_page(row, ev: pd.DataFrame, axs) -> None:
    """Six panels for a fold: the sectors it used with its dips marked, up to four of its dips, the folded curve with 30-min averages."""
    d, f = load(row.tic), passing_fold(row.tic)
    P, t0, dur = f["period"], f["t0"], f["dur"]
    cur = {k: flat_all([x for x in d[k] if x[0] in f["sectors"]]) for k in COL}
    t, y = cur["pdcsap"]
    lim = 100 * max(3.0 * f["depth"], 4 * es.robust_std(y))
    n = np.arange(np.ceil((t[0] - t0 - dur) / P), np.floor((t[-1] - t0 + dur) / P) + 1)
    seen = [c for c in t0 + n * P if (np.abs(t - c) < dur / 2).sum() >= 2]
    for k in COL:
        axs[0].plot(*cur[k] * np.array([[1], [100]]), ".", ms=1, color=COL[k], alpha=0.5, rasterized=True)
        axs[5].plot((cur[k][0] - t0 + P / 2) % P - P / 2, 100 * cur[k][1], ".", ms=1, color=COL[k], alpha=0.3, rasterized=True)
    for c in seen:
        axs[0].axvline(c, color="k", lw=0.5, alpha=0.6)
    axs[0].set_title(f"TIC {row.tic}  T={row.Tmag:.1f}  sectors {f['sectors']} of {row.n_sectors}  fold S/N {f['snr']:.1f} ratio {f['ratio']:.2f}", fontsize=7, loc="left")
    x = (t - t0 + P / 2) % P - P / 2
    b = np.floor(x / (1 / 24)).astype(int)
    u = np.unique(b)
    axs[5].plot((u + 0.5) / 24, [100 * np.mean(y[b == q]) for q in u], "k-", lw=0.8)
    axs[5].set_xlim(-1.5, 1.5)
    axs[5].set_title(f"P={P:.3f} d, {100 * f['depth']:.2f}%, {len(seen)} dips in data", fontsize=6)
    for ax, c in zip(axs[1:5], seen + [None] * 4):
        if c is None:
            ax.set_axis_off()
            continue
        for k in COL:
            m = np.abs(cur[k][0] - c) < 1.2
            ax.plot(cur[k][0][m] - c, 100 * cur[k][1][m], ".", ms=2, color=COL[k], alpha=0.6, rasterized=True)
        ax.axvspan(-dur / 2, dur / 2, color="0.85", zorder=0)
        near = ev[(ev.flux == "pdcsap") & (ev.tic != row.tic) & (np.abs(ev.t - c) < 0.15)].tic.nunique()
        ax.set_title(f"t={c:.2f}, {near} other stars dip", fontsize=6)
    for ax in axs:
        ax.set_ylim(-lim, lim * 0.8)
        ax.tick_params(labelsize=5)


def plot(s: pd.DataFrame, per_page=6, stem="page") -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    PAGES.mkdir(parents=True, exist_ok=True)
    ev = pd.read_csv(WORK / "pool_events.csv.gz")
    for i in range(0, len(s), per_page):
        g = s.iloc[i:i + per_page]
        fig, axs = plt.subplots(len(g), 6, figsize=(17, 2.1 * len(g)), squeeze=False, gridspec_kw=dict(width_ratios=[2.4, 1, 1, 1, 1, 1.6]))
        for (_, row), a in zip(g.iterrows(), axs):
            (fold_page if row.routes == "fold:pdcsap" else page)(row, ev, a)
        fig.tight_layout()
        fig.savefig(PAGES / f"{stem}_{i // per_page:02d}.png", dpi=100)
        plt.close(fig)
    print("pages in", PAGES)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("step", choices=["read", "period", "plot"])
    ap.add_argument("--tics", type=int, nargs="*")
    a = ap.parse_args()
    if a.step == "read":
        read_all(a.tics or suspects().tic)
    elif a.step == "period":
        periods()
    else:
        q = pd.read_csv(WORK / "suspects.csv")
        plot(q[q.tic.isin(a.tics)] if a.tics else q)
