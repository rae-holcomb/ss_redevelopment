#!/usr/bin/env python3
"""P171: is the label period of each P142 star really in its TESS-SPOC light curves?  Rules written before any light curve was looked at.

Per star and flux (SAP, PDCSAP): good cadences (QUALITY 0), each sector divided by its median, averaged to 30 min. The fold period F is the catalogue period
(P_orb for binaries, the pulsation period otherwise). If F < 5 d a running mean one F (at least 1 d) wide is removed. The longest unbroken block of sectors is
used, or all sectors when it covers fewer than 3 F or F > 10 d.
  visible      share of variance explained by the curve folded on F (50 phase bins, adjusted, best of a scan within 0.3% of F) is above that of all 60 control
               periods, drawn from 0.55-1.8 F away from ratios of whole numbers up to 7 (added after
               a 22-star trial: strong signals also show at, say, 4/5 F) and scanned the same way. Chance alone passes 1 time in 61.
  binaries     depths of the deepest minimum and of the deepest one more than 0.1 of an orbit away (0.25 for contact), on 100 phase bins. Measured only if both
               are more than 5 times their error. `rep_half`: ratio >= 0.8 and separation within 0.03 of half an orbit, so the curve repeats at F/2.
  pulsators    the strongest Lomb-Scargle peak (0.1 d to a third of the block) is within 1.5 / block length of 1/F (`strongest`); red giants are not tested.
Verdict, best of the two fluxes: `ok`; `not visible` (neither flux); `label` (visible, but a half-orbit label does not repeat at half, an orbit label does, or
another period is stronger for a pulsator). A binary whose second minimum cannot be measured passes on visibility alone (`second_seen` = False).

Second version, changed AFTER seeing the first result and plots of its failures (the first verdict is kept as `verdict_v1`):
  1. a sector whose scatter exceeds half its level is dropped (`bad_sectors`: near-zero flux level);  2. detached binaries with F >= 5 d: a running median 1.5 d wide
  is removed, because spots and drifts hid clear eclipses;  3. detached minima use 300 bins, with at least 2 points each, because 1% bins flattened narrow eclipses;
  4. red giants keep the brightness steps between sectors (SAP after crowding correction, one constant per star): scaling each sector alone destroys periods above ~27 d;
  5. a pulsator whose strongest peak is the label counts as visible.
Output: datasets/proposed/p142_label_check.csv.   Usage: python tools/periodic_training/check_labels.py [--n N] [--workers W]
"""
import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "claude_files"))
import determinism  # noqa: E402

determinism.pin_blas_threads()
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
DATA = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p142")
OUT = REPO / "datasets/proposed/p142_label_check.csv"
RATIOS = np.unique([k / m for k in range(1, 8) for m in range(1, 8) if 0.5 <= k / m <= 2])


def load(files: pd.DataFrame, col: str, levels: bool = False, bad: list | None = None) -> tuple:
    from astropy.io import fits
    T, Y, S = [], [], []
    for r in files.sort_values("sector").itertuples():
        with fits.open(DATA / r.relpath, memmap=False) as h:
            d, hd = h[1].data, h[1].header
            t, y, q = (np.asarray(d[c], float) for c in ("TIME", col, "QUALITY"))
        k = np.isfinite(t) & np.isfinite(y) & (q == 0)
        if k.sum() < 100 or np.median(y[k]) <= 0:
            continue
        t, y, med = t[k], y[k], np.median(y[k])
        if 1.4826 * np.median(np.abs(y - med)) > 0.5 * med:
            if bad is not None:
                bad.append(r.sector)
            continue
        y = (y - (1 - hd["CROWDSAP"]) * med) / hd["FLFRCSAP"] if levels else y / med
        b = np.floor(t * 48).astype(int)
        u, i = np.unique(b, return_inverse=True)
        n = np.bincount(i)
        T.append(np.bincount(i, t) / n)
        Y.append(np.bincount(i, y) / n)
        S.append(np.full(len(u), r.sector))
    if not T:
        return (np.array([]),) * 3
    if levels:
        c = np.median(np.concatenate(Y))
        Y = [v / c for v in Y]
    return tuple(np.concatenate(x) for x in (T, Y, S))


def prepare(t, y, s, F: float, detached: bool = False) -> tuple:
    """Detrended series of the block to use."""
    if F < 5:
        w = max(F, 1.0)
        c = np.r_[0, np.cumsum(y)]
        a, b = np.searchsorted(t, t - w / 2), np.searchsorted(t, t + w / 2)
        y = y - (c[b] - c[a]) / (b - a)
    elif detached:
        y = y - pd.Series(y, index=pd.to_datetime(t, unit="D")).rolling("1.5D", center=True).median().to_numpy()
    else:
        y = y - 1
    u = np.unique(s)
    run = max(np.split(u, np.flatnonzero(np.diff(u) > 1) + 1), key=len)
    k = np.isin(s, run)
    if F > 10 or np.ptp(t[k]) < 3 * F:
        k = np.ones(len(t), bool)
    t, y = t[k], y[k]
    mad = 1.4826 * np.median(np.abs(y - np.median(y)))
    ok = y < np.percentile(y, 95) + 6 * mad  # upward spikes only: eclipses point down
    return t[ok], y[ok]


def r2(t, y, P, nb: int = 50) -> float:
    b = ((t / P) % 1 * nb).astype(int)
    n = np.bincount(b, minlength=nb)
    m = np.bincount(b, y, minlength=nb)
    k, N, tot = (n > 0).sum(), len(y), np.sum((y - y.mean()) ** 2)
    ex = np.sum(m[n > 0] ** 2 / n[n > 0]) - N * y.mean() ** 2
    return 1 - (1 - ex / tot) * (N - 1) / max(N - k, 1)


def scan(t, y, P) -> tuple:
    step = max(0.02 * P / np.ptp(t), 6e-5)
    f = P * (1 + np.arange(-0.003, 0.003 + step / 2, step)) if step < 0.003 else np.array([P])
    v = [r2(t, y, p) for p in f]
    return max(v), f[int(np.argmax(v))]


def minima(t, y, F, away: float) -> dict:
    nb = 300 if away < 0.2 and len(y) > 1500 else 100
    b = ((t / F) % 1 * nb).astype(int)
    n = np.bincount(b, minlength=nb).astype(float)
    if (n < 2).sum() > 0.15 * nb:
        return {}
    m = np.array([np.median(y[b == i]) if n[i] > 1 else np.nan for i in range(nb)])
    res = y - m[b]
    e = 1.4826 * np.median(np.abs(res)) / np.sqrt(np.maximum(n, 1)) * 1.25
    base = np.nanpercentile(m, 85)
    i = int(np.nanargmin(m))
    d = np.abs((np.arange(nb) - i + nb / 2) % nb - nb / 2) / nb
    j = int(np.nanargmin(np.where(d > away, m, np.nan)))
    d1, d2 = base - m[i], base - m[j]
    return dict(d1=d1, ratio=d2 / d1, sep=((j - i) / nb) % 1, second_seen=bool(d1 > 5 * e[i] and d2 > 5 * e[j]))


def one(job) -> dict:
    s, files = job
    out = dict(tic=s["tic"], role=s["role"], cls=s["cls"], bin=s["bin"], label_period=s["label_period"])
    F, eb = s["P_cat"], s["cls"].startswith("EB_")
    rng, bad = np.random.default_rng(s["tic"]), []
    for flux, col in (("sap", "SAP_FLUX"), ("pdc", "PDCSAP_FLUX")):
        t, y, sec = load(files, col, s["cls"] == "SR" and flux == "sap", bad)
        if len(t) < 200:
            out[f"{flux}_visible"] = False
            continue
        t, y = prepare(t, y, sec, F, s["cls"] in ("EB_unequal", "EB_near_equal"))
        v, P = scan(t, y, F)
        c = F * np.exp(rng.uniform(np.log(0.55), np.log(1.8), 800))
        c = c[np.min(np.abs(c[:, None] / F / RATIOS - 1), axis=1) > 0.012][:60]
        ctl = max(scan(t, y, p)[0] for p in c)
        out |= {f"{flux}_r2": v, f"{flux}_ctl": ctl, f"{flux}_visible": v > ctl, f"{flux}_P": P, f"{flux}_cycles": np.ptp(t) / F}
        if eb:
            out |= {f"{flux}_{k}": x for k, x in minima(t, y, P, 0.25 if s["cls"] == "EB_contact" else 0.1).items()}
        elif s["cls"] != "SR":
            from astropy.timeseries import LombScargle
            T = np.ptp(t)
            f = np.arange(3 / T, 10, 0.2 / T)
            p = LombScargle(t, y).power(f, method="fast")
            out |= {f"{flux}_ls_P": 1 / f[p.argmax()], f"{flux}_strongest": abs(f[p.argmax()] - 1 / F) < 1.5 / T, f"{flux}_ls_rel": p[np.abs(f - 1 / F) < 1.5 / T].max() / p.max()}
    return out | dict(bad_sectors=" ".join(map(str, sorted(set(bad))))) | judge(s["cls"], out)


def judge(cls: str, o: dict) -> dict:
    seen = [f for f in ("sap", "pdc") if o.get(f"{f}_visible") or o.get(f"{f}_strongest")]
    if not seen:
        return dict(verdict="not visible", detail="")
    f = max(seen, key=lambda x: o[f"{x}_r2"] - o[f"{x}_ctl"])
    if cls == "SR":
        return dict(verdict="ok", detail="", flux=f)
    if not cls.startswith("EB_"):
        good = any(o.get(f"{x}_strongest") for x in seen)
        return dict(verdict="ok" if good else "label", detail="" if good else f"strongest at {o[f'{f}_ls_P']:.4g} d", flux=f)
    if not o.get(f"{f}_second_seen"):
        return dict(verdict="ok", detail="second minimum not measured", flux=f)
    ra, sep = o[f"{f}_ratio"], o[f"{f}_sep"]
    half = ra >= 0.8 and abs(sep - 0.5) <= 0.03
    want = cls != "EB_unequal"
    return dict(verdict="ok" if half == want else "label", detail="" if half == want else f"ratio {ra:.2f}, separation {sep:.2f}", flux=f)


def main() -> None:
    a = argparse.ArgumentParser()
    a.add_argument("--n", type=int, default=0)
    a.add_argument("--workers", type=int, default=1)
    a = a.parse_args()
    s, f = pd.read_csv(REPO / "datasets/proposed/p142_training_vars.csv"), pd.read_csv(DATA / "files_index.csv")
    if a.n:
        s = s.groupby("cls").head(a.n)
    g = dict(list(f.groupby("tic")))
    with ProcessPoolExecutor(a.workers, initializer=determinism.init_worker) as ex:
        d = pd.DataFrame(list(ex.map(one, [(r, g[r["tic"]]) for r in s.to_dict("records")], chunksize=4)))
    if a.n:
        pd.set_option("display.width", 250, "display.max_columns", 60)
        print(d.drop(columns=["role", "bin"]).round(3).to_string())
    else:
        if OUT.exists():
            v = pd.read_csv(OUT)
            d["verdict_v1"] = d.tic.map(v.set_index("tic")["verdict_v1" if "verdict_v1" in v else "verdict"])
        d.round(5).to_csv(OUT, index=False)
    print(pd.crosstab([d.cls, d.role], d.verdict).to_string())


if __name__ == "__main__":
    main()
