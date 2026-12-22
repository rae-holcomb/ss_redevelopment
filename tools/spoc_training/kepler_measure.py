"""How much of a known rotation signal SAP and PDCSAP keep (P140b, rules in KEPLER_PLAN.md).

Usage: python tools/spoc_training/kepler_measure.py test                 fake signals with a known loss in quiet stars; reads no Kepler star
       python tools/spoc_training/kepler_measure.py run <output folder>  -> amplitudes.csv.gz, kept.csv
"""
import pickle
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import pilot as pl  # pins BLAS threads before numpy
import numpy as np
import pandas as pd

import determinism
from tess_lc import _regrid_mean

HERE = Path(__file__).resolve().parent
OUT = pl.MAIN / "data" / "p140"
BINS = ["1-3", "3-5", "5-8", "8-12", "12-16", "16-24", "24-40"]
REF, CHECK, N_WORK = 1, 0, 4
MAX_SEC = 4  # sectors used per quiet star


def amp(t, f, periods) -> np.ndarray:
    """5-95% range (relative flux) of the fitted constant + sine + cosine (+ first harmonic below 13.7 d) at each period."""
    out = np.empty(len(periods))
    for i, P in enumerate(periods):
        w = 2 * np.pi * t / P
        X = [np.ones_like(t), np.sin(w), np.cos(w)] + ([np.sin(2 * w), np.cos(2 * w)] if P < 13.7 else [])
        X = np.array(X).T
        y = X @ np.linalg.lstsq(X, f, rcond=None)[0]
        out[i] = np.subtract(*np.percentile(y, [95, 5]))
    return out


def sectors(d: dict, flux: str) -> list:
    """(t, relative flux - 1 corrected for dilution) of each sector on the 30-min grid."""
    out = []
    for s in d[flux]:
        t, f = _regrid_mean(s["t"], s["f"] / np.median(s["f"]) - 1, 1800)
        ok = np.isfinite(f)
        if ok.sum() > 200:
            out.append((t[ok] - t[0], f[ok] / (s["share"] if flux == "sap" else 1.0)))
    return out


def quiet_star(periods, tic) -> dict:
    """Mean over sectors of A^2 at every period, for one quiet star."""
    d = pickle.load(open(pl.LC / f"{tic}.pkl", "rb"))
    r = {}
    for fl in pl.FLUXES:
        s = sectors(d, fl)[:MAX_SEC]
        r[fl] = np.mean([amp(t, f, periods) ** 2 for t, f in s], 0) if s else np.full(len(periods), np.nan)
    return r


def background(stars: pd.DataFrame, n_quiet=None, skip=()) -> dict:
    """A0^2 per star and flux: median over quiet stars in the same brightness half, at the star's own period."""
    q = pd.read_csv(pl.STARS)
    q = q[~q.tic.isin(set(skip))].head(n_quiet or len(q))
    with ProcessPoolExecutor(N_WORK, initializer=determinism.init_worker) as ex:
        r = list(ex.map(partial(quiet_star, stars.Prot.to_numpy(float)), [int(t) for t in q.tic], chunksize=5))
    cut = stars.Tmag.median()
    faint_q, faint_s = (q.Tmag > cut).to_numpy(), (stars.Tmag > cut).to_numpy()
    out = {}
    for fl in pl.FLUXES:
        M = np.array([x[fl] for x in r])
        out[fl] = np.where(faint_s, np.nanmedian(M[faint_q], 0), np.nanmedian(M[~faint_q], 0))
    return out


def kept(d: pd.DataFrame, ref=(REF,), n_boot=4000, seed=0) -> pd.DataFrame:
    """Kept fraction per flux type and period bin: median of A / Rper over the same median in the reference bin(s)."""
    rng, rows = np.random.default_rng(seed), []
    for fl in pl.FLUXES:
        x = np.sqrt(np.maximum(d[f"A2_{fl}"] - d[f"A02_{fl}"], 0)) / (d.Rper * 1e-6)
        g = {b: x[d.pbin == b].dropna().to_numpy() for b in range(7)}
        r = np.concatenate([g[b] for b in ref])
        rb = np.median(r[rng.integers(0, len(r), (n_boot, len(r)))], 1)
        for b in range(7):
            v = g[b]
            bb = np.median(v[rng.integers(0, len(v), (n_boot, len(v)))], 1) / (rb if (b,) != tuple(ref) else 1)
            bb = bb[np.isfinite(bb)]  # SAP: the reference median can be zero in a resample
            lo, hi = np.percentile(bb, [2.5, 97.5]) / (np.median(r) if (b,) == tuple(ref) else 1)
            rows.append(dict(flux=fl, pbin=b, label=BINS[b], n=len(v), kept=np.median(v) / np.median(r), lo=lo, hi=hi, n_floored=int((v == 0).sum()), median_ratio=np.median(v)))
    k = pd.DataFrame(rows)
    s = k[k.flux == "sap"].set_index("pbin")
    failed = [b for b in range(7) if b not in ref and not 0.75 <= s.kept[b] <= 1.33 and not s.lo[b] <= 1 <= s.hi[b]]
    k["measured"] = ~k.pbin.isin(failed)
    return k


def star(job) -> dict:
    """A^2 per flux of one Kepler star (cached sectors from data/p140)."""
    tic, P = int(job[0]), float(job[1])
    f = OUT / "lc" / f"{tic}.pkl"
    if not f.exists():
        import kepler_stars  # noqa: F401
        i = pd.read_csv(OUT / "files_index.csv")
        save, pl.LC = pl.LC, OUT / "lc"
        pl.read_star(tic, [str(OUT / p) for p in i[(i.tic == tic) & i.status.isin(["done", "skipped"])].relpath])
        pl.LC = save
    d = pickle.load(open(f, "rb"))
    r = dict(tic=tic)
    for fl in pl.FLUXES:
        a = [amp(t, y, [P])[0] for t, y in sectors(d, fl)]
        r[f"A2_{fl}"], r[f"n_{fl}"] = (np.mean(np.square(a)) if a else np.nan), len(a)
    return r


def run(out: Path) -> None:
    s = pd.read_csv(HERE / "kepler_stars.csv").reset_index(drop=True)
    with ProcessPoolExecutor(N_WORK, initializer=determinism.init_worker) as ex:
        d = s.merge(pd.DataFrame(list(ex.map(star, list(zip(s.tic, s.Prot)), chunksize=5))), on="tic", validate="1:1")
    b = background(d)
    for fl in pl.FLUXES:
        d[f"A02_{fl}"] = b[fl]
    out.mkdir(parents=True, exist_ok=True)
    d.to_csv(out / "amplitudes.csv.gz", index=False, float_format="%.6g")
    k = kept(d)
    k.to_csv(out / "kept.csv", index=False, float_format="%.4g")
    print(k.round(2).to_string())


def test() -> None:
    """Fake rotators: sinusoids in quiet stars, PDCSAP keeping a known fraction, catalogue amplitudes off by a factor of ~2."""
    truth = np.array([1, 0.95, 0.8, 0.7, 0.4, 0.4, 0.3])
    rng, q = np.random.default_rng(5), pd.read_csv(pl.STARS)
    k = pd.read_csv(HERE / "kepler_stars.csv")
    hosts = rng.choice(q.tic.to_numpy(), len(k), replace=True)
    rows = []
    for r, h in zip(k.itertuples(), hosts):
        d = pickle.load(open(pl.LC / f"{h}.pkl", "rb"))
        o = dict(tic=r.tic, Prot=r.Prot, Rper=r.Rper, pbin=r.pbin, Tmag=float(q.Tmag[q.tic == h].iloc[0]))
        A = r.Rper * 1e-6 * 0.7 * 10 ** rng.normal(0, 0.3) / 1.975
        for fl in pl.FLUXES:
            v = [amp(t, f + A * (truth[int(r.pbin)] if fl == "pdcsap" else 1) * np.sin(2 * np.pi * t / r.Prot + rng.uniform(0, 6.28)), [r.Prot])[0] for t, f in sectors(d, fl)[:6]]
            o[f"A2_{fl}"] = np.mean(np.square(v)) if v else np.nan
        rows.append(o)
    d = pd.DataFrame(rows)
    b = background(d, n_quiet=150)
    for fl in pl.FLUXES:
        d[f"A02_{fl}"] = b[fl]
    print(kept(d).assign(truth=np.r_[np.ones(7), truth / truth[REF]]).round(2).to_string())


if __name__ == "__main__":
    test() if sys.argv[1] == "test" else run(Path(sys.argv[2]))
