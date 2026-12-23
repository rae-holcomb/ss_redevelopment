"""Search real TESS light curves for a second periodic signal (P174 stage 2; rules in PROTOCOL.md). Real light curves only, no fakes.

Usage: python tools/two_signals/search.py spectra [--n-workers 4]   -> runs/p174/quiet_{sap,pdcsap}.npz (the level noise reaches)
       python tools/two_signals/search.py stars   [--n-workers 4]   -> runs/p174/peaks_{sap,pdcsap}.csv.gz (every peak looked at, both star sets)
runs/ is the main checkout's.
"""
import argparse
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "claude_files"))
import determinism  # noqa: E402

determinism.pin_blas_threads()
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from tess_lc import _regrid_mean  # noqa: E402

MAIN = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment")  # data and runs live in the main checkout only
SPOC = HERE.parent / "spoc_training"  # star lists only: importing its `pilot` clashes with tools/quiet_stars/pilot.py in a full test run
RUN = MAIN / "runs" / "p174"
MAX_SEC, N_REF, MAX_ITER, SEED = 14, 100, 6, 174
FREQ = np.arange(1 / 12.3, 10, 1 / 27 / 5)  # cycles per day, five points per resolution element of one sector
PER = 1 / FREQ
BANDS = ((PER < 2, 5.0), ((PER >= 2) & (PER < 5), 12.5), (PER >= 5, 30.75))  # trial periods; remove variation slower than this (d)
FLUXES = ("pdcsap", "sap")


# --- rules (pure functions of periods) -------------------------------------------------------------------------------------------
def ratio(a, b):
    return np.maximum(a / b, b / a)


def period_class(p: float, p1: float, split: float = 1.3, span: float = np.inf, width: float = 2.0) -> str:
    """Class of a period relative to the main one; first match wins (PROTOCOL.md, with amendment 1). `span` is the longest sector in days."""
    if any(abs(1 / p - n / p1) < width / span for n in (1, 2, 3, 4)):
        return "unresolved"
    r = ratio(p, p1)
    if r < split:
        return "close"
    if any(abs(r / n - 1) <= 0.05 for n in (2, 3, 4, 5)):
        return "harmonic"
    if any(abs(p / q - 1) <= 0.10 for q in (13.7, 6.85)):
        return "instrument"
    return "separate"


# --- one light curve ---------------------------------------------------------------------------------------------------------------
def main_terms(t, p, n_harm=4):
    """Harmonics of one period, each allowed to change linearly through the sector."""
    x = 2 * (t - t[0]) / (t[-1] - t[0]) - 1
    w = 2 * np.pi * np.outer(t, np.arange(1, n_harm + 1)) / p
    c = np.c_[np.sin(w), np.cos(w)]
    return np.c_[c, c * x[:, None]]


def slow_terms(t, cut):
    T = t[-1] - t[0]
    return np.cos(np.pi * np.outer((t - t[0]) / T, np.arange(int(2 * T / cut) + 1)))


def basis(A):
    """Orthonormal basis of the columns (rank-safe: the main signal and the slow terms can overlap)."""
    u, s, _ = np.linalg.svd(A, full_matrices=False)
    return u[:, s > 1e-8 * s[0]]


def spectrum(t, f, removed):
    """(explained, total) sum of squares at every trial frequency, after removing `removed` periods and slow variation."""
    ex, tot = np.empty(len(FREQ)), np.empty(len(FREQ))
    M = [main_terms(t, p) for p in removed]
    w = 2 * np.pi * np.outer(t, FREQ)
    S, C = np.sin(w), np.cos(w)
    for sel, cut in BANDS:
        q = basis(np.column_stack([slow_terms(t, cut)] + M))
        r = f - q @ (q.T @ f)
        s, c = S[:, sel], C[:, sel]
        qs, qc = q.T @ s, q.T @ c
        ss, cc = (s * s).sum(0) - (qs * qs).sum(0), (c * c).sum(0) - (qc * qc).sum(0)
        sc = (s * c).sum(0) - (qs * qc).sum(0)
        rs, rc = r @ s, r @ c
        det = ss * cc - sc**2
        good = det > 1e-3 * len(t) ** 2 / 4  # below this the removed terms leave almost nothing of the sine
        ex[sel] = np.where(good, (rs**2 * cc - 2 * rs * rc * sc + rc**2 * ss) / np.where(good, det, 1), 0)
        tot[sel] = r @ r
    return ex, tot


def spectra(pieces, removed):
    a = np.array([spectrum(t, f, removed) for t, f in pieces])
    return a[:, 0], a[:, 1]


def share(ex, tot):
    return ex.sum(0) / tot.sum(0)


def sectors(d: dict, flux: str) -> list:
    """(t, relative flux - 1 corrected for dilution) of each sector on the 30-min grid; same as tools/spoc_training/kepler_measure.py."""
    out = []
    for x in d[flux]:
        t, f = _regrid_mean(x["t"], x["f"] / np.median(x["f"]) - 1, 1800)
        ok = np.isfinite(f)
        if ok.sum() > 200:
            out.append((t[ok] - t[0], f[ok] / (x["share"] if flux == "sap" else 1.0)))
    return out


def load(path, flux):
    d = pickle.load(open(path, "rb"))
    d = {k: sorted(v, key=lambda s: s["t"][0])[:MAX_SEC] for k, v in d.items()}
    # absolute times are not needed: every sector has its own phases
    return sectors(d, flux)


def refine(pieces, p1):
    """The period within 10% of p1 whose four harmonics (constant through the sector) explain most, all sectors together."""
    best = (-1.0, p1)
    for p in p1 * np.linspace(0.9, 1.1, 41):
        e = 0.0
        for t, f in pieces:
            w = 2 * np.pi * np.outer(t, np.arange(1, 5)) / p
            q = basis(np.c_[np.ones_like(t), t - t.mean(), np.sin(w), np.cos(w)])
            e += np.sum((q.T @ f) ** 2)
        best = max(best, (e, p))
    return float(best[1])


# --- level of quiet stars -----------------------------------------------------------------------------------------------------------
def quiet_table() -> pd.DataFrame:
    q = pd.read_csv(SPOC / "step2_stars.csv").sort_values("tic").reset_index(drop=True)
    q["path"] = [str(MAIN / f"data/p139/lc/{t}.pkl") for t in q.tic]
    q["half"] = np.where(np.arange(len(q)) % 2 == 0, "calibration", "check")
    q["p1"] = np.random.default_rng(SEED).choice(rotators().p1.to_numpy(), len(q))
    return q


def rotators() -> pd.DataFrame:
    k = pd.read_csv(SPOC / "kepler_stars.csv").rename(columns=dict(Prot="p1"))
    k = k.assign(set="kepler195", source="Kepler", path=[str(MAIN / f"data/p140/lc/{t}.pkl") for t in k.tic])
    f = pd.read_csv(HERE.parent / "own_ranker" / "fresh_stars.csv").query("set == 'dev'").rename(columns=dict(period="p1"))
    f = f.assign(set="fresh_dev", path=[str(MAIN / f"data/p147/lc/{t}.pkl") for t in f.tic])
    c = ["tic", "KIC", "source", "set", "p1", "Tmag", "contratio", "ra", "dec", "path"]
    r = pd.concat([k, f], ignore_index=True).reindex(columns=c)
    assert len(r) == 480 and r.tic.is_unique
    return r


def quiet_star(job):
    path, p1, flux = job
    x = load(path, flux)
    return spectra(x, [p1]) if len(x) else None


def run_spectra(nw):
    q = quiet_table()
    RUN.mkdir(parents=True, exist_ok=True)
    for fl in FLUXES:
        t0 = time.time()
        with ProcessPoolExecutor(nw, initializer=determinism.init_worker) as ex:
            r = list(ex.map(quiet_star, [(a, b, fl) for a, b in zip(q.path, q.p1)], chunksize=4))
        n = np.array([0 if x is None else len(x[0]) for x in r])
        E = np.zeros((len(q), MAX_SEC, len(FREQ)), np.float32)
        V = np.zeros_like(E)
        for i, x in enumerate(r):
            if x is not None:
                E[i, :n[i]], V[i, :n[i]] = x
        np.save(RUN / f"quiet_{fl}_ex.npy", E)
        np.save(RUN / f"quiet_{fl}_tot.npy", V)
        pd.DataFrame(dict(tic=q.tic, Tmag=q.Tmag, half=q.half, n=n)).to_csv(RUN / f"quiet_{fl}.csv", index=False)
        print(fl, len(q), "quiet stars,", round(time.time() - t0), "s", flush=True)


@lru_cache(maxsize=2)
def quiet_arrays(flux):
    return (np.load(RUN / f"quiet_{flux}_ex.npy", mmap_mode="r"), np.load(RUN / f"quiet_{flux}_tot.npy", mmap_mode="r"), pd.read_csv(RUN / f"quiet_{flux}.csv"))


def levels(flux, mag, n, skip):
    """95th percentiles at every trial period: all n sectors together, and one sector alone. Calibration stars only."""
    E, V, q = quiet_arrays(flux)
    ok = q[(q.half == "calibration") & (q.n >= n) & (q.tic != skip)]
    i = np.sort(ok.index.to_numpy()[np.argsort(np.abs(ok.Tmag.to_numpy() - mag), kind="stable")[:N_REF]])
    e, v = np.asarray(E[i][:, :n]), np.asarray(V[i][:, :n])
    return np.percentile(e.sum(1) / v.sum(1), 95, axis=0), np.percentile((e / v).reshape(-1, len(FREQ)), 95, axis=0), len(i)


def amplitude(pieces, p, removed):
    """Typical 5-95% range of the sine at p (4 harmonics if p is the main period), after removing `removed`; root mean square over sectors."""
    a = []
    for t, f in pieces:
        w = 2 * np.pi * np.outer(t, np.arange(1, 5 if not removed else 2)) / p
        X = np.c_[np.sin(w), np.cos(w)]
        cut = max([c for s, c in BANDS if PER[s].min() <= p] + [5.0]) if p < 12.3 else 60.0
        N = np.column_stack([slow_terms(t, cut)] + [main_terms(t, r) for r in removed])
        x = np.linalg.lstsq(np.c_[X, N], f, rcond=1e-8)[0][: X.shape[1]]
        a.append(np.subtract(*np.percentile(X @ x, [95, 5])))
    return float(np.sqrt(np.mean(np.square(a))))


def search_star(job) -> list:
    """Every peak looked at, strongest first, each removed before the next look."""
    tic, path, p1, mag, flux = job
    x = load(path, flux)
    if len(x) < 2:
        return []
    n, longest = len(x), max(t[-1] - t[0] for t, _ in x)
    lev, lev1, n_ref = levels(flux, mag, n, tic)
    before = share(*spectra(x, [])) / lev
    p1r = refine(x, p1)
    near = (ratio(PER, p1r) <= 1.1) | (ratio(PER, p1r / 2) <= 1.1)
    s1 = float(before[near].max()) if near.any() else np.nan
    a1 = amplitude(x, p1r, [])
    removed, rows = [p1r], []
    for it in range(MAX_ITER):
        ex, tot = spectra(x, removed)
        S = share(ex, tot) / lev
        j = int(S.argmax())
        p = float(PER[j])
        win = ratio(PER, p) <= 1.3
        one = ex / tot
        best = [int(np.flatnonzero(win)[(o[win] / lev1[win]).argmax()]) for o in one]
        hits = sum(ratio(PER[b], p) <= 1.1 and o[b] >= lev1[b] for b, o in zip(best, one))
        c = period_class(p, p1r, span=longest)
        rows.append(dict(tic=tic, flux=flux, n=n, n_ref=n_ref, p1_cat=p1, p1=p1r, S1=s1, amp1=a1, it=it, p2=p, S=float(S[j]), cls=c, n_repeat=hits,
                         span=longest, cycles=longest / p, amp2=amplitude(x, p, removed)))
        if c == "separate":
            break
        removed.append(p)
    return rows


def run_stars(nw):
    r, q = rotators(), quiet_table()
    for fl in FLUXES:
        t0 = time.time()
        jobs = [(int(a.tic), a.path, float(a.p1), float(a.Tmag), fl) for s in (r, q) for a in s.itertuples()]
        with ProcessPoolExecutor(nw, initializer=determinism.init_worker) as ex:
            rows = [y for x in ex.map(search_star, jobs, chunksize=4) for y in x]
        d = pd.DataFrame(rows).merge(pd.concat([r[["tic", "set"]], q[["tic", "half"]].rename(columns=dict(half="set"))]), on="tic", validate="m:1")
        d.to_csv(RUN / f"peaks_{fl}.csv.gz", index=False, float_format="%.6g")
        print(fl, d.groupby("set").tic.nunique().to_dict(), round(time.time() - t0), "s", flush=True)  # counts only


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["spectra", "stars"])
    ap.add_argument("--n-workers", type=int, default=4)
    a = ap.parse_args()
    (run_spectra if a.step == "spectra" else run_stars)(a.n_workers)
