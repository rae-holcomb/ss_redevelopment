"""Is the rotation signal visible at the known period? (P147 step 1; method in PROTOCOL.md)

Usage: python tools/own_ranker/visible.py quiet | real | fake [--n-workers 6]   -> runs/p147/amp_{quiet,real,fake}.pkl (main checkout; holds star IDs, never commit)
trace_loss.py turns them into "visible" or not.
"""
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "spoc_training"))
import pilot as pl  # noqa: E402  pins BLAS threads before numpy
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import determinism  # noqa: E402
from kepler_measure import amp, sectors  # noqa: E402

RUN = pl.MAIN / "runs" / "p147"
LC = dict(real130=RUN / "lc", kepler195=pl.MAIN / "data/p140/lc")
GRID = np.r_[np.geomspace(0.1, 13.69, 55), np.geomspace(13.71, 110, 24)]  # `amp` drops the harmonic at 13.7 d
N_REF, PCT, SLOW = 200, (90, 95, 99), 2.0
MAX_SEC = 14  # sectors measured per quiet star; no real rotator here has more (checked in real_jobs)
MAX_SEC_FAKE = 22  # fake signals are measured only on hosts that can match a real star (MAX_SEC x 1.6)


def measure(t, f, periods) -> np.ndarray:
    """One sector, periods x (A: amplitude, B: amplitude with slow variation fitted too, explained and total sum of squares after removing slow variation)."""
    T, out, Q = t[-1] - t[0], np.empty((len(periods), 4)), {}
    for i, P in enumerate(periods):
        K = int(2 * T / max(2.5 * P, SLOW))  # cosines k = 1..K have periods 2T/k longer than that
        if K not in Q:
            q = np.linalg.qr(np.cos(np.pi * np.outer((t - t[0]) / T, np.arange(K + 1))))[0]
            Q[K] = q, f - q @ (q.T @ f)
        q, r = Q[K]
        w = 2 * np.pi * t / P
        S = np.array([np.sin(w), np.cos(w)] + ([np.sin(2 * w), np.cos(2 * w)] if P < 13.7 else [])).T
        R = S - q @ (q.T @ S)
        x = np.linalg.lstsq(R.T @ R, R.T @ r, rcond=1e-10)[0]
        out[i] = amp(t, f, [P])[0], np.subtract(*np.percentile(S @ x, [95, 5])), np.sum((R @ x) ** 2), np.sum(r**2)
    return out


def measured(pieces: list, periods) -> np.ndarray:
    """Sectors x periods x 4."""
    return np.array([measure(t, f, periods) for t, f in pieces]).reshape(-1, len(periods), 4)


def combine(a: np.ndarray) -> np.ndarray:
    """Per-sector values (sectors x 4) -> the three measures A, B, C of one star."""
    return np.array([np.sqrt(np.mean(a[:, 0] ** 2)), np.sqrt(np.mean(a[:, 1] ** 2)), a[:, 2].sum() / a[:, 3].sum()]) if len(a) else np.full(3, np.nan)


def star(job) -> tuple:
    """(key, {flux: sectors x periods x 4}) of one light curve file."""
    key, path, periods = job
    d = {fl: sorted(x, key=lambda s: s["t"][0])[:MAX_SEC] for fl, x in pickle.load(open(path, "rb")).items()}
    return key, {fl: measured(sectors(d, fl), periods) for fl in pl.FLUXES}


def fake(job) -> list:
    """The same for every injected signal of one quiet star at its label period: full strength in SAP, weakened in PDCSAP, as in the training tables."""
    import coverage as cov
    import inject as inj
    import weaken as wk
    tic, n = job
    d, tobs = wk.load(tic)
    p_max, out = float(cov.searchable_range(*inj.light_curve(d["sap"]))["p_max"]), []
    for k in range(1, n + 1):
        par, g, full, weak = wk.signal(tic, k, p_max, tobs)
        a = {}
        for fl, s in (("sap", full), ("pdcsap", weak)):
            x = {fl: [dict(q, f=q["f"] * (1 + np.interp(q["t"], g, s) * (q["share"] if fl == "sap" else 1.0))) for q in d[fl]]}
            a[fl] = measured(sectors(x, fl), [par["label_period"]])
        out.append((f"q{tic}_s{k}", a, par["label_period"]))
    return out


def real_jobs() -> list:
    """Every real rotator with its light-curve file; the 130 are cached from the validation files first (open part only: the P139 table holds no other)."""
    import kepler_test as kt
    s = kt.tables("p139_seta")["sap"][1]
    assert len(s) == 130 and s.split.eq("validation").all()
    LC["real130"].mkdir(parents=True, exist_ok=True)
    root = pl.MAIN / "data" / "tess_validation"
    i = pd.read_csv(root / "files_index.csv")
    i = i[i["product"].eq("spoc") & i.status.isin(["done", "skipped"])]
    keep, pl.LC = pl.LC, LC["real130"]
    for t in s.noise_tic:
        if not (pl.LC / f"{int(t)}.pkl").exists():
            pl.read_star(int(t), [str(root / p) for p in i.relpath[i.tic == t]])
    pl.LC = keep
    k = kt.tables("p140k")["sap"][1]
    assert max(s.n_sectors.max(), k.n_sectors.max()) <= MAX_SEC
    return [((st, r.star_id), LC[st] / f"{int(r.noise_tic)}.pkl", [r.true_period]) for st, x in (("real130", s), ("kepler195", k)) for r in x.itertuples()]


def main(what: str, n_workers: int, first=None) -> None:
    RUN.mkdir(parents=True, exist_ok=True)
    q = pd.read_csv(pl.HERE / "step2_stars.csv").query("tic != 233738966").sort_values("n_sectors_used", ascending=False)
    t0 = time.time()
    if what == "fake":
        q = q[q.n_sectors_used <= MAX_SEC_FAKE]
        f, jobs = fake, [(int(a), 6 if b == "many" else 2) for a, b in zip(q.tic, q.group)]
    else:
        f, jobs = star, real_jobs() if what == "real" else [(int(t), pl.LC / f"{t}.pkl", GRID) for t in q.tic]
    if first:
        jobs = jobs[::len(jobs) // first]
    with ProcessPoolExecutor(n_workers, initializer=determinism.init_worker) as ex:
        r = list(ex.map(f, jobs, chunksize=2))
    r = {x[0]: x[1:] for y in r for x in y} if what == "fake" else dict(r)
    if not first:
        pickle.dump(r, open(RUN / f"amp_{what}.pkl", "wb"))
    print(what, len(r), "done in", round(time.time() - t0), "s")


class Quiet:
    """The three measures of the quiet stars on the period grid."""

    def __init__(self):
        self.a = pickle.load(open(RUN / "amp_quiet.pkl", "rb"))
        q = pd.read_csv(pl.HERE / "step2_stars.csv").set_index("tic")
        self.tic = np.array(sorted(self.a))
        self.mag = q.Tmag.reindex(self.tic).to_numpy()

    def levels(self, flux: str, P: float, mag: float, n: int, skip=None) -> np.ndarray:
        """Measures (A, B, C) x percentiles PCT at period P among the N_REF quiet stars closest in brightness, each cut to its first n sectors."""
        o = [t for t in self.tic[np.argsort(np.abs(self.mag - mag), kind="stable")][:N_REF + 5] if t != skip and len(self.a[t][flux])][:N_REF]
        g = int(np.argmin(np.abs(np.log(GRID / P)) + 9 * ((GRID < 13.7) != (P < 13.7))))
        return np.percentile([combine(self.a[t][flux][:n, g]) for t in o], PCT, axis=0).T


if __name__ == "__main__":
    n = int(sys.argv[sys.argv.index("--n-workers") + 1]) if "--n-workers" in sys.argv else 6
    main(sys.argv[1], n, int(sys.argv[sys.argv.index("--first") + 1]) if "--first" in sys.argv else None)
