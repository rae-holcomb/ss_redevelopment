"""Measure every candidate period of both fluxes in both light curves (P151; plan in PROTOCOL_TWO_FLUX.md).

Usage: python tools/own_ranker/two_flux_measure.py tables dev|judge    candidate tables of the fresh stars -> runs/p151_<set>_{sap,pdcsap}/, light curves -> data/p147/lc/
       python tools/own_ranker/two_flux_measure.py train|dev|judge [--n-workers 6] [--first N]    -> runs/p151/measured_<what>.pkl (main checkout)
`judge` stops unless the frozen choices (two_flux_frozen.json) are committed.
"""
import functools
import pickle
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
for p in (HERE.parents[1] / "claude_files", HERE.parent / "spoc_training"):
    sys.path.insert(0, str(p))
import pilot as pl  # noqa: E402  pins BLAS threads before numpy
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import determinism  # noqa: E402
from kepler_measure import sectors  # noqa: E402

RUN = pl.MAIN / "runs" / "p151"
FRESH_LC = pl.MAIN / "data" / "p147" / "lc"
FROZEN = HERE / "two_flux_frozen.json"
SLOW = 2.0  # d; slow variation is fitted with cosines longer than max(2.5 P, SLOW), as in visible.py
NAMES = ["acf", "acf_half", "acf_odd_even", "fold", "fold_2P", "B", "C", "C_2P", "C_half", "C_median"]
FACTORS = (1.0, 2.0, 0.5)


def fresh(which: str) -> pd.DataFrame:
    """The fresh stars of one set. The judging set only opens once the frozen choices are committed."""
    assert which in ("dev", "judge")
    if which == "judge":
        r = subprocess.run(["git", "status", "--porcelain", "--", *(str(HERE / x) for x in ("two_flux_frozen.json", "two_flux.py", "two_flux_measure.py"))], capture_output=True, text=True, cwd=HERE, check=True)
        if not FROZEN.exists() or r.stdout.strip():
            sys.exit("the judging stars stay closed until two_flux_frozen.json and the code are committed")
    s = pd.read_csv(HERE / "fresh_stars.csv")
    s = s[s["set"].eq(which)].reset_index(drop=True)
    assert len(s) == 285 and s.tic.is_unique
    return s


def explained(t, f, periods, n_amp: int) -> np.ndarray:
    """Periods x (5-95% range of the fitted wave (first n_amp periods only), explained and total sum of squares), slow variation fitted too: measures B and C of visible.py, without A."""
    T, out, Q = t[-1] - t[0], np.empty((len(periods), 3)), {}
    for i, P in enumerate(periods):
        K = int(2 * T / max(2.5 * P, SLOW))
        if K not in Q:
            q = np.linalg.qr(np.cos(np.pi * np.outer((t - t[0]) / T, np.arange(K + 1))))[0]
            Q[K] = q, f - q @ (q.T @ f)
        q, r = Q[K]
        w = 2 * np.pi * t / P
        S = np.array([np.sin(w), np.cos(w)] + ([np.sin(2 * w), np.cos(2 * w)] if P < 13.7 else [])).T
        R = S - q @ (q.T @ S)
        x = np.linalg.lstsq(R.T @ R, R.T @ r, rcond=1e-10)[0]
        out[i] = np.subtract(*np.percentile(S @ x, [95, 5])) if i < n_amp else np.nan, np.sum((R @ x) ** 2), np.sum(r**2)
    return out


def one_flux(pieces: list, flux: str, periods: np.ndarray) -> np.ndarray:
    """Periods x NAMES for one light curve (list of sectors as pilot.read_star writes them)."""
    import inject as inj
    import ml_features as ml
    from acf_utils import compute_acf
    t, f = inj.light_curve(pieces)
    lags, acf = compute_acf(t, f)
    out = np.full((len(periods), len(NAMES)), np.nan)
    for i, P in enumerate(periods):
        a = ml._alias_discrimination_features(t, f, lags, acf, float(P))
        out[i, :5] = [a[k] for k in ("acf_height_at_P", "acf_half_lag_contrast", "acf_odd_even_contrast", "fold_half_corr", "fold_half_corr_at_2P")]
    s = sectors({flux: pieces}, flux)
    if s:
        x = np.array([explained(a, b, np.outer(FACTORS, periods).ravel(), len(periods)) for a, b in s]).reshape(len(s), len(FACTORS), len(periods), 3)
        out[:, 5] = np.sqrt(np.mean(x[:, 0, :, 0] ** 2, axis=0))
        out[:, 6:9] = (x[..., 1].sum(0) / x[..., 2].sum(0)).T
        out[:, 9] = np.median(x[:, 0, :, 1] / x[:, 0, :, 2], axis=0)
    return out


def real_star(job) -> list:
    sid, path, periods = job
    d = pickle.load(open(path, "rb"))
    d = {fl: sorted(d[fl], key=lambda s: s["t"][0]) for fl in pl.FLUXES}
    return [(sid, periods, {fl: one_flux(d[fl], fl, periods) for fl in pl.FLUXES})]


def fake_star(job) -> list:
    """The quiet star and its injected versions: full strength in SAP, weakened in PDCSAP, as in the training tables."""
    import coverage as cov
    import inject as inj
    import weaken as wk
    tic, versions = job
    d, tobs = wk.load(tic)
    p_max, out = float(cov.searchable_range(*inj.light_curve(d["sap"]))["p_max"]), []
    for k, (label, periods) in versions.items():
        v = d
        if k:
            par, g, full, weak = wk.signal(tic, k, p_max, tobs)
            assert abs(par["label_period"] / label - 1) < 1e-6, (tic, k)
            v = {fl: [dict(q, f=q["f"] * (1 + np.interp(q["t"], g, s) * (q["share"] if fl == "sap" else 1.0))) for q in d[fl]] for fl, s in (("sap", full), ("pdcsap", weak))}
        out.append((f"q{tic}_s{k}", periods, {fl: one_flux(v[fl], fl, periods) for fl in pl.FLUXES}))
    return out


def periods_of(tables: dict) -> pd.Series:
    """star_id -> sorted candidate periods of both fluxes (P_eval)."""
    c = pd.concat([c[["star_id", "P_eval"]] for c, _ in tables.values()])
    assert np.isfinite(c.P_eval).all() and (c.P_eval > 0).all()
    return c.groupby("star_id").P_eval.apply(lambda x: np.unique(x.to_numpy(float)))


def measure(what: str, tables: dict, n_workers: int, first=None) -> None:
    P = periods_of(tables)
    if what == "train":
        s = tables["sap"][1]
        jobs = []
        for tic, g in s[s.star_id.isin(P.index)].groupby("noise_tic"):
            jobs.append((int(tic), {int(k): (float(p) if np.isfinite(p) else np.nan, P[i]) for k, p, i in zip(g.signal, g.true_period.astype(float), g.star_id)}))
        n = pd.read_csv(pl.HERE / "step2_stars.csv").set_index("tic").n_sectors_used
        jobs.sort(key=lambda x: -n[x[0]] * len(x[1]))
        f = fake_star
    else:
        jobs, f = [(i, FRESH_LC / f"{i[3:]}.pkl", P[i]) for i in P.index], real_star
    if first:
        jobs = jobs[::max(1, len(jobs) // first)]
    t0, out = time.time(), []
    with ProcessPoolExecutor(n_workers, initializer=determinism.init_worker) as ex:
        for n, r in enumerate(ex.map(f, jobs, chunksize=2), 1):
            out += r
            if n % 300 == 0:
                print(f"{n}/{len(jobs)}, {time.time() - t0:.0f} s", flush=True)
    if not first:
        RUN.mkdir(parents=True, exist_ok=True)
        pickle.dump({i: (p, a) for i, p, a in out}, open(RUN / f"measured_{what}.pkl", "wb"))
    print(what, len(out), "light-curve pairs in", round(time.time() - t0), "s")


def build_tables(which: str, n_workers: int) -> None:
    """Candidate tables of the fresh stars, exactly as for the 195 Kepler rotators (kepler_test.build). Prints counts and errors, never outcomes."""
    import build_feature_tables as bft
    import evaluation as ev
    import scorecard as sc
    s = fresh(which)
    root = pl.MAIN / "data" / "p147"
    i = pd.read_csv(root / "files_index.csv")
    i = i[i.status.isin(["done", "skipped"])]
    p = i.groupby("tic").relpath.apply(lambda x: [str(root / y) for y in x])
    pl.LC = FRESH_LC
    for t in s.tic:
        if not (FRESH_LC / f"{t}.pkl").exists():
            pl.read_star(int(t), p[t])
    for flux, col in pl.FLUXES.items():
        out = pl.MAIN / "runs" / f"p151_{which}_{flux}"
        (out / "shards").mkdir(parents=True, exist_ok=True)
        tasks = [dict(kind="tessval", path=p[r.tic][0], paths=p[r.tic], flux_column=col, star_id=f"TIC{r.tic}", true_period=float(r.period), load_kwargs={}, meta=dict(tic=int(r.tic)),
                      context=dict(noise_tic=int(r.tic), is_rotator=True, label_source=str(r.source), product="spoc", n_files=len(p[r.tic]))) for r in s.itertuples()]
        with ProcessPoolExecutor(n_workers, initializer=determinism.init_worker) as ex:
            r = list(ex.map(functools.partial(bft.build_one_star, shard_dir=str(out / "shards"), pipeline_methods=sc.DEFAULT_PIPELINE_METHODS, rel_tol=ev.REL_TOL), tasks, chunksize=4))
        print(flux, "built", len(r), "errors", sum(x["error"] is not None for x in r), "combined (stars, rows)", bft.combine(out), flush=True)


def main(a: list) -> None:
    n = int(a[a.index("--n-workers") + 1]) if "--n-workers" in a else 6
    if a[0] == "tables":
        return build_tables(a[1], n)
    sys.path.insert(0, str(HERE))
    if a[0] == "train":
        import train as tr
        t = {fl: tr.table(fl) for fl in pl.FLUXES}
    else:
        import kepler_test as kt
        fresh(a[0])
        t = kt.tables(f"p151_{a[0]}")
    measure(a[0], t, n, int(a[a.index("--first") + 1]) if "--first" in a else None)


if __name__ == "__main__":
    main(sys.argv[1:])
