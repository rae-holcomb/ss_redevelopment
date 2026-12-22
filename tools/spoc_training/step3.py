"""Test 2 of PROTOCOL_STEP3.md: step 2 again in PDCSAP, with signals weakened by weaken.py.

Usage: python tools/spoc_training/step3.py build [--n-workers 5]  -> runs/p139c_pdcsap (main checkout); prints counts and errors, never outcomes
       python tools/spoc_training/step3.py judge <output folder>  -> rules, per-star and learning-curve files for the 130 and the 195
"""
import json
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import judge2 as j2  # pins BLAS threads before numpy
import judge as j
import pandas as pd

import determinism
import pilot as pl
import ranking_model as rm

RUN = "p139c"


def one(job) -> list:
    """pilot.one with the weakened signal in place of the full one; quiet versions are already copied."""
    import inject as inj
    import weaken as wk
    tic, _, _, _, _ = job
    full = inj.make_signal

    def weak(rng, p_max, tobs):
        k = weak.k = weak.k + 1
        while (pl.MAIN / "runs" / f"{RUN}_pdcsap" / "shards" / f"q{tic}_s{k}.pkl").exists():  # pilot.one skips finished versions
            k = weak.k = weak.k + 1
        inj.make_signal = full
        try:
            d, g, _, w = wk.signal(tic, k, p_max, tobs)
        finally:
            inj.make_signal = weak
        return d, g, w
    weak.k = 0
    inj.make_signal = weak
    try:
        return pl.one(job)
    finally:
        inj.make_signal = full


def build(n_workers: int = 5) -> None:
    import build_feature_tables as bft
    s = pd.read_csv(pl.HERE / "step2_stars.csv").sort_values("n_sectors_used", ascending=False)
    s = s[s.tic != j2.EB]
    out, old = (pl.MAIN / "runs" / f"{r}_pdcsap" for r in (RUN, "p139b"))
    (out / "shards").mkdir(parents=True, exist_ok=True)
    for t in s.tic:
        if not (out / "shards" / f"q{t}_s0.pkl").exists():
            shutil.copy2(old / "shards" / f"q{t}_s0.pkl", out / "shards" / f"q{t}_s0.pkl")
    errs, n, t0 = [], 0, time.time()
    jobs = [(int(a), b, "pdcsap", 6 if b == "many" else 2, RUN) for a, b in zip(s.tic, s.group)]
    with ProcessPoolExecutor(n_workers, initializer=determinism.init_worker) as ex:
        for k, r in enumerate(ex.map(one, jobs, chunksize=2), 1):
            n += len(r)
            errs += [x["error"] for x in r if x["error"]]
            if k % 250 == 0:
                print(f"{k}/{len(jobs)} stars, {time.time() - t0:.0f} s", flush=True)
    print("built", n, "errors", len(errs), set(errs), "combined (stars, rows)", bft.combine(out), flush=True)


def load(run: str) -> tuple:
    c, s = rm.load_table(str(j.RUNS / f"{run}_pdcsap"))
    info = pd.read_csv(pl.HERE / "step2_stars.csv").set_index("tic")
    s["block"], s["size"] = s.noise_tic.map(info.block), s.noise_tic.map(info["size"])
    return j2.without(c, s, j2.EB)


def same_signals(new, old) -> None:
    """The two tables must hold the same stars, labels and signals."""
    a, b = (x.set_index("star_id").sort_index() for x in (new, old))
    assert a.index.equals(b.index)
    for k in ("true_period", "period_lo", "period_hi", "p_max", "inj_p_eq", "inj_rvar_pct", "inj_spot_seed"):
        pd.testing.assert_series_equal(a[k], b[k], check_dtype=False)


def judge(out: Path) -> None:
    import kepler_test as kt
    c, s = load(RUN)
    same_signals(s, load("p139b")[1])
    A, K = kt.tables("p139_seta")["pdcsap"], kt.tables("p140k")["pdcsap"]
    r = dict(real130=j2.run(c, s, *A, "pdcsap", out / "real130"), kepler195=j2.run(c, s, *K, "pdcsap", out / "kepler195"))
    r["pass_130"] = r["real130"]["recommend_full_build"]
    n = r["kepler195"]["net"]
    r["pass_kepler"] = bool(n["new"] >= n["current_same_limit"])
    r["success"] = bool(r["pass_130"] and r["pass_kepler"])
    r["full_strength_on_kepler195"] = j2.run(*load("p139b"), *K, "pdcsap", out / "kepler195_full_strength")
    (out / "verdict.json").write_text(json.dumps(r, indent=1))
    print(json.dumps(r, indent=1))


if __name__ == "__main__":
    build(int(sys.argv[3]) if "--n-workers" in sys.argv else 5) if sys.argv[1] == "build" else judge(Path(sys.argv[2]))
