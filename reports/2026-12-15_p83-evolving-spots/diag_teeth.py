"""P83 diagnosis: re-run Stage 2 (default comb variant) on the v9 candidate lists and dump every tooth.

For each star in data/diag_terms_<SET>.csv.gz, rebuild InitialGuess objects from the v9 per_candidate table (P0,
method), run fit_rotation_period on the Stage-2 ACF, and record per fitted candidate and tooth n: comb centre m_n,
free vertex v_n, fitted height h_n, plus the candidate's period, outcome vs truth, gates and half-lag terms.
Writes data/diag_teeth_<SET>.csv.gz. Usage: nice -n 15 python diag_teeth.py SETKEY [--n-workers 3]
"""
import sys, argparse, warnings
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "claude_files"))
import determinism
determinism.pin_blas_threads()
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
from acf_utils import compute_acf
from alias_metrics import half_lag_contrast_terms
from preprocessing import load_smarts_fits
from guesses import InitialGuess
from comb_fit import fit_rotation_period, failed_gate_names
import evaluation as ev
import coverage as cov
from diag_halflag import SETS, RUNS


def star_teeth(args):
    warnings.simplefilter("ignore")
    sid, path, sectors, truth, guesses = args
    pre = load_smarts_fits(path, **({} if sectors is None else {"sectors": sectors}))
    lags, acf, counts = compute_acf(pre.time, pre.flux, return_counts=True)
    gs = [InitialGuess(P0=float(p), method=str(m), rank=int(r)) for p, m, r in guesses]
    res = fit_rotation_period(lags, acf, gs, acf_counts=counts)
    rows = []
    for ci, c in enumerate(res.candidates):
        f = c.fit
        if f is None:
            continue
        P = float(f.P)
        out = ev.classify_period(P, truth, 0.1, None)
        terms = half_lag_contrast_terms(lags, acf, P)
        li = f.local_info or {}
        base = dict(star_id=sid, ci=ci, P=P, outcome=out, passed=bool(c.passed_gates),
                    failed=";".join(failed_gate_names(c.gate_results)),
                    hl_terms=";".join(f"{t:.4f}" for t in terms),
                    selected=bool(res.success and c.fit is res.best_fit), redchi=float(f.redchi))
        for n, pk in f.per_peak.items():
            m = li["model_t0"] + li["model_P"] * n + li["drift_a"] * n * n if li else np.nan
            v = li.get("free_vertex", {}).get(n, np.nan) if li else np.nan
            rows.append(dict(base, n=int(n), m=float(m), v=float(v), h=float(pk["height"])))
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("set"); ap.add_argument("--n-workers", type=int, default=3)
    a = ap.parse_args()
    run, man, fy = SETS[a.set]
    man = pd.read_csv(ROOT / man).set_index("star_id")
    stars = pd.read_csv(Path(__file__).parent / f"data/diag_terms_{a.set}.csv.gz").star_id.unique()
    c = pd.read_csv(RUNS / run / "per_candidate.csv")
    tasks = []
    for sid in stars:
        r = man.loc[sid]
        sec = None if fy or pd.isna(r.get("sectors")) else list(cov.parse_pattern(r["sectors"]))
        kc = c[c.star_id == sid]
        tasks.append((sid, str(ROOT / "data/smarts_dev" / Path(r["path"]).name), sec, float(r["true_period"]),
                      list(zip(kc.P0, kc.method, kc.cand_rank))))
    out = []
    with ProcessPoolExecutor(a.n_workers, initializer=determinism.init_worker) as ex:
        for rows in ex.map(star_teeth, tasks, chunksize=4):
            out.extend(rows)
    pd.DataFrame(out).to_csv(Path(__file__).parent / f"data/diag_teeth_{a.set}.csv.gz", index=False)
    print(len(stars), "stars", len(out), "tooth rows")
