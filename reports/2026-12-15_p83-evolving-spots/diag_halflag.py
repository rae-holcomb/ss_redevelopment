"""P83 diagnosis: per-peak half-lag terms and ACF peak drift for candidates the v9 runs fitted.

Reads the v9 per_candidate tables (main checkout runs/, the state behind the _v9 baselines), recomputes each
star's Stage-2 ACF, and for every fitted candidate period P records, for k = 1..6:
  hk      ACF window max at k P (half width 0.1 P)      -- the half-lag gate's h(kP)
  hh      ACF window max at (k - 1/2) P                 -- h((k-1/2)P)
  pk_lag  lag of the ACF maximum within +-0.4 P of the tracked expectation (sequential tracking)
  pk_h    its height
Writes data/diag_terms.csv.gz (one row per candidate x k). Usage:
  nice -n 15 python diag_halflag.py SETKEY [--n-workers 3]
"""
import sys, os, argparse
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "claude_files")); sys.path.insert(0, str(ROOT / "benchmarks"))
import determinism
determinism.pin_blas_threads()
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
from acf_utils import compute_acf
from alias_metrics import acf_window_max
from preprocessing import load_smarts_fits
import coverage as cov

RUNS = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs")
SETS = {"B_fy": ("v9_bfy", "datasets/dev_medium_b_clean.csv", True),
        "B_as": ("v9_bas", "datasets/dev_medium_b_clean.csv", False),
        "A_fy": ("v9_dmfy", "datasets/dev_medium_clean_v2.csv", True),
        "A_as": ("v9_dmas", "datasets/dev_medium_clean_v2.csv", False)}


def star_terms(args):
    sid, path, sectors, cands = args
    kw = {} if sectors is None else {"sectors": sectors}
    pre = load_smarts_fits(path, **kw)
    lags, acf = compute_acf(pre.time, pre.flux)[:2]
    rows = []
    for ci, P, outcome, fg in cands:
        prev = 0.0
        for k in range(1, 7):
            hk = acf_window_max(lags, acf, k * P, 0.1 * P)
            hh = acf_window_max(lags, acf, (k - 0.5) * P, 0.1 * P)
            exp = prev + P
            lo, hi = exp - 0.4 * P, exp + 0.4 * P
            m = (lags >= lo) & (lags <= hi)
            if m.sum() < 3 or hi > lags[-1]:
                pl, ph = np.nan, np.nan
            else:
                j = np.argmax(acf[m]); pl, ph = lags[m][j], acf[m][j]
                prev = pl
            rows.append((sid, ci, P, outcome, fg, k, hk, hh, pl, ph))
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("set"); ap.add_argument("--n-workers", type=int, default=3)
    ap.add_argument("--max-stars", type=int, default=400)
    a = ap.parse_args()
    run, man, fy = SETS[a.set]
    man = pd.read_csv(ROOT / man)
    c = pd.read_csv(RUNS / run / "per_candidate.csv"); c = c[c.star_id.isin(set(man.star_id)) & c.error.isna()]
    c["fg"] = c.failed_gates.fillna("")
    allowed = {"half_lag_consistency", "frac_vertex_tol"}
    c["only_hv"] = c.fg.apply(lambda x: x != "" and set(x.split(";")) <= allowed)
    keep = c[c.only_hv | c.passed_gates]
    stars = list(dict.fromkeys(keep.star_id))[: a.max_stars]
    root = ROOT / "data/smarts_dev"
    tasks = []
    for sid in stars:
        r = man[man.star_id == sid].iloc[0]
        sec = None if fy or pd.isna(r.get("sectors")) else list(cov.parse_pattern(r["sectors"]))
        kc = keep[keep.star_id == sid]
        tasks.append((sid, str(root / Path(r["path"]).name), sec,
                      list(zip(kc.cand_rank, kc.P_fit, kc.outcome, kc.fg + "|" + kc.passed_gates.astype(str)))))
    out = []
    with ProcessPoolExecutor(a.n_workers, initializer=determinism.init_worker) as ex:
        for rows in ex.map(star_terms, tasks, chunksize=4):
            out.extend(rows)
    df = pd.DataFrame(out, columns=["star_id", "cand_rank", "P", "outcome", "fg", "k", "hk", "hh", "pk_lag", "pk_h"])
    Path(__file__).parent.joinpath("data").mkdir(exist_ok=True)
    df.to_csv(Path(__file__).parent / f"data/diag_terms_{a.set}.csv.gz", index=False)
    print(len(stars), "stars", len(df), "rows")
