"""Offline evaluation of ml_features.half_coherence_features on the T10 dev_medium candidate table (read-only).

For every candidate row in ``<tables>/candidates.csv.gz`` it computes the half-coherence features
at the candidate's period (fitted_P when finite, else the seed period) on the star's full-year
light curve (``preprocessing.load_smarts_fits``, as the T10 build with sectors ignored), and labels
each wrong candidate as a noise-period lure when it lies within REL_TOL of its noise source's P_ref
(T20 ``sources.csv``). Writes ``half_coherence_candidates.csv.gz`` to ``--outdir``. No drive needed.

Usage::

    $PY tools/audit/eval_half_coherence.py --tables <runs/t10_dev_medium_fullyear> \
        --sources reports/2026-10-21_t20-noise-sources-phase2/data/sources.csv --outdir <dir> --n-workers 2
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "claude_files"))
import determinism  # noqa: E402

if __name__ == "__main__":
    determinism.pin_blas_threads()

import argparse  # noqa: E402
from concurrent.futures import ProcessPoolExecutor  # noqa: E402
from functools import partial  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import evaluation as ev  # noqa: E402


def one_star(item, data_root: str) -> list:
    """Half-coherence features for every candidate of one star; item = (star_id, [(cand_index, P), ...])."""
    from ml_features import half_coherence_features
    from preprocessing import load_smarts_fits
    star, cands = item
    pre = load_smarts_fits(str(Path(data_root) / f"{star}.fits"))
    return [dict(star_id=star, cand_index=ci, P_feat=P, **half_coherence_features(pre.time, pre.flux, P))
            for ci, P in cands]


def main():
    """CLI entry point."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--tables", required=True)
    ap.add_argument("--sources", required=True)
    ap.add_argument("--data-root", default=str(REPO / "data/smarts_dev"))
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--n-workers", type=int, default=2)
    a = ap.parse_args()
    c = pd.read_csv(Path(a.tables) / "candidates.csv.gz",
                    usecols=["star_id", "cand_index", "period", "fitted_P", "outcome", "method", "noise_tic",
                             "noise_classification", "true_period", "fit_error", "beyond_reach"])
    c["P_feat"] = c.fitted_P.where(np.isfinite(c.fitted_P) & (c.fitted_P > 0), c.period)
    items = [(s, list(zip(d.cand_index, d.P_feat))) for s, d in c.groupby("star_id")]
    with ProcessPoolExecutor(a.n_workers, initializer=determinism.init_worker) as ex:
        rows = [r for rs in ex.map(partial(one_star, data_root=a.data_root), items, chunksize=8) for r in rs]
    f = pd.DataFrame(rows)
    c = c.merge(f.drop(columns="P_feat"), on=["star_id", "cand_index"])
    pref = pd.read_csv(a.sources).set_index("tic").P_ref
    c["noise_P_ref"] = c.noise_tic.map(pref)
    c["noise_lure"] = (c.outcome == ev.WRONG) & (np.abs(c.P_feat / c.noise_P_ref - 1) < ev.REL_TOL)
    c["group"] = np.select([c.outcome.isin([ev.CORRECT, ev.DIFFROT]), c.noise_lure,
                            c.outcome.isin(["half", "double"]), c.outcome == ev.WRONG],
                           ["success", "noise_lure", "alias", "wrong_other"], "other")
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    c.to_csv(out / "half_coherence_candidates.csv.gz", index=False, compression="gzip")
    print(c.groupby("group")[["half_snr_min", "half_amp_ratio"]].median())


if __name__ == "__main__":
    main()
