"""P112 pilot: does our pipeline still find the injected 15-d and 30-d periods after each correction? Quiet stars only, with an uninjected control.

Usage: python tools/lc_pilot/recover_injected.py OUTDIR [--n-workers 4]     (writes ``injected_recovery.csv``)
"""
from __future__ import annotations

import argparse
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import evaluate as E  # noqa: E402  (pins BLAS threads before numpy)
import measure as M  # noqa: E402
import pandas as pd  # noqa: E402

PIPES = ("raw3", "cpm1", "cpm3", "poly3")


def star(row: dict) -> list:
    warnings.simplefilter("ignore")
    out, secs = [], list(map(int, row["sectors"].split()))
    for pipe in PIPES:
        for keep in (False, True):
            for v, P in [("none", 15.0), ("none", 30.0)] + [(f"P{P:g}_ph{ph:g}", P) for P in (15.0, 30.0) for ph in (0.0, 0.25)]:
                r = M.recovery(M.normalise(E.ours(row["tic"], secs, pipe, v), keep), P)
                out.append(dict(tic=row["tic"], pipeline=pipe, keep_levels=keep, variant=v, period=P, injected=v != "none",
                                **{k: r[k] for k in ("ls_period", "ls_outcome", "pipeline_period", "pipeline_outcome")}))
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("outdir")
    ap.add_argument("--n-workers", type=int, default=4)
    a = ap.parse_args(argv)
    import determinism
    m = pd.read_csv(E.S.OUTFILE)
    with ProcessPoolExecutor(a.n_workers, initializer=determinism.init_worker) as ex:
        r = [x for y in ex.map(star, m[m.group == "quiet"].to_dict("records")) for x in y]
    pd.DataFrame(r).to_csv(Path(a.outdir) / "injected_recovery.csv", index=False, float_format="%.6g")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
