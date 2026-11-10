"""Re-score a saved scorecard run against a new noise table, without re-running the pipeline.

The v5 noise columns (noise_class, noise_quiet_coherent, noise_period_match, ...) depend only on
the star's final answer and its row in ``benchmarks/noise_sources_dev.csv``. This rebuilds those
per-star columns with ``scorecard._noise_columns`` and recomputes ``scorecard.compute_metrics``,
keeping the original ``config`` block (plus a ``noise_table_rescored`` note). Pipeline outcomes are
untouched. Check it first by re-scoring against the noise table the run used: the output must
equal the input metrics.

Usage::

    $PY tools/rescore_noise.py --metrics benchmarks/baselines/dev_medium_fullyear_v5.json \
        --tables benchmarks/baselines/dev_medium_fullyear_v5_tables --manifest datasets/dev_medium.csv \
        --noise-table benchmarks/noise_sources_dev.csv --out <new.json> [--out-tables <dir>]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks"))
sys.path.insert(0, str(ROOT / "claude_files"))

import pandas as pd  # noqa: E402

import scorecard as sc  # noqa: E402


def rescore(per_star: pd.DataFrame, manifest: pd.DataFrame, noise_tab: dict) -> pd.DataFrame:
    """Return per_star with its noise_* columns rebuilt from ``noise_tab`` (keyed by sim_id)."""
    sim = manifest.set_index("star_id").sim_id
    ps = per_star.copy()
    cols = [sc._noise_columns(noise_tab.get(int(sim[s])), p if pd.notna(p) else None, o, sc.ev.REL_TOL)
            for s, p, o in zip(ps.star_id, ps.final_period, ps.final_outcome)]
    new = pd.DataFrame(cols, index=ps.index)
    for c in new.columns:
        ps[c] = new[c]
    return ps


def main():
    """CLI entry point."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--metrics", required=True)
    ap.add_argument("--tables", required=True)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--noise-table", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-tables")
    a = ap.parse_args()
    old = json.loads(Path(a.metrics).read_text())
    ps = pd.read_csv(Path(a.tables) / "per_star.csv", float_precision="round_trip")
    pm = pd.read_csv(Path(a.tables) / "per_method.csv", float_precision="round_trip")
    ps = rescore(ps, pd.read_csv(a.manifest), sc.load_noise_table(a.noise_table))
    m = sc.compute_metrics(ps, pm, sc.ev.REL_TOL)
    m["config"] = dict(old["config"], noise_table_rescored=str(a.noise_table))
    Path(a.out).write_text(json.dumps(m, indent=2, default=float))
    if a.out_tables:
        Path(a.out_tables).mkdir(parents=True, exist_ok=True)
        ps.to_csv(Path(a.out_tables) / "per_star.csv", index=False)
        pm.to_csv(Path(a.out_tables) / "per_method.csv", index=False)


if __name__ == "__main__":
    main()
