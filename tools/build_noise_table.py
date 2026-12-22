#!/usr/bin/env python3
"""
build_noise_table.py -- per-star noise-source table for scorecard v5 (tasks T24/T25).

Joins each star of the dev_small, dev_medium and dev_medium_b_clean (P57) manifests (never the holdout) to its SMARTS
noise-source light curve via SIM_ID -> noise TIC, using the T20 flags file

    <SMARTS_DATA_ROOT>/extracted/galaxy_ids/noise_source_flags.csv.gz

and writes a small committed table, `benchmarks/noise_sources_dev.csv` (one row per sim_id),
so the scorecard never needs the external drive. Columns:

    sim_id, tic, noise_class (T20 `classification`), noise_periodic, noise_exclude
    (`exclude_from_training`), noise_P_ref (days; pipeline period on the noise stack, else LS
    peak; present even for `quiet` sources, where it is a weak LS peak), noise_amp_ppm,
    noise_persist, noise_near_lmc, noise_quiet_coherent, in_dev_small, in_dev_medium, in_dev_medium_b.

`noise_quiet_coherent` marks the ~34 `quiet` sources that carry coherent short-period signals
(0.1-2.2 d, ~300 ppm, S/N > 20 in both halves of the year) that T20's `periodic` cut misses.
The list is `benchmarks/noise_quiet_coherent.csv`, copied verbatim from
`reports/2026-11-09_smarts-note-review/checks/quiet_coherent.csv` on branch
claude/smarts-note-review-2d28d8 (commit fd543bf, 2026-11-09; generator c07c_quiet_coherent.py).
It is matched by TIC.

P57 note (2026-11-20): the drive's flags file was updated on 2026-11-10 after this table was first
built: the 24 dev stars marked `noise_quiet_coherent` are now class `periodic_low_amplitude` with
`exclude_from_training` True. A plain rebuild would flip their `noise_exclude` to True and make
dev_small_clean / dev_medium_clean (frozen, and the `_v8` baselines) fail the scorecard guard, so the
P57 rebuild used `--keep-existing` (old rows unchanged, dev_medium_b rows added from the current flags).

P58 note (2026-12-14): rebuilt without `--keep-existing`, so every row carries the 2026-11-10 flags. 24 stars became
`noise_exclude` and 236 moved `quiet` -> `systematic_common_mode`. Use the `_clean_v2` manifests with this table.

2026-12-22 (Rae): sources found contaminated after the T20 flags are listed in `benchmarks/noise_exclude_extra.csv` (tic, date, reason,
source) and become `noise_exclude` here. Add new ones there, then rebuild this table and version the clean manifests. The drive's flags
file does not have them yet, so tools that read it directly (`build_train_sample.py`, `build_dev_medium_b.py`) don't either.

Usage
-----
    python tools/build_noise_table.py                      # drive root: $SMARTS_DATA_ROOT or /Volumes/Data_Vault/smarts_data
    python tools/build_noise_table.py --root "/Volumes/Data_Vault 1/smarts_data"
The output is written atomically. Stops with a clear message if the drive is not mounted.
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_ROOT = "/Volumes/Data_Vault/smarts_data"
FLAGS_REL = "extracted/galaxy_ids/noise_source_flags.csv.gz"
EXTRA_EXCLUDE = ROOT / "benchmarks" / "noise_exclude_extra.csv"
MANIFESTS = {"in_dev_small": ROOT / "datasets" / "dev_small.csv",
             "in_dev_medium": ROOT / "datasets" / "dev_medium.csv",
             "in_dev_medium_b": ROOT / "datasets" / "dev_medium_b_clean.csv"}  # P57 (2026-11-20)


def build(flags: pd.DataFrame, coherent_tics, manifests: dict, extra_exclude_tics=()) -> pd.DataFrame:
    """Return the per-sim_id noise table for the stars in `manifests`.

    Parameters
    ----------
    flags : DataFrame with T20's noise_source_flags columns (sim_id, tic, classification, ...).
    coherent_tics : iterable of TICs of the quiet-but-coherent sources.
    manifests : {flag column name: DataFrame with a `sim_id` column}.
    extra_exclude_tics : TICs to mark noise_exclude on top of the flags file.
    """
    ids = pd.concat([m[["sim_id"]] for m in manifests.values()]).drop_duplicates()
    t = ids.merge(flags, on="sim_id", how="left")
    if t["tic"].isna().any():
        raise SystemExit(f"{int(t['tic'].isna().sum())} manifest sim_ids missing from the flags file")
    out = pd.DataFrame({
        "sim_id": t["sim_id"], "tic": t["tic"].astype("int64"),
        "noise_class": t["classification"], "noise_periodic": t["periodic"].astype(bool),
        "noise_exclude": t["exclude_from_training"].astype(bool), "noise_P_ref": t["P_ref"],
        "noise_amp_ppm": t["amp1_ppm_all"], "noise_persist": t["persist"],
        "noise_near_lmc": t["near_lmc"].astype(bool)})
    out["noise_quiet_coherent"] = out["tic"].isin(set(int(x) for x in coherent_tics))
    out["noise_exclude"] |= out["tic"].isin(set(int(x) for x in extra_exclude_tics))
    for col, m in manifests.items():
        out[col] = out["sim_id"].isin(set(m["sim_id"]))
    return out.sort_values("sim_id").reset_index(drop=True)


def main(argv=None):
    """CLI entry point."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=os.environ.get("SMARTS_DATA_ROOT", DEFAULT_ROOT))
    ap.add_argument("--coherent", type=Path, default=ROOT / "benchmarks" / "noise_quiet_coherent.csv")
    ap.add_argument("--out", type=Path, default=ROOT / "benchmarks" / "noise_sources_dev.csv")
    ap.add_argument("--keep-existing", action="store_true",
                    help="keep the flag values of sim_ids already in --out (only add new stars and refresh the "
                         "in_* columns); see the P57 note in the module docstring")
    a = ap.parse_args(argv)
    flags_path = Path(a.root) / FLAGS_REL
    if not flags_path.exists():
        sys.exit(f"{flags_path} not found: plug in the Data_Vault drive (or pass --root / set SMARTS_DATA_ROOT).")
    flags = pd.read_csv(flags_path)
    table = build(flags, pd.read_csv(a.coherent)["tic"],
                  {k: pd.read_csv(v) for k, v in MANIFESTS.items()}, pd.read_csv(EXTRA_EXCLUDE)["tic"])
    if a.keep_existing and a.out.exists():
        old = pd.read_csv(a.out)
        member = [c for c in MANIFESTS if c in table.columns]
        keep = old.drop(columns=[c for c in old.columns if c.startswith("in_")]).merge(
            table[["sim_id"] + member], on="sim_id", how="left")
        table = pd.concat([keep, table[~table.sim_id.isin(old.sim_id)]], ignore_index=True)[table.columns]
        table = table.sort_values("sim_id").reset_index(drop=True)
    tmp = a.out.with_suffix(".tmp")
    table.to_csv(tmp, index=False)
    tmp.replace(a.out)
    print(f"wrote {a.out}: {len(table)} stars; classes {table.noise_class.value_counts().to_dict()}; "
          f"quiet_coherent {int(table.noise_quiet_coherent.sum())}")


if __name__ == "__main__":
    main()
