# Noise-flag refresh: the v2 clean dev sets

**Date:** 2026-12-14 · **Author:** coordinator #4 · **Branch:** `claude/p58-noise-refresh` · **Status:** draft

## TL;DR
- The committed noise table now carries the drive's 2026-11-10 flags. 22 stars leave dev_medium_clean (874 → 852) and 2 leave dev_small_clean (47 → 45). dev_medium_b_clean is unaffected.
- New judging numbers (success / wrong): hand 0.272 / 0.018 full-year, 0.157 / 0.022 assigned; ranker 0.338 / 0.012 and 0.214 / 0.016. This is a cleaner test set, not a better pipeline: no per-star answer changed.
- The ranker's 0.85 setting still holds. 0.84 now misses by one star.
- New files are versioned (`_clean_v2`); the old manifests and baselines are kept as history.
- **Needed from Rae:** `goals.json` must be pointed at the v2 set, or its dev_medium goals stop matching new runs. Two test files and the runtime star list were retargeted.

## Question / goal
P58 (`docs/TASKS_PROPOSED.md`): bring the committed noise flags up to date, so that stars whose "quiet" noise source is now known to be weakly periodic no longer judge the pipeline.

## What I did
1. Rebuilt `benchmarks/noise_sources_dev.csv` from the drive without `--keep-existing`. Only class, periodic and exclude values changed: 24 stars became `periodic_low_amplitude` and excluded, 236 moved `quiet` → `systematic_common_mode` (not excluded).
2. Wrote `datasets/dev_{small,medium}_clean_v2.csv`. The v1 files are untouched.
3. Derived `benchmarks/baselines/dev_medium_clean_v2_{fullyear,assigned}_v9.json` from the `_v9` tables with `tools/rescore_subset.py --refresh-noise` (new option: the stored per-star noise classes were stale too). Check: rescoring onto the v1 manifest reproduces `_v9`; the only differing value is the assigned median runtime, in the last floating-point digit.
4. Reran `tools/train_ranker_v1.py`, which now scores dev_medium on the v2 stars (`runs/ranker_p62/clean_v2`). Thresholds and out-of-fold predictions are byte-identical to `runs/ranker_p62/base`, as expected: training doesn't use the dev sets.
5. Replaced runtime-profile star 030879 (now excluded) with 023763: same period bin, outcome, sector count and runtime.

Dataset strings: `datasets/dev_medium_clean_v2.csv,data_root=data/smarts_dev,sectors={ignored,manifest}`.

## Results
![Before and after](figures/before_after.png)

Compare pale with solid bars: wrong rates fall for both methods, most in assigned coverage, and success barely moves.

![Threshold pick](figures/pick.png)

The ranker must sit on or below the dashed line in all four panels. 0.85 is the lowest target that does. At 0.84 it fails only dev_medium assigned (0.0235 vs 0.0223, one star).

![Dropped wrong answers](figures/dropped_wrong.png)

Hand arbitration's wrong answers among the 22 dropped stars (2 full-year, 7 assigned). Points on the solid line report the noise source's own period (dashed: 2× and ½×). Four of the nine do, so these were partly correct detections of the wrong signal. The other five don't match that period.

![Wrong rate by noise class](figures/noise_class.png)

With refreshed classes, hand arbitration is wrong more often on `systematic_common_mode` noise than on quiet noise: 8/229 vs 7/621 full-year (Fisher p = 0.035), 7/229 vs 12/621 assigned (p = 0.31). These are small counts and one of several possible splits, so treat it as a hint. The `final.quiet_noise` block now covers 621 stars instead of 872, so don't compare it with older baselines.

`check_goals.py` on both sets, using a scratch copy of `goals.json` pointed at v2: every goal has the same result before and after (G9 and G11 still fail as draft goals, G10 and G12 pass).

Tests: 621 passed.

## What didn't work
Nothing was abandoned. Not redone: the headline card (H1-H5), and the RT2 runtime baseline `profile15_fullyear_v8.json`, which still includes the replaced star.

## Open questions for Rae
1. **Point `benchmarks/goals.json` at the v2 set?** It is your file, so this branch doesn't change it. Only the dataset strings would change, not the targets.
2. Test edits to check: `tests/test_noise_exclusion.py` and `tests/test_wavelet_determinism.py` now name the v2 manifests (assertions unchanged), plus one new test for the v2 baselines.

## Reproduce
```bash
PY=/opt/anaconda3/envs/ss_openblas/bin/python
$PY tools/build_noise_table.py          # needs the Data_Vault drive
$PY tools/build_clean_manifests.py
for m in fullyear assigned; do
  $PY tools/rescore_subset.py benchmarks/baselines/dev_medium_clean_${m}_v9_tables --refresh-noise \
    --manifest datasets/dev_medium_clean_v2.csv --source-metrics benchmarks/baselines/dev_medium_clean_${m}_v9.json \
    --out benchmarks/baselines/dev_medium_clean_v2_${m}_v9.json --tables-out benchmarks/baselines/dev_medium_clean_v2_${m}_v9_tables
done
nice -n 15 $PY tools/train_ranker_v1.py --outdir <main>/runs/ranker_p62/clean_v2
$PY reports/2026-12-14_p58-noise-refresh/figures.py --collect
```
