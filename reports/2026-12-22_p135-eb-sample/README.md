# A larger sample of eclipsing binaries and pulsators, and the plan for a second look at declined stars

**Date:** 2026-12-22 · **Branch:** `claude/eb-second-look-d3b0c1` · **Status:** interim (sample and design only; no light curve seen)

## Key Question/Problem
In a small sample, the pipeline proposed the right period for most eclipsing binaries but then declined them. Does that hold in a larger sample, and can the
easy ones be recovered from the declined stars without adding wrong answers for rotators or quiet stars?

## Sample
295 stars: 195 eclipsing binaries (115 unequal eclipses, 45 near-equal, 35 contact or ellipsoidal) and 100 pulsators. 148 are for tuning and 147 for judging.
List: `datasets/proposed/p135_periodic_vars.csv`. None is in `tess_validation_v1` or P103's probe.

![sample](figures/sample.png)
Look at the lower left panel: depths run from below 1% to near-total, and both halves (circles, triangles) cover the same range.

- **Draw:** random inside class x period bins, with no cut on brightness, depth, contamination or number of sectors. A star needs one SPOC or QLP light curve.
- **Not a natural mix:** the bins are filled evenly, so totals must be reweighted with `stratum_weight` before they describe a whole catalogue.
- **150 EBs come from Prsa+2022,** which are stars TESS observed at 2-min cadence, so brighter than a typical full-frame star.
- **45 EBs and 60 pulsators come from Gaia** and were kept only if a second, non-Gaia source gives the same period. They are cleaner than average.
- **Period checks of the 195 EBs:** 135 agree with a second source, 47 have no second source, 7 differ by a factor of two and 6 differ otherwise. The last 13 stay in,
  flagged, and results will be shown with and without them.
- **Gaps:** 7 of 12 planned Gaia EBs with unequal eclipses beyond 10 d (few have a second period). TIC gives no contamination value for 131 stars.
- The long-period bins were drawn deeper after the first draw came up short; all first picks were kept, and no light curve had been seen.

## Download needed
All sectors: 2,120 files, 1.29 GB (1,541 SPOC, 579 QLP). At most 13 sectors per star: 0.88 GB. None of them is on the laptop or the drive.

## Second look
Design, tests and the limits fixed in advance: `tools/eb_second_look/DESIGN.md`. The untuned prototype `claude_files/eclipse_look.py` is off and called by nothing.

## Open question for Rae
Near-equal eclipses: label P_orb/2 (proposed) or P_orb? Results will be reported both ways.

## Reproduce
```bash
PY=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python
$PY tools/eb_second_look/build_sample.py --check
$PY tools/eb_second_look/price.py reports/2026-12-22_p135-eb-sample/figures
```
