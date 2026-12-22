# Two last tests: the current ranker on Kepler rotators, and training with weakened PDCSAP signals

Written and committed 2026-12-22, before any Kepler star was given a period or any weakened signal was built. Rae approved both ("Run both tests", 2026-12-22, relayed by the coordinating session). The full training set is on hold.
What is already known about the 195 Kepler stars: their signal amplitudes at the known period in SAP and PDCSAP (`reports/2026-12-22_p140-pdc-loss/`). No pipeline or ranker has been run on them.

## Test 1: which flux does the current ranker do better on, on 195 Kepler rotators?
**Sample:** `kepler_stars.csv` (rules in `KEPLER_PLAN.md`): Kepler field, 1-40 d, Kepler amplitude 0.3-2%, about 30 stars in each of seven period bins (16 at 3-5 d). The bins are filled evenly on purpose, so **totals are not catalog rates**; results per period bin come first.

**Independence:** `kepler_test.py overlap` counts the 195 in the ranker's training tables, its dev and tuning tables, the 130 real rotators, step 2's stars, and `tess_validation_v1` (both splits), and stops if any count is not zero.
They were also chosen to exclude every SMARTS noise star. Two weaker links remain: 33 of the 130 are other Kepler-field stars, and part of the 130's periods come from the same kind of catalogue.

**Run:** the same loader, pipeline, settings and frozen ranker as for the 130 (`kind="tessval"` in the scorecard; no training). Three answers per star and flux: hand rules; the current ranker at its own limit; the current ranker at the **quiet-star limit of step 2**,
confidence above **0.3755066990852356 (SAP)** and **0.29249125719070435 (PDCSAP)**, copied from step 2's 1,493 quiet stars and not re-derived.

**Right and wrong:** the existing outcome definitions (`evaluation.py`), unchanged. The truth is the McQuillan+2014 period. No latitude range is known for real stars, so the "differential rotation" outcome cannot occur, as for the 130: right means within 10%.
A star whose spots have moved to another latitude since Kepler by more than 10% in period counts as wrong. As a diagnosis only, I count wrong answers within 10-20% of the Kepler period; they stay wrong. Half and double periods are wrong, and are also listed separately.

**Too short to test:** a star is searchable if the existing `searchable` flag is true in **both** fluxes. The others are reported in their own row.

**Verdict, fixed now:** current ranker at the quiet-star limit, searchable stars, right minus wrong per star, PDCSAP minus SAP, paired bootstrap over stars (10,000).
- If the 95% interval excludes zero, the Kepler stars favour that flux. Otherwise they show **no clear preference**, and I give the direction.
- The same number for all 195 stars, below and above 10 d, at the ranker's own limit, and without the 28 stars flagged as possible close binaries or pulsators (all below 3 d) is reported next to it. If any of these points the other way, I say so.

**Also reported:** right / wrong / none by period (<5, 5-10, 10-24, >24 d) and number of sectors (2-3, 4-6, 7 or more); half and double periods; the share right against the number of stars answered.

## Test 2: does weakening the training signals like real PDCSAP does change step 2's verdict?
**The only change from step 2** is that each fake signal is weakened before it goes into the PDCSAP light curve. Same 1,493 stars, signals, seeds, sky folds, decline-limit rule, ranker settings and 3 seeds. Quiet versions are copied from step 2's tables. PDCSAP only.

**The recipe** (`weaken.py`). *Approved by Rae:* weaken by the loss measured on the Kepler stars. *This session's recommendations, approved only for this test:* the scatter, the value beyond 24 d, and weakening each part of a signal by its own period.
- Typical fraction kept: 1 up to 5 d, 0.90 at 6.5 d, 0.77 at 10 d, 0.25 from 14 to 20 d, 0.12 at 29 d and longer; straight lines in log period between.
- Scatter (factor, 1 sigma): 1 up to 5 d, 1.4 at 6.5 and 10 d, 1.8 from 14 d. One random deviation per signal, used at all periods and in all sectors. Never more than 1 kept.
- The signal is simulated without gaps, split into periods with a Fourier transform, each part multiplied by its fraction, and put back together. Labels do not change.

**Check before building all tables:** pure sine waves must keep the intended fraction within 3%, and spot signals with labels of 8-30 d (at least 40 of them, measured per sector like the Kepler stars) must keep the intended fraction for their label period within 10% in the median.
If the check fails, I fix the code, not the recipe, and say so.
**Result (2026-12-22, before any table was built): passed.** Sine waves are within 3%. 80 spot signals: measured / intended 1.03 in the median; by label period 0.99 (8-12 d), **1.31 (12-16 d)**, 1.00 (16-24 d) and 1.06 (24-30 d).
At 12-16 d real spot signals keep about a third instead of a quarter, because spots that come and go also put signal at shorter periods, which PDCSAP spares. The recipe is not adjusted for this.
Rehearsal: `kepler_test.py score` on the 130 returns step 2's numbers (PDCSAP 67 / 16, SAP 47 / 14).

**Judging, on both sets:**
1. **The 130 real rotators, step 2's rules unchanged:** no stop rule fires (more than 8 fewer right or 5 more wrong than the current ranker at its own limit; more than 1.5 times the hand rules' periods on quiet stars), **and** right minus wrong, mean of 3 seeds, is higher than the current ranker's at the same quiet-star limit.
2. **The 195 Kepler stars:** right minus wrong, mean of 3 seeds, all 195 stars in PDCSAP, is not lower than the current ranker's at the same quiet-star limit. All 195, because declining on stars that are too short to test is part of the job.

**Success means both.** Then I recommend that Rae takes the full PDCSAP training set off hold; nothing is built without that.
**If either fails, or they disagree, the test has failed** and this line of work stops: no further variants. A disagreement is reported as such.
The Kepler stars are **not fully independent** for this test, because the weakening was measured on them. That favours the new ranker, so a failure there would count for more than a pass.

**Reported, not decisive:** step 2's ranker (full-strength signals) on the Kepler stars, so the effect of weakening shows on both sets; results by period; learning curve. The 130 have now been used three times, so small gains there mean little.
