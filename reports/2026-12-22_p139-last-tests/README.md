# Two last tests: SAP or PDCSAP on Kepler stars, and training with weakened signals

**Date:** 2026-12-22 · **Author:** SPOC training-set session · **Branch:** `claude/p99-spoc-training-design-7285f5` · **Status:** draft, for Rae's review

> **Update 2026-12-22 (Rae), after this report:** the SPOC training set is **not** closed. We leave the pre-computed SMARTS light curves behind. They have too many known problems, even though the ranker trained on them scores slightly better today. Our own training light curves (our spot signals in real quiet TESS stars) are the starting point, with their flaws, and we improve from there. The SMARTS-trained ranker is a comparison, **not a bar our own ranker has to clear**. The measurements below stand; only the "stop" and "keep the current ranker" conclusions are replaced.

## Key Question/Problem
1. Does the current ranker do better on SAP or on PDCSAP light curves, on real rotators it has never been checked on?
2. Step 2 trained on fake signals that were too strong for PDCSAP. Does weakening them the way PDCSAP does change its "no"?

## TL;DR
1. **The Kepler stars favour neither flux.** PDCSAP is better below 10 d and worse above. Over the 125 testable stars the two tie (right minus wrong: difference 0, 95% interval -14 to 14); over all 195, SAP is ahead by 18 (0 to 36).
2. **Weakening did not change the verdict.** The new ranker still does not beat the current one on the 130 real rotators (64 right / 19 wrong against 67 / 16). It does on the Kepler stars, but by the rules set beforehand **it must pass on both, so this line of work stops.**

| Kepler period | Stars | SAP right / wrong | PDCSAP right / wrong |
|---|---|---|---|
| Below 5 d | 46 | 40 / 3 | 43 / 3 |
| 5-10 d | 44 | 24 / 4 | 32 / 5 |
| 10-24 d | 35 | 10 / 3 | 8 / 11 |
| Light curve too short to test | 70 | 13 / 9 | 5 / 19 |

*Current ranker, quiet-star limit. "Wrong" includes half and double periods.*

**What it means for a PDCSAP catalog:** PDCSAP often reports a slow rotator at half its period, so **the wrong periods land below 10 d.** Publishing only periods up to 10 d does not remove them, as I had suggested earlier.
Of the 60 periods PDCSAP reported at 5-10 d in this sample, 35 were right.

**You need to decide** the flux. I recommend PDCSAP as the main light curve with SAP as a check, at the ranker's own, stricter limit (question 1).

## Task and goals
Approved by Rae ("Run both tests", 2026-12-22). Rules, limits and code were committed before scoring (`tools/spoc_training/PROTOCOL_STEP3.md`, c1a63c6). No pipeline code changed; no development list or baseline was used.

## Test 1: SAP or PDCSAP
**The sample is not a catalog.** 195 Kepler-field rotators, amplitude 0.3-2%, spread evenly over 1-40 d. Read the rates per period, not the totals.
**It is independent:** none of the 195 is in the ranker's training or tuning tables, the 130 real rotators, step 2, the SMARTS noise stars, or `tess_validation_v1`.

![kepler](figures/fig_kepler.png)
Left: right answers up, wrong ones down; hatching marks half periods. Compare the two bars from 10 d on. Right: for the testable stars, both fluxes are equally reliable at any number of answers.

| PDCSAP minus SAP, right minus wrong (95% interval) | |
|---|---|
| **Testable stars, quiet-star limit (decides)** | **0 (-14 to 14)** |
| Testable stars, ranker's own limit | +1 (-10 to 12) |
| All 195 stars | -18 (-36 to 0) |
| Testable, below 10 d | +10 (1 to 20) |
| Testable, above 10 d | -10 (-19 to -1) |
| Testable, without the 28 possible binaries or pulsators | -3 (-16 to 10) |
| Testable, hand rules | +20 (7 to 33) |

- **These point different ways, as the table shows.** The hand rules favour PDCSAP; all 195 stars favour SAP.
- **By number of sectors** (testable stars, right / wrong): 2-3 sectors SAP 7 / 0, PDCSAP 6 / 1; 4-6 sectors 41 / 6 and 50 / 11; 7 or more 26 / 4 and 27 / 7. More sectors did not fix PDCSAP's wrong answers.
- **At the ranker's own limit,** all 195 stars: SAP 82 / 11, PDCSAP 80 / 19. The quiet-star limit adds many wrong answers in PDCSAP (88 / 38).

### Failures: PDCSAP halves slow periods
![periods](figures/fig_periods.png)
Each star's reported period against Kepler's. Dotted: half and double. The shaded corner holds slow rotators reported below 10 d: 29 in PDCSAP, 3 in SAP.

![half](figures/fig_half.png)
The four stars that PDCSAP puts at half the period while SAP is right. SAP (orange) shows the slow wave; PDCSAP (purple) keeps mostly the faster ripple.

- **Why:** PDCSAP removes about three quarters of a 12-24 d signal but spares the part at half the period (`reports/2026-12-22_p140-pdc-loss/`).
- **Half periods explain 17 of PDCSAP's 38 wrong answers.** Most of the others are also too short: slow stars reported at 9-10 d or near 1 d.
- **Old periods:** Kepler observed these stars 6-15 years earlier. I used the existing outcome definitions, so an answer more than 10% off is wrong even if spots have moved to another latitude. Only 7 (SAP) and 6 (PDCSAP) wrong answers are within 10-20%.

## Test 2: training with weakened signals
**What changed from step 2:** only the strength of the fake signals. That they follow the measured loss is Rae's decision. The scatter, the value beyond 24 d and weakening each part by its own period are my recommendations, used for this test only.

![test2](figures/fig_test2.png)
Compare the dark red bars with the dark blue ones, as the rules do. On the Kepler stars, also compare them with the light blue ones.

| Right / wrong, PDCSAP | 130 real rotators | 195 Kepler rotators |
|---|---|---|
| Current ranker, its own limit | 64 / 15 | 80 / 19 |
| **Current ranker, quiet-star limit** | **67 / 16** | **88 / 38** |
| Trained on full signals (step 2) | 63 / 21 | 88 / 25 |
| **Trained on weakened signals** | **64 / 19** | **82 / 18** |
| Passes? | **no** (no stop rule fires, but 45 is not above 51) | yes (64 against 50) |

- **The two sets disagree, which counts as a failure** by the rules.
- **The Kepler pass is weaker than it looks.** The current ranker loses there because the quiet-star limit is too loose for it. At its own limit it does as well as the new one: 80 / 19 against 82 / 18 (difference in right minus wrong +3, interval -8 to 14).
- **Weakening is not what helps on the Kepler stars.** The ranker trained on full signals has the same right minus wrong (63 against 64). Weakening only made the ranker more cautious: fewer right and fewer wrong.
- **The Kepler stars are not fully independent here,** because the weakening was measured on them. That favours the new ranker.

## What didn't work, and caveats
- **At 12-16 d the weakened signals were about 30% stronger than intended.** Changing spots also put signal at shorter periods, which PDCSAP spares. I recorded this before building the tables and did not adjust the recipe.
- **The 130 have now been used for four comparisons,** and most of them rotate faster than 5 d. That hid PDCSAP's problem with slow stars.
- **The real share of wrong periods in a catalog is unknown.** It depends on how many slow rotators are strong enough to be reported. Many slow stars vary less than these.

## Open questions for Rae
1. **SAP or PDCSAP?** *Recommend PDCSAP as the main light curve, with SAP as a check, at the ranker's own limit.* PDCSAP finds more rotators below 10 d in both samples, and gives periods to fewer quiet stars (14 against 31 of 1,493). But alone it would list
   slow rotators as fast ones. Keeping only periods on which SAP and PDCSAP agree within 10% gives:

   | Ranker's own limit, right / wrong | PDCSAP alone | Both agree |
   |---|---|---|
   | 195 Kepler rotators | 80 / 19 (81% right) | 65 / 6 (92%) |
   | 130 real rotators | 64 / 15 (81%) | 43 / 6 (88%) |

   It costs a fifth to a third of the right periods. **I looked at this after seeing test 1,** so it needs a test on fresh stars before it is adopted. Alternative: PDCSAP alone, with this error stated in the catalog.
2. **Close the SPOC training set?** *Recommend yes:* no full build, and keep the current ranker. This is what the rules say.

## Reproduce
```bash
PY=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python; R=reports/2026-12-22_p139-last-tests
$PY tools/spoc_training/kepler_test.py overlap && $PY tools/spoc_training/kepler_test.py build
$PY tools/spoc_training/kepler_test.py score $R/data/test1
$PY tools/spoc_training/weaken.py check && $PY tools/spoc_training/step3.py build
$PY tools/spoc_training/step3.py judge $R/data/test2
$PY $R/diagnose.py && $PY $R/diagnose_test2.py && $PY $R/make_figures.py
```

## Citations
McQuillan et al. 2014 (Kepler periods), Santos et al. 2019, 2021 (period check and flags), Caldwell et al. 2020 (TESS-SPOC light curves). All in `docs/BIBLIOGRAPHY.md`.
