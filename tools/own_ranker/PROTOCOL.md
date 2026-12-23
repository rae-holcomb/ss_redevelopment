# Our own ranker, saved as the working model, and where real stars are lost: rules

Written and committed 2026-12-22, before this session scored any real star (P141 first part, P147 step 1). Nothing here is tuned or adopted.
**What was already known:** step 2 and the last tests of P139 trained almost the same rankers and scored them on the same 130 and 195 real rotators with the same limit rule (about 58 right / 18 wrong in SAP and 64 / 19 in PDCSAP on the 130).
So the limit rule is not chosen blind; it is kept unchanged so that the numbers stay comparable. The stage definitions below are new.

## The saved models
- One ranker per flux. SAP: `runs/p139b_sap` (full-strength fake signals). PDCSAP: `runs/p139c_pdcsap` (signals weakened as measured, Rae's decision). 1,493 quiet stars each, without the eclipsing binary TIC 233738966.
- Settings as in step 2 (`tools/spoc_training/judge2.py`): same input columns, 150 rounds, depth 3, log-flat period weights, quiet stars together weighing as much as the fake signals in the decline model.
- **Seeds:** seeds 0, 1, 2, each with five folds by sky block. The working model is the average of all three: candidate scores are averaged over seeds, the first choice is taken, and one decline model per seed and fold is trained on those averaged out-of-fold scores; their confidences are averaged.
  Each seed is also scored alone, so the spread shows. Claims about "better" need the mean of the seeds, as in CLAUDE.md; this task makes none.

## The decline limit
**Rule: the lowest confidence at which no more of the 1,493 quiet stars get a period than the hand rules give on the same stars and flux.** It uses out-of-fold confidences of quiet stars only: no fake signal and no real star enters.
A second, stricter limit is saved next to it and only reported: at most 1% of the quiet stars (14) get a period, in either flux. Neither is a recommendation for a catalog.

## Stages: where a star is lost
Each star and flux gets **one** stage. "Right" is the existing outcome `correct` or `diffrot` (within 10%, `evaluation.py`); half, double and other wrong answers are not right. If the working model's answer is right, the stage is **right**, whatever the tests below say.
Otherwise it is the **first** of these that applies:

| Stage | Applies when |
|---|---|
| 0 too short | the known period is longer than the light curve can be searched for (the existing `searchable` flag is false in this flux) |
| 1 not visible | the signal at the known period is no stronger than in quiet stars (next section) |
| 2 never proposed | none of the three methods that feed the comb fit lists a period within the right range |
| 3 lost in the comb fit | proposed, but no row of the candidate table is right: dropped before the fit, or the fit moved it more than 10% away |
| 4 ranked too low | a right candidate is in the table, but another one is ranked first |
| 5 declined | the right candidate is first, but its confidence is at or below the limit |

- **The comb checks:** our ranker sees every candidate, also those that fail a check, so a failed check alone cannot lose a star for the ranker. For stages 4 and 5 I record whether every right candidate failed at least one check.
  The **hand rules** are traced too, with stage 3b "rejected by the comb checks": a right candidate exists, but none passes all checks; stage 4 then means that a wrong candidate that also passes was preferred.
- **Next to the stage** I record what was reported instead: nothing, half, double, or another wrong period; and what kind the ranker's first choice is.

## How "not visible" is measured
- In each sector, on 30-min bins, corrected for light from neighbours in SAP: fit a constant plus a sine wave at the known period (plus its first harmonic below 13.7 d) and take the 5-95% range of the fit (`kepler_measure.amp`, already used for the PDCSAP loss). Combine sectors by the root mean square.
- **Reference:** the same number, at the same period and flux, for the 200 quiet stars closest in brightness, each cut to at most as many sectors as the star has (its first ones). A fake signal's own host star is not among them.
- **Not visible** = at or below the 95th percentile of those 200. So about 1 in 20 stars without any signal passes as visible. I report the counts for the 90th and 99th percentile too.
- **Limits of this measure:** it only says that there is more variation at that period than in quiet stars. It does not say that the period stands out from other variation in the same star, so "visible" is an upper bound. Quiet stars were chosen for being quiet, so real non-rotating stars can be noisier.
- **Checks:** right answers that are "not visible" are counted; fake signals, whose injected size is known, show at what size the measure says visible.

## Fake signals for comparison
- Fake signals are scored out of fold (by models that never saw their patch of sky), with the same single limit as the real stars.
- **Matching, per flux:** each real rotator gets up to five fake signals, the nearest in log period, log amplitude at the known period (the measure above) and log number of sectors, with every one of the three within a factor 1.4, 1.4 and 1.6. A fake signal can serve more than one star.
  Real stars without any match are counted and left out of both sides. Each real star has weight 1; its fakes share that weight. Intervals: bootstrap over real stars.

## Data rules
The 130 are the SPOC stars of the open part of `tess_validation_v1`; rows of the locked 30% are never read into a result. No validation star ID is written to a committed file.

## Revision 1, 2026-12-22: the first "not visible" measure failed its own check in SAP
Written after the first count on real stars, which I had seen. With the amplitude measure above, **91 of 95 right SAP answers on the Kepler stars, 41 of 61 on the 130 and 1,103 of 1,747 on fake signals came out as "not visible"**, so it does not measure visibility.
Cause: slow drifts and jumps in SAP leak into a sine fit at any period, so the quiet stars' 95th percentile is far too high. PDCSAP was affected less (0 of 82, 7 of 63, 160 of 2,259).
**Two alternatives, and the choice is made on fake signals only, not on real stars:**
- B: the same amplitude, but with slow variation (cosines with periods longer than 2.5 times the known period, and longer than 2 d) fitted at the same time, so that drifts do not count.
- C: with the same slow terms removed, the **share of the remaining variance** that the sine wave at the known period explains, summed over sectors.

Everything else stays: same 200 quiet stars, same 95th percentile, so about 5% of signal-free stars pass with any of the three.
**Rule for the choice:** the measure that calls the most of the rightly answered fake signals visible, averaged over the two fluxes. The choice and all three numbers are reported. No other stage changes.

**Result:** share of right fake signals called visible, PDCSAP / SAP: A 0.93 / 0.37, B 0.93 / 0.39, **C 0.96 / 0.84. C is used.** In SAP it still misses about one in six right signals, so SAP's "not visible" is an upper limit; the 90th and 99th percentile counts are reported.
**Matching to fake signals uses amplitude B**, for the same reason (drifts do not count as amplitude); the factors are unchanged.
