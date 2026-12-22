# Step 2 of the SPOC training-set pilot: 1,500 stars. Protocol, committed before any new star is scored

Rae said to go on on 2026-12-22, after stop rule 3 fired in the 300-star pilot (`reports/2026-12-22_p139-spoc-pilot/`), with the decline limit set from quiet stars.

## Changed from the pilot
- **Stars:** 1,500 from the train side of the same frozen sky split, from the final quiet-star list (2,825 stars): the 300 pilot stars, then a random draw (seed 1392) up to 420 with an ideal searchable limit of 13.7 d or more, and 1,080 others.
  None within 1 deg of a validation star. Tune and judge stars stay unread.
- **Signals:** 6 per many-sector star, 2 on the rest (Rae, 2026-12-22), plus each star once without a signal. Pilot signals are kept. PDCSAP still has no simulated loss: the trend vectors are not downloaded.
- **Decline limit:** one confidence limit per ranker, the lowest at which no more quiet stars get a period than with the hand rules on the same stars. It uses out-of-fold confidences of quiet stars only: no injected and no real rotators.
- **Decline-model weights:** the quiet stars together weigh as much as the injected signals together, as in the design. Ranker settings, log-flat weights, folds by sky block and seeds 0-2 are as in the pilot.

## Star list changed to 1,494, 2026-12-22, before any new star was scored
Rae decided to drop the 17 quiet stars whose QLP "variable" period was found in SPOC (`qlp_test` = found); relayed by the coordinating session. Six were in the draw (none in the pilot, none many-sector). They are out of the
training stars, the quiet-star counts and the decline limit, and are not replaced: 420 many-sector stars and 1,074 others. The nested sizes are 300, 749 and 1,494 (labelled 750 and 1500). The rest of the draw is unchanged.
Checked the same day, before scoring, against the final list on `main` (`datasets/proposed/p113_spoc_quiet_stars.csv.gz`, commit 3d69169, 2,808 passing stars): all 1,494 are in it with `passed` true.

## An eclipsing binary among the quiet stars, noted 2026-12-22 before any new star was scored
TIC 233738966 (33 sectors, many-sector group) is an eclipsing binary: 6% eclipses every 9.27 d, found by the eclipsing-binary session and missed by the quiet-star screen. Rae has not decided whether it leaves the list, so it stays in for now.
- **Everything is given with and without it:** every quiet-star count, the counts that set the decline limits (both rankers), both stop rules and the full-build verdict.
- **"Without"** removes its quiet version and its injected signals and retrains, which is what dropping it would mean. So small differences can also come from retraining.
- **If a verdict differs between the two, the report says so plainly.** "With" is the main result unless Rae drops the star before scoring; then it is "without".

**Decided 2026-12-22, before any new star was scored or any table built: Rae drops it** ("drop it, and pass that on to both sessions", said in a side chat and relayed by that session). **"Without" is the main result: 1,493 stars** (419 many-sector, 1,074 others).
"With" is still reported next to it, as promised above. `step2_stars.csv` keeps the star, because the "with" version needs it; `judge2.py` removes it.

## Reading PDCSAP above about 10 d, noted 2026-12-22 before scoring
Signals are injected into PDCSAP at full strength, with no weakening. The Kepler test measured that real PDCSAP keeps about 0.78 of the signal at 8-12 d, 0.27 at 12-16 d and 0.22 at 16-24 d (`reports/2026-12-22_p140-pdc-loss/`).
So above about 10 d the injected PDCSAP signals are too strong: scores on them are too good there, and the ranker learns from slow signals that are easier than real ones. The real rotators are not affected by this as a test.
Rae decided the same day that the full training set, if PDCSAP is chosen, weakens signals by the measured loss. This test is not changed: its rules were already committed and its tables are being built.

## Stop rules, for SAP and PDCSAP separately
1. **Clearly worse on real rotators** (same numbers as the pilot): on the mean of 3 seeds, more than 8 fewer right or more than 5 more wrong than the current ranker on the 130 real rotators.
2. **Too many false periods:** on quiet stars whose own sky blocks set neither the model nor the limit (limit from the other four folds), more than 1.5 times as many false periods as the hand rules, mean of 3 seeds.

The numbers in rule 1 were shown to Rae and kept. The 1.5 in rule 2 is this session's choice; Rae has not commented on it.

## What justifies the full build (tightened 2026-12-22, before any new star was scored; Rae's conditions, relayed by the coordinating session)
- **Same decline limit for both rankers:** the current ranker is also judged at the quiet-star limit (no more quiet stars given a period than with the hand rules, on the same 1,500 stars), next to its own frozen limit.
- **The new ranker must beat it:** neither stop rule fires, **and** right minus wrong on the real rotators, mean of 3 seeds, is *higher* than the current ranker's at that same quiet-star limit. SAP and PDCSAP are judged separately.
  A tie means no full build for that flux type on this evidence. (The first draft said "at least" the current ranker's, at its own limit.)
- "Wrong" counts half and double periods.

## Reported, not decisive
- **Learning curve:** the same training on 300, 750 and 1,500 nested stars; right answers when each ranker answers as many real rotators as the current ranker does.
- **Avoiding slow periods:** real rotators beyond 10 d found, against the current ranker (proposed to Rae as a limit, not decided); injected signals within 10% of 13.7 d and in the neighbouring bins (8-12.3 and 15.1-20 d), searchable ones only.
- False periods near 13.7 d among all and among searchable quiet stars.
- The 130 real rotators are used here for the third time, so a small gain on them would not be proof.
