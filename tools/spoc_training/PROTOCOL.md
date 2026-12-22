# Pilot of the SPOC training set (P139): protocol, committed before any pilot star is scored

Rae approved the pilot with the pass and reject limits of the design report, section 7 (2026-12-22).
Those limits judge the full ranker. The pilot is judged only by the three stop rules below.

## Data
- **Stars:** 300 quiet stars that pass in the list at commit `9c63225` (not final), minus every star QLP calls periodic (Rae, 2026-12-21: such stars are dropped) and every star within 1 deg of a validation star. 100 have an
  ideal searchable limit of 13.7 d or more, 200 less. If the final list drops any of them, results are also given without them.
- **Split:** the sky is cut into blocks and each block is assigned to train, tune or judge (`split.py`, seed 139). Pilot stars come only from train blocks, so tune and judge stars stay unseen.
- **Signals:** 2 per star, plus the star once without a signal. SAP and PDCSAP use the same signals. PDCSAP has **no** simulated PDC loss, because the trend vectors are not downloaded.
- **Label:** the period of the visible spots. "Partly right" is their central range, cut to 0.6-1.7 times the label, so half and double never count.
- **Real rotators:** the 130 SPOC stars of the unlocked 70% (set A), rebuilt with today's code. The locked 30% and the holdout are never read.

## Compared
Hand rules; the current ranker (frozen, per-bin target 0.85); a pilot ranker per flux type (same settings and target as the current one, log-flat weights, seeds 0-2, folds by sky block). Nothing is tuned.

## Stop rules (the design's three; the numbers are this session's choice, shown to Rae on 2026-12-22 before scoring)
1. **Little to fix:** on the 300 stars without a signal, fewer than 1% (at most 2) get a period within 10% of 13.7 d from both the hand rules and the current ranker, in both flux types.
2. **Injections too easy:** hand-rule success on injected rotators is more than 20 points above that on real rotators of similar period and amplitude, with a 95% interval that excludes zero.
   Similar: injections reweighted to the real stars' cells of period (<1, 1-3, 3-10, 10-20 d) and measured flux range (split at the real stars' median). Cells need 5 stars of each kind.
3. **Pilot ranker clearly worse on set A:** on the mean of 3 seeds, more than 8 fewer right or more than 5 more wrong than the current ranker, in the same flux type.

A stop rule that fires means: stop and ask Rae. It is not an automatic rejection of the design.

## Extra reporting (added 2026-12-22 before scoring, at the coordinating session's suggestion; no stop rule changes)
- **Rule 2 split at 5 d:** the same comparison for periods below and above 5 d, per flux type. PDCSAP injections skip SPOC's correction, so slow ones will look easy for a known reason.
- **False periods near 13.7 d among searchable stars:** the rate among quiet stars that can be searched to 13.7 d, next to the rate among all 300.
- **First choice before declining:** for diagnosis if rule 3 fires (this session's addition).
