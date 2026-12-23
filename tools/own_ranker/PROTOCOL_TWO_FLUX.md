# One ranking from SAP and PDCSAP together, and the flags: plan

Written and committed 2026-12-22, before any fresh star (`fresh_stars.csv`) was measured, plotted or scored (P151, with P144's flags). Nothing here is adopted; Rae decides.
**Already known:** the results of P147 on the 325 older rotators, which suggested both the two-flux ranking and the flags. Those stars are not used to choose anything here.
**Pairing checked:** `runs/p139b_sap` and `runs/p139c_pdcsap` hold the same 6,155 versions (1,493 quiet stars, 4,662 signals) with identical labels, spot seeds and amplitudes. PDCSAP signals are weakened as measured.

## Methods compared
**Simple rules** use the two saved rankers (`runs/own_ranker_v0`) unchanged. To compare a SAP confidence with a PDCSAP one, each is replaced by its **quiet rank**: the number of the 1,493 quiet stars with a higher out-of-fold confidence in that flux. Low is good.

| Name | A period is reported when |
|---|---|
| SAP alone, PDCSAP alone | quiet rank below the limit in that flux |
| both agree | the first choices agree within 10% and both quiet ranks are below a limit |
| either one | the lower of the two quiet ranks is below a limit; that flux's period is given |
| agree or strong | agreement with a loose limit, or one flux with a strict one; each half gets half of the allowed quiet stars |

**New rankers.** Rows are the candidates of both fluxes, not merged. Each candidate period is measured directly in **both** light curves: ACF height and half/double contrasts, folded half-cycle correlation, share of variance explained at P, 2P and P/2 with slow variation fitted
(measure C of P147), and amplitude (measure B). Added: the log ratios PDCSAP / SAP of amplitude and explained share, whether the other flux proposes the same period (10%), that candidate's fit quality, and which flux the row comes from.
- **Design A, full:** all 138 present inputs of the candidate in its own flux, plus the above.
- **Design B, compact:** only the direct measurements in both fluxes, period and coverage, whether both propose it, and the saved rankers' scores for the period in each flux (out of fold on the training stars).
- Same training as the saved rankers: 1,493 quiet stars and 4,662 signals, the same settings, log-flat period weights, five folds by sky block, seeds 0-2 averaged, and one decline model on the first choice. Its margin is taken to the best candidate at a **different** period (more than 10% away), because the same period can now appear twice.

## Decline limit
Same rule as the saved rankers: no more of the 1,493 quiet stars get a period than with the hand rules. The hand rules give 59 in SAP and 21 in PDCSAP. **Main limit: 21, for every method**, so that methods are compared at the same number of false periods. 14 (1%) and 59 are reported too, and the whole curve.
The saved single-flux limits (59 in SAP, 21 in PDCSAP) are also shown, because the flags use them.
**Quiet stars kept out of training:** counts use out-of-fold confidences, and for the honest false-period count the limit of each fold comes from the quiet stars of the other four folds (nested). The quiet stars set aside in P139 are on Data_Vault, which may not be read tonight;
if the copy is verified in time they are scored once with the frozen models, otherwise that is reported as not done.

## What is counted
- **Right:** the existing outcome `correct` or `diffrot` (within 10%). **Wrong:** any other reported period, half and double included. All 285 stars count, also those too slow to be searched.
- **Wrong in both fluxes is its own group:** a wrong answer P for which the first choices of both saved rankers (before declining) lie within 10% of P. The known period may then be wrong or have changed. These stay in the main wrong count, and every table also gives the count without them. Half and double periods found in both are shown separately, since a halved period can appear in both.
- By known period (<1, 1-5, 5-10, 10-20, >20 d) and by Kepler's own amplitude (<0.1%, 0.1-0.3%, >0.3%, clusters unknown).

## Choices made on the development stars and the fakes (never on the judging stars)
1. **Design A or B:** higher right minus wrong on the 285 development stars at the main limit. Within 5 of each other: the one with more right fake signals (log-flat weighted).
2. **The simple rule** to compete with: the one of the five with the highest right minus wrong on the development stars at the main limit; ties go to the rule named first in the table.
3. **Start of the half-period flag:** among starts from 5 to 12 d in 0.5 d steps, the one with the largest (share of half-period answers flagged) minus (share of right answers flagged) among PDCSAP answers of the saved ranker, on the development stars; ties go to the lower start. The fakes are a check only.
   If fewer than 5 half periods are found, the start is taken from the fakes instead. An extra test at 2P (is it stronger in SAP?) is exploratory.

## Flags
From the two saved rankers at their saved limits. Each star with a period in at least one flux gets one of: **both agree** (within 10%), **SAP only**, **PDCSAP only**, **disagree**. On top: **possible half period**, when the reported period comes from PDCSAP (PDCSAP only, or disagree) or agrees in both, and is at or above the start; the agreeing ones are shown apart.
For an answer P of the new ranker: the same names by which saved rankers report P (10%), and **new** if neither does. Reliability = right / reported, with 95% Wilson intervals.

## Judging, once
Models, limits, the chosen design, the chosen simple rule and the flag start are frozen in a committed file first. Then the 285 judging stars are measured and scored a single time. The SMARTS-trained ranker is shown for reference only.
**Better than X** means all of, at the main limit on the same stars: (a) right minus wrong is higher, with the paired 95% bootstrap interval over stars above zero; (b) at most 3 more wrong; (c) the mean over the three seeds taken alone is also higher. Otherwise "no clear difference".
**Recommendation rule:** the new ranker only if it is better than the chosen simple rule and than both single fluxes. If it does not beat the simple rule, the simple rule, if that one is better than the best single flux. If neither, one flux with flags.
Expected power: with 285 stars and about a tenth of them changing, a net gain below about 10 stars will not be clear.

## Choices, 2026-12-22, after the development stars and before any judging star was measured (`two_flux_frozen.json`)
Right / wrong on the 285 development stars at the main limit: SAP 105 / 18, PDCSAP 101 / 16, both agree 98 / 14, either one 113 / 17, agree or strong 114 / 15, design A 118 / 17, design B 113 / 14.
- **Design A.** Right minus wrong 101 against 99, so within 5; A has more right fake signals (54% against 53%, log-flat).
- **Simple rule: agree or strong** (99; either one 96).
- **Half-period flag from 7 d.** Only 3 half periods among the development stars' PDCSAP answers, so the start comes from the 22 among the fakes, as planned: 82% of half periods and 11% of right periods flagged. The development stars alone would give 6.5 d.
- **One fix after the first look at these numbers:** the quiet rank left out a star between the last allowed quiet star and the next one, which the saved limits report. It now matches the confidence limits, for all rules alike. Before the fix, the rules had 101 / 15 (PDCSAP), 110 / 11 (either one) and 112 / 15 (agree or strong);
  the simple rule would have been "either one" (99 against 97). Both rules are reported on the judging stars.
- The first version of the half-period table also counted declined stars; corrected before the start was set.
