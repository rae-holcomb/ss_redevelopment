# Outlier removal (P161) and long periods (P157) on Roman light curves: plan

Written 2026-12-22 and committed before any light curve was scored with either fix. Later changes go under "Changes" with the reason.
"Working ranker" is `runs/roman_ranker_noise_v0` with its strict limit (0.636). Definitions of right, bad answer, no visible signal, searchable and false short period are those of `PLAN.md`; noise types are those of `NOISE_PLAN.md`.

## Known before writing (existing validation tables only, nothing new scored)
- Lomb-Scargle steps by one cycle per season from 35.5 d, so its long peaks can only be 23.665, 17.75, 14.2 d ... Every period between 20.3 and 28.4 d becomes 23.665 d.
- **Why the fit fails there:** the comb fit first finds where the first ACF peak is (`t0`), then needs a second one at `t0 + 23.665 d` inside the ACF's 49.7 d. All failures have `t0` above 26.03 d, all successes below: the first ACF peak lies later than the proposed
  period, so the second falls off the end ("only 1 usable peak window"). It is the wrong starting period meeting a short season, not a numerical failure.
- **The fit often does not help when it "works":** with two teeth and fewer than two clean peaks the solver returns the starting period unchanged. On white noise, of 296 such candidates 135 fail, 104 come back at exactly 23.665 d and 57 move.

## 1. Outlier removal: variants
Residual from a centred running median of `w` points, in units of 1.4826 x the median absolute residual of the whole season. Points beyond `k` become missing (the pipeline already handles missing points).

| name | w (points of 12.1 min) | k | extra rule |
|---|---|---|---|
| `w5k5` | 5 (1 h) | 5 | none |
| `w5k5iso` | 5 | 5 | kept if a direct neighbour is also beyond k on the same side, so that eclipses, flares and steep pulsators survive |
| `w5k4iso` | 5 | 4 | the same |
| `w11k5` | 11 (2.2 h) | 5 | none; expected to harm fast signals, tested as the common simple choice |

**Real signals** (simple simulated shapes at amplitudes of 3-300 x the point noise, no outliers): fast rotators 0.05-0.3 d, large spots (the validation stars with the largest amplitude / noise), delta Scuti, RR Lyrae, contact binaries, eclipses lasting 0.5-4 h, flares lasting 0.5-4 h.
**A variant is acceptable** if all hold:
1. rotators and pulsators: at most 0.1% of points lost in every case (a case = shape x period x amplitude);
2. eclipses of 1 h or longer: at most 5% of the points inside eclipse lost in every case;
3. white noise validation stars: at most 0.1% of points lost on average, and right periods not down by more than 0.5 points.
Flares and eclipses of 0.5 h (2-3 points) are reported, without a mark: at that length they cannot be told from outliers.
**Choice:** among acceptable variants, most right periods averaged over the three outlier levels (working ranker frozen). Within 0.3 points of the best, take the one that loses the fewest good points.

## 2. Long periods: variants
Only peaks longer than a tenth of the season (7.1 d) are touched; there half a step is more than 5% of the period.

| name | what changes |
|---|---|
| `refine` | the same peaks are chosen; each is then moved to the highest power within one step either side, on a grid 10 times finer. The stored periodogram is unchanged, so ranker features keep their meaning |
| `fine` | the periodogram itself is 5 times finer there; peaks are picked from it. More true peaks, but also side lobes that compete for the 10 places |

**Choice:** most right periods at 10-24.8 d averaged over white, `outliers_mid` and `combined_mid` (frozen ranker), among variants that pass marks 2-5 of section 4 on all three. Within 1 point, take `refine` (it changes less).

## 3. Validation (1,000 stars, 3,000 light curves per condition)
Four arms: no fix, chosen clip, chosen long-period fix, both. Conditions: white, outliers low / mid / high, all five types together at low / mid / high; for "both" also trend, jumps, correlated and missing blocks at mid.
1. **Frozen** working ranker and strict limit.
2. **Retrained** once per arm: same 2,000 stars, `mixed_v0` noise, settings, 5 seeds; strict limit set as before (at most 36 bad answers on the `mixed_v0` validation light curves).
Reported: right periods, candidate recall for searchable stars with a visible signal, bad answers, no-signal periods, false short periods, beyond 24.8 d, repeated values, error of the period at 10-24.8 d, seconds per star.

## 4. Pass marks
Against the working ranker without fixes on the same light curves. For 3,000 validation light curves / for 9,000 test light curves.

| | mark |
|---|---|
| 1. right periods, searchable stars | the clip: at least +2 points at `outliers_mid`; the long-period fix: more right at 10-24.8 d; either: not down by more than 0.5 points on white |
| 2. bad answers | at most 5 / 12 more, and at most 45 / 135 in all |
| 3. periods for no-signal stars | at most 1%, and at most 3 / 5 more |
| 4. false short periods | at most 0.5% overall and 1.0% in each period range |
| 5. false periods beyond 24.8 d | at most 2.7% of those light curves, and at most 4 / 10 more |
| 6. repeated values (long-period fix) | above 5 d, no exact value (to 0.001 d) reported for more than 3 different stars |
| 7. time | at most 5% more per star |

The allowances in 2, 3 and 5 are about two standard errors of a paired count when as many answers change as did between the last two rankers. **Candidate recall** is the direct measure of the clip: aim for within 2 points of white at `outliers_mid`.

## 5. Judging, once, on new stars
- `romrot_v2a` recipe, new seeds 26,000,000 + j, never used (dev 20 M, holdout 21 M, train 22 M, validation 23 M, unseen checks 24 M and 25 M). An overlap check compares ids, seeds and every drawn parameter with all of these.
- **3,000 stars, 9,000 light curves,** as large as `romrot_v2a` dev plus beyond. About 360 stars fall at 10-24.8 d (1,080 light curves); if 6% of these change their answer, the difference is known to 0.7 points, just enough for the effect expected. A third as many stars would leave 1.3 points.
- Noise: **`combined_mid`** is the main result (as in P158), `white_v0` checks for harm.
- **Compared:** working ranker without fixes, working ranker with both, retrained with both. The single fixes are run too, for the recommendation per fix.
- Models, limits and variants are committed first.

**Recommendation rules.** A fix is recommended as an option for the Roman scripts if it passes marks 2-7 and gains right periods on the test stars (for the long-period fix: at 10-24.8 d). **Retraining** is recommended over the frozen ranker with the same fixes only if it passes the marks and
has either at least 1 point more right periods, or at least 12 fewer bad answers while losing at most 0.5 points. Differences between rankers are read against the scatter of the 5 seeds.

## Limits
Both fixes are options, off by default, switched on only by the Roman scripts. No holdout, no Data_Vault, no work on correlated noise.

## Changes
- 2026-12-22, after the shape test and before any light curve was scored: **all four running-median variants fail rule 1** (they remove up to 20-38% of the points of 0.1-0.4 d signals, worst at amplitudes near 10 x the noise, and up to 47% of a validation star's points).
  The extremes of a fast cycle stand far from the median of their neighbours, and the median residual that sets the threshold does not grow with them. So another method was added at three thresholds, `near3`, `near4` and `near5`: a point is removed only if it
  lies more than k sigma outside the range of what its two neighbours on each side suggest (their values, the lines through them, the cubic through all four). `near3` fails rule 3 (0.47% of points lost), `near4` (0.03%) and `near5` (0.001%) pass all shape rules
  and go on to scoring. `w5k5` is scored on white and `outliers_mid` for comparison only; it cannot be chosen.
- The shape test reads 150 validation light curves with the largest amplitudes and 150 random ones, not all 3,000; the scored tables record the number of removed points for all.
- 2026-12-22, after scoring the variants on validation stars with the frozen ranker, before any retraining and before the test stars exist:
  - **Clip chosen by the rule: `near5`** (1,059 right averaged over the three outlier levels, `near4` 1,061, so tied within 0.3 points; `near5` loses fewer good points).
  - **Long periods:** the rule gives `refine` (`fine` is 0.65 points better at 10-24.8 d, inside the 1-point tie). But the rule missed two things that `fine` does: the right period is among the candidates for 85% instead of 72% of visible stars at 10-24.8 d, which a retrained
    ranker could use, and right periods beyond 24.8 d rise from 3 to 16. Its one fault is that periods still sit on a (finer) grid, so one value repeats for 5 stars. So a third variant, **`fineref`**, is added: `fine`, then every long peak moved to its own maximum.
  - **Both `refine` and `fineref` go on to retraining, with the clip.** Choice on validation stars, retrained: more right at 10-24.8 d over the same three conditions if they differ by more than 1 point; otherwise more right periods in all, beyond 24.8 d included; marks 2-5 must hold for both. Only the chosen one goes to the test stars.
  - **Single fixes are retrained too** (`near5` and the chosen long-period fix alone).
  - **The marks for bad answers were set against the unfixed ranker on the same light curves.** With outliers that ranker declines more, so it gives fewer bad answers (25 at `outliers_mid`, 36 allowed on mixed noise). `near5` gives 31 there, one above the mark. The mark stays as written and the miss is reported.
- 2026-12-22, after retraining, before the test stars exist: **`fineref` chosen.** Retrained with the clip it has a mean over seeds of 299 right at 10-24.8 d summed over the three conditions, `refine` 285: 1.4 points apart, above the 1-point tie. Fixes for the test stars: **`near5+fineref`**.
