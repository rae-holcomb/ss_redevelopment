# Preliminary Roman ranker: plan (P156 first, then the ranker of P145)

Written 2026-12-22 and committed before any training star was built or scored. Changes after that go under "Changes" with the reason.
The only results known when this was written are the installed baseline's (`benchmarks/baselines/romrot_*_v10.json`, `reports/2026-12-22_p145-roman-scorecard/`).

## Words
- **Light curve**: one star at one magnitude. Every star exists at F146 17, 19 and 21, so 3 light curves per star.
- **Amplitude / noise**: `rvar_season_mmag x f_blend / sigma_mmag`, the 5-95% range of the star's season after dilution, over the noise of one 12.1-min point.
- **No visible signal**: amplitude / noise below 0.1. There the share of candidate lists holding a "right" period equals chance (P145, Results 5).
- **Right**: scorecard `correct` or `diffrot`. **Bad answer**: a reported period that is not right, *or any period reported for a star with no visible signal*, right or not.
  Baseline on the dev stars: 100 bad answers in 9,000 light curves (41 / 34 / 25 at F146 17 / 19 / 21), none of them on a star with no visible signal.
- **Searchable**: true period up to 24.8 d (`0.5 x 49.694 d`).

## 1. Training stars
- `romrot_v2a` recipe, unchanged (`make_romrot_v2a.draw_row`), new seeds: **train** 22,000,000 + j, 2,000 stars; **validation** 23,000,000 + j, 1,000 stars. 9,000 light curves.
  `romrot_v2a` uses 20,000,000 + j (dev) and 21,000,000 + j (holdout). A check compares ids, seeds and drawn parameters with every row of `romrot_v2a`.
- The recipe already holds what is needed: about 27% of stars are beyond 24.8 d, 66% are slower than 1 d, and 28% of light curves have no visible signal. No reweighting, no period prior added.
- **Noise in one place:** `tools/roman_ranker/noise.py`. A noise source gives the time stamps, the noise at each, and its per-point size. Now: the white noise of `romrot_v2a`. Real Roman noise replaces it there.
- Features and candidates come from the same code as the scorecard (`build_feature_tables.build_one_star`). Magnitude is not a feature.

## 2. Model (no tuning)
As our TESS rankers: XGBoost `rank:ndcg` on candidates, then a second model giving the confidence that the first choice is right, trained on out-of-fold choices. Depth 3, 150 rounds, 5 folds; settings
taken from `tools/own_ranker` / `rm.HEAD_PARAMS` and not tuned on simulated Roman noise. Folds group by star, so a star's three magnitudes never straddle a split. **5 seeds.** The working model averages the five;
each seed is also judged alone, for the scatter.

## 3. Label rule (P156), chosen on the validation stars
| rule | light curves below the limit |
|---|---|
| `as_now` | labels unchanged: lucky matches count as right |
| `none_right` at 0.1 or 0.2 | kept, but no candidate is right |
| `left_out` at 0.1 or 0.2 | removed from training |

- (All-wrong stars give a ranking loss nothing to order, so `none_right` and `left_out` can differ only in the confidence model.)
- **Measure:** right answers on searchable light curves with a visible signal, at the validation set's baseline number of bad answers. Mean over 5 seeds.
- **Pick** the highest mean. If others lie within 2 standard errors of the paired seed difference, take the one that alters least: `as_now`, then 0.1 before 0.2, then `none_right` before `left_out`.
- Also shown, not used to pick: the whole right-against-bad curve, and how often each rule reports a period for stars with no visible signal.

## 4. Decline limit
One limit on the confidence for all magnitudes and periods. **Main limit:** the lowest that gives no more bad answers on the 3,000 validation light curves than the baseline gives on the same light curves.
**Loose limit** (second reading, for Rae's wish to find any trustworthy period): the lowest at which 90% of reported validation periods are not bad. Both are fixed on validation and applied unchanged to the dev stars.

## 5. Judging, once, on the dev stars
`romrot_v2a_m17/19/21` and `romrot_beyond_v2a_m17/19/21`; never the holdout. The label rule, models and limits are saved and committed first. Reported: right / wrong / declined by magnitude and period; stars beyond 24.8 d;
bad answers; right answers at the baseline's own number of bad answers at each magnitude (needs dev truth, so descriptive only); the ceiling 68-70 / 61-63 / 47-48%; range over seeds; answers that may be right by luck
(estimated by moving the success window sideways, as in P145). The hand-set answers in our tables must equal the installed baseline star by star, or the run is invalid.

**Useful** means all three, at the main limit, for the working model and for the mean of the single seeds:
1. searchable stars with a right period: up by at least **5 points** averaged over the three magnitudes, and not down at any magnitude;
2. bad answers on all 9,000 light curves: at most **125** (the baseline's 100 plus 25%, for counting noise in both the limit and the test);
3. false periods beyond 24.8 d: at most **2.7%** of light curves (baseline 55 of 2,469, 2.2%).

## 6. Rule for false short periods
- **False short period:** a reported period below 0.35 d that is not right, on a star with a true period above 1 d.
- **Baseline:** 81 of 6,273 light curves, **1.29%** (1.5 / 1.3 / 1.0% at F146 17 / 19 / 21). By true period: 0.1% at 1-3 d, 0.8% at 3-10 d, 1.3% at 10-24.8 d, 1.7% at 24.8-35.5 d, 2.3% beyond.
- **Meaningful:** more than **0.5%** over all true periods above 1 d, or more than **1.0%** in any one of the five true-period ranges above. Judged at the main limit, for the working model.
- **Why these values:** it rises with period and real Season 1 stars may be slower than this set, so false fast rotators could outnumber real ones even at 1%. 0.5% asks the ranker to remove more than half of today's, and is about 31 light
  curves, enough to measure (Poisson range about 21-43). The second limit stops slow stars from hiding behind the 1-3 d ones.
- **If exceeded, the recommendation is to trace and fix false short periods (P155) before any larger training set**, whatever section 5 says. The loose limit's rate is reported beside it as a warning, not judged.

## 7. Larger training set
Recommended only if section 5 says useful, section 6 is not exceeded, and more stars still help: training on nested 500 / 1,000 / 2,000 stars with the chosen rule, right answers on validation at the baseline's bad answers must
rise by at least 1 point of searchable light curves from 1,000 to 2,000, and by more than 2 standard errors over seeds.

## Changes
None.
