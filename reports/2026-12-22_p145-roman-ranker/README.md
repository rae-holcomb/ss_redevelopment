# Preliminary Roman ranker on our own simulated stars

**Date:** 2026-12-22 · **Author:** Claude session (P145, P156) · **Branch:** claude/p145-roman-ranker-e3930c · **Status:** draft

## Key Question/Problem
The first Roman scorecard showed that the pipeline often fits the right rotation period and then declines to report it. Can a ranker trained on our own simulated Roman stars win those back without adding false periods?
And should training labels count matches that are right only by luck?

## TL;DR
**Yes. The ranker finds a right period for 59% / 53% / 37% of stars at F146 = 17 / 19 / 21, against 47% / 41% / 28% with the hand-set checks.** These are the 2,177 test stars with true periods up to 24.8 d.
"Right" means within 10% of the equatorial period (39% / 35% / 25%, against 32% / 27% / 19%) or inside the star's own range of periods.

- **Bad answers did not rise:** 85, against 100, in 9,000 light curves. The five training seeds gave 76 to 98.
- **False periods below 0.35 d on slow rotators went from 81 to 0,** and true fast rotators were not lost. The fixed rule for tracing them first is not triggered.
- **Stars beyond 24.8 d:** false periods fell from 55 to 18 of 2,469.
- **It gained 763 right answers and lost 6.** Most gains are weak signals (amplitude 0.3-1 times the noise) and periods of 3-10 d.
- **Lucky matches barely matter.** Labels as they are now did as well as marking no-signal stars "nothing right here". Leaving those stars out of training was worse.
- **What is left:** 8-11 points below the estimated ceiling. Over half of the 85 bad answers are stars whose spots last under two rotations.

**Recommendation: do not build a larger training set now.** Doubling from 1,000 to 2,000 stars added 0.7 points, under the 1 point fixed in advance. Test the ranker on less ideal noise first.

**Main caution:** the noise is white and simulated. The clean result on short periods in particular may not survive real Roman noise.

**For you to decide:** whether to adopt this as the working Roman ranker, and where to set its decline limit.

## Task and goals
P156, then the ranker part of P145 (`docs/TASKS_PROPOSED.md`). No goal in `benchmarks/goals.json` covers Roman. Pipeline defaults, scorecard, test set and baselines are unchanged, and the Roman holdout was not used.

## What I did
- **Plan first:** [`tools/roman_ranker/PLAN.md`](../../tools/roman_ranker/PLAN.md) (commit `f674801`) fixed the label rules, limits, tests and the false-short-period rule before any training star existed. The models and limits were committed (`871fbac`) before the test stars were scored.
- **Training stars:** 2,000 for training and 1,000 for validation, from the `romrot_v2a` recipe with new seeds, each at all three magnitudes (9,000 light curves, `datasets/romrot_ranker_v0.csv`). No id, seed or drawn value is shared with any
  `romrot_v2a` star (`data/overlap.json`). 27% lie beyond 24.8 d.
- **Model:** as our TESS rankers. One model orders a star's candidates, a second gives the confidence that the first choice is right. Settings were not tuned. Folds group by star. Five seeds, averaged.
- **Decline limit**, set on the validation stars: the *main limit* gives as many bad answers as the hand-set checks give there. A *loose limit* accepts 10% bad answers.
- **Bad answer:** a reported period that is not right, or any period for a star with no visible signal (amplitude under 0.1 times the noise of one point).
- **Judged** on `romrot_v2a_m17/19/21` and `romrot_beyond_v2a_m17/19/21`. The hand-set answers in our tables equal the installed baseline for all 9,000 light curves.

## Results

### 1. Against the baseline
| 3,000 stars per magnitude | F146 = 17 | 19 | 21 |
|---|---|---|---|
| right, up to 24.8 d: hand-set checks | 1,019 (46.8%) | 888 (40.8%) | 599 (27.5%) |
| **right: ranker, main limit** | **1,292 (59.3%)** | **1,159 (53.2%)** | **812 (37.3%)** |
| range over single seeds | 1,284-1,296 | 1,154-1,173 | 806-821 |
| right: ranker at the baseline's exact number of bad answers | 1,295 | 1,175 | 827 |
| right: ranker, loose limit | 1,380 (63.4%) | 1,254 (57.6%) | 903 (41.5%) |
| estimated ceiling | 68-70% | 61-63% | 47-48% |
| bad answers, all stars: hand-set / main / loose | 41 / 38 / 142 | 34 / 25 / 133 | 25 / 22 / 107 |
| wrong, up to 24.8 d: hand-set / main | 21 / 32 | 13 / 18 | 11 / 15 |

![right against bad](figures/right_against_bad.png)
Grey squares against blue circles: more right answers at about the same number of bad ones. Past the circles the curve is nearly flat, so the loose limit buys 4 points for more than four times the bad answers (382 in all). It would fail the tests below on bad answers and on stars beyond 24.8 d (4.0%).

- **The last row went up.** Among stars up to 24.8 d, wrong periods rose from 45 to 65 while right ones rose by 757; the total fell because stars beyond reach improved more.
- About 20 of the right answers may be luck (10 / 6 / 3.5), estimated by moving the success window sideways as in the scorecard report.
- The exact-number row uses the test stars' own truth to place the limit, so it is descriptive only.

| test fixed in advance | needed | result | |
|---|---|---|---|
| gain in right periods, mean of three magnitudes | at least 5 points | 11.6 (seeds 11.3-12.0) | pass |
| bad answers in 9,000 | at most 125 | 85 (seeds 76-98) | pass |
| false periods beyond 24.8 d | at most 2.7% | 0.7% (baseline 2.2%) | pass |
| false short periods | at most 0.5%, and 1.0% in any period range | 0.0% (baseline 1.29%) | not triggered |
| 1,000 to 2,000 training stars | at least 1 point | 0.7 | **fail**: no larger set |

### 2. By period
![by period](figures/success_by_period.png)
The gain is largest at 3-10 d (33% to 56% at F146 = 17) and nearly absent below 0.3 d, where little was being missed.

| right / stars, hand-set to ranker | 0.1-0.3 d | 0.3-1 d | 1-3 d | 3-10 d | 10-24.8 d |
|---|---|---|---|---|---|
| F146 = 17 | 279 to 285 / 434 | 283 to 326 / 475 | 233 to 292 / 433 | 158 to 266 / 476 | 66 to 123 / 359 |
| 19 | 253 to 260 / 434 | 248 to 290 / 475 | 205 to 265 / 433 | 130 to 238 / 476 | 52 to 106 / 359 |
| 21 | 182 to 195 / 434 | 171 to 205 / 475 | 134 to 190 / 433 | 77 to 150 / 476 | 35 to 72 / 359 |

### 3. What it gains and loses
![gained and lost](figures/gained_and_lost.png)
Middle panel: at amplitude / noise 0.3-1, 37% of light curves are newly right. At 0.1-0.3, where the hand-set checks found none, 96 of 830 are. Orange (lost) is almost invisible: 6 in all.

![gained examples](figures/gained_examples.png)
Four newly right stars that the hand-set checks declined. The folded light curves (right) show the signal in each.

### 4. False short periods
![false short periods](figures/false_short_periods.png)
Left: the baseline's rate climbs with true period; the ranker's is zero in all five ranges. Right: its remaining bad answers lie near the true period or near half of it, not at the bottom.

- **It is not simply refusing short periods.** It reports 810 periods below 0.35 d and all are right. The hand-set checks report 860, of which 776 are right.
- Of the 81 baseline cases, it now declines 67, gets 12 right and gets 2 wrong at longer periods.
- At the loose limit 6 return (0.10%), all in noise with little or no signal:

![short false periods, loose limit](figures/short_false_loose.png)
Nothing is visible by eye in either the ACF or the folded light curve. The plan's rule is judged at the main limit, where there are none to show.

### 5. Beyond 24.8 d
| true period | light curves | false periods: hand-set | ranker | right: hand-set | ranker |
|---|---|---|---|---|---|
| 24.8-35.5 d | 420 | 7 | 10 | 3 | 12 |
| 35.5-200 d | 2,049 | 48 | 8 | 0 | 0 |

A star up to 27.6 d can still be "right", because the 10% window reaches below 24.8 d; others can through their own range of periods.

### 6. The bad answers that remain
![new wrong answers](figures/new_wrong_answers.png)
Row 1: a half period: the ACF has a lower peak at half the true period, as expected for spots on both sides. Rows 3-4: spots change faster than the star turns, so no period repeats. Row 5: the 23.67-d case below. In row 6 the ACF peak is at the true period but the ranker chose a neighbour.

- 85 bad answers come from 59 stars: 57 wrong, 21 half, 5 double, 2 "right" with no visible signal. 74 are new; 89 of the baseline's 100 are gone.
- 46 of the 85 have spots lasting under 2 rotations, and 41 are within 25% of the true period.
- **Surprise: one exact value, 23.665 d, is reported 46 times, 11 of them bad.** It is a third of the season. The Lomb-Scargle search steps by one cycle per season, so its longest interior peak always lands there, and 35 of the 46 were never
  refined because the fit failed. The right ones are right only because the 10% window is wide.

### 7. Lucky matches and training size (validation stars only)
![validation choices](figures/validation_choices.png)
Left: right answers per label rule, one dot per seed (the axis does not start at zero). Middle: periods reported for stars with no visible signal. Right: more training stars help less and less.

| label rule for stars below a limit in amplitude / noise | right, main limit | right, loose limit | periods for no-signal stars, loose limit |
|---|---|---|---|
| **labels as now (chosen)** | **1,100.6** | 1,172.0 | 24.0 |
| nothing right, below 0.1 | 1,099.8 | 1,183.4 | 17.8 |
| nothing right, below 0.2 | 1,095.0 | 1,188.2 | 10.6 |
| left out, below 0.1 | 1,091.6 | 1,157.4 | 59.2 |
| left out, below 0.2 | 1,071.8 | 1,137.8 | 71.2 |

The first three are tied at the main limit, and the plan's tie rule picks the one that changes least. **At the loose limit "nothing right" looks better on both counts,** by 1% of right answers. I did not switch, because the main limit was the
fixed measure, but it is the natural choice if you prefer a looser limit. The no-signal stars themselves are needed: without them the ranker does not learn to decline.

### 8. What it relies on
![feature importance](figures/feature_importance.png)
Thin lines are the range over seeds; `h_top_score` is the first model's own score. The wavelet peak nearest the candidate's period matters most apart from that, although wavelets propose no candidates. The hand-set checks contribute only a little.

## What didn't work
- **Leaving no-signal stars out of training** (section 7).
- **More training stars:** 1,037, 1,085 and 1,101 right on validation with 500, 1,000 and 2,000 stars.

## Caveats
- **White noise only.** Real Roman noise will have trends and artefacts that can look periodic. The ranker has never seen any, so its confidence and limit must be redone then.
- **No star below 0.1 d and no pulsators or eclipsing binaries** in training or test, so nothing here says how it treats them.
- The test set has the same recipe as the training set. That is the best case. The rates describe broad, independent ranges, not a real Roman population.
- The three magnitudes are the same stars, not independent samples.
- These test stars have now been used once for this ranker. Further choices should be made on the validation stars.

## Open questions for Rae
1. **Adopt this as the working (preliminary) Roman ranker?** I suggest yes. It is saved in `runs/roman_ranker_v0/`; nothing in the pipeline uses it yet.
2. **Main or loose limit?** I suggest the main one for now. The loose one finds 4 points more, but about 1 in 10 of its periods is bad, and you may prefer it for a catalogue with confidences attached.
3. **Larger training set?** I suggest not. Next would be a test with less ideal noise (P158), then rebuilding on real noise when it exists.
4. **The 23.67-d value:** refine or flag it (P157)? I suggest a small test of a finer search step at long periods.
5. **Label rule for later rankers:** keep labels as they are, or mark no-signal stars as "nothing right"? The two are tied at the main limit.

## Reproduce
```bash
zsh tools/roman_ranker/run_all.sh roman_ranker_v0 white_v0 reports/2026-12-22_p145-roman-ranker   # everything, about 20 min on 6 workers
~/micromamba/envs/ss_arm64/bin/python reports/2026-12-22_p145-roman-ranker/prepare.py             # validation tables, feature importance
~/micromamba/envs/ss_arm64/bin/python reports/2026-12-22_p145-roman-ranker/figures.py             # figures and data/summary.json
~/micromamba/envs/ss_arm64/bin/python tools/run_notebook.py reports/2026-12-22_p145-roman-ranker/notebook.ipynb --kernel ss_arm64
```
For real Roman noise: add a source to `tools/roman_ranker/noise.py`, then run `run_all.sh` with a new name, that source and a new report folder.

## Citations
Chen & Guestrin 2016 (XGBoost); Lundberg, Erion & Lee 2018 (SHAP values, section 8). Both in `docs/BIBLIOGRAPHY.md`.
