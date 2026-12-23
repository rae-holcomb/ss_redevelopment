# Roman light curves: removing outliers and finding long periods

**Date:** 2026-12-22 · **Author:** Claude session (P161, P157) · **Branch:** claude/p161-p157-roman-fixes-cd1e13 · **Status:** draft

**Decision (Rae, 2026-12-22):** outlier removal is on in the Roman scripts, accepting the one-answer miss; it must be re-evaluated on real Roman data. The long-period fix stays off, and the present ranker stays.

## Key Question/Problem
Our period search on simulated Roman light curves has two known weak spots. A few wild points hide periods it would otherwise find, and its steps at long periods are so coarse that many stars get exactly the same period, 23.665 d. Can two simple changes fix this without damaging real signals or adding false periods?

## TL;DR
**Outlier removal works, but missed one of the limits I set beforehand, by a single star's answer. The long-period fix helps little. Retraining the ranker adds too many bad answers.**

Test on 3,000 new simulated stars (9,000 light curves), used once, with all five noise types:

| | right, stars up to 24.8 d | bad answers | right at 10-24.8 d (of 1,077) |
|---|---|---|---|
| working ranker, no fixes | 35.6% | 69 | 152 |
| + outlier removal | **38.5%** | 82 | 163 |
| + finer long periods | 35.8% | 71 | 167 |
| + both | 38.8% | 88 | 180 |
| + both, retrained | 39.8% | 106 | 192 |

A bad answer is a wrong period, or any period for a star with no visible signal.

- **Outlier removal: I suggest using it in the Roman scripts, but that needs your exception.** It adds 187 right periods and 13 bad answers; my limit was 12. With the decline limit moved to give 69 bad answers again, it would still have 2,492 right periods against 2,326. I worked that out after seeing
  the result, so it does not replace the rule. On white noise it changes almost nothing.
- **Finer long periods: not yet.** The pile-up at 23.665 d disappears, but five stars still share a value near 30 d, which breaks another of my rules. On white noise the 22 extra right periods at 10-24.8 d match only the stars' own spread of surface periods: the number within 10% of the equatorial period does not rise.
- **Retraining: no.** It gives 37 more bad answers than the working ranker. With correlated noise it is fooled more often: 105 bad answers against 70 in 3,000 validation light curves.

Both changes are options, off by default. TESS results are unchanged.

**For you to decide:** whether to accept the one-answer miss and switch on outlier removal for Roman.

## Task and goals
P161 and P157 in `docs/TASKS_PROPOSED.md`. No goal in `benchmarks/goals.json` covers Roman. Pipeline defaults, scorecard, existing manifests, baselines and test assertions are unchanged. The Roman holdout and Data_Vault were not used, and the two earlier rankers' folders were only read.
No `check_goals.py` table: no default changed, and a test shows that default results are the same as before.

## What I did
- **Plan first:** [`FIXES_PLAN.md`](../../tools/roman_ranker/FIXES_PLAN.md), committed before scoring, with every later change dated. Models, limits and the test-star list were committed before judging.
- **Outlier removal** (`clip_outliers` in `claude_files/preprocessing.py`): four running-median versions and three versions of a neighbour rule, on simple simulated signals and on validation stars.
- **Long periods** (`long_mode` in `guess_lombscargle`): move each peak to its own maximum, sample 5 times finer above 7.1 d, or both.
- **Choice on 1,000 validation stars** (3,000 light curves per condition): white noise, outliers at three levels, all five noise types at three levels, and each other type at the middle level.
- **Retrained** with the same 2,000 stars, settings and five seeds. The averaged ranker gives the answers; single seeds show the scatter.
- **Judged once** on `datasets/romrot_ranker_test_v1.csv`: 3,000 new stars from the `romrot_v2a` recipe. No id, seed or drawn value is shared with any earlier set (`data/overlap.json`). The size makes the change at 10-24.8 d known to about 0.7 points.

## Results

### 1. Test stars
![test stars](figures/test_stars.png)
Large symbols are the averaged ranker, ticks its five seeds. Outlier removal moves right periods far beyond the scatter; bad answers also rise.

Against the limits fixed in the plan, on the test stars, compared with the working ranker without fixes:

| | outlier removal | finer long periods | both | both, retrained |
|---|---|---|---|---|
| bad answers, all five noise types (at most 12 more) | **+13, missed** | +2 | **+19, missed** | **+37, missed** |
| bad answers, white noise (at most 12 more) | +1 | +12 | +12 | **+18, missed** |
| no-signal, false short and beyond-24.8-d periods | met | met | met | met |
| same value for at most 3 stars above 5 d (long-period fix) | does not apply | **5 stars, missed** | **5, missed** | **5, missed** |
| time per star (at most 5% more) | +3.4% | +3.4% | **+7.6%, missed** | same as "both" |

- **By the plan's rules nothing here is recommended.** My suggestion to use outlier removal is a judgement on top of them.
- The 13 extra bad answers are a net count: 45 new ones, 32 gone. A typical chance difference for that many changes is about 9.
- The limit is hard on this fix: without it, outliers make the ranker decline more, so it makes fewer mistakes. I saw this on the validation stars (31 against 25) before judging, wrote it down, and kept the limit.
- Of all periods reported, 2.9% are bad without fixes, 3.2% with outlier removal, 3.3% with both, 3.9% retrained.

![right at equal bad answers](figures/right_at_equal_bad.png)
Each line shows every possible decline limit; the symbols are the frozen ones. At 69 bad answers outlier removal gives 166 more right periods, and the long-period fix alone only 8. The retrained ranker orders its answers better too (2,551 against 2,503 for the same fixes), so its problem is mostly a loose limit. Worked out after judging.

### 2. What outlier removal does to real signals
A point is removed only if it lies more than 5 times the noise outside the range suggested by its two neighbours on each side.

![clip on real shapes](figures/clip_on_real_shapes.png)
Left: running medians cut into fast signals, the chosen rule does not. Middle: flares lose their sharp peak.

- **Fast rotators, pulsators, contact binaries:** at most 0.005% of points lost in any case. **Eclipses of 1 h or longer:** at most 0.05% of the points in eclipse.
- **Eclipses of 0.5 h (2-3 points):** up to 14% lost.
- **Flares lose their peak:** up to 80% of the points of a 0.5-h flare, 41% at 1 h and 21% at 2 h. That is harmless for rotation, but cleaned light curves must not be used to study flares.
- **Outliers found:** 86-88% of all, 97-99% of those above 10 times the noise.
- Unusual stars (white noise, 900 light curves): periods for pulsators, binaries and very fast rotators stay the same with both fixes, apart from 3 fewer right binaries and 2 fewer right fast rotators. At most 3 points were removed from any of them.

![removed points](figures/removed_points.png)
Red crosses are removed points. Without them the ACF peaks stand out and the period is found.

![by outlier level](figures/by_outlier_level.png)
Validation stars. Without the fix, right periods fall from 49.5% to 36.5% as outliers reach 2% of points; with it they stay at 47.4%. The right period is among the candidates for 88-90% of visible stars at every level (76-89% without).

### 3. Why the fit fails at 23.665 d
![why the fit fails](figures/why_the_fit_fails.png)
The search steps by one cycle per season, so between 17.75 and 35.5 d the only peak it can propose is 23.665 d. The comb fit places its first tooth on the first ACF peak and needs a second one 23.665 d later, inside the ACF's 49.7 d. If the first peak lies beyond 26.0 d, the second falls off the end and the fit fails. This explains every failure:

- Of 296 such candidates on white validation light curves, 135 fail for this reason.
- 104 more come back at exactly 23.665 d, because too few clean peaks are left to correct the start value.
- Only 57 move to another period.

### 4. Long periods, before and after
![reported against true](figures/reported_against_true.png)
The horizontal line of answers at 23.665 d (29 on white noise, 23 with all noise types) is gone after the fix, and answers follow the diagonal up to about 35 d.

![long period accuracy](figures/long_period_accuracy.png)
Dark blue: within 10% of the equatorial period. Light blue: right only because the period lies within the star's own spread of surface periods.

- **White noise, 10-24.8 d:** right periods go from 257 to 279, but those within 10% stay at 172 / 171. The median error of the right ones grows from 6.05% to 6.94%.
- **All five noise types:** 152 to 167 with this fix alone, of which within 10%: 95 to 97.
- Those answers are real periods of high-latitude spots, not noise: the first example in section 5 shows a clear 29.8-d wave on a star with a 19.7-d equator.
- **Beyond 24.8 d:** right periods rise from 9 to 36 on white noise and from 6 to 19 with all types. Wrong ones rise too, from 14 to 22 and from 20 to 24.
- **Still repeated:** 30.083 d is given to 5 stars on white noise. The final step is still a grid, 0.25 d wide at 30 d. This is much smaller than the error of such a period, but it breaks my rule. Fitting a curve through the peak should remove it.
- Validation stars showed no value repeated for more than 3 stars; three times as many test stars did.

### 5. Stars gained and lost
![gained and lost](figures/gained_and_lost.png)
Both fixes with retraining, against no fixes. With all noise types, 314 light curves are gained and 19 lost, at all periods. On white noise most gains are at long periods.

![examples](figures/examples_gained_lost_bad.png)
Two gained, two lost, two new bad answers. The lost star was borderline: 3.47 d counted as right, 3.48 d as wrong. The bad answers are half periods.

### 6. Why not retrain
![by noise type](figures/by_noise_type.png)
Validation stars. The working ranker with both fixes (purple) stays close to the unfixed one under almost every noise type. The retrained one (green) gives more periods to stars without a signal under correlated noise (53 against 31) and with all types at the high level (14 against 3).

It gains 1.0 point of right periods over the frozen ranker with the same fixes, which would have been enough, but it misses the limit on bad answers. Retrained with outlier removal alone it gains 0.6 points (39.1% right, 84 bad), too little for the plan's rule.

## What a TESS check would take
Either option could later become a pipeline default, but only after a check on TESS:
- **Scorecards:** `dev_medium_clean_v3` and `dev_medium_b_clean_v2`, each full-year and assigned, graded with `check_goals.py` against the `_v10` baselines. That is four runs per option, a few minutes in all. Neither set may regress.
- **Outlier removal:** repeat the simple-signal test at the TESS cadence first. The rule looks at two points on each side, so at 30-min sampling, eclipses and flares up to about 2 h are at risk instead of 1 h. The TESS ranker's features would shift too, so it needs a check or a retraining.
- **Long periods:** probably little to gain. A year of TESS data has a much finer step; the coarse range starts at a tenth of the time span.

## What didn't work
- **Running-median clipping,** the usual simple choice. It removed up to 49% of the points of a pulsator or a strongly spotted star, worst at amplitudes near 10 times the noise and periods of 0.1-0.4 d.
- **The finer search without the last step** left values repeated for 5 validation stars; **moving the peaks only** never proposes the periods the coarse search missed.

## Changes to the plan
All dated in the plan, all made before judging: the neighbour rule replaced the failing running medians; a combined version of the long-period fix was added; single fixes were retrained too.

## Caveats
- **The outlier share, size and noise levels are guesses.** Nobody has published them for Roman, and the gain depends directly on them.
- Simulated outliers are single points. Outliers lasting several points would not be removed.
- Correlated noise remains the main source of false periods. I did not work on it.
- The three magnitudes of one star are not independent, so counts of light curves vary more than their size suggests.
- These test stars are now used. A changed version needs new ones.

## Open questions for Rae
1. **Switch on outlier removal in the Roman scripts,** although it gave 13 more bad answers where I allowed 12? I suggest yes, with the present ranker and limit.
2. **Leave the long-period fix off for now?** I suggest yes: first smooth out the last grid step (P167), then decide whether more periods for high-latitude spots are worth having.
3. **Should a period that matches only the star's own spread count fully as right?** At 10-24.8 d this decides whether the long-period fix helps at all.
4. **Keep the present ranker?** I suggest yes. Retraining becomes interesting again with a stricter limit (P169).

## Tests
Full suite in one process: 1007 passed, 8 skipped, 14 warnings in 56 s. The 6 tests skipped for missing local data pass once the data folders are linked; the other 2 skip by design on this machine. The new `tests/test_roman_fixes.py` checks that default results are unchanged, that nothing in the pipeline switches the options on, and that the test stars overlap no earlier set.

## Reproduce
```bash
PY=~/micromamba/envs/ss_arm64/bin/python; F=tools/roman_ranker/fixes.py
nice -n 15 $PY tools/roman_ranker/shapes.py
nice -n 15 $PY $F tables --arms near5 fineref near5+fineref --conditions white_v0 outliers_low outliers_mid outliers_high combined_low combined_mid combined_high
nice -n 15 $PY $F tables --arms near5+fineref --conditions trend_mid jumps_mid red_mid gaps_mid
nice -n 15 $PY $F train --arms near5 fineref near5+fineref
nice -n 15 $PY $F stars
nice -n 15 $PY $F unseen --arms none near5+fineref
nice -n 15 $PY $F answers
nice -n 15 $PY $F judge --arms none near5 fineref near5+fineref --conditions combined_mid white_v0   # about 40 min; refuses a second run
nice -n 15 $PY $F seconds --arms none near5 fineref near5+fineref
R=reports/2026-12-22_p161-p157-roman-outliers-long-periods
$PY $R/prepare.py && $PY $R/figures.py && $PY tools/run_notebook.py $R/notebook.ipynb --kernel ss_arm64
```
`data/summary.json` holds the headline counts, recomputed from the per-star tables apart from the counts files; the script stops if the two differ.
Models and answers are in the main checkout's `runs/roman_ranker_fixes_v0/`. The feature tables (2 GB) were deleted and can be rebuilt with the commands above.

## Citations
VanderPlas 2018 (sampling of periodogram peaks; read through a machine summary only, see the entry in `docs/BIBLIOGRAPHY.md`). The noise levels come from the earlier report on Roman noise and its sources.
