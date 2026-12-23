# The Roman ranker on less ideal noise

**Date:** 2026-12-22 · **Author:** Claude session (P158) · **Branch:** claude/youthful-goldberg-b5ea54 · **Status:** draft

## Key Question/Problem
The preliminary Roman ranker was trained and tested on ideal white noise. Real Roman light curves will also have slow trends, jumps, correlated noise, outliers and missing data. Does the ranker start to report false periods then, and does training it on such noise help?

## TL;DR
**Trends, jumps, outliers and missing blocks do not fool the ranker. Noise that is correlated over hours to days does.** With such noise at a middle level, the current ranker gives a period to 227 of 848 light curves whose star has no visible signal. On white noise it
does so for 2. These false periods lie mostly at 1.6-10 d and often come with high confidence, so nobody would spot them in a catalogue.

**Retraining on mixed noise helps a lot but does not solve it.** On the test stars, used once, with all five noise types together (9,000 light curves):

| | right, stars up to 24.8 d | bad answers | periods for stars with no visible signal |
|---|---|---|---|
| hand-set checks | 31.5% | 275 | 117 of 2,534 |
| current ranker | 37.3% | 207 | 75 |
| retrained, same limit rule | 38.3% | 118 | 18 |
| **retrained, strict limit** | **37.2%** | **75** | **9** |

- **Cost of robustness:** on white noise the retrained ranker with the strict limit finds 49.5% right instead of 50.6%, with 32 bad answers instead of 36 (3,000 validation light curves).
- **What is left:** with correlated noise alone, the retrained ranker still gives 31 of 848 no-signal light curves a period (51 with the looser limit). That is above the 1% I fixed as acceptable.
- **False periods below 0.35 d on slow stars stay solved** (at most 1 in any of the 19 conditions on the validation stars, 0 on the test stars).
- **Pulsators and binaries:** pulsation periods are right for 167 of 169 stars. For binaries, 60 of 100 are reported at half the orbital period, with very high confidence.

**Recommendation: replace the current ranker with the retrained one, using the strict limit.** It meets all three replacement tests fixed in advance. Do not trust the decline step at 1.5-10 d until we know how correlated Roman's noise is.

**Main caution:** nobody has published the size or shape of these effects for Roman, so the noise levels are my guesses.

**For you to decide:** whether to adopt the retrained ranker, and whether to work next on telling correlated noise from rotation.

## Task and goals
P158 in `docs/TASKS_PROPOSED.md`; also checks P155 (false short periods). No goal in `benchmarks/goals.json` covers Roman. Pipeline defaults, scorecard, test sets and baselines are unchanged. The Roman holdout was not used, and `runs/roman_ranker_v0` was only read.

**Deviation from the brief:** the pulsator and binary light curves exist only on Data_Vault, which the brief excluded. The coordinating session (not Rae) allowed reading about 300 of them, read-only. 269 were read in 17 s.

## What I did
- **Plan first:** [`tools/roman_ranker/NOISE_PLAN.md`](../../tools/roman_ranker/NOISE_PLAN.md), commit `9cdab34`, before any scoring. Retrained models and limits were committed (`198c174`) before the test stars were scored.
- **Noise:** five types at three levels, alone and all together, always on top of the same white noise. Sizes are in units of the white noise of one point (about 1.6 / 2.9 / 10 mmag at F146 = 17 / 19 / 21).
- **Current ranker**, unchanged, on the 1,000 validation stars at three magnitudes: 3,000 light curves for each of 18 noise conditions plus white.
- **Retrained ranker:** the same 2,000 training stars, settings and five seeds. A third of the light curves keep white noise only; the others get each noise type with probability 1/2 at a random level.
- **Two decline limits**, both set on validation stars with mixed noise. *Same rule* as before: no more bad answers than the hand-set checks (55 there). *Strict:* at most 36, as on white noise. The plan added the strict one because the hand-set checks
  themselves get worse on this noise, which loosens the rule.
- **Judged once** on `romrot_v2a_m17/19/21` and `romrot_beyond_v2a_m17/19/21` with all five types at the middle level.
- **Bad answer:** a period that is not right, or any period for a star with no visible signal (amplitude under 0.1 times the white noise of one point).

## Results

### 1. The noise
![noise types](figures/noise_types.png)
One star with each noise type. At the middle level most of it is hard to see by eye, including the correlated noise that causes the trouble.

| type | low / mid / high | basis |
|---|---|---|
| slow trend (1-3 half-waves per season) | range 0.3 / 1 / 3 x noise | guess; K2 bulge trends were larger than the signals |
| jumps (1 + about 2 per season) | typical step 0.3 / 1 / 3 x noise | guess; the season is interrupted for snapshots and calibration |
| correlated, memory of 0.1-3 d | range 0.3 / 1 / 3 x noise | mid is about the 0.5 ppt that Wilson+2023 aim to stay under on up to 12 h (at F146 = 17); longer times are a guess |
| outliers, 5-50 x noise | 0.1 / 0.5 / 2% of points | guess |
| missing blocks of 0.25-5 d | 3 / 10 / 30% of the season | guess; interruptions exist, lengths are unpublished |

### 2. The current ranker, by noise type and level
![by noise level](figures/by_noise_level.png)
Look at the third column, second and third rows: the blue line leaves the allowed range (dotted) only for correlated noise, alone or as part of "all five". Everywhere else it loses some right periods and stays clean. Note the logarithmic scale.

| 3,000 validation light curves | right: hand-set / current / retrained strict | bad: hand-set / current / retrained strict | no-signal periods (of 848) | verdict by the plan |
|---|---|---|---|---|
| white | 38.5 / 50.6 / 49.5% | 36 / 36 / 32 | 0 / 2 / 2 | fine |
| slow trend, mid | 39.4 / 47.9 / 47.1% | 143 / 29 / 24 | 71 / 0 / 0 | fine at all levels |
| jumps, mid | 37.3 / 45.4 / 45.2% | 74 / 35 / 26 | 35 / 8 / 2 | fine at all levels |
| **correlated, low** | 38.1 / 49.8 / 48.3% | 40 / 56 / 37 | 0 / 12 / 5 | retrain |
| **correlated, mid** | 38.1 / 46.1 / 44.2% | 29 / **403** / 70 | 9 / **227** / 31 | needs a pipeline fix |
| **correlated, high** | 31.6 / 37.1 / 35.5% | 30 / **672** / 47 | 12 / **321** / 16 | needs a pipeline fix |
| outliers, mid | 31.9 / 43.3 / 42.1% | 36 / 31 / 25 | 0 / 0 / 1 | candidates lost: see below |
| missing blocks, mid | 37.2 / 45.4 / 46.1% | 40 / 34 / 26 | 0 / 0 / 0 | fine at all levels |
| all five, mid | 31.5 / 37.8 / 37.7% | 98 / 72 / 22 | 42 / 30 / 2 | retrain |

- **Outliers** cause no false periods but hide true ones: the right period is among the candidates for 84% of visible stars at the middle level and 76% at the high one, against 89% on white noise. The plan calls a loss above 5 points a pipeline problem, because no ranker can win
  those back. The middle level is only just over that line. Nothing removes outliers from Roman light curves before the search today, so clipping them first is the obvious fix (P161).
- **The hand-set checks have the opposite weakness.** Trends and jumps make them report many periods near 0.1 d (143 bad at the middle trend level), while correlated noise hardly affects them.
- **"All five" looks milder than correlated noise alone.** My reading, not tested: the outliers dilute the correlated noise in the ACF, so it no longer looks convincing.

### 3. What the false periods look like
![bad answers by type](figures/bad_answers_by_type.png)
Third column, middle row: the current ranker's false periods form a band at about 1.5-10 d, whatever the star's true period. Red crosses are stars with no visible signal. Retraining (bottom row) removes most of the band, not all.

![noise only](figures/noise_only_periods.png)
Four of these stars. The noise alone makes a rippling ACF with peaks at regular spacing by chance, just what a spotted star with changing spots would show. The top one has a confidence of 0.98.

- The median false period is about 11 times the noise's own memory. The rate is highest for short memories: 37% / 31% / 12% of no-signal light curves for the shortest, middle and longest third.
- **A higher limit on the current ranker is not enough.** Holding it to 36 bad answers at the middle level would need a limit of 0.948 and leaves 853 right; the retrained ranker has 937 right at 36.

![new false periods](figures/new_false_periods.png)
The most confident new bad answer for each noise type. For the other types these are ordinary mistakes, near the true period or at half of it, not periods made of noise.

### 4. Test stars, judged once
![test stars](figures/test_stars.png)
Middle panel: the retrained ranker lies well to the left of the current one (fewer bad answers) at the same height. No single seed (small symbols) of one overlaps with the other.

| all five, mid level | hand-set | current | retrained, same rule | retrained, strict |
|---|---|---|---|---|
| right, F146 = 17 / 19 / 21 | 39.0 / 34.6 / 20.8% | 46.9 / 40.3 / 24.6% | 47.7 / 41.2 / 26.1% | 46.3 / 40.1 / 25.2% |
| bad answers in 9,000 (range over seeds) | 275 | 207 (200-245) | 118 (105-131) | 75 (73-82) |
| no-signal periods, of 2,534 | 117 | 75 | 18 | 9 |
| false periods beyond 24.8 d, of 2,469 | 90 | 59 | 34 | 21 |
| false periods below 0.35 d, of 6,273 | 165 | 0 | 0 | 0 |

| replacement test fixed in advance | same rule | strict |
|---|---|---|
| fewer bad answers than the current ranker | yes | yes |
| no more periods for no-signal stars, no short-period problem | yes | yes |
| on white noise: at most 2 points lost **and** at most 45 bad answers | **no** (0.1 points gained, 49 bad) | yes (1.0 point lost, 32 bad) |

- With the strict limit it wins 104 right answers and loses 101 against the current ranker, so the gain is purely in fewer bad answers.
- **Right-hand panel, 0.1-0.3 d:** on this noise the current ranker finds fewer of the fastest rotators than the hand-set checks (45% against 49%). Retraining restores them.
- The false 23.665-d value (P157) is reported 31 times by the current ranker and 34 times by the retrained one, so it is not solved by training.

### 5. Star types it has never seen (white noise, small check, nothing tuned)
![unseen types](figures/unseen_types.png)
Dark blue is right; light blue is half the true period.

- **Selection:** 60 simulated rotators of 0.03-0.1 d at three magnitudes (180 light curves), and 269 WG6 development stars: a seeded random pick of 50 eclipsing binaries, 50 ellipsoidal binaries, 50 RR Lyrae, 50 delta Scuti and 50 type II Cepheids, and all 19 Cepheids; improved
  noise, season 1, catalogue period up to 24.8 d. No heartbeat stars qualified, since all their periods exceed 100 d.
- **Pulsators:** the catalogue period for 167 of 169 (current ranker; 168 retrained). They get a trustworthy period, but nothing marks it as pulsation rather than rotation.
- **Binaries:** the orbital period for 39 of 100, **half of it for 60**, with a median confidence of 0.999. The hand-set checks give half for 74. By your rule (orbital period wanted), a high confidence does not protect against this.
- **Fast rotators:** 50 of 180 right, 2 wrong, 128 declined. The search stops at 0.0504 d, and of the 78 light curves below that 69 are declined, 7 are "right" through the star's own range of periods or the 10% window, and 2 are wrong.
- These WG6 stars are bright and strongly variable (F146 15.3-20.2, median 18.2), so this is an easy test.

## What didn't work
- **Retraining as the full answer to correlated noise.** The training mix already contains it in a third of light curves, and false periods remain. The features probably cannot fully separate it from quickly changing spots.
- **The unchanged limit rule.** It copies the hand-set checks' number of bad answers, which grows with worse noise, so it gives a looser ranker just when a stricter one is needed.

## Tests
All 70 test files pass (1,001 tests, 2 skipped), but only with `tests/test_own_ranker.py` run in its own process. In one process with `tests/test_roman_ranker.py`, one of its tests fails, because both import a different file called `train`. This also happens on the commit I started from; I left the existing tests alone (P163).

## Caveats
- **Levels and shapes are guesses.** The ranker was retrained on the same noise family it was tested on, which flatters it. Real noise may differ.
- **The test noise was chosen before I knew that correlated noise alone is much worse than "all five".** The test-star numbers therefore understate the worst case; section 2 shows it.
- Not tested: a period shared by many stars (for example from the dither pattern), or noise shared between neighbours. The second could help, because shared noise can be recognised and removed.
- The strict limit was set on the same validation stars used in section 2. The test stars are the independent check. They have now been used twice for this family of rankers.
- "No visible signal" is measured against white noise only, so the other noise can also hide signals counted here as visible.

## Open questions for Rae
1. **Replace the current ranker with the retrained one, strict limit?** I suggest yes. It is in `runs/roman_ranker_noise_v0/`; nothing in the pipeline uses either.
2. **What next for correlated noise?** I suggest a small study of how to tell it from rotation (P160), since it is the one thing that breaks the ranker. The alternative is to wait for real Roman noise and measure how correlated it is.
3. **Remove outliers before the search?** I suggest testing simple clipping (P161). It is cheap, but it touches the pipeline, so the TESS sets must be checked too.
4. **Is 1% the right ceiling for periods given to stars with no visible signal?** I chose it. In a field where most stars show nothing, even 1% could rival the number of real detections.
5. **Binaries at half the orbital period:** flag them, or accept the photometric period? The ranker cannot tell today.

## Reproduce
```bash
PY=~/micromamba/envs/ss_arm64/bin/python
nice -n 15 $PY tools/roman_ranker/stress.py validate   # about 33 min on 6 workers
nice -n 15 $PY tools/roman_ranker/stress.py train      # about 5 min
nice -n 15 $PY tools/roman_ranker/stress.py fit
nice -n 15 $PY tools/roman_ranker/stress.py answers
nice -n 15 $PY tools/roman_ranker/stress.py judge      # about 6 min
nice -n 15 $PY tools/roman_ranker/unseen.py --wg6      # reads 269 files from Data_Vault; without --wg6 it simulates simple shapes
$PY reports/2026-12-22_p158-roman-ranker-noise/prepare.py && $PY reports/2026-12-22_p158-roman-ranker-noise/figures.py
$PY tools/run_notebook.py reports/2026-12-22_p158-roman-ranker-noise/notebook.ipynb --kernel ss_arm64
```
`data/summary.json` holds the headline counts, recomputed from the per-star tables separately from `data/conditions.csv` and `data/dev_counts.csv`.

## Citations
Poleski et al. 2019 (K2 bulge systematics); Pont, Zucker & Queloz 2006 (correlated noise); Roman Observations Time Allocation Committee 2025 (survey design); Wilson et al. 2023 (0.5 ppt target). All in `docs/BIBLIOGRAPHY.md`.
