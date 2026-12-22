# First full Roman scorecard on romrot_v2a

**Date:** 2026-12-22 · **Author:** Claude session (P145) · **Branch:** claude/p145-roman-scorecard-82f39c · **Status:** draft

## Key Question/Problem
Roman Season 1 is the critical path, but our simulated Roman rotators had only ever had a small rehearsal. This run asks how well the current pipeline recovers rotation periods from one 71-day Roman season,
where it loses stars, and how much of that loss a ranker trained on Roman light curves could win back.

## TL;DR
**Today's pipeline finds a right period for 47% / 41% / 28% of stars at F146 = 17 / 19 / 21**, counting the 2,177 development stars with true periods up to 24.8 d, the longest the pipeline can search in one season.
"Right" is the scorecard's success: within 10% of the equatorial period (32% / 27% / 19%), or inside the range of periods at the star's own spot latitudes. No ranker is involved: the hand-set checks decide.

- **It rarely reports a false period.** 98-99% of the periods it reports for these stars are right. Nearly every loss is a star with no answer.
- **Two things decide success.** The signal must reach about the noise of a single point: below 0.3 times the noise, no star is recovered. And spots must last: with a clear signal, 96-97% of stars are recovered if spots
  last over 15 rotations, but only 4-9% if they last under 2. Number of spots and shear matter little. Blending acts by diluting the signal.
- **A Roman ranker could help a lot.** 704 / 725 / 773 stars are declined although the right period was fitted. But long candidate lists also hit the right period by luck. After removing luck, a perfect ranker
  on the same candidates would reach roughly 68-70% / 61-63% / 47-48%. That is a ceiling, not a forecast.
- **Stars beyond 24.8 d are nearly always declined, as they should be.** Of the 683 beyond 35.5 d, 18 / 18 / 12 get a false period.
- **Main surprise: 84 of the 100 false periods are shorter than 0.35 d**, mostly on slow rotators. The checks accept point-to-point noise riding on a slow signal.

**For you to decide:** whether to install these runs as the Roman reference, and what to do about the false short periods. These rates describe the set's broad, independent ranges. They are not a yield forecast for real Roman stars.

## Task and goals
P145, first part (`docs/TASKS_PROPOSED.md`). No goal in `benchmarks/goals.json` covers Roman. Measurement only: no change to the pipeline, scorecard, set, baselines or tests.

## What I did
- Ran the scorecard on `romrot_v2a_m17`, `_m19`, `_m21` (2,317 stars each, P up to 35.5 d) and `romrot_beyond_v2a_m17`, `_m19`, `_m21` (683 stars each, 35.5-200 d) at commit `daf3cd2`. All 9,000 light curves took 4.5 min, with no errors.
- **Development stars only.** `build_romrot_tasks` keeps rows with `eval_set == "dev"`, and no dataset string exists for the holdout. The star lists match the 3,000 development rows exactly.
- **Decision step:** candidates from three methods (pairwise histogram, Lomb-Scargle, ACF power spectrum) are fitted; those passing every hand-set check compete, and the lowest reduced chi-squared wins, with a guard against
  factor-of-2 errors. If none passes, the star is declined.
- **Check:** I recomputed every outcome from the reported periods and the set's own table, with separately written rules. All 9,000 agree with the scorecard (`data/recheck.json`).
- The three magnitudes are the *same stars* with different noise and blending, so they are not independent samples.
- **Amplitude / noise** below means the star's 5-95% range in that season, after dilution by neighbours, divided by the noise of one 12.1-min point.

## Results

### 1. Outcomes
| true period | F146 | stars | correct | diffrot | half | double | wrong | declined |
|---|---|---|---|---|---|---|---|---|
| up to 24.8 d | 17 | 2,177 | 687 | 332 | 2 | 0 | 19 | 1,137 |
| | 19 | 2,177 | 597 | 291 | 3 | 0 | 10 | 1,276 |
| | 21 | 2,177 | 411 | 188 | 1 | 0 | 10 | 1,567 |
| 24.8-35.5 d | 17 | 140 | 0 | 1 | 0 | 0 | 2 | 137 |
| | 19 | 140 | 0 | 1 | 0 | 0 | 3 | 136 |
| | 21 | 140 | 0 | 1 | 0 | 0 | 2 | 137 |
| 35.5-200 d | 17 | 683 | 0 | 0 | 0 | 0 | 18 | 665 |
| | 19 | 683 | 0 | 0 | 0 | 0 | 18 | 665 |
| | 21 | 683 | 0 | 0 | 0 | 0 | 12 | 671 |

`diffrot` = inside the star's own range of periods over its spot latitudes. This set has strong shear, so that is a generous credit; quote `correct` when in doubt.
The scorecard's own totals mix the first two groups: success 44.0% / 38.4% / 25.9% of 2,317.

![recovered against true](figures/recovered_vs_true.png)
Look at how tight the diagonal is, and at the cloud of false periods at the bottom right: slow rotators given periods of 0.05-0.35 d.

### 2. By period
Correct + diffrot, out of the stars in each bin:

| F146 | 0.1-0.3 d | 0.3-1 d | 1-3 d | 3-10 d | 10-24.8 d |
|---|---|---|---|---|---|
| stars | 434 | 475 | 433 | 476 | 359 |
| 17 | 182 + 97 | 199 + 84 | 152 + 81 | 104 + 54 | 50 + 16 |
| 19 | 163 + 90 | 172 + 76 | 134 + 71 | 88 + 42 | 40 + 12 |
| 21 | 119 + 63 | 124 + 47 | 89 + 45 | 52 + 25 | 27 + 8 |

![success by period](figures/success_by_period.png)
Success falls steadily beyond 3 d, at every magnitude. Section 4 shows that much of this is spot lifetime rather than period.

### 3. What drives failures
![drivers](figures/drivers.png)
Top left: at the same amplitude / noise the three magnitudes agree, so magnitude acts only through noise and dilution. Second panel: spot lifetime takes success from about 13% to nearly 100%.

- **Amplitude / noise.** Below 0.3, none of the stars is recovered (642 / 819 / 1,207 stars, which is 55% / 64% / 76% of all failures). Above 1, success levels off at 75% / 75% / 74%: more signal no longer helps.
- **Spot lifetime.** For amplitude / noise above 3: spots decaying in under 2 rotations, 5 of 124 / 4 of 103 / 5 of 58 recovered; over 15 rotations, 514 of 530 / 414 of 426 / 188 of 195.
- **Inclination.** A modest effect: stars seen closer to pole-on do worse, even at equal amplitude / noise.
- **Shear.** Little effect on success, but that is partly because `diffrot` credits any period in the star's range.
- **Number of spots.** No clear effect.
- **Blending.** It matters at F146 = 21, where the most blended sixth of stars (under 51% of the light) succeeds 20% of the time against 30% for the cleanest half. It adds nothing once amplitude / noise is fixed.

![model](figures/driver_model.png)
Fitting all parameters together gives the same order. Right panel: the only strong confounding is between spot lifetime in rotations and period (rank correlation -0.74).

### 4. Period or spot lifetime?
The set ties the two together: below 10 d, spot lifetimes are drawn in days, so faster stars have spots lasting many more rotations.

![decay against period](figures/decay_vs_period.png)
Read across a row for the effect of period, up a column for lifetime. Lifetime dominates. Period matters as well for intermediate lifetimes: at 2-5 rotations and F146 = 17, success falls from 32 of 40 (1-3 d) to 8 of 30 (10-24.8 d).

### 5. Where the losses happen
Stars up to 24.8 d without a right answer:

| stage | F146 = 17 | 19 | 21 |
|---|---|---|---|
| right period never proposed | 397 | 521 | 762 |
| proposed, but lost before or in the fit | 43 | 31 | 36 |
| fitted, but another period reported | 14 | 12 | 7 |
| **fitted, but nothing reported** | **704** | **725** | **773** |

![loss by stage](figures/loss_by_stage.png)
The bottom row matters most: "never proposed" (grey) almost vanishes once amplitude / noise passes 0.3. Of the never-proposed stars, 346 / 480 / 732 lie below 0.3, out of a ranker's reach.

**These counts flatter the pipeline.** A star has a dozen or more candidates and the success window can be wide, so some lists contain a right period by accident. I estimated that chance in two ways: windows of equal width on either
side of the star's own success window, and scoring each list against the truth of other stars.

![luck](figures/right_by_luck.png)
Below amplitude / noise 0.1 the observed rate (29-30%) equals the chance rate (27-28%), so nothing is there. At 0.1-0.3 it is 61-63% against 27-36%: real signals that the pipeline never reports today.

| fraction with a right period, up to 24.8 d | F146 = 17 | 19 | 21 |
|---|---|---|---|
| today | 47% | 41% | 28% |
| every star with a right candidate counted | 80% | 75% | 63% |
| **luck removed (two estimates)** | **68-70%** | **61-63%** | **47-48%** |

A real ranker will fall short of the last row, because it must also decline noise. For clear signals the luck estimates are probably too high (candidates cluster around real periods), which would make that row somewhat low.

**What blocks the declined stars** (amplitude / noise above 0.3, right period fitted: 426 / 397 / 319 stars): the peak-height check fails for 364 / 341 / 264 and the half-lag check for 228 / 201 / 173 (a star can fail several).
The right candidate has the lowest reduced chi-squared in only 13-16% of them, so loosening the checks and keeping the present choice rule would mostly produce wrong periods. A ranker has to choose as well as accept.

### 6. Beyond the longest searchable period
![beyond](figures/beyond_reach.png)
Left: false-period rates, 1.4-2.1% at 24.8-35.5 d and 1.8-2.6% beyond 35.5 d, against 0.5-1.0% for searchable stars. Right: no star gets half its true period; the false periods are all below 1 d.
The one success is a 27.0-d star with anti-solar shear, whose spots turn in 22.5-25.2 d; it is reported at 23.7-23.8 d at all three magnitudes.

### 7. The false short periods
![false periods](figures/false_periods.png)
Left: of 53 periods reported below 0.1 d, 11 are right. Middle: 81 of the 84 false periods below 0.35 d belong to stars slower than 1 d, most with amplitude / noise of 0.3-3. Right: an example. The slow signal lifts the whole ACF at short lags
and the comb locks onto noise between neighbouring points.

This set has no star below 0.1 d, so it cannot say where a short-period cut should go.

### 8. Example failures
![gallery](figures/gallery.png)
The median star, by amplitude / noise, of each failure group at F146 = 19. Row 2 shows an obvious 7.8-d rotator that is declined: its first ACF peak is right, but later peaks drift as spots come and go. In row 4 the ACF peak itself is
more than 10% from the true period.

## What didn't work
- **The rehearsal looked better than the full set** (correct 35% / 33% / 23%, against 30% / 26% / 18% on the full 2,317). It was sampling: 64% of the rehearsal's stars had amplitude / noise above 1, against 56% of the full set.
  On the same 232 stars today's pipeline does slightly better than the rehearsal did, with one more wrong period at F146 = 17 and one more at 21.
- **The raw count of declined stars with a right candidate** overstates a ranker's potential; see section 5.

## Caveats
- Noise is simulated white noise. Real Roman noise may contain systematics, which would mainly affect the false-period rate.
- Rates depend on the set's ranges, which were chosen broad and independent. They would need reweighting to describe a real population.

## Open questions for Rae
1. **Install these runs as the Roman reference?** I suggest yes: `romrot_v2a_m17/19/21` and the three `beyond` runs, in `benchmarks/baselines/`. Nothing was installed.
2. **False short periods:** leave them to the Roman ranker, or test a separate check first (P155)? I suggest the ranker first, with slow and beyond-reach stars in its training set so that it sees this failure.
3. **How should a ranker's training labels treat lucky matches?** In stars with no visible signal, about 28% would have a candidate labelled "right" by accident. I suggest settling this before training (P156).
4. **Should the headline be `correct` or `correct + diffrot`?** I led with the second, because it is the scorecard's success, and give both.

## Reproduce
```bash
MAIN=/Users/raeholcomb/Documents/GitHub/ss_redevelopment; PY=~/micromamba/envs/ss_arm64/bin/python
for s in romrot_v2a romrot_beyond_v2a; do for m in 17 19 21; do nice -n 15 $PY benchmarks/scorecard.py --manifest ${s}_m$m --outdir $MAIN/runs/${s}_m$m --n-workers 6 --resume; done; done
$PY reports/2026-12-22_p145-roman-scorecard/prepare.py    # runs -> data/stars.csv.gz, data/recheck.json ($ROMAN_RUNS overrides the runs folder)
$PY reports/2026-12-22_p145-roman-scorecard/figures.py    # figures and data/summary.json
$PY tools/run_notebook.py reports/2026-12-22_p145-roman-scorecard/notebook.ipynb --kernel ss_arm64
```

## Citations
None: every number comes from our own runs.
