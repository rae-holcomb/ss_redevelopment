# Plan: what rotation signals can we recover when there is no noise?

**Date:** 2026-12-14 · **Author:** Claude, with Rae · **Task:** P77 in `docs/TASKS_PROPOSED.md` · **Status:** draft for Rae to mark up; only the pilot has been run

## In short
- **Goal:** simulate spotted stars with known physics, run them through the pipeline, and learn which failures come from the star, which from the coverage, and which from our method.
- **Size:** about 6,200 pipeline runs on about 2,700 simulated stars. Roughly 30 min of pipeline time at 3 workers, plus simulation time.
- **Generators:** butterpy as the main one, our own `synthetic.py` as a second spot model, and fleck to check the light curve physics.
- **These stars are for diagnosis only.** We don't tune thresholds or train on them.

## Why it's worth doing: the pilot
Sixteen noise-free stars, all with a true period of 10 d at every latitude (no differential rotation), full-year TESS-like coverage. Only the random spot history differs.

![pilot](figures/fig_pilot_drift.png)

- **ACF peaks drift with no noise and no differential rotation.** Left and middle: each line is one star. A line that leaves zero means its ACF peaks are not at multiples of 10 d. Sudden jumps near ±4.5 d only mean the peak left the search window.
- **Short-lived spots bias the period short.** With a spot decay time of 5 rotations, all 8 fitted periods are short (median −3.8%, worst −7.4%). At 10 rotations the median is −0.8%, with scatter from −5.4% to +3.1%.
- **Our usual scoring hides this.** All 16 count as "correct", because the tolerance is ±10%.
- Simple theory (a cosine under butterpy's decay curve) predicts only about −0.5% at 5 rotations. So most of the drift comes from something else. Chance overlap of the spots that happen to be present is my guess, and the experiment should test it.

Eight stars per group is a hint, not a measurement. Reproduce with `pilot.py` (~30 s).

## Questions and what I expect

| # | Question | Expectation to test | Stage |
|---|---|---|---|
| 1 | What makes ACF peaks drift? | Spot lifetime and the number of spots present matter even without shear; shear adds more | A, B |
| 2 | Which methods do better for which stars? | Open | A, D |
| 3 | What does differential rotation do? | Matters most when long-lived spots sit at several latitudes; the fit should follow the spots, not the equator | A, B |
| 4 | Which spot patterns can't be detected? | Pole-on stars, evenly spread spots, spots that die within a rotation; two opposite spots give P/2 | A, B |
| 5 | How do gaps confuse us? | Aliases tied to the ~13.7 d orbit and to the spacing between sector groups | C |
| 6 | Does baseline ÷ period matter? | Two ratios matter separately: ACF reach ÷ P and spot lifetime ÷ P | C |

## Design

**Standard star.** Everything varies around this: 13 sectors, inclination 70°, shear +0.1, spot decay time 5 rotations, spot latitudes 10–40°, solar activity, no noise. Each experiment is repeated at P = 1, 5, 15 and 40 d.

| Stage | What | Stars | Runs |
|---|---|---|---|
| **0. Check the tools** | The same spots through butterpy, fleck and `synthetic.py` | ~20 | 0 |
| **A. One knob at a time** | Decay time 0.5, 1, 2, 3, 5, 10 rotations; shear −0.3, 0, 0.1, 0.3, 0.6; inclination 10, 30, 50, 70, 90°; activity 0.1, 1, 3, 10; latitudes low, middle, high. 19 settings × 4 periods × 20 random spot histories | 1,520 | 1,520 |
| **B. Hand-placed spots** | 10 patterns × 4 periods × 5 random orientations: one spot; two opposite; two at 90°; three or six evenly spaced; a polar spot; two latitudes with shear; one long-lived plus many short-lived; a single spot that dies; spots reappearing at the same longitude | 200 | 200 |
| **C. Coverage** | 200 stars from stage A, each through 8 real TESS sector patterns and 6 gap-free baselines (0.5 to 10 rotations) | reuses A | 2,800 |
| **D. Everything varied at once** | 1,000 stars spread evenly over the full parameter space, half of them from `synthetic.py`'s spot model | 1,000 | 1,000 |
| **E. Noise ladder** | 225 stars from stage A at three white-noise levels (1%, 10%, 50% of the spot amplitude, per 30-min point) | reuses A | 675 |
| **Total** | | **~2,700 scored, plus checks** | **~6,200** |

Twenty repeats pins a 50% success rate to about ±22 points (95%). That shows big effects in stage A. Pooling over the four periods tightens it to about ±11.

Stage E stays small. It shows where noise-free conclusions stop holding. It isn't a model of TESS noise.

### Two truths per star
1. **Equatorial period,** the label SMARTS uses.
2. **Visible-spot period:** the average of the spots' own periods, weighted by how much each one modulates the light curve during the observed times. We also store the spread.

The second is the fair target for the method. The first is what gyrochronology wants. The gap between them is a result in itself, because no light curve method can close it.

### What we measure
- **Candidates:** for each method, whether the visible-spot period is proposed, and at what rank.
- **Comb fit:** whether a fit started at the true period passes the gates, and which gate fails.
- **Final answer:** signed error in percent against both truths, as well as our usual outcomes (correct, P/2, 2P, wrong, declined). The signed error is essential, as the pilot shows.
- **ACF drift:** peak lag minus n × P for each peak.
- **Signal descriptors:** amplitude, strength of the P/2 harmonic against P, and how long the signal stays in phase.

Hand arbitration gives the final answer throughout. The ranker learned from stars with TESS noise, so noise-free results from it would be hard to interpret. I'd run it on stage E only.

### Added test: is our Lomb-Scargle grid too coarse?
Run every star twice, with the current grid (`samples_per_peak=1`) and a 5× finer one, and compare the rank of the true period. On pure sines over 27 d, the current grid's highest point had a median power of 0.79 and a worst case of 0.41, where 1.0 is perfect. This also informs the "circle back" idea (P78).

## Tools: what I checked

**butterpy 1.1.0** is installed in `ss_openblas` from its GitHub tag, without `cartopy` (needed only for map plots). Numpy and scipy did not change, and the determinism test passes. A one-year star takes 0.3 s (low activity) to 4.6 s (10× solar). Five years at 10× solar takes 32 s.

Things the build must handle:
- **Steady emergence with random latitudes crashes** (`vary_emergence=False, butterfly=False`). Use the butterfly option, or place the regions ourselves.
- **Spot growth time differs from SMARTS.** Version 1.1.0 uses min(2 d, decay time / 10). SMARTS used max(2 d, decay time / 5). I'd use the SMARTS rule, so results carry over to our training set.
- **The star starts with no spots.** Simulate at least 3 decay times before the observations begin.
- **Activity cycles start at minimum,** so year one is nearly spotless. Keep emergence steady here and leave cycles for multi-year work.
- **It uses numpy's global random generator,** so seed it for every star.
- **Its flux sum is single precision.** We sum the spots ourselves in double precision.

**fleck 1.1.3** is not installed yet. From its source code, it treats spots the same way butterpy does: small, foreshortened, with no overlap. **So it's a narrower check than I first suggested.** Its value is in two tests:
- With limb darkening off, it should match butterpy almost exactly. That validates our setup.
- With limb darkening on, it shows whether leaving that out (as butterpy and SMARTS do) changes the recovered periods.

fleck has no spot evolution of its own. Its formula looks like it would accept spot sizes that change with time, but I haven't tested that. Neither tool handles large spots that overlap or cross the limb.

## Figures the report must include
1. ACF drift against peak number, by decay time and by shear.
2. Signed period error against each stage A knob, for both truths.
3. Success rate by method and knob (heat map).
4. Stage B gallery: star map, light curve, ACF and periodogram for every pattern.
5. Success against ACF reach ÷ P and decay time ÷ P (2D map).
6. Reported period against true period for each coverage pattern, with alias lines.
7. Rank of the true period, coarse grid against fine grid.
8. Example light curves of each kind of failure.

## What the results could change

| If we find | Then |
|---|---|
| A period bias set by spot lifetime | Correct for it, or report a larger uncertainty. Links to the open question of short periods above 30 d (P75) |
| Stars undetectable without noise | A hard completeness limit to quote, separate from noise |
| One method wins for a type of star | A ranker feature that identifies that type |
| The finer LS grid ranks the truth higher | Test it on the dev sets with the usual two-set rule |
| Aliases tied to particular coverage patterns | A coverage-aware alias feature |

Any pipeline change still has to prove itself on the SMARTS dev sets.

## How it would run
1. **Build and check** (one agent session): generator wrapper with tests, tool comparison, and a ~30-star rehearsal. Stop for your review.
2. **Full run:** your local job, resumable, 3 workers, low priority.
3. **Analysis and report** (one agent session).

The work touches only new files, so it can run beside the Roman work. Only the full run competes for the machine.

## Questions for Rae
1. **OK to install fleck?** It adds `fleck` 1.1.3 and `shapely` 2.2.0. A dry run shows no change to numpy, scipy or astropy.
2. **Which truth should headline the results?** I recommend the visible-spot period, with the equatorial period always shown beside it.
3. **Are P = 1, 5, 15 and 40 d the right four periods?** 40 d probes the long-period problem. Adding 0.3 d would cover the fastest rotators, for about 25% more runs in stages A and B.
