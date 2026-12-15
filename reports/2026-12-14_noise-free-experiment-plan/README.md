# Plan: what rotation signals can we recover when there is no noise?

**Date:** 2026-12-14 · **Author:** Claude, with Rae · **Task:** P77 in `docs/TASKS_PROPOSED.md` · **Status:** draft for Rae to mark up; only small pilots have been run

## In short
- **Goal:** simulate spotted stars with known physics, run them through the pipeline, and learn which failures come from the star, which from the coverage, and which from our method.
- **Size:** about 7,400 pipeline runs on about 3,150 simulated stars, about an hour at 3 workers.
- **Generators:** butterpy as the main one, our own `synthetic.py` as a second spot model, and fleck to check the light curve physics.
- **These stars are for diagnosis only.** We don't tune thresholds or train on them.

## Why it's worth doing: the pilot
**Correction (2026-12-14).** The first pilot had 8 stars per group and suggested that short-lived spots make periods about 4% short. **With 40 stars per group, that bias is gone.** The coordinator flagged that SMARTS doesn't show it, which prompted the rerun.

![bias check](figures/fig_bias_check.png)

All stars here have no differential rotation. The simulated ones have no noise and a true period of 10 d.

| Spot decay time | Simulated: median error | Simulated: scatter (std) | SMARTS: median error | SMARTS: scatter (std) |
|---|---|---|---|---|
| ~5 rotations (SMARTS: 3–7) | −0.2% (−1.2 to +1.1) | 2.9% | 0.0% (−0.4 to +0.5) | 3.0% |
| ~10 rotations (SMARTS: 7–10) | −0.6% (−0.8 to −0.1) | 1.5% | −0.1% (−0.6 to +0.3) | 1.7% |

Brackets are 95% ranges on the median. Simulated rows use the SMARTS growth rule and 38 and 39 stars; SMARTS rows use 76 and 39 answered dev stars. Stars more than 15% off (P/2 answers, for example) are left out of both.

- **Spot growth time is not the cause.** On the same stars, butterpy's fast growth and SMARTS's slow growth give medians within 0.3 points of each other. The first 8 stars were an unlucky draw: they come out short under both rules.
- **The scatter is real, and matches SMARTS.** Noise-free stars scatter about as much as SMARTS stars with noise. That suggests random spot evolution, not noise, sets the precision when the pipeline gets the period right.
- **ACF peaks still drift in individual stars** with no noise and no shear (below), in either direction.
- **Lesson for the design:** 20 repeats per setting can't show a bias under about 2%. We report a range on every median and don't read trends from single cells.

![pilot](figures/fig_pilot_drift.png)
The original 16 stars. Each line is one star; leaving zero means its ACF peaks are not at multiples of 10 d. Jumps near ±4.5 d only mean the peak left the search window. Don't read a bias from the right-hand panel.

Scripts: `pilot.py`, `pilot_growth.py`, `smarts_bias_check.py`.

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

**Standard star.** Everything varies around this: 13 sectors, inclination 70°, shear +0.1, spot decay time 5 rotations, spot latitudes 10–40°, 20 spots present at once, no noise. **The number of spots is the same at every period** (Rae, 2026-12-14; the first version used a fixed daily rate, which gave slow rotators far more spots). Stages A and B are repeated at P = 0.3, 1, 5, 15 and 40 d (Rae added 0.3 d).

| Stage | What | Stars | Runs |
|---|---|---|---|
| **0. Check the tools** | The same spots through butterpy, fleck and `synthetic.py` | ~20 | 0 |
| **A. One knob at a time** | Decay time 0.5, 1, 2, 3, 5, 10 rotations; shear −0.3, 0, 0.1, 0.3, 0.6; inclination 10, 30, 50, 70, 90°; spots at once 2, 20, 60, 200; latitudes low, middle, high. 19 settings × 5 periods × 20 random spot histories | 1,900 | 1,900 |
| **B. Hand-placed spots** | 10 patterns × 5 periods × 5 random orientations: one spot; two opposite; two at 90°; three or six evenly spaced; a polar spot; two latitudes with shear; one long-lived plus many short-lived; a single spot that dies; spots reappearing at the same longitude | 250 | 250 |
| **C. Coverage** | 200 stars from stage A, each through 8 real TESS sector patterns and 6 gap-free baselines (0.5 to 10 rotations) | reuses A | 2,800 |
| **D. Everything varied at once** | 1,000 stars spread evenly over the full parameter space, half of them from `synthetic.py`'s spot model | 1,000 | 1,000 |
| **E. Noise ladder** | 225 stars from stage A at three white-noise levels (1%, 10%, 50% of the spot amplitude, per 30-min point) | reuses A | 675 |
| **F. Detrending** (added) | Every stage A star at 15 and 40 d again, with a cubic removed | reuses A | 760 |
| **Total** | | **3,150** | **7,405** |

Twenty repeats pins a 50% success rate to about ±22 points (95%). That shows big effects in stage A. Pooling over the five periods tightens it to about ±10.

Stage E stays small. It shows where noise-free conclusions stop holding. It isn't a model of TESS noise.

### Two truths per star
1. **Equatorial period,** the label SMARTS uses.
2. **Visible-spot period,** with the range of periods the visible spots cover.

We compute the second from the simulation's inputs, never by searching the light curve, so it can't inherit our method's mistakes:
- **Period of each spot.** We know its latitude and the shear, so its period is exact.
- **Weight of each spot.** This is the power it adds to the rotational signal at the times we observed: its area squared, times how strongly its brightness varies over one turn at that latitude and inclination. Spots that live in a gap or never set count for little or nothing.
- **Average.** The weighted mean rotation rate, turned back into a period.
- **Range.** The periods holding the middle 90% of the weight.

![visible period](figures/fig_visible_period.png)

A trial on 32 noise-free stars (`visible_period.py`) shows why we need both the average and the range:
- **Shear +0.3:** all 6 answers fall inside the range.
- **Shear +0.1:** only 1 of 8 does. The range is narrow, so these errors (up to 7% from the average) come from something other than the spread in spot periods.
- **Shear +0.6:** the range spans about 10 to 14 d and the average is near 11 d, but 5 of the 6 answers sit at 9.7–10.4 d, close to the fastest spots. They are about 10% off the average but near the edge of the range: one is inside, and four are 1–4% below it.

**Proposed headline:** the signed error from the visible-spot average, plus how far the answer falls outside the range (zero if inside). The equatorial error is always shown beside them. Where the range is wide, judge by the range.

**Limit:** this describes where the spots are, not how their signals add up. Spots growing, fading and overlapping can shift one star's apparent period by several percent even without shear, as the pilot shows. That leftover shift is one of the things we want to measure.

### What we measure
- **Candidates:** for each method, whether the visible-spot period is proposed, and at what rank.
- **Comb fit:** whether a fit started at the true period passes the gates, and which gate fails.
- **Final answer:** signed error in percent against both truths, as well as our usual outcomes (correct, P/2, 2P, wrong, declined). The scatter matters as much as the median, as the pilot shows.
- **ACF drift:** peak lag minus n × P for each peak.
- **Signal descriptors:** amplitude, strength of the P/2 harmonic against P, and how long the signal stays in phase.

Hand arbitration gives the final answer throughout. The ranker learned from stars with TESS noise, so noise-free results from it would be hard to interpret. I'd run it on stage E only.

### Added test: is our Lomb-Scargle grid too coarse?
Run every star twice, with the current grid (`samples_per_peak=1`) and a 5× finer one, and compare the rank of the true period. On pure sines over 27 d, the current grid's highest point had a median power of 0.79 and a worst case of 0.41, where 1.0 is perfect. This also informs the "circle back" idea (P78).

## Tools: what I checked

**butterpy 1.1.0** is installed in `ss_openblas` from its GitHub tag, without `cartopy` (needed only for map plots). Numpy and scipy did not change, and the determinism test passes. A one-year star takes 0.3 s (low activity) to 4.6 s (10× solar). Five years at 10× solar takes 32 s.

Things the build must handle:
- **Steady emergence with random latitudes crashes** (`vary_emergence=False, butterfly=False`). Use the butterfly option, or place the regions ourselves.
- **Spot growth time differs from SMARTS.** Version 1.1.0 uses min(2 d, decay time / 10). SMARTS used max(2 d, decay time / 5). We use the SMARTS rule, so results carry over to our training set. The pilot found little difference between them.
- **The star starts with no spots.** Simulate at least 3 decay times before the observations begin.
- **Activity cycles start at minimum,** so year one is nearly spotless. Keep emergence steady here and leave cycles for multi-year work.
- **It uses numpy's global random generator,** so seed it for every star.
- **Spots peak on whole days.** Add a random fraction of a day, which matters at P = 0.3 d.
- **Its flux sum is single precision.** We sum the spots ourselves in double precision.

**fleck 1.1.3** is installed, with `shapely` 2.2.0. Numpy, scipy and astropy did not change. It treats spots the same way butterpy does: small, foreshortened, with no overlap. I gave both tools the same 12 evolving, differentially rotating spots (`fleck_check.py`):
- **Limb darkening off:** they agree to 3 parts in 10¹³ of the signal. butterpy's light curve formula and our handling of it are right.
- **Limb darkening on** (quadratic, 0.4 and 0.2): the signal is 14% larger, and the two light curves correlate at 0.990. Stage 0 will check whether the recovered periods change.
- **Spot evolution works** by giving fleck a size and position for every spot at every time. It runs quickly, so fleck can be used on many stars, not just a few.

Neither tool handles large spots that overlap or cross the limb, so fleck doesn't test that.

## Figures the report must include
1. ACF drift against peak number, by decay time and by shear.
2. Signed period error against each stage A knob, for both truths, with the visible-spot range drawn.
3. Success rate by method and knob (heat map).
4. Stage B gallery: star map, light curve, ACF and periodogram for every pattern.
5. Success against ACF reach ÷ P and decay time ÷ P (2D map).
6. Reported period against true period for each coverage pattern, with alias lines.
7. Rank of the true period, coarse grid against fine grid.
8. Example light curves of each kind of failure.

## What the results could change

| If we find | Then |
|---|---|
| Scatter set by spot lifetime, as the pilot suggests | Report an uncertainty that grows as spot lifetime shrinks, if lifetime can be estimated from the ACF |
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

## Decisions
- **fleck:** approved and installed (Rae, 2026-12-14).
- **Periods:** 0.3 d added to 1, 5, 15 and 40 d (Rae, 2026-12-14).
- **Spot count independent of period; detrending test added** (Rae, 2026-12-14).
- **Spot growth at least 2 days; at 0.3 and 1 d, decay times of 2–50 days (standard 5) instead of rotations** (Rae, 2026-12-14, from the literature in `docs/BIBLIOGRAPHY.md`).
- **Stage G, M-dwarf-like stars, added** (Rae, 2026-12-14). 375 stars: many small spots covering 25%, a giant polar spot, and a high-latitude band. Spots last 50 d or more, with shear 0.02. Literature in `docs/BIBLIOGRAPHY.md`, "Starspots on M dwarfs".
- **Open:** the headline truth. See the proposal under "Two truths per star".
