# Noise-free experiment: simulator, runner and rehearsal

**Date:** 2026-12-14 · **Author:** noise-free experiment session · **Task:** P77 · **Branch:** `claude/p77-noise-free-build` · **Status:** draft

## TL;DR
- **The experiment is built and ready to run.** The rehearsal (33 stars, 68 runs) finished with no errors, and an interrupted run can resume.
- **The light curve formula is right.** It matches both butterpy and fleck to better than one part in a billion.
- **Limb darkening made no difference** to the fitted period in the one star tested.
- **A lead on long periods:** half of eight noise-free 40 d stars were declined. Removing a slow brightness trend recovered all eight. Eight stars is too few to rely on.
- **Full run:** 3,150 stars, 6,645 runs, about 40–60 min at 3 workers.
- **Your call:** whether to add a detrending test to the full run.

## Question / goal
Step 1 of the [experiment plan](../2026-12-14_noise-free-experiment-plan/README.md): build the simulator and runner, check them, rehearse on about 30 stars, then stop for review. No `goals.json` goal is involved. No pipeline code changed.

## What I built
| File | What it does |
|---|---|
| `claude_files/spot_sim.py` | Makes stars from butterpy, `synthetic.py` or hand-placed spots; computes light curves and the visible-spot period |
| `tools/run_noise_free.py` | Builds the design, runs the pipeline, scores against both truths; resumable |
| `tests/test_spot_sim.py`, `tests/test_run_noise_free.py` | 32 tests |

The runner's final answer is identical to the scorecard's for the same light curve (tested).

## Results
The rehearsal has **one star per setting**, so it shows that things work. It can't answer the six questions. Settings at the same period also share a spot history, so they aren't independent.

### Hand-placed patterns behave as expected
![gallery](figures/fig_pattern_gallery.png)
Orange titles are answers that differ from the rotation period. Two, three and six evenly spaced spots give P/2, P/3 and P/6. The light curve really does repeat that often, so no method could do better. A spot that fades within a rotation is declined. Each answer now records whether it is P/2 to P/6.

### Coverage and noise
![views](figures/fig_views.png)
Two stars, each seen 18 ways. Look at the left panel's 3- and 4-rotation rows: answers 7–10% short, with no noise. The full run will show whether that is typical. Stretches of 1–2 rotations are declined, as they should be. White noise at up to half the signal, per 30-min point, barely moved either answer.

### Limb darkening
![limb darkening](figures/fig_limb_darkening.png)
The shape changes slightly and the fitted period doesn't. The full run repeats this on 20 stars.

### 40 d stars: a trend may be causing declines
All four rehearsal stars at 40 d with butterpy spots were declined, although the first one's rotation is easy to see by eye:

![long period](figures/fig_long_period.png)

As many spots grow and fade, the star slowly brightens or dims. That tilts the ACF, and in this star its later peaks sink below zero. I tested whether removing the trend helps on eight independent standard stars per period (`trend_check.py`):

![trend](figures/fig_trend.png)

| Period | As is | Straight line removed | Cubic removed |
|---|---|---|---|
| 15 d | 8 of 8 | 8 of 8 | 8 of 8 |
| 40 d | 4 of 8 | 6 of 8 | 8 of 8 |

**I don't fully understand the cause.** In the star plotted just above, the ACF looks good even before detrending: its peaks are positive and close to multiples of 40 d. Two quality gates still reject it (half-lag consistency and vertex tolerance, the same two in all four declined stars). Those gates may be too strict for long periods, with the trend only tipping the balance.

**Reasons for caution:**
- Only four stars changed. The last time I read a trend from eight stars, it was a fluke.
- Two of the recovered periods are 9% off.
- Detrending can also remove real long-period signal, or make noise look periodic. That must be tested on SMARTS and on stars that don't rotate before any change. Logged as P80.

### Lomb-Scargle grid
![ls grid](figures/fig_ls_grid.png)
The coarse grid usually keeps most of the true peak (median 94%) but sometimes loses most of it. Even so, the true period made the top 10 in 49 of 56 runs with the coarse grid and 51 of 56 with the fine one. So far that's a small gain.

## What to know before the full run
- **Long-period stars carry many more spots at once.** Spots appear at a fixed rate per day, as in SMARTS, but last a fixed number of rotations. The standard star has about 4 spots at once at 0.3 d, 19 at 5 d and 162 at 40 d. Comparing periods therefore also compares spot counts. I added a `spots_present` column. Half of stage D uses `synthetic.py`, where the number of spots doesn't depend on the period, which helps separate the two.
- **Spot latitudes differ from the pilots.** The pilots used butterpy's butterfly pattern, which early on gives two separate latitude bands. The standard star now has one evenly filled band. So the pilots' strong-shear result, where answers sat near the fastest spots, may not carry over.

## Changes from the plan
- Gap-free baselines are 1, 2, 3, 4, 6 and 10 rotations instead of starting at 0.5, since less than one rotation can't be tested.
- The 20 limb-darkened stars count as runs, which brings the total to 6,645.

**One slip:** my first rehearsal (about 1 min, 2 workers) overlapped another session's heavy job, against the one-heavy-job rule. I reran it after that job finished. Every number here comes from the rerun.

## Open questions for Rae
1. **Add a detrending test to the full run?** I recommend it: rerun every stage A star at 15 and 40 d with a cubic removed. That is 760 more runs, or about 5 min, and 20 independent histories per setting instead of 8.
2. **OK to start the full run?** It is your local job. Please agree a slot with the coordinator, since only one heavy job can run at a time.

## Reproduce
```bash
P=/opt/anaconda3/envs/ss_openblas/bin/python
nice -n 15 $P tools/run_noise_free.py --outdir runs/p77_rehearsal --rehearsal --n-workers 3
nice -n 15 $P reports/2026-12-14_noise-free-build/trend_check.py
nice -n 15 $P reports/2026-12-14_noise-free-build/figures.py
# full run:
nice -n 15 $P tools/run_noise_free.py --outdir runs/p77_full --n-workers 3
```
