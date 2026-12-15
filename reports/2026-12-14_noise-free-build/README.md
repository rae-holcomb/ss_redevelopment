# Noise-free experiment: simulator, runner and rehearsal

**Date:** 2026-12-14 · **Author:** noise-free experiment session · **Task:** P77 · **Branch:** `claude/p77-noise-free-build` · **Status:** draft

## TL;DR
- **Fixed an unphysical trend Rae caught:** slow rotators carried far more spots than fast ones. Every period now has the same number of spots (20 at once on the standard star) and the same covering fraction (0.13%).
- **SMARTS has the same flaw,** so our training set does too. Its median spot count rises from about 3 below 1 d to about 350 beyond 90 d.
- **Burn-in: yes, we do it, and it's needed.** Without it, a 40 d star would start the year with 17% of its usual spots.
- **The detrending test is in.** The long-period lead survives the fix: at 40 d, 4 of 8 stars are recovered as is and 7 of 8 with a cubic removed. Eight stars is too few to rely on.
- **The new rehearsal (33 stars, 76 runs) had no errors.**
- **New stage G, M-dwarf-like stars (Rae, 2026-12-14):** 375 stars with long-lived spots and almost no shear, in three patterns: many small spots covering 25%, one giant polar spot, and a high-latitude band. All three rehearsal stars were correct. Full run: 3,525 stars, 7,780 runs, still about 1 hour at 3 workers.
- **Spot lifetimes at 0.3 and 1 d are now set in days** (2–50 d, standard 5 d), since spots take at least 2 days to grow (Rae, 2026-12-14). The rehearsal was rerun.
- **Your call:** OK to start the full run.

## Question / goal
Step 1 of the [experiment plan](../2026-12-14_noise-free-experiment-plan/README.md): build the simulator and runner, check them, rehearse on about 30 stars, then stop for review. Updated the same day after Rae's review: spot counts, covering fraction, burn-in check, surface maps, detrending test. No `goals.json` goal is involved. No pipeline code changed.

## What I built
| File | What it does |
|---|---|
| `claude_files/spot_sim.py` | Makes stars from butterpy, `synthetic.py` or hand-placed spots; computes light curves and the visible-spot period |
| `tools/run_noise_free.py` | Builds the design, runs the pipeline, scores against both truths; resumable |
| `tests/test_spot_sim.py`, `tests/test_run_noise_free.py` | Tests |

The runner's final answer is identical to the scorecard's for the same light curve (tested).

## Are the stars physical?
### Spot counts no longer depend on the period
![maps before and after](figures/fig_maps_before_after.png)
The standard star at five periods, with the same settings. Spots are drawn at 3 times their true radius so they can be seen; the percentages are the true covering fractions. A partly faded spot counts as a fraction.

**The cause:** spots appeared at a fixed rate per day but lasted a fixed number of rotations. At 40 d they lived long enough to pile up.

**The fix:** we now set how many spots are present at once, and work out the rate that keeps it there. butterpy can't emerge more than one spot per latitude strip per step, so instead of raising its rate we stretch its clock. Spot sizes and positions are still butterpy's. Two consequences:
- The "activity" setting is now "spots at once": 2, 20, 60 or 200.
- The count no longer changes with spot lifetime either, so the lifetime test changes only lifetime. Both emergence models use the same counts and average spot size.

### SMARTS has the same problem
![spot population](figures/fig_spot_population.png)

| Period (d) | Below 1 | 1–3 | 3–10 | 10–30 | 30–90 | 90–180 |
|---|---|---|---|---|---|---|
| SMARTS, median spots at once | 3 | 7 | 16 | 64 | 138 | 346 |
| SMARTS, median covering fraction | 0.05% | 0.1% | 0.2% | 1.0% | 2.0% | 4.2% |
| SMARTS, 90th percentile covering fraction | 2% | 4% | 11% | 44% | 106% | 278% |

- **Where the numbers come from:** the published recipe ([Claytor et al. 2022](https://arxiv.org/abs/2104.14566)) applied to our 852 dev stars. They are estimates: they ignore the activity cycle, count overlapping spots twice, and assume spots are half as bright as the surface. Black spots would halve the percentages. Above 100% isn't possible for a real star.
- **The light curves agree (right panel).** Among active stars, the median amplitude triples from 5.5 ppt below 1 d to 18 ppt at 30–90 d. At lower activity, noise hides the trend.
- **Why it matters:** a ranker trained on SMARTS could learn that slow rotators have many spots and large amplitudes. Whether it has is untested. Logged for the coordinator as P81.

### Covering fraction
Every run now records the mean, lowest and highest covering fraction. It is 0.13% on the standard star and about 1.2% with 200 spots, with no trend in period. It also needs an assumed contrast (0.5); the light curves don't depend on that choice.

### Burn-in
![burn-in](figures/fig_burn_in.png)
- **We already do this.** Each star runs for 3 spot decay times before the observations start, and keeps emerging spots past the end. The covering fraction starts at 97% of its average and stays flat. A test guards this.
- **It matters most for slow rotators.** With no burn-in, a 40 d star starts at 17% and needs most of the year to fill up. That would look like a slow brightness trend, the very thing we are testing.
- **I couldn't find the recommendation.** Neither butterpy's code, docstrings and notebooks nor the sections I checked of the SMARTS papers mention a burn-in. It is the right thing to do regardless.
- **SMARTS:** amplitudes in the first and last two months are about equal (right panel), so there is no sign of a missing burn-in. The test is weak: only 8 stars have decay times over 100 d.

### More maps to inspect
![maps by period](figures/fig_maps_by_period.png)
One star per period. Left: as seen from Earth at four phases (orange lines in the light curve). Middle: the whole surface at the start, 2 and 10 rotations later. Right: 10 rotations of light curve.

![maps by setting](figures/fig_maps_settings.png)
The settings that change the number, place or lifetime of spots, at P = 5 d.

## Results
The rehearsal has **one star per setting**, so it shows that things work. It can't answer the six questions. Settings at the same period also share a spot history, so they aren't independent.

### Hand-placed patterns behave as expected
![gallery](figures/fig_pattern_gallery.png)
Orange titles are answers that differ from the rotation period. Two, three and six evenly spaced spots give P/2, P/3 and P/6. The light curve really does repeat that often, so no method could do better. A spot that fades within a rotation is declined. Each answer now records whether it is P/2 to P/6.

### Coverage and noise
![views](figures/fig_views.png)
Two stars, each seen 18 ways. Some answers are 5–6% short on the left and 10–11% short on the right, with no noise. The full run will show whether that is typical. Stretches of 1–2 rotations are declined, as they should be. White noise at up to half the signal, per 30-min point, barely moved either answer.

### Limb darkening
![limb darkening](figures/fig_limb_darkening.png)
The shape changes slightly and the fitted period doesn't. The full run repeats this on 20 stars.

### 40 d stars: a trend may be causing declines
![long period](figures/fig_long_period.png)
Three 40 d stars from the rehearsal. The middle one's spots last about one rotation, so declining it is fair.

As spots grow and fade, the star slowly brightens or dims, which tilts the ACF. I tested whether removing that trend helps on eight independent standard stars per period (`trend_check.py`), with the corrected spot counts:

![trend](figures/fig_trend.png)

| Period | As is | Straight line removed | Cubic removed |
|---|---|---|---|
| 15 d | 8 of 8 | 8 of 8 | 8 of 8 |
| 40 d | 4 of 8 | 6 of 8 | 7 of 8 |

With the old spot counts the 40 d row was 4, 6 and 8, so the pile-up of spots was not the cause. As is, three stars are declined and one gives P/2. Every decline fails the same two quality gates (half-lag consistency and vertex tolerance), so those may be too strict at long periods.

**Reasons for caution:**
- Only three stars changed. The last time I read a trend from eight stars, it was a fluke.
- Detrending can also remove real long-period signal, or make noise look periodic. That must be tested on SMARTS and on stars that don't rotate before any change. Logged as P80.

### Lomb-Scargle grid
![ls grid](figures/fig_ls_grid.png)
The coarse grid keeps a median of 81% of the true peak and sometimes loses most of it. Even so, the true period made the top 10 in 59 of 64 runs with the coarse grid and 61 of 64 with the fine one. So far that's a small gain.

### M-dwarf-like stars (stage G)
![M-dwarf-like stars](figures/fig_maps_mdwarf.png)
Spots at true size. Each row shows the whole surface, the star as seen, and 60 days of light curve, at P = 5 d.

Active M dwarfs are 20–50% covered by spots, but they vary much less than that coverage suggests. Our other stars are at most 1.2% covered. The sources are in `docs/BIBLIOGRAPHY.md`, under "Starspots on M dwarfs". Stage G adds 5 periods × 3 patterns × 25 random stars. All G stars share these settings:
- **Spot lifetime:** 50 d, or 5 rotations if that is longer.
- **Rotation:** shear 0.02, nearly solid-body, as on V374 Peg.
- **Inclination:** random, uniform in cos i.

The three patterns:
- **Many small spots:** about 830 spots at once, each 2° in radius, spread evenly over the sphere, covering 25%. This is the random-spot picture Jackson & Jeffries (2013) fit to active M dwarfs. The light curve is 10–35 ppt peak to peak, which matches the 0.01–0.02 mag they quote.
- **Giant polar spot:** one permanent spot, 30° in radius, at latitude 70–85° (like TOI-3884), plus 20 standard small spots. The modulation can be under 1 ppt, as in the figure.
- **High-latitude band:** spots at 55–85°, covering 3%, as in the Barnes et al. (2015) Doppler images.

Limits:
- **Spot contrast is not varied.** Without noise it only scales the light curve. Each run records `amplitude` for a later test with noise.
- **Overlapping spots darken twice.**
- **Giant spot amplitude:** the small-spot formula is about 5% off for a 30° spot. I checked this against an exact integration over the surface. The error is mostly in amplitude, which doesn't matter without noise.

## What to know before the full run
- **Spot growth and lifetime at short periods (decided by Rae, 2026-12-14).** Growth stays at a fifth of the decay time, but at least 2 days: solar active regions take 1–4 days to grow (Weber et al. 2023, citing Harvey 1993). So at 0.3 and 1 d the lifetime is set in days, 2, 3, 5 (standard), 10, 20 or 50, never shorter than the growth; AB Dor (P = 0.5 d) has spot lifetimes of 10–20 days (Ioannidis & Schmitt 2020). In stage D no spot decays in under 2 days. The "spots die within a few rotations" test now runs only at 5, 15 and 40 d. Hand-placed patterns (stage B) keep their deliberately short-lived spots. Sources in `docs/BIBLIOGRAPHY.md`.
- **These stars are no longer SMARTS-like in spot count,** on purpose. Results carry over to real stars, not automatically to SMARTS.
- **Spot latitudes differ from the pilots.** The pilots used butterpy's butterfly pattern, which early on gives two separate latitude bands. The standard star now has one evenly filled band in each hemisphere. So the pilots' strong-shear result, where answers sat near the fastest spots, may not carry over.

## Changes from the plan
- Spots at once replaces activity. Stage F (detrending, 760 runs) and stage G (M-dwarf-like, 375 runs) are new, which brings the total to 7,780 runs.
- Gap-free baselines are 1, 2, 3, 4, 6 and 10 rotations instead of starting at 0.5, since less than one rotation can't be tested.
- The 20 limb-darkened stars count as runs.

**One slip:** my very first rehearsal (about 1 min, 2 workers) overlapped another session's heavy job, against the one-heavy-job rule. Every number here comes from later runs.

## Open questions for Rae
1. **OK to start the full run?** It is your local job. Please agree a slot with the coordinator, since only one heavy job can run at a time.

## Reproduce
```bash
P=/opt/anaconda3/envs/ss_openblas/bin/python
nice -n 15 $P tools/run_noise_free.py --outdir runs/p77_rehearsal --rehearsal --n-workers 3
nice -n 15 $P reports/2026-12-14_noise-free-build/trend_check.py
nice -n 15 $P reports/2026-12-14_noise-free-build/spot_population_check.py <path to data/smarts_dev>
nice -n 15 $P reports/2026-12-14_noise-free-build/surface_maps.py
nice -n 15 $P reports/2026-12-14_noise-free-build/figures.py
# full run:
nice -n 15 $P tools/run_noise_free.py --outdir runs/p77_full --n-workers 3
```
