# The Roman rotator development set `romrot_v0`: generator, star table and rehearsal (P34)

**Date:** 2026-12-14 · **Author:** coordinator #4 · **Branch:** `claude/p34-romrot-v0` · **Status:** draft, **on hold** (Rae, 2026-12-14: rebuild after the spot-lifetime fixes from the noise-free experiment)

## TL;DR
- **On hold (Rae, 2026-12-14): don't use this set yet.** It will be rebuilt after the noise-free spot fixes (P81): its spot lifetimes are in rotations, so the fastest stars' spots live only hours.
- **Built:** the generator, the star table (`datasets/romrot_v0.csv`: 3,375 stars, 2,700 dev + 675 holdout) and scorecard support. Light curves are regenerated from the table, so nothing large is stored.
- **Rehearsal (150 star-seasons):** no errors. Correct or diffrot: 22, 16 and 7 of 50 at F146 17, 19 and 21. One wrong, three half-period answers (one star), the rest declined. A plumbing check, not a rate.
- **Full run, after the rebuild:** about 20 min at 3 workers.
- **Expect many declines.** Only 70% / 57% / 30% of reachable stars have Rvar/σ above 0.7 at 17 / 19 / 21.
- **About 9% of reachable stars can't score correct:** even without noise, their own season's period falls outside the success window.

## Question / goal
P34 in `docs/TASKS_PROPOSED.md`, step 2 of the roadmap. Build the set designed in `reports/2026-11-13_p34-roman-rotators/` with Rae's later decisions. No goal IDs apply: `goals.json` has no Roman rotator goal.

## What I did
- **Generator** (`tools/make_roman_rotators.py`): 27 type × period cells, 100 dev + 25 holdout stars each. Every star is one spot signal seen at F146 17, 19 and 21: same spots and neighbours, different noise. celerite2 0.3.2 was already installed.
- **Noise:** WG6 improved σ with 0.9 mmag added in quadrature, which gives Wilson+2023's 1.3 ppt floor.
- **Blending (my choice of model):** Penny+2019 star counts, their 3×3-pixel aperture, and a random number of neighbours per star. The star's share of the light scales its rotation signal down.
- **Diagnostic periods, never scored:** `p_best_achievable` from a long noise-free draw (Rae's request), and `p_season_noisefree` from the star's own season without noise (my addition).
- **Holdout:** its own seed range, and no dataset string selects it.
- **Scorecard:** new dataset strings only; no metric, goal or existing manifest changed.
  - `romrot_v0_m<17|19|21>`: 2,300 dev stars with P_eq ≤ 35.5 d.
  - `romrot_quick_v0_m<k>`: the first 20 stars per cell (460).
  - `romrot_beyond_v0_m<k>`: 400 stars with P_eq > 35.5 d, a decline test.
- **Rehearsal:** `rehearsal.py`, 50 dev stars at three magnitudes.

## Results

### The light curves look right
![examples](figures/examples.png)

Each row is one star at three magnitudes. The black true signal is the same shape across a row, shrinks where neighbours add light (bottom right: 53% own light), and sinks into the noise by magnitude 21 for the quieter stars.

### Noise and blending
![noise and blending](figures/noise_blend.png)

Right panel: half the stars at magnitude 21 keep at least 93% of their signal, and 16-17% lose more than half of it. At 17 and 19 blending hardly matters. Middle panel: Wilson+2023 count about 1.5-2 times more stars at 19-23 mag, but say their catalogue overpredicts (77% too many at I = 14-24), so I used Penny.

Penny+2019 find most simulated microlensing sources have a share below 0.5, with source numbers rising toward faint magnitudes. Here that share of stars is 16% at 21 mag, 40% at 23, 52% at 24 and 64% at 25. The two are compatible, but this is not a precise check.

### Most old dwarfs are at or below the noise
![signal strength](figures/signal_strength.png)

F and G dwarfs sit mostly below the dashed line at every magnitude. Share of dev stars above 0.7:

| type | F146 17 | 19 | 21 |
|---|---|---|---|
| F | 0.11 | 0.03 | 0.00 |
| G | 0.39 | 0.14 | 0.00 |
| K | 0.68 | 0.40 | 0.02 |
| M | 0.90 | 0.69 | 0.16 |
| active | 1.00 | 0.96 | 0.50 |
| giant | 1.00 | 1.00 | 0.97 |

0.7 is a rough guide: in the rehearsal, 4 of 75 runs below it were still correct (lowest 0.54), and 31 of 75 above it were declined.

### Some stars can't be scored correct in one season
![achievable periods](figures/achievable.png)

Left: a long noise-free draw misses P_eq by more than 10% for 6.7% of reachable stars, always inside the differential-rotation window, so scoring accepts it. Right: in the star's own 71 d, noise-free, 14% miss by more than 10% and 9.2% also miss the window. The scatter grows above ~10 d, where few rotations fit in a season. 43 more stars show no peak below 35.5 d.

### Rehearsal outcomes
![rehearsal](figures/rehearsal.png)

Correct answers need both a strong signal and several rotations; strong giants above ~15 d are often declined.

![failures](figures/failures.png)

- **Top (half):** the spots sit at 2.2-2.4 d, and the answer is half of that. The true ACF peak is clearly the taller one, so this is a choice error, not a missing signal. It happens at all three magnitudes.
- **Middle (wrong):** a 45 d star, beyond reach, answered with 0.08 d from a flat, noisy ACF. The prototype saw the same kind of false short period.
- **Bottom (declined):** a strong 25 d signal with under three cycles.

## What didn't work
- **First blending version:** Wilson's counts divided by their 1.77 overcount, plus Penny at 25 mag. It mixed two papers and applied an I-band correction to F146. Replaced by Penny's table alone; rehearsal outcome counts did not change.

## Limits
- `pop_weight` is left out until Zach's population arrives.
- The GP has no spot geometry or limb darkening, and there are no Roman systematics, so results will be optimistic.
- σ is the WG6 curve, extrapolated at 21 mag. Blending changes the signal only, not σ.
- The neighbour model ignores light from stars centred outside the aperture, and uses one star density for all fields.
- Two cells are narrow because the type ranges end inside them: F at 23-25 d and active at 10-12 d.
- Cells are equally filled. Overall rates on this set are not forecasts for Roman.
- All three magnitudes share the same stars, so they are not independent samples.

## Open questions for Rae
1. **Is the blending model good enough for development?** It is the one new physical assumption (figure "Noise and blending"). I think so.
2. **After your full run, should those scorecards become the committed Roman baseline?** I'd suggest yes, with magnitude 19 as the main one.

## Reproduce
After merging, from the repo root. No drive needed. All five are resumable (`--resume`). Don't run them alongside another heavy job.
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_v0_m17 --outdir runs/romrot_v0_m17 --n-workers 3 --resume
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_v0_m19 --outdir runs/romrot_v0_m19 --n-workers 3 --resume
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_v0_m21 --outdir runs/romrot_v0_m21 --n-workers 3 --resume
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_beyond_v0_m17 --outdir runs/romrot_beyond_v0_m17 --n-workers 3 --resume
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_beyond_v0_m19 --outdir runs/romrot_beyond_v0_m19 --n-workers 3 --resume
```
Table (5 min), rehearsal (25 s) and figures:
```bash
/opt/anaconda3/envs/ss_openblas/bin/python tools/make_roman_rotators.py --build-v0 --check
/opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-14_romrot-v0-build/rehearsal.py
/opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-14_romrot-v0-build/figlib.py
```

## Citations
All are in `docs/BIBLIOGRAPHY.md`.
- Penny, M. T. et al. 2019, ApJS 241, 3, arXiv:1808.02490 (Table 2 star counts; 3×3-pixel aperture; f_s).
- Wilson, R. F. et al. 2023, arXiv:2305.16204 (1.3 ppt floor; Table 1 star counts and their overprediction).
