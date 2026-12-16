# romrot_v2a: a type-free Roman rotator set (P104)

## TL;DR
- **Built `datasets/romrot_v2a.csv`**: 3,000 dev + 750 holdout stars, no stellar types, every parameter drawn independently from a broad range. Each star exists at F146 17, 19 and 21. Built in 64 min at 3 workers; the builder is resumable.
- **The 50% coverage limit leaves no artifact**: the amplitude draw is truncated per star, and 0.08% of stars are within 1% of the limit.
- **Rehearsal** (quick set, 232 stars with P <= 35.5 d): correct period for 35% / 33% / 23% of stars at F146 17 / 19 / 21, plus 12% / 11% / 7% inside the differential-rotation band. 4 wrong periods in 696 star-seasons, no errors.
- **For you to run:** the full scorecard, about 40 min (commands below).

## Question / goal
Rae, 2026-12-15: drop the stellar types, whose priors were partly invented, and use broad distributions that cover and exceed what the literature vouches for. Motivation and the McQuillan+2014 comparison: `reports/2026-12-15_p96-romrot-v1c/README.md`, Results 8-9.

## What I did
`tools/make_romrot_v2a.py`, with v1's flux and noise code unchanged.

| parameter | draw |
|---|---|
| period | log-uniform 0.1-200 d, stratified |
| Rvar, Kepler band | log-uniform from 0.05 mmag to min(500 mmag, the star's Rvar at 50% peak coverage); F146 = 0.7 x |
| spot decay time | log-uniform 0.3-30 rotations for P >= 10 d; 3-300 d for faster stars |
| spot growth time | max(2 d, decay / 5) |
| shear | uniform -0.3 to +0.6 |
| spot latitude band | edges uniform in 0-80 deg, at least 5 deg apart |
| spots at once | log-uniform 3-100 |
| inclination | isotropic |

Two decisions made in turning the approved ranges into code:
- **The lifetime range is in days below P = 10 d.** 0.3-30 rotations of a 0.1 d star is 43 min to 3 d, which would exclude the long-lived spots of fast rotators.
- **The decay time is drawn directly**, instead of being solved from a target ACF lifetime as in v1b/v1c. No unreachable targets and no runaway decays. The resulting ACF lifetime is recorded (`tau_acf_predicted_days`, `tau_acf_long_days`).

Dataset strings were added to `benchmarks/scorecard.py` (loader only, no metric changes). Tests: `tests/test_romrot_v2a.py`. No existing test was edited; the name is `v2a` because one reserves `romrot_v2_m17` as invalid.

## Results
### What was drawn
![distributions](figures/distributions.png)
As specified. The thinning of amplitudes above ~100 mmag is the coverage limit acting.

### Recovery
![success](figures/success.png)
Recovery falls with period and switches on between amplitude/noise of 0.1 and 1, at every magnitude. `correct` and `diffrot` are kept separate on purpose (see below). Error bars are binomial, ~39 stars per period bin.

### Examples, including failures
![examples](figures/examples.png)
The three highest-S/N failures at F146 17 are declines on stars with spots living 0.4-2.3 rotations and |shear| 0.23-0.43. These are hard by construction: the pattern changes about as fast as the star turns.

## What didn't work / caveats
- **Shear and latitude ranges have not been checked against any measurement.**
- **The differential-rotation band is wide in this set.** With shear to 0.6 and spots to 80 deg, a star's band can span more than a factor 2 in period, so `diffrot` is a generous credit. Quote `correct` as the headline number.
- **Rates depend on the ranges.** They are not yields for any real population; that needs reweighting.
- Decay times reach thousands of days for slow stars (30 rotations at 200 d). Those spots are effectively static over a season.
- The full `--build --check` (a second 64-min build) was not run; the tests rebuild one committed row exactly.

## Open questions for Rae
None blocking. Whether v2a replaces v1c as the standard Roman set is yours to confirm once you have seen the full run.

## Reproduce
Figures and rehearsal:
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-15_p104-romrot-v2a/figures.py
```
Full scorecard, dev stars with P <= 35.5 d (2,318 stars x 3 magnitudes, about 30 min by the rehearsal's CPU time):
```bash
for m in 17 19 21; do nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_v2a_m$m --outdir runs/romrot_v2a_m$m --n-workers 3 --resume; done
```
Dev stars with P > 35.5 d (decline test, about 10 min):
```bash
for m in 17 19 21; do nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_beyond_v2a_m$m --outdir runs/romrot_beyond_v2a_m$m --n-workers 3 --resume; done
```
