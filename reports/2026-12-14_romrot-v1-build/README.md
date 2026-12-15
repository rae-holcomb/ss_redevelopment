# The Roman rotator development set `romrot_v1`: physical spots, star table and rehearsal (P34)

**Date:** 2026-12-14 · **Author:** romrot_v1 build session · **Branch:** `claude/p34-romrot-v1-4ceada` · **Status:** draft

## TL;DR
- **Built:** `datasets/romrot_v1.csv` (3,375 stars, the same seeds and cells as v0) on butterpy spots, plus dataset strings `romrot[_quick|_beyond]_v1_m<17|19|21>`. v0 is untouched.
- **Fixes from the noise-free experiment are in:** about 19 spots present at every period, growth time ≥ 2 d, and lifetimes in days for fast rotators.
- **Rehearsal (150 star-seasons, 0 errors):** correct or diffrot for 17, 14 and 5 of 50 at F146 17, 19 and 21 (v0: 22, 16, 7). The losses are mostly giants and M dwarfs with short-lived spots.
- **Deviation:** amplitude is scaled to hit the target Rvar in the season itself. Scaling on a long run left a period trend.
- **Full run:** about 25 min at 3 workers, for Rae.
- **Your calls:** the lifetime priors and the amplitude scaling.

## Question / goal
P34 in `docs/TASKS_PROPOSED.md`, step 2 of the roadmap in `docs/TASKS.md`: rebuild the Roman rotator set on the noise-free experiment's
spot simulator (`claude_files/spot_sim.py`, P77), keeping v0's table, noise, blending and scorecard machinery. No goal in
`benchmarks/goals.json` applies.

## What I did
- **Generator** `tools/make_romrot_v1.py`; it reuses v0's priors, noise, blending and cells from `tools/make_roman_rotators.py`.
  - **Paired with v0:** each v1 star has the seed of a v0 star, and with it the same period, shear, latitudes, target Rvar, noise scatter and neighbours. New draws (inclination, lifetime floor) use their own random stream, so the two sets compare star by star.
  - **Spots:** `spot_sim.butterpy_spots`, no butterfly, `SPOTS_AT_ONCE` = 20, latitudes filled between MINLAT and MAXLAT, inclination isotropic (cos i uniform).
  - **Lifetime:** decay time = max(τ_rot × P, floor). τ_rot comes from v0's per-type prior in rotations. The floor is per star, log-uniform in 3–20 d.
    - Where τ_rot × P is under 2 d, the floor always wins: those spots get lifetimes in days.
    - Growth = max(2 d, decay / 5).
    - `lifetime_set_in` records which rule won.
  - **Amplitude:** the spot areas are scaled by `area_scale` until the noise-free season's Rvar equals the star's target (v0's Kepler-band prior × 0.7). The number of spots never changes.
  - **Diagnostics, never scored:** one long noise-free run of the same spots (≥ 200 rotations and ≥ 10 lifetimes) gives
    - `p_best_achievable` (its ACF period), `rvar_long_mmag`;
    - `p_season_noisefree` (ACF of the season without noise);
    - P77's visible-spot period `p_visible` (with `_lo`, `_hi`);
    - `spots_present`, `covering_peak`, `n_spots_season`.
- **Table:** `python tools/make_romrot_v1.py --build` (18 min at 3 workers). `--check` rebuilds it byte for byte (18 min; passed after the rounding fix under "What didn't work").
- **Scorecard** (`benchmarks/scorecard.py`): the romrot regex now accepts `v1`, and tasks carry their version. No metric changed.
  - `romrot_v1_m<k>`: 2,300 reachable dev stars.
  - `romrot_quick_v1_m<k>`: 460 stars.
  - `romrot_beyond_v1_m<k>`: 400 stars.
- **Rehearsal:** `rehearsal.py`, the same 150 star-seasons as v0's, under `nice -n 15` at 3 workers.
- **`spot_sim.py`:** docstring only. Its own stars stay diagnosis-only; it is now also this set's generator.
- **Tests:** `tests/test_romrot_v1.py`, 10 tests, 4.4 s.
  - Light curves are bit-reproducible from the table.
  - The three magnitudes share the same spots.
  - The holdout is never selected.
  - The rebuild matches the table, and `--check` behaves.
  - Growth ≥ 2 d, and the lifetime rule holds.
  - No amplitude or spot-count trend with period.
  - One star is scored end to end.

## Results

### The light curves look right
![examples](figures/examples.png)
Each row is one star at three magnitudes; black is the diluted noise-free signal. The spots evolve visibly within a season
(top: K, 25.5 d, spots decaying over 195 d; bottom: active, 1.4 d, 11 d), unlike a fixed sinusoid.

### Lifetime, spot count and amplitude against period
![lifetime and amplitude](figures/lifetime_amplitude.png)

**Top row.**
- Left: no star's decay time is below 3.1 d. The crosses mark lifetimes set by the days floor, all at P ≤ 12.3 d.
- Middle: in rotations, fast rotators' spots live 10–150 rotations. That is the AB Dor-like behaviour the brief asked for.
- Right: the effective number of spots present stays near 19 at every period. That is P81's artefact gone.

**Bottom row.**
- Left: the season's Rvar.
- Middle: how much larger a long baseline's Rvar would be.
- Right: the spot-area scale.

| type | stars (reachable dev) | slope of target Rvar vs log P | median long-run / season Rvar | spots present (median) | slope of spots present | lifetime set in days |
|---|---|---|---|---|---|---|
| F | 400 | 0.045 | see bins below | 19.0 | 0.003 | 33% |
| G | 300 | 0.007 | | 18.6 | 0.004 | 1% |
| K | 300 | 0.111 | | 19.0 | 0.015 | 0% |
| M | 500 | −0.011 | | 19.1 | 0.000 | 21% |
| active | 400 | −0.014 | | 18.9 | 0.001 | 30% |
| giant | 400 | 0.000 | | 18.8 | 0.004 | 23% |

- **Slopes** are dex per dex of P. The target never sees P: K's 0.111 is about 2.7 standard errors from zero, from v0's draws. The test allows 4.
- **The long run's Rvar exceeds the season's for slow stars:** median ratio 1.00 at 0.1–1 d, 1.07 at 1–3 d, 1.18 at 3–10 d, 1.35 at 10–23 d and 1.44 at 23–35.5 d.
- **Covering fraction** at the season's peak (median): 0.1% F, 0.2% G, 0.4% K, 1.0% M, 2.3% active, **22% giants**. The giants' 100-mmag amplitudes need large spots, and the formula treats spots as small.

### Achievable-period diagnostics (never scored)
![achievable](figures/achievable.png)
Left: a long run of the same spots misses P_eq by more than 10% for 4.0% of reachable stars. It is outside the success
window for 1.3% (30 stars: 12 giants, 8 F, 7 K, 3 G, median P 18 d, typical shear). These are mostly types with short lifetimes in rotations. Middle: the star's own season, noise-free,
misses by more than 10% for 9.5%, outside the window for 6.3%. The F stars at 20–30 d, with lifetimes of 1–4 rotations,
drift by up to 40%. Right: the visible-spot period never leaves the window (0%), and misses P_eq by > 10% for 4.9%.

| diagnostic | stars with a value | off P_eq by > 10% | outside the success window | no peak |
|---|---|---|---|---|
| p_best_achievable | 2,274 | 4.0% | 1.3% | 26 |
| p_season_noisefree | 2,225 | 9.5% | 6.3% | 75 |
| p_visible | 2,300 | 4.9% | 0.0% | 0 |

v0's corresponding numbers were 6.7% / 0% and 14% / 9.2%.

### Rehearsal outcomes
![rehearsal](figures/rehearsal.png)

| F146 | correct | diffrot | half | wrong | declined |
|---|---|---|---|---|---|
| 17 | 16 | 1 | 0 | 0 | 33 |
| 19 | 13 | 1 | 0 | 1 | 35 |
| 21 | 4 | 1 | 0 | 0 | 45 |

- **Success needs signal well above the noise.** Below the red line (Rvar/σ = 0.7), 2 of 75 star-seasons are correct and 72 declined. Above it, 34 of 75 succeed.
- **Strong giants are declined at any period.** Their lifetimes are 1–5 rotations.
- **Speed:** 0.47 s per star-season including generation (v0: 0.37 s). Generating one light curve takes 0.12 s on average (0.06–0.23 s over 27 stars, one per cell), so regenerating inside the scorecard costs about 25% more and needs no design change.

### Failures, with their ACFs
![failures](figures/failures.png)
- **Top: a giant at 2.73 d with spots that decay in 3.7 rotations, declined at Rvar/σ = 108.** The noisy and noise-free ACFs coincide. The first peak is at P_eq, then the ACF falls away as the spots change. This is P77's decline mode: the half-lag and peak-position checks fail, and noise plays no part.
- **Middle: an M dwarf at 2.78 d (8.4 rotations), declined.** The peaks sit at P_eq but on a slow trend from long-lived spots that rise and fade. It fails the same checks plus the peak-height check.
- **Bottom: the one wrong answer.** A G dwarf at 45 d, beyond reach and below the noise, answered with 0.08 d from a flat ACF. This is the same failure as in v0.

### v0 vs v1 on the same stars
![v0 vs v1](figures/v0_v1.png)

| outcome | v0 F146 17 | v1 17 | v0 19 | v1 19 | v0 21 | v1 21 |
|---|---|---|---|---|---|---|
| correct | 21 | 16 | 15 | 13 | 6 | 4 |
| diffrot | 1 | 1 | 1 | 1 | 1 | 1 |
| half | 1 | 0 | 1 | 0 | 1 | 0 |
| wrong | 0 | 0 | 1 | 1 | 0 | 0 |
| declined | 27 | 33 | 32 | 35 | 42 | 45 |

- **Star by star:** 29 succeed in both, 16 only in v0 and 7 only in v1, and 98 in neither.
  - v0-only: 8 giants, 6 M dwarfs, 1 G, 1 K.
  - v1-only: 4 active stars, 2 M dwarfs, 1 K.
- **Same nominal lifetime, different result.** 13 of the 16 v0-only star-seasons have the same lifetime in rotations in both versions. So, at the same nominal lifetime, physical spots weaken the ACF more than the GP did. v0's τ set the coherence of a quasi-periodic kernel; v1's sets how fast each spot's area fades. These are different quantities (first open question).
- **Half-period answers are gone.** v0's three P/2 answers all came from one star with two GP bands; v1 has none.

## What didn't work
- **Scaling the amplitude on a long run** (first build). The season's Rvar then fell below the target as P grew: the median season / long-run ratio was 1.00 at 0.1–1 d and 0.69 at 23–35.5 d (`data/longrun_scaling_trial.csv`). That is an amplitude–period trend within every type, so I scaled on the season instead and rebuilt.
- **Storing diagnostics at full precision.** The first `--check` said DIFFERS. A row-by-row rebuild of 92 rows found one value off: `p_best_achievable` 31.517165496597944 vs …91. Numpy's float reductions depend on memory alignment, as in T14. Every drawn parameter and every `area_scale` matched. Columns computed from light curves are now stored to 10 significant digits (`STORE_DIGITS`), and the committed table was rounded the same way. Light curves were never affected, since they use the stored values.
- **Per-type lifetimes in days from Giles et al. (2017).** Only Sec. 2–3.1 and part of 4.2 were readable here (the PDF could not be rendered). They give no per-type values, only that F stars above ~6200 K have decay times under 100 d, up to a third of cooler stars'. I kept v0's per-type priors in rotations, which already cite Giles, and added the floor in days.

## Limits
- **Spot geometry:** small-spot formula, no limb darkening, overlapping spots darken twice. At the giants' 22% coverage this is a stretch.
- **No Roman systematics.** Cells are equally filled. The three magnitudes share stars. As in v0, overall rates are not forecasts.
- **Spot latitudes fill a band evenly** in both hemispheres. There is no butterfly pattern and no polar spots.

## Open questions for Rae
1. **Lifetime priors.** I kept v0's per-type τ in rotations (F 1–4, G 2–8, K 3–12, M 5–20, active 2–20, giants 1–5) as the decay time of spot area, with a 3–20 d floor. Giles' τ is an ACF e-folding time, closer to v0's GP than to our spot decay. So the same numbers make v1's spots evolve faster than intended, which may be why giants and M dwarfs lose most (see "v0 vs v1"). Options:
   - (a) keep them;
   - (b) convert from ACF e-folding to spot decay with a calibration run on the spot simulator (measure the ACF decay of simulated stars against their decay time);
   - (c) read Giles Figs. 5 and 8 and Basri+2022 in full and set priors in days per type.

   I'd do (b) before the full scorecard.
2. **Amplitude scaling.** The season's Rvar is set equal to the Kepler-band target × 0.7 (my deviation, see above). The alternative keeps a long-run amplitude and lets slow stars' seasons come out 30–45% smaller. That is realistic for a single 71-d window, but it is an amplitude–period trend. Is the season version right?
3. **Giants' spots cover 22%.** Lower the giant Rvar prior, or accept large spots under the small-spot formula?
4. **The days floor** (3–20 d, log-uniform) is my choice from GJ 65, Speedy Mic and AB Dor.

## Reproduce
From the repo root. No drive needed. Don't run these alongside another heavy job.

Rae's full scorecard runs, about 25 min in all at 3 workers. All five are resumable.
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_v1_m17 --outdir runs/romrot_v1_m17 --n-workers 3 --resume
```
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_v1_m19 --outdir runs/romrot_v1_m19 --n-workers 3 --resume
```
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_v1_m21 --outdir runs/romrot_v1_m21 --n-workers 3 --resume
```
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_beyond_v1_m17 --outdir runs/romrot_beyond_v1_m17 --n-workers 3 --resume
```
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_beyond_v1_m19 --outdir runs/romrot_beyond_v1_m19 --n-workers 3 --resume
```
Table check (18 min), rehearsal (27 s), figures and the notebook:
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python tools/make_romrot_v1.py --build --check --n-workers 3
```
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-14_romrot-v1-build/rehearsal.py
```
```bash
/opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-14_romrot-v1-build/figlib.py
```
```bash
/opt/anaconda3/envs/ss_openblas/bin/python tools/run_notebook.py reports/2026-12-14_romrot-v1-build/notebook.ipynb
```

## Citations
All are in `docs/BIBLIOGRAPHY.md`, each with a P34 `romrot_v1` "Used for" line added in this commit.
- Barnes, J. R. et al. 2017, MNRAS 471, 811: the 3-d lower end of the lifetime floor.
- Basri, G. et al. 2022, ApJ 924, 31: lifetimes have a floor in days.
- Claytor, Lucas & Llama 2021, butterpy: the spots.
- Giles, Collier Cameron & Haywood 2017, MNRAS 472, 1618, arXiv:1707.08583: per-type lifetimes; read depth upgraded.
- Ioannidis & Schmitt 2020, A&A 644, A26: the 20-d upper end of the floor.
- Norton, A. A. et al. 2017, ApJ 842, 3, and Weber, M. A. et al. 2023, SSRv 219, 63: growth of at least 2 d.
- Penny, M. T. et al. 2019, ApJS 241, 3: blending, and Wilson, R. F. et al. 2023, ApJS 269, 5: the noise floor (both unchanged from v0).
- Wolter, Schmitt & van Wyk 2005, A&A 435, 261: the lifetime floor.
