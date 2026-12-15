# Calibrating romrot spot lifetimes to Giles' ACF e-folding time, and `romrot_v1b` (P85)

**Date:** 2026-12-15 · **Author:** P85 session · **Branch:** `claude/p85-romrot-lifetimes-e3d181` · **Status:** draft

## TL;DR
- **Mapping (837 noise-free stars):** Giles' ACF e-folding time τ_ACF depends only on decay/P and growth/P, plus shear. A decay of 1 rotation gives τ_ACF ≈ 0.6 rotations, 3 gives ≈ 3 and 10 gives ≈ 19.
- **Predicted without simulating** to 0.03 dex (scatter 0.1). Spot count (3–100) does not change τ_ACF.
- **The premise was mostly wrong:** v1's realised τ_ACF was 0.15 dex *longer* than its priors, not shorter. Only F stars and giants were 0.1 dex short.
- **Built `romrot_v1b`:** realised/target τ_ACF is +0.02 to +0.05 dex. Spot counts are per star, log-uniform in 3–100 (Rae's decision).
- **Rehearsal:** 15/13/5 of 50 succeed at F146 17/19/21 (v1: 17/14/5). Stars with 3–10 spots succeed 2 of 17 times when bright.
- **Your calls:** giants' spot coverage (70% at the 90th percentile); priors in days or rotations; **spot count: I recommend no** (fixed ~20).

## Question / goal
P85 in `docs/TASKS_PROPOSED.md` (from P34 v1's open question 1, approved by Rae 2026-12-15). Giles et al. (2017) lifetimes, behind v0's and v1's per-type priors, are e-folding times of the ACF envelope. v1 used the same numbers as each spot's area decay time. The task: measure the mapping, invert it, rebuild as `romrot_v1b`, and rehearse.

Mid-task, the coordinator relayed Rae's decision (2026-12-15) to let spots-at-once vary per star over 3–100, independent of period. It is in v1b. No goal in `benchmarks/goals.json` applies, and no scorecard was run beyond the 150-star-season rehearsal.

## What I did
- **Giles' estimator.** `spot_sim.acf_efold_time` fits Giles' Eq. 2, exp(−t/τ)(A cos 2πt/P + B cos 4πt/P + y0), to the ACF up to a lag of 2.5 P (their Sec. 3.2).
  - It uses least squares instead of their MCMC, starts τ at their Eq. 6, and lets P move within 0.7–1.4 P.
  - A test recovers a known 5-d and 30-d envelope to within 15%.
- **Prediction.** `spot_sim.predicted_tau_acf` multiplies the ACF of one spot's area envelope (Gaussian growth and decay) by the mean of cos(2π f(lat) lag) over the latitude band (shear), then fits Giles' model to the product.
- **Mapping grid** (`mapping.py`, 837 noise-free stars; about 25 min at 3 workers under `nice`).
  - Each star gets a long run (≥ 150 rotations, ≥ 15 decay times, ≥ 365 d) and up to five 71-d windows (lags ≤ 35.5 d).
  - Grid A: P = 0.3–60 d × decay 0.3–30 rotations, with v1's growth rule max(2 d, decay/5).
  - Grid B: shear 0–0.4. Grid C: growth fixed at 2 d, decay/2 or = decay.
  - Grid D: 3, 10, 50 and 100 spots present at once (A has 20), with area rescaled for Rvar.
  - Seeds and geometry: 3 seeds each (2 in C); isotropic inclination; v0's latitude draws.
  - Long runs holding over 3,000 spots are cut into independent segments, whose ACFs are averaged. butterpy appends each region to an astropy Table, so one call slows quadratically.
- **Realised τ_ACF of v0 and v1** for the 50 rehearsal stars (`realised_v0_v1.py`).
- **Giles Fig. 5 digitised** by marker colour (`digitise_giles.py`; about 60% of the markers recovered, the rest hidden by overlaps).
- **`romrot_v1b`** (`tools/make_romrot_v1b.py`, `datasets/romrot_v1b.csv`, 3,375 stars; 26 min at 3 workers).
  - **Kept from v1:** seeds, cells, splits, periods, shear, latitudes, inclination, the 3–20 d floor, target Rvar and season area scaling, noise, blending and magnitudes.
  - **Lifetime:** each star's v0 draw (`tau_rot_drawn`) is now a τ_ACF target (`tau_acf_target_rot`/`_days`). `decay_acf_days` solves for the decay whose predicted τ_ACF, with the star's own shear and band, equals it (brentq, rounded to 5 significant digits).
  - Decay = max(that, the v1 floor), and `lifetime_set_in` is `acf` or `days`. `tau_acf_predicted_days` records the prediction at the final decay.
  - If the target is above what the star's shear allows, the decay that reaches 95% of the maximum is used, and `acf_target_reachable` is False (41 stars: 37 active, 4 G).
  - **Spot count:** `spots_at_once` is log-uniform in 3–100 from stream `[seed, 5]`. The realised `spots_mean_season` comes from the spot envelopes in the season.
  - **New diagnostic columns, never scored:** `tau_acf_long_days` and `tau_acf_season_days` (realised).
  - **Dataset strings:** `romrot[_quick|_beyond]_v1b_m<17|19|21>` (`benchmarks/scorecard.py`: regex, loader, meta columns; no metric changed). `romrot_v1.csv` is untouched.
- **Tests:**
  - `tests/test_romrot_v1b.py` (10 tests): pairing with v1, rebuild of the rows, `--check`, reproducible light curves, the lifetime rule and calibration, log-uniform spot count uncorrelated with period, dataset strings, one star scored end to end.
  - 3 new tests in `tests/test_spot_sim.py`.
  - `make_romrot_v1b.py --build --check` rebuilt the table byte for byte (see Reproduce).
- **Rehearsal** (`rehearsal.py`): the same 150 star-seasons as v0 and v1, under `nice -n 15` at 3 workers (27 s, 0 errors).

## Results

### 1. Decay time → τ_ACF
![mapping](figures/mapping.png)
**Left: points are simulations, lines are the prediction.**
- **Scale-free:** in rotation units the curve depends only on decay/P and growth/P. Period enters only through the 2-d growth minimum, which lifts the P = 0.3 d and 1 d curves.
- **The curve crosses τ_ACF = decay near 3 rotations.** Shorter-lived spots give a shorter τ_ACF; longer-lived ones a much longer one, because the fit window is only 2.5 P. Over that window a Gaussian envelope is nearly flat, so τ_ACF grows roughly as decay²/P.

**Right: one 71-d season is a poor τ_ACF estimator beyond a few days' period.**

| P (d) | median log10(season / long run) | 16–84% spread (dex) |
|---|---|---|
| 0.3 | −0.01 | ±0.05 |
| 1 | 0.00 | ±0.1 |
| 3 | −0.03 | ±0.3 |
| 10 | −0.09 | ±0.4 |
| 20 | **+0.38** (biased: lags stop at 35.5 d < 2.5 P) | ±0.9 |

| grid | stars | median log10(simulated / predicted) | std (dex) |
|---|---|---|---|
| A (period) | 273 | +0.03 | 0.12 |
| B (shear) | 156 | +0.04 | 0.17 |
| C (growth) | 156 | +0.02 | 0.21 |
| D, 3 / 10 / 50 / 100 spots | 63 each | +0.03 / +0.03 / +0.03 / +0.02 | 0.11 / 0.09 / 0.10 / 0.10 |

The only systematic miss: at 0.3 rotations and P ≥ 10 d the simulations run 0.2–0.3 dex longer than predicted. This is the regime of the non-periodic y0 term, and no romrot star has a decay that short.

![shear and growth](figures/shear_growth.png)
**Shear caps τ_ACF:** at shear 0.4 it saturates near 10 rotations, whatever the decay. **Growth matters too:** equal growth and decay doubles τ_ACF at long lifetimes. The middle panel shows the prediction holds with each star's own shear and latitude band, which is what the inversion uses.

### 2. Spot count
![spot count](figures/spotcount.png)
- **τ_ACF does not depend on the number of spots** (top left and middle; table above). Each spot contributes the same envelope ACF; more spots only average it better.
- **Long-run harmonic content barely changes:**
  - power at 2f / power at f has median 0.16, 0.12, 0.14, 0.15 and 0.18 at 3, 10, 20, 50 and 100 spots;
  - Giles' B/A has median 0.07–0.12, with no trend.
- **What does change is the shape within a season** (middle and bottom rows; same star, Rvar 10 mmag).
  - **3 spots:** a flat continuum with isolated dips, and one dip dominates the Rvar. Skewness of the flux is −3.1, against −0.3 at 20 spots and 0.0 at 100. The season ACF has a half-lag shoulder and fades fast.
  - **100 spots:** a smoother, more random-phase signal.
- **Rvar per unit spot area grows as √N:** 0.31, 0.56, 0.77, 1.28 and 1.83 ppt from 3 to 100 spots. At fixed Rvar, total spot coverage therefore scales as √N (next section's giant problem).

### 3. v0 and v1 against their nominal lifetimes
![realised](figures/realised_v0_v1.png)

| | median log10(realised τ_ACF / nominal) |
|---|---|
| v0 (GP) | −0.09 |
| v1, all | **+0.15** |
| v1, unfloored F | −0.12 |
| v1, unfloored giants | −0.08 |
| v1, unfloored K | +0.30 |
| v1, unfloored M | +0.31 |
| v1, floored M / active | +1.4 |

- **v0's GP:** its τ is the SHO envelope, so it realises Giles' τ_ACF closely.
- **v1 did not mostly lose coherence.** Only F stars and giants (short lifetimes, below the 3-rotation crossing) were about 20% short. The days floor makes fast rotators far more coherent than their priors.
- **So the 16 rehearsal successes v1 lost against v0 have another cause.** The Gaussian envelope and the slow spot-area trend change the ACF's shape, not only its e-folding time. The giant at 2.73 d (v1's failure example) has an identical decay in v1 and v1b, and is declined in both.

### 4. Per-type priors, before and after
![priors](figures/priors.png)
**Left: Giles Fig. 5, digitised** (`data/giles_fig5_digitised.csv`; τ_AR / P, 16–84%):

| type | P ≈ 10 d | P ≈ 20 d | v0/v1 prior (v1b target) |
|---|---|---|---|
| F | 1.4–5.8 | 1.5–3.3 | 1–4 |
| G | 2.7–10.7 | 1.0–3.6 | 2–8 |
| K | 4.1–14.3 | 1.6–6.9 | 3–12 |
| M | 4 stars | 1.7–9.2 | 5–20 |

- **v0's ranges match Giles' 10-d sample.** At 20 d Giles' stars live about half as many rotations, so τ_AR is roughly constant in days (K median 73 d at 10 d vs 69 d at 20 d).
- Giles has no giants or active stars; those priors are unchanged from v0.
- **I kept v0's ranges as the targets**, which keeps v1b paired with v1 star by star (open question 2).

**Middle: decay per type, v1 (grey) vs v1b.** Median change in v1b vs v1:

| type | change in decay |
|---|---|
| F | +0.05 dex (longer) |
| G | +0.02 dex |
| giant | +0.03 dex |
| active | 0.00 dex |
| K | −0.06 dex (shorter) |
| M | −0.14 dex (10.9 → 7.5 rotations) |

**Right: target vs realised τ_ACF in v1b.**

| v1b stars | median realised / target |
|---|---|
| lifetime set by the τ_ACF target | +0.02 to +0.05 dex (16–84% within ±0.1 dex) |
| floored F | +0.41 dex |
| floored giants | +0.33 dex |
| floored active | +0.67 dex |
| floored M | +0.92 dex |

### 5. The 3–20 d floor, checked against the mapping
![floor](figures/floor.png)
- **Left: what the floor means in τ_ACF.** At P = 0.3 d a 3-d decay already means τ_ACF ≈ 54 rotations, and 20 d means ≈ 700. At P = 1 d the floor spans 5–67 rotations; at P ≥ 3 d it is under 10.
- **So for P ≲ 2 d the floor, not the per-type prior, sets the coherence.** M dwarfs and active stars below 1 d are much more coherent than their 2–20-rotation targets. That is the AB Dor-like behaviour P34 wanted (Basri+2022: young fast rotators have long rotational lifetimes).
- **Which stars it sets:** in v1b the floor wins for 27% of F stars, 21% of M dwarfs, 33% of active stars and 17% of giants; almost no G and no K.
- **I kept it.** The floor's sources (Doppler imaging and spot modelling of AB Dor, Speedy Mic and GJ 65) measure spot lifetimes, the same quantity as our decay time, not ACF e-folding times.

### 6. Spot count in the table
![counts](figures/counts.png)
- **Count vs period:** the correlation of the logs is +0.016 over 3,375 stars. The test requires |r| < 3/√N overall and < 4/√n in each type.
- **Drawn vs realised:** the realised mean count follows the drawn one (median ratio 1.00).
- **Right: rehearsal outcome by count** (section 7).

### 7. Rehearsal: v0 / v1 / v1b on the same 150 star-seasons
![rehearsal](figures/rehearsal.png)

| F146 | v0 correct+diffrot | v1 | v1b | v1b wrong | v1b half/double |
|---|---|---|---|---|---|
| 17 | 22 | 17 | 15 | 0 | 0 |
| 19 | 16 | 14 | 13 | 1 | 0 |
| 21 | 7 | 5 | 5 | 0 | 0 |

- **Star by star:** 24 succeed in all three and 98 in none. v1b gains 4 over v1 (3 M dwarfs whose decay got shorter, 1 giant) and loses 7.
- **The 7 losses are mostly spot-count changes, not lifetime changes.** Their decay times moved by less than 10%. The giant 1022001 (identical decay, now 66 spots) is lost at all three magnitudes.
- **Few-spot stars.** Among the 68 bright (Rvar/σ > 0.7), reachable star-seasons:

  | spots at once | star-seasons | succeed |
  |---|---|---|
  | 3–10 | 17 | **2** |
  | 10–30 | 30 | 18 |
  | 30–100 | 21 | 11 |

  - Types are mixed (9 of the 17 are giants), but few-spot giants go 0/9 against 4/15 for the other giants.
  - They fail as declines through `half_lag_consistency` and `frac_vertex_tol` (P83's gates), never as half- or double-period answers. v1b gives no half or double answers at all; the one wrong answer is v0's and v1's G dwarf at 45 d.
- **Overall success among those 68 star-seasons:** v0 41, v1 34, v1b 31.

### 8. Failures, with their ACFs
![failures](figures/failures.png)
- **Top: a giant at 28.2 d with 3 spots, declined at Rvar/σ = 145.** One or two large spots make broad, asymmetric dips on a flat top. The ACF has a shoulder at half lag, and the first peak sits at P_eq with height 0.68. The noisy and noise-free ACFs coincide, so noise plays no part: this is the shape of a few-spot star.
- **Middle: an M dwarf at 25.5 d with 8 spots, declined at Rvar/σ = 8.** Double dips: a strong interpulse at P/2 (the ACF goes to −0.1 at half lag, not −0.6), with the full-period peak at P_eq. The gates read it as a P/2 conflict and decline.
- **Bottom: a K dwarf at 25.5 d with 31 spots, declined at Rvar/σ = 2.6.**
  - The noise-free ACF is a near-perfect cosine; the season fit even hits τ's upper bound (10⁴ rotations).
  - Noise halves the ACF peaks, and the decline comes from `half_lag_consistency`/`frac_vertex_tol` with only two periods in the season.
  - This failure is about the pipeline's gates (P83), not lifetimes.

## What didn't work
- **One butterpy call per long run.** Runs with 100 spots and short lifetimes hold 15–30 thousand spots. butterpy appends regions to an astropy Table one at a time, so a run took about 2 minutes. Segmenting the runs (≤ 3,000 spots each, ACFs averaged) brought the whole grid to about 25 min. `spot_sim.butterpy_spots` itself is unchanged, so v1 still rebuilds.
- **Storing the solved decay to 8 digits.** The first `--check` found 154 of 3,375 rows different. In a 54-row rebuild across 3 workers, only the τ_ACF fit columns differed, in the 10th digit (`curve_fit` results differ in their last bits between processes, as in T14 and v1's `p_best_achievable`). The decay is solved from those same fits and sets the light curve, so it is now rounded to 5 significant digits and the τ_ACF columns to 4. The table, check and rehearsal were redone after that change.
- **Season-only calibration.** A 71-d τ_ACF scatters by ±0.3–0.9 dex for P ≥ 3 d and is biased at 20 d. The calibration therefore uses the semi-analytic prediction, checked against long runs.

## Limits
- **Giles' τ_AR is fitted to Kepler light curves with real noise and four years of data**, by MCMC on an Edelson–Krolik ACF. Ours is least squares on a noise-free, evenly sampled ACF. With these settings the estimator is unbiased on known envelopes.
- **The prediction ignores foreshortening harmonics, the slow total-area term and inclination.** These leave the 0.1-dex per-star scatter.
- **Giles Fig. 5 percentiles are approximate.** About 40% of the markers are hidden by overlaps, and the 10-d M sample is 4 stars.
- **Spot geometry is v1's:** the small-spot formula, no limb darkening, and overlapping spots darken twice.

## Open questions for Rae
1. **Let spot count vary per star (3–100)? My recommendation: no.** Keep a fixed ~20 (or a narrow range such as 10–40) until we have evidence of where real stars sit. v1b is built with 3–100 as you decided. The evidence:
   - **It doesn't change what we calibrated.** τ_ACF is independent of the count (0.01-dex differences across 3–100). Long-run harmonic content barely moves.
   - **It changes outcomes, through light-curve shape.** Few spots make flat-topped, dip-dominated, strongly skewed seasons (skewness −3 at 3 spots). Bright star-seasons with 3–10 spots succeed 2 of 17 times, against 29 of 51 above 10. Since a third of the log-uniform range lies below 10 spots, a third of the set inherits that difficulty.
   - **Failures are declines, not half/double answers**, so the cost is completeness rather than wrong periods.
   - **It breaks the giants physically.** At fixed Rvar, coverage scales as √N. Giants' peak coverage now has median 22%, 90th percentile 70% and maximum 333%, and 18% of giants exceed 50%. Our small-spot formula is meaningless there. Other types stay at or below 43%.
   - If you keep 3–100, at least lower the giant Rvar prior or cap giant counts (v1's open question 3, now worse).
2. **Lifetime priors in days or in rotations?** Giles' τ_AR is roughly constant in days between his 10-d and 20-d samples. Basri+2022 find L_day roughly constant at 50–250 d, while L_rot falls with P (their Figs. 12, 15). Our priors are in rotations at all periods, matching Giles at 10 d but twice too long at 20 d and beyond, for slow F, G, K and M stars. Changing them would make slow stars harder. It's your call whether that is the realism we want. I left it unchanged so v1b stays paired with v1.
3. **M-dwarf prior (5–20 rotations)** is above Giles' 20-d M sample (1.7–9.2) and rests on 4 stars at 10 d. Keep it?
4. **41 stars (37 active) have shear too strong for their τ_ACF target** (shear 0.4 caps τ_ACF near 10 rotations). They are flagged `acf_target_reachable = False` and use the decay reaching 95% of the cap. Acceptable?
5. **The P85 premise was mostly wrong** (v1's coherence was too long, not too short), and v1b recovers slightly less than v1. The v0 → v1 losses look more like the pipeline's half-lag and vertex gates meeting real spot shapes (P83) than like lifetimes. I'd treat P83 as the next lever for romrot rather than further lifetime work.

## Reproduce
From the repo root, no drive. Don't run these alongside another heavy job.

Rae's full v1b scorecard runs, about 25 min in all at 3 workers (20 min reachable, 4 min beyond, from the rehearsal's 0.47 s per star-season). All are resumable:
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_v1b_m17 --outdir runs/romrot_v1b_m17 --n-workers 3 --resume
```
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_v1b_m19 --outdir runs/romrot_v1b_m19 --n-workers 3 --resume
```
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_v1b_m21 --outdir runs/romrot_v1b_m21 --n-workers 3 --resume
```
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_beyond_v1b_m17 --outdir runs/romrot_beyond_v1b_m17 --n-workers 3 --resume
```
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_beyond_v1b_m19 --outdir runs/romrot_beyond_v1b_m19 --n-workers 3 --resume
```
Steps of this report, in order: mapping (~25 min), v0/v1 realised τ (~2 min), Giles digitisation (needs the figure PNG from ar5iv, not committed), the table (26 min; `--check` rebuilds and compares), the rehearsal (27 s), examples, figures and the notebook:
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-15_p85-romrot-lifetimes/mapping.py
```
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-15_p85-romrot-lifetimes/realised_v0_v1.py
```
```bash
/opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-15_p85-romrot-lifetimes/digitise_giles.py four_plot_RMS_tau_Teff.png
```
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python tools/make_romrot_v1b.py --build --check --n-workers 3
```
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-15_p85-romrot-lifetimes/rehearsal.py
```
```bash
/opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-15_p85-romrot-lifetimes/examples.py
```
```bash
/opt/anaconda3/envs/ss_openblas/bin/python tools/run_notebook.py reports/2026-12-15_p85-romrot-lifetimes/notebook.ipynb
```

## Citations
All are in `docs/BIBLIOGRAPHY.md`, with P85 "Used for" lines added in this commit.
- Giles, Collier Cameron & Haywood 2017, MNRAS 472, 1618 (arXiv:1707.08583): the τ_AR definition (Eq. 2, fit to 2.5 P, Eq. 6), and Fig. 5 per-type values. Read in full.
- Basri et al. 2022, ApJ 924, 31 (arXiv:2110.13284): L_rot vs P (Fig. 15), L_day (Fig. 12), shear and baseline effects (Sec. 3.3). Sections read.
- Claytor, Lucas & Llama 2021, butterpy: the spots.
- Virtanen et al. 2020, SciPy: `curve_fit`, `brentq`.
- Unchanged from v1 (the floor and growth): Barnes+2017, Ioannidis & Schmitt 2020, Wolter+2005, Norton+2017, Weber+2023.
