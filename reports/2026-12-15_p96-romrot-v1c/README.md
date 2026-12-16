# romrot_v1c: giant coverage cap and two lifetime modes for slow rotators (P96)

**Date:** 2026-12-15 · **Author:** P96 session · **Branch:** `claude/p96-romrot-v1c-031278` · **Status:** draft

## TL;DR
- **Built `romrot_v1c`** (5,250 rows): giants' peak coverage kept at or below 50% by redrawing the amplitude of stars over it (178 of 1,000 giant rows, all giants; spot count still log-uniform 3–100), plus a `days` lifetime row for every star with P > 10 d, same seed.
- **Rehearsal (55 slow stars × 3 magnitudes):** `days` 7/5/3 correct at F146 17/19/21, `rotations` 10/7/4 (v1b identical). Paired: 14 both, 7 rotations only, 1 days only. Past 15 d, `days` finds almost nothing at F146 ≥ 19.
- **Reading:** slow-rotator detection leans on long-lived spots, but it is rare in both modes (~13% vs ~9% pooled). Small sample; the full run decides.
- **Your calls:** cap level, "slow" = P > 10 d, and the full run is now ~40 min (not 25). Build took ~2 h, not 40 min: see Results 5.

## Question / goal
P96 in `docs/TASKS_PROPOSED.md` (roadmap item 2 in `docs/TASKS.md`). No goal in `benchmarks/goals.json` applies; no scorecard beyond the rehearsal.

## What I did
- **Coverage cap** (`tools/make_romrot_v1c.py`): after v1b's light-curve pass, a star whose season peak coverage (`covering_peak`) exceeds 0.5 gets a new Rvar, drawn from its type's prior truncated at the largest Rvar its spots allow (equivalent to rejection sampling); `area_scale` and the Rvar columns scale with it. The first draw stays in `rvar_f146_drawn_mmag`; `rvar_f146_mmag` is what is simulated; `cap_factor` is their ratio (median 0.33, min 0.014 where redrawn). An earlier version of this branch clipped these stars to exactly 50%, which piled 178 stars up at the cap (Rae caught it); only those rows were rebuilt. Why 0.5: P85's threshold, and every other type already stays at or below 0.43 (v1b). The spot count keeps Rae's 3–100 rule.
- **Lifetime mode** column `lifetime_mode`: `rotations` is v1b's rule. `days` sets the target τ_ACF to `tau_rot_drawn` × 10 d instead of × P, then v1b's inversion and 3–20 d floor.
- **Where "slow" starts: P > 10 d.** Giles+2017 Fig. 5 (digitised in P85) gives the same τ_AR in days at 10 and 20 d (K median 73 vs 69 d), so below ~10 d lifetimes in rotations is the supported description and above it days; Basri+2022 Sec. 3.2 agree (L_day roughly constant). Below 10 d the two modes are identical, so only P > 10 d stars get a second row. The days floor already makes fast rotators constant in days.
- **Table:** `datasets/romrot_v1c.csv`: 3,375 `rotations` rows (`romrot1c-<seed>`) + 1,875 `days` rows (`romrot1c-<seed>d`, same seed, geometry, spot count, noise stream). v1b and v0 untouched. Strings: `romrot[_quick|_beyond]_v1c_m<k>` (all stars, rotations) and `romrot[_quick|_beyond]_v1c_days_m<k>` (slow stars, days). `scorecard.py` changed only in the dataset regex/loader/meta columns.
- **Tests:** `tests/test_romrot_v1c.py` (pairing, cap, lifetime rule, row rebuild, dataset strings, one star scored). I had to change one existing assertion in `tests/test_romrot_v1b.py` (it required `romrot_v1c_m17` to be unparseable; now `v1d`), the only test edit.
- **Rehearsal** (`rehearsal.py`): first 5 slow reachable quick-dev stars of each of the 11 cells with P > 10 d, 55 stars × 3 mags = 165 star-seasons per version, for v1c days, v1c rotations and v1b (143 s total, 0 errors).

## Results
### 1. Coverage cap
![coverage cap](figures/coverage_cap.png)
Left: giants' peak coverage, v1b vs v1c, with the cap. Right: coverage vs spot count; the excess is at high N, as √N predicts. v1b giants: median 22%, 90th percentile 70%, max 333%, 18% above 50%. v1c: median 20%, 90th percentile 40%, max below 50%, and no pile-up at the cap (0.2% of giants within 1% of it).

### 2. Lifetimes
![lifetimes](figures/lifetimes.png)
Left: decay time vs period, both modes; the `days` mode flattens above 10 d. Right: the ratio, median 0.90 at 10–15 d, 0.65 at 15–23, 0.49 at 23–35.5, 0.33 beyond (a handful sit above 1: one star whose `rotations` target is unreachable under shear).

### 3. Headline: success vs period by mode
![success vs period](figures/success_vs_period.png)
Success (correct) in bins of true period, one panel per magnitude. v1b (grey) lies exactly under v1c rotations: the cap changed no rehearsal outcome. `days` (orange) is below `rotations` at every period past 10–15 d and is 0 beyond 15 d at F146 19 and 21. Counts of 55: v1b 10/7/4, rotations 10/7/4, days 7/5/3 at F146 17/19/21. Error bars are binomial on a few stars per bin; read the trend, not the points.

### 4. Paired outcomes and examples
![paired](figures/paired.png)
Left: the same star-season in both modes: 14 correct in both, 7 only with long (`rotations`) lifetimes, 1 only with `days`, 143 neither. Right: success vs the days-mode decay/P (1–10 rotations): the successes sit at decay > 3 P.
![examples](figures/examples.png)
Three slow rotators (K 11 d, M 24 d, active 10 d), noise at F146 19, both modes. The M star's days-mode decay (90 d vs 158 d) is visible as a less regular two-cycle signal; the K and active stars barely change because the floor and short targets already fix their lifetime.

### 5. Build time
The build took about 2 h wall against my 40-min estimate. I did not time stages. The rows are 1.55× v1b's 3,375 (26 min), so ~40 min was expected on an idle machine; the rest was most likely contention with the comb-check session's scorecards (3 workers each on 4 cores, at nice 15), which I did not measure. **The builder does not checkpoint**: it holds all rows in memory and writes once at the end. A resumable build (write each chunk of 500 rows to a part file, skip finished parts) would be a small change; I did not make it.

### 6. What the stellar types are (added after review)
![surface maps](figures/type_maps.png)
One v1c star per type (P 10–23 d, spot count near 20, mid-season), each spot drawn at its surface area. A type is only a set of prior ranges (`TYPE_PRIORS`); Teff is a label and is never used. The visible difference is mostly the amplitude prior: F, G and K are pinpricks at 0.1–0.4% coverage, the giant is large blobs at 28%. Made by `type_maps.py`.

### 7. A cap on spot decay time would be prudent (added after review, from a side chat with Rae; not implemented)
The G star in the maps drew a τ_ACF target of 8.0 rotations (104 d) and got a spot decay time of **1,754 d, or 134 rotations**. This comes from v1b's inversion: with strong shear (0.28), spots at different latitudes drift out of phase, so τ_ACF levels off as spots live longer, and a target on that flat part needs an enormous decay time. Such a star has effectively permanent spots, with differential rotation doing all the evolving. The match is also poor: predicted τ_ACF 104 d, measured on its long light curve 273 d.

![decay cap](figures/decay_cap.png)
Decay time over target τ_ACF against shear; red points are above 3×. Only stars whose decay was set by the inversion are counted (the 3–20 d floor sets 566 `rotations` and 13 `days` rows, for other reasons).

| `rotations` mode, decay set by the inversion | stars | share of all 3,375 |
|---|---|---|
| decay > 3× target | 19 | 0.6% |
| decay > 5× target | 4 | 0.1% |
| decay > 10× target | 1 | 0.03% |
| decay > 50 rotations | 2 | 0.06% |

- The four above 5× are 3 active stars and that G star, median shear 0.30 against 0.10 for the whole set.
- The calibration fails on those four: measured τ_ACF is a median 2.5× the predicted value, against 1.06× for the other inverted stars.
- `days` mode is cleaner: 5 above 3×, none above 5×.
- **Recommendation:** too few to move the full run's results, so no rebuild for this alone. If v1c is rebuilt for another reason, cap the decay at 3× the τ_ACF target and flag the stars that hit the cap. Made by `decay_cap.py`.

### 8. Periods and amplitudes against McQuillan+2014 (added after review)

![McQuillan check](figures/mcquillan_check.png)

All 34,030 rotators of McQuillan, Mazeh & Aigrain (2014, Table 1), split at our type boundaries in Teff (their sample stops at 6500 K). Red: our prior's period range and its amplitude median ±2σ. `Rper` converted from ppm to mmag; it is a range within one period, ours is over a season, a smaller difference than those below.

| | stars | period 1–99% (d) | our period range | median Rvar (mmag) | our median | inside our box |
|---|---|---|---|---|---|---|
| F | 4,060 | 0.5–28 | 1–25 | 1.9 | 0.6 | 63% |
| G | 14,937 | 0.6–43 | 5–50 | 5.7 | 1.2 | 48% |
| K | 13,160 | 0.8–44 | 8–70 | 7.7 | 2.5 | 71% |
| M | 1,873 | 0.7–56 | 0.1–150 | 7.8 | 5.0 | 94% |

- Period ranges hold 89–100% of each class. What they miss is mostly the fast tail (10% of G, 7% of K, 5% of F).
- **F/G/K amplitude medians are 3–5× below the measured ones**, and 48% of measured G stars lie above our +2σ.
- McQuillan is detected rotators only, so its low-amplitude edge is a detection limit and its medians are biased high. That argues for extending below it, but it is no support for an upper limit as low as ours.
- Made by `mcquillan_check.py`; numbers in `data/mcquillan_check.json`. The table itself is not committed.

### 9. Proposal: one broad, type-free parameter range (Rae's direction, 2026-12-15; not built)

Rae: drop the stellar types, and use broad distributions that cover and exceed what the literature vouches for.

![type-free proposal](figures/typefree_proposal.png)

Draft ranges, each parameter drawn independently. These are deliberately wide choices, not measurements.

| parameter | draw | what the literature shows |
|---|---|---|
| period | log-uniform 0.1–200 d | McQuillan 0.2–70 d; M dwarfs and giants extend longer (Newton+2016, Iwanek+2019) |
| Rvar, Kepler band | log-uniform 0.05–500 mmag, upper end lowered per star to its 50%-coverage maximum | McQuillan 1–99%: 0.57–60 mmag, detected stars only |
| lifetime (τ_ACF) | log-uniform 0.3–30 rotations | Giles+2017 16–84%: about 1–14 rotations. Contains both of v1c's lifetime modes, so the mode split can go |
| shear | uniform −0.3 to +0.6 (negative = anti-solar) | not yet checked against any measurement |
| spot latitude band | edges anywhere in 0–80° | not yet checked |
| spots at once | log-uniform 3–100 | Rae's choice, unchanged |
| inclination | isotropic | geometry |
| brightness | every star at F146 17, 19, 21 | unchanged |

Results are then reported against period, amplitude/noise and lifetime. A population (e.g. "bulge G dwarfs") can be applied afterwards by reweighting, without new simulations. Logged as P104.

## What didn't work
- First version of the lifetime test assumed days-mode decay ≤ rotations-mode decay for every star. One active star (shear 0.29) breaks it: its rotations target is unreachable (decay set at 95% of the shear-saturated maximum), while the smaller days target is reachable and solves a little higher. Test now allows that case.

## Open questions for Rae
1. **Cap level:** 0.5, enforced by redrawing giants' amplitude below each star's maximum. Alternatives: a lower ceiling (0.3 would also touch other types) or capping the giant Rvar prior itself.
2. **"Slow" at 10 d:** the days mode then divides lifetimes by 1.1–3.5 over 10–35 d. A later threshold (e.g. 20 d) would change fewer stars; Giles' two samples (10 and 20 d) cannot place the break more finely.
3. **Rehearsal is small** (55 stars; 8 paired differences). Treat "slow rotators need long-lived spots" as indicated, not shown, until the full run.
4. **Full run cost:** ~40 min, not 25 (rotations set as v1b, plus 1,100 reachable and 400 beyond days stars). Whether to run the beyond days set (a decline test; one season cannot recover those) is yours.
5. Make the builder resumable?
6. At the next rebuild, cap spot decay at 3× the τ_ACF target (Results 7)?

## Reproduce
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python tools/make_romrot_v1c.py --build --n-workers 3
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-15_p96-romrot-v1c/rehearsal.py
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-15_p96-romrot-v1c/figures.py
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-15_p96-romrot-v1c/type_maps.py
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-15_p96-romrot-v1c/decay_cap.py
```
Full scorecard (Rae; resumable, ~40 min in all at 3 workers, one at a time):
```bash
for m in 17 19 21; do nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_v1c_m$m --outdir runs/romrot_v1c_m$m --n-workers 3 --resume; done
```
```bash
for m in 17 19 21; do nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_v1c_days_m$m --outdir runs/romrot_v1c_days_m$m --n-workers 3 --resume; done
```
```bash
for k in 17 19; do nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_beyond_v1c_m$k --outdir runs/romrot_beyond_v1c_m$k --n-workers 3 --resume; done
```
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python benchmarks/scorecard.py --manifest romrot_beyond_v1c_days_m19 --outdir runs/romrot_beyond_v1c_days_m19 --n-workers 3 --resume
```
Pair star by star on `star_id` (days rows end in `d`).
