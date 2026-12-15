# P91: keep the SMARTS period distribution out of the ranker

**Date:** 2026-12-15 · **Author:** agent session (P81 + P91) · **Branch:** `claude/p81-p91-ranker-priors-8588ae` · **Status:** draft

## TL;DR
- **The ranker's period prior comes from the training mix, not from the `period` columns.** With all four period-only columns dropped, other features still predict candidate period with R² = 0.998.
- Prior-shift test: tilting the training mix by P^±1 moves per-bin success strongly, with or without the period columns. Example: 0.2–1 d goes 0.46 → 0.57, and 90–120 d goes 0.13 → 0.00.
- `log_period` is half prior, half context: main effect 3–4% and interactions 3–4% of the correct-vs-alias SHAP push.
- None of the three variants passes the two-set rule. Log-flat weights (B) cost 0.008–0.020 success at the operating point, against seed noise of ≤ 0.007. Dropping columns (A, C) costs 0.008–0.016.
- **Recommendation: no default change yet.** If the ranker must carry no SMARTS prior (D6), log-flat weights are the only lever, at about −0.01 to −0.02 success on SMARTS dev sets. That trade is Rae's call.

## Question / goal
Task P91 in `docs/TASKS_PROPOSED.md`, roadmap step 5 in `docs/TASKS.md`, from D6. The training stars have a non-flat distribution in log P. Does the ranker learn it as a prior ("longer candidates are more often right")? If so, can it be removed while keeping period as context? Judged under the threshold tuning rule and `check_goals.py --baseline` (G9–G11 and the regression guard). P81 (same branch, `reports/2026-12-15_p81-spot-count-features/`) recommends keeping the amplitude features, so the variants here keep them.

## What I did
All runs are training only, on the existing feature tables (`runs/p31_l0x_train_tables/`, the same inputs as the shipped ranker). There were no pipeline or scorecard runs. Dev tables: dev_medium on `datasets/dev_medium_clean_v2.csv` and dev_medium_b on `datasets/dev_medium_b_clean.csv`, each in full-year and assigned coverage. Runs live in `runs/p81p91/` in the main checkout; commands are in `run_variants.sh`.

1. **Training stars per dex** (`train_distribution.py`), before and after log-flat weights.
2. **SHAP split** (`shap_split.py`). I used TreeSHAP interaction values from XGBoost `pred_interactions`. The period group G is `period`, `log_period`, `fitted_P` and `tess_timescale_rel_dist`: the features that are functions of the candidate period alone.
   - main(G) = Σ φ_ij for i, j in G
   - inter(G) = 2 Σ φ_ij for i in G, j not in G
   - Both are measured as the push: the correct row minus the best P/2 or 2P row of the same star. I used 1,500 / 1,419 pairs from the four dev tables, averaged over the 5 fold models.
3. **Variants** (`tools/train_ranker_v1.py`, new flags, defaults unchanged):
   - **A** (current weights): `--drop-features period`
   - **B** (log-flat): A plus `--query-weights logflat`
   - **C** (no period): `--drop-features period,log_period,fitted_P,tess_timescale_rel_dist`
   - Diagnostics:
     - **C_strict**: C plus the ten coverage-ratio and count features that divide by the baseline.
     - Seed-1 reruns: A_s1, B_s1, base_s1.
   - Reference: `default_check`, the default trainer, which reproduces the shipped model (see the P81 report).
   - Log-flat weights (`ranking_model.log_flat_weights`): a reflected Gaussian KDE of log10 P_true (bandwidth 0.1 dex) over 0.1–180 d. Weight = 1/density, clipped at 10× the median, mean 1. They apply to the ranker's query weights and to the decline model's rotator rows (negatives weight 1).
   - Threshold calibration stays unweighted.
4. **Edges**: analysed with the fine bins 0.1–0.2 d and 60–90 / 90–120 / 120–180 d.
5. **P / cadence**: **B_cad** = B plus `--add-p-over-cadence` (log10 P/30 min).
6. **Prior-shift test**, two ways.
   - Training side: weights log-flat × P^tilt with tilt = −1 or +1, for B and C (`--weight-tilt`).
   - Literal test side: the same per-bin rates reweighted to a log-flat test mix (`figures.py`).
7. **Leakage** (`leakage.py`): an XGBoost regression of log10(candidate period) on each run's inputs, with 5-fold GroupKFold by star, on 40,000 dev rows.
8. Comparison: `tools/compare_ranker_variants.py`. It computes per-bin success, wrong, declined, P/2, 2P and the asymmetry; the two-set rule; and `check_goals.py --baseline` on each of the four tables.

## Results

### 1. Training distribution
![training stars per dex](figures/fig_train_per_dex.png)
Left: the grey histogram (as trained now) falls steeply below 0.5 d and has steps at the stratum edges, from uniform-in-P sampling inside each stratum. The orange histogram (log-flat weighted) is flat except for the residual steps the 0.1 dex kernel smooths over. Right: the weights.

| bin | stars | per dex | per dex, log-flat weighted |
|---|---|---|---|
| 0.1–1 d | 687 | 687 | 1235 |
| 1–3 d | 687 | 1440 | 1316 |
| 3–10 d | 685 | 1310 | 1210 |
| 10–30 d | 685 | 1436 | 1176 |
| 30–60 d | 684 | 2272 | 1389 |
| 60–120 d | 287 | 953 | 977 |
| 120–180 d | 285 | 1618 | 1309 |

Below 0.3 d the density falls to about 140 stars per dex, so the weights reach 8.1×. The weights range from 0.568 to 8.116 (median 0.863), and the effective sample is 2,779 of 4,000 rotators.

### 2. Is `log_period` a prior or context?
![SHAP main vs interactions](figures/fig_shap_split.png)
Orange: the period group's main effect (prior). Blue: its interactions (context), as a push toward the correct row, by true-period bin. The main effect changes sign with period and alias kind: it favours the shorter candidate at 1–3 d and the longer one at 60–180 d. The interactions push toward the correct row in most bins.

| run | alias | mean push, main | mean push, inter | mean abs, main | mean abs, inter | mean abs, all features | main share | inter share |
|---|---|---|---|---|---|---|---|---|
| base | 2P | 0.041 | 0.056 | 0.092 | 0.079 | 2.244 | 0.041 | 0.035 |
| base | P/2 | −0.020 | 0.029 | 0.077 | 0.079 | 2.352 | 0.033 | 0.033 |
| A | 2P | 0.044 | 0.055 | 0.089 | 0.083 | 2.251 | 0.040 | 0.037 |
| A | P/2 | −0.024 | 0.034 | 0.072 | 0.093 | 2.354 | 0.031 | 0.039 |
| B | 2P | 0.032 | 0.058 | 0.079 | 0.082 | 2.122 | 0.037 | 0.039 |
| B | P/2 | −0.024 | 0.021 | 0.063 | 0.074 | 2.167 | 0.029 | 0.034 |

So the answer to step 2 is half and half, and both halves are small: the explicit period group carries about 7% of the push. Log-flat weighting (B) shrinks the main effect only slightly, because a main effect also arises when detectability differs by period, not only from the population mix.

### Why dropping columns does not remove the prior
`data/leakage.csv`: from C's 134 inputs, log10(candidate period) is predicted with R² = 0.998 (median error 0.019 dex, 97.6% within 0.1 dex). From C_strict's 124 inputs, R² = 0.997 (0.022 dex, 96.0%). Durations in days (peak widths, curvature, wavelet scales) carry the period. Any period prior the training mix teaches can therefore be learned without the period columns, which the tilt test below confirms.

### 3–4. Variants, per bin, and the P/2-vs-2P asymmetry
![asymmetry by bin](figures/fig_asymmetry_by_bin.png)
Left: the asymmetry (n_2P − n_P/2)/(n_2P + n_P/2) of the ranker's top-1 errors. Middle: the same as counts. Right: top-1 success (always answering). Four tables pooled.
- **Edges are structural.** In 0.1–0.2 d, every alias error is 2P (P/2 < 0.1 d is off the candidate grid). At 90–180 d every alias error is P/2, because 2P > 180 d is beyond what a year (or a sector) can confirm. All variants share this, so it is a candidate-range effect, not a prior. No weighting can fix it, and SMARTS has no stars beyond 0.1–180 d to extend the weights over (step 4's "wider range" is not available here). Report these bins separately; they are excluded from the asymmetry conclusions below.
- **Interior.** Base has more 2P errors at 0.2–3 d (asymmetry +0.35 / +0.33) and more P/2 errors at 30–90 d (−0.71 / −0.83). Log-flat weights (B) move 0.2–1 d to −0.13 and 1–3 d to +0.08, and its 0.2–1 d success rises 0.459 → 0.497. It loses at 60–90 d (0.295 → 0.205), and the seed-1 rerun reproduces this (0.214). A and C look like base.

Ranker-only top-1 success, four tables pooled (n = 7,408 star-tables; `data/compare/perbin.csv`):

| run | success | n P/2 | n 2P | asymmetry |
|---|---|---|---|---|
| base | 0.433 | 310 | 214 | −0.18 |
| base_s1 | 0.433 | 318 | 222 | −0.18 |
| A | 0.431 | 324 | 220 | −0.19 |
| A_s1 | 0.431 | 320 | 224 | −0.18 |
| B | 0.423 | 304 | 162 | −0.30 |
| B_s1 | 0.422 | 300 | 170 | −0.28 |
| C | 0.428 | 320 | 204 | −0.22 |
| C_strict | 0.430 | 294 | 228 | −0.13 |
| B_cad | 0.424 | 298 | 168 | −0.28 |

At the operating point, under the two-set rule (reference: base at precision target 0.85; `data/compare/two_set.csv`):

![operating points](figures/fig_operating_points.png)
Each panel is one tuning → judging direction and one coverage mode. A point to the upper-left of the grey cross is better. Filled points pass "no regression".

| variant | tuned → judged | pick | full-year success / wrong | assigned success / wrong | passes wrong | no regression |
|---|---|---|---|---|---|---|
| base | dm → dmb | 0.85 | 0.346 / 0.017 | 0.227 / 0.013 | ✓ | ✓ |
| base | dmb → dm | 0.85 | 0.338 / 0.012 | 0.214 / 0.016 | ✓ | ✓ |
| base_s1 | dm → dmb | 0.85 | 0.347 / 0.016 | 0.234 / 0.012 | ✓ | ✓ |
| base_s1 | dmb → dm | 0.85 | 0.336 / 0.008 | 0.218 / 0.016 | ✓ | ✗ |
| A | dm → dmb | 0.86 | 0.341 / 0.018 | 0.225 / 0.010 | ✗ | ✗ |
| A | dmb → dm | 0.87 | 0.322 / 0.006 | 0.201 / 0.015 | ✓ | ✗ |
| B | dm → dmb | 0.87 | 0.327 / 0.012 | 0.217 / 0.009 | ✓ | ✗ |
| B | dmb → dm | 0.84 | 0.336 / 0.013 | 0.209 / 0.020 | ✗ | ✗ |
| C | dm → dmb | 0.87 | 0.338 / 0.015 | 0.216 / 0.011 | ✓ | ✗ |
| C | dmb → dm | 0.87 | 0.322 / 0.005 | 0.198 / 0.015 | ✓ | ✗ |
| B_cad | dm → dmb | 0.86 | 0.331 / 0.014 | 0.216 / 0.008 | ✓ | ✗ |
| B_cad | dmb → dm | 0.85 | 0.327 / 0.009 | 0.209 / 0.018 | ✗ | ✗ |
| C_strict | dm → dmb | 0.85 | 0.339 / 0.018 | 0.229 / 0.014 | ✗ | ✗ |
| C_strict | dmb → dm | 0.86 | 0.320 / 0.006 | 0.208 / 0.014 | ✓ | ✗ |

dm = `dev_medium_clean_v2`, dmb = `dev_medium_b_clean`. Rows for A_s1, B_s1 and the tilt runs are in the CSV.

`check_goals.py --baseline` (`data/compare/check_goals.txt`): A, B, C, B_cad, C_strict, A_s1, B_s1 and base_s1 all PASS the regression guard on all four tables. The change in overall success:

| run | dm full-year | dm assigned | dmb full-year | dmb assigned |
|---|---|---|---|---|
| A | −0.016 | −0.013 | −0.012 | −0.011 |
| B | −0.020 | −0.015 | −0.019 | −0.010 |
| C | −0.016 | −0.015 | −0.008 | −0.011 |
| B_s1 | −0.008 | −0.002 | −0.010 | −0.002 |
| base_s1 | −0.002 | +0.005 | +0.001 | +0.007 |

All four tilt runs FAIL, with −0.023 to −0.076.

Seed noise: base_s1 moves success by at most 0.007, but B vs B_s1 differ by up to 0.014 at the operating point. The decline-threshold pick (a 0.01 grid) adds noise on top of the models. Every period variant is slightly worse than base, and none is better.

### 5. P / cadence
B_cad equals B within seed noise: ranker-only 0.424 vs 0.423, and at the operating point it is within the B / B_s1 spread. This is expected: SMARTS and the TESS grid are all 30-min cadence, so log(P/cadence) is log P plus a constant, and trees cannot tell them apart. The feature only matters when one model is trained on several cadences (P92 / multi-mission), where it is the unitless form of the period. I recommend adding it then, not now.

### 6. Prior-shift test
![prior-shift test](figures/fig_prior_shift.png)
Left: the training weights per dex for tilt −1, 0, +1 (on top of log-flat). Middle and right: per-bin ranker top-1 success for the B family (with `log_period`) and the C family (no period columns).

Per-bin success follows the training prior in both families:

| bin | base | B | B tilt −1 | B tilt +1 | C | C tilt −1 | C tilt +1 |
|---|---|---|---|---|---|---|---|
| 0.2–1 d | 0.459 | 0.497 | 0.568 | 0.268 | 0.453 | 0.563 | 0.259 |
| 3–10 d | 0.516 | 0.505 | 0.417 | 0.445 | 0.509 | 0.428 | 0.454 |
| 60–90 d | 0.295 | 0.205 | 0.089 | 0.357 | 0.268 | 0.080 | 0.357 |
| 90–120 d | 0.128 | 0.115 | 0.000 | 0.218 | 0.103 | 0.000 | 0.218 |
| 120–180 d | 0.058 | 0.070 | 0.000 | 0.198 | 0.070 | 0.000 | 0.194 |

A ranker with no prior would hold its per-bin rates fixed. This one does not, so the prior is learned, and dropping the period columns (C) changes nothing (C tilt ≈ B tilt). The tilted models do not just trade P/2 against 2P: their long- or short-period losses are mostly other wrong candidates (`perbin.csv` half/double columns).

**Literal test-side reweighting** (`data/test_reweight.csv`): applying a log-flat mix to the dev sets moves overall ranker-only success from 0.433 to 0.419 for base and from 0.423 to 0.414 for B. Base stays ahead on both mixes. The per-bin rates of a fixed model cannot change under test reweighting by construction, so this form of the test can only move averages; the training-side tilt is the informative version.

### Recommendation
1. **Don't change the default now.** No variant passes the two-set rule, and all lose 0.01–0.02 success at the operating point.
2. **Don't drop `log_period` to remove the prior.** It doesn't remove it (leakage R² 0.998, tilt test), and it costs about as much as keeping `log_period` with log-flat weights.
3. **If D6's "no SMARTS prior in the ranker" holds, use B** (drop raw `period`, log-flat query weights over 0.1–180 d) for the P90 real-noise retrain. B is the only variant that changes the prior, and its cost is −0.008 to −0.020 at the operating point on dev sets drawn from the SMARTS prior. Those dev sets favour base by design, so this cost is an upper bound on what a prior-free model gives up there.
4. Add `log_P_over_cadence` when training mixes cadences (P92), not before.

## What didn't work
- **Dropping columns as a prior remover (C, C_strict).** The period is rebuilt from other features (R² 0.997–0.998), and the tilt test responds identically with and without the columns.
- **Log-flat removing the SHAP main effect.** B's main effect is only about 10–20% smaller than base's (`shap_split_summary.csv`). A main effect also arises when detectability varies with period, not only from the population mix, so main effect ≠ population prior.
- **Extending weights beyond the recoverable range (step 4).** SMARTS has no stars outside 0.1–180 d, so the edges were reported separately instead.

## Open questions for Rae
- **Is −0.01 to −0.02 success on SMARTS dev sets an acceptable price** for a ranker without the SMARTS prior (B)? The dev sets share the training prior, so they cannot measure what B gains on a survey with a different period mix. A TESS or Roman validation set with known periods could (the unlocked TESS 70% is literature-biased and small).
- **The prior-shift test.** The brief asked for test-set reweighting. A fixed model's per-bin rates cannot change under that by construction, so I also ran the training-side version (tilted weights) and treat that as the test. Is that the reading you intended?
- **Threshold calibration is unweighted in B.** The precision target is set on the dev mix. Under a log-flat deployment mix, per-bin thresholds still apply, but the overall precision would shift.
- **Seed noise at the operating point is about ±0.01** (B vs B_s1, through the 0.01 pick grid). Should two-set judgements of ranker changes average 2–3 seeds from now on?
- **`fitted_P` and `tess_timescale_rel_dist`** are period-only features that C dropped. In B they stay; with log-flat weights, that is fine.

## Reproduce
```bash
PY=/opt/anaconda3/envs/ss_openblas/bin/python
R=/Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs/p81p91
zsh reports/2026-12-15_p91-period-prior/run_variants.sh            # 12 training runs, ~1.5 min each, nice -n 15
nice -n 15 $PY tools/train_ranker_v1.py --outdir $R/default_check  # reference
$PY tools/compare_ranker_variants.py --runs base=$R/default_check A=$R/p91_A B=$R/p91_B C=$R/p91_C B_cad=$R/p91_B_cad \
    C_strict=$R/p91_C_strict B_tiltm1=$R/p91_B_tiltm1 B_tiltp1=$R/p91_B_tiltp1 C_tiltm1=$R/p91_C_tiltm1 \
    C_tiltp1=$R/p91_C_tiltp1 A_s1=$R/p91_A_s1 B_s1=$R/p91_B_s1 base_s1=$R/base_s1 \
    --ref base --ref-target 0.85 --out reports/2026-12-15_p91-period-prior/data/compare
$PY reports/2026-12-15_p91-period-prior/train_distribution.py
$PY reports/2026-12-15_p91-period-prior/shap_split.py --runs base=$R/default_check A=$R/p91_A B=$R/p91_B C=$R/p91_C
$PY reports/2026-12-15_p91-period-prior/leakage.py --runs C=$R/p91_C C_strict=$R/p91_C_strict
$PY reports/2026-12-15_p91-period-prior/figures.py
```

## Citations
- Lundberg, Erion & Lee 2018 (arXiv:1802.03888) and Lundberg et al. 2020 (Nature Machine Intelligence 2, 56): TreeSHAP and SHAP interaction values.
- Angus et al. 2018 (MNRAS 474, 2094), Sec. 3.2: the log-flat ("uninformed") prior on rotation period, the convention behind the weights.

All three are in `docs/BIBLIOGRAPHY.md`.
