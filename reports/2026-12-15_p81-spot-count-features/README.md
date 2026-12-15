# P81: does the ranker rely on SMARTS's spot-count trend with period?

**Date:** 2026-12-15 · **Author:** agent session (P81 + P91) · **Branch:** `claude/p81-p91-ranker-priors-8588ae` · **Status:** draft

## TL;DR
- **Recommendation: keep the amplitude features.** The trend is real in SMARTS: at fixed activity, `r_var` has partial Spearman ρ = 0.32 with log P. But the ranker barely uses it to choose between P and its aliases. The amplitude group carries about 1% of the correct-vs-alias SHAP push.
- Dropping the features (3 or 7) or decorrelating them leaves ranker top-1 success within 0.013 of base. It does cost the decline model: `drop_amp3` loses 0.034 overall success on dev_medium full-year, which fails the regression guard. No variant passes the two-set rule.
- In the unlocked TESS validation rotators, amplitude does not rise with period. The log r_var vs log P slope is +0.04 (SAP; 68% interval −0.01 to +0.10) and −0.12 (PDCSAP), against +0.078 in SMARTS.
- Risk: the decline model uses amplitude as an SNR proxy (4% of its SHAP). Recheck after retraining on real noise.

## Question / goal
Task P81 in `docs/TASKS_PROPOSED.md`, roadmap step 3 in `docs/TASKS.md`. In SMARTS, spots emerge at a fixed daily rate and live for a set number of rotations, so long-period stars carry more spots and larger amplitudes. Does the ranker learn "big amplitude means long period", a shortcut real stars may not follow? The task has three parts: (a) find the period-correlated features at fixed activity and measure the ranker's use of them; (b) compare with real TESS; (c) recommend reweight, drop or keep. No goal in `goals.json` is targeted. The judging guard is G9–G11 plus the regression guard.

## What I did
1. **Correlations** (`correlations.py`). For each SMARTS star, I took the best candidate row from the training tables (`runs/p31_l0x_train_tables/train_3k`, `train_1k_fullyear`) and from the four dev tables (dev_medium on `datasets/dev_medium_clean_v2.csv`, dev_medium_b on `datasets/dev_medium_b_clean.csv`). For every feature I computed the partial Spearman ρ with log true P, controlling for log activity and inclination (SMARTS header). Expected spot counts came from the `spot_population_check.py` formula.
2. **Ranker use** (`shap_p81.py`). I computed TreeSHAP with XGBoost `pred_contribs`; shap is not installed. The quantity is the push: SHAP(correct row) − SHAP(alias row), for the best P/2 row (1,500 pairs) and the best 2P row (1,419 pairs), averaged over the 5 fold models of the shipped ranker (`runs/ranker_p62/base`). Star-level features such as `r_var` are constant within a star, so they can move the ranking only through interactions, and the push captures exactly that. I also computed the decline model's mean |SHAP|.
3. **Retrains** (`tools/train_ranker_v1.py`, new flags, defaults unchanged):
   - `drop_amp3`: `--drop-features r_var,flux_std,flicker_std`
   - `drop_amp7`: the three above plus `acf_std,mean_peak_trough_depth,min_peak_trough_depth,std_peak_trough_depth`
   - `ampdecorr`: `--query-weights ampdecorr`, which weights rotators by P(r_var quintile) / P(quintile | period decile)
   - `base_s1`: the default trainer with `--seed 1`, as a seed-noise floor

   Reference: `default_check`, the default trainer rerun. On the common stars it is byte-identical to `runs/ranker_p62/base` (`thresholds.json` and OOF are identical; the dev top-1 files are equal). Comparison: `tools/compare_ranker_variants.py`, judged by the two-set rule and `check_goals.py --baseline`.
4. **TESS** (`tess_amplitude.py`). I read `r_var` from the existing feature tables `runs/p64_tessval_{sap,pdcsap}`, keeping only the unlocked `split == validation` rotators (190 SAP, 130 PDCSAP). I fitted the slope of log r_var on log P_lit (bootstrap 68% intervals), overall, per Teff class, and with the Teff class controlled. Only binned statistics and fits are saved; no per-star TESS rows and no fluxes.

No pipeline or scorecard runs were needed; everything uses the existing feature tables.

## Results

### (a) Which features track period at fixed activity
![partial correlations](figures/fig_partial_corr.png)
Look at the orange bars, the amplitude features. At fixed activity they all keep a positive partial ρ with log P, and the peak–trough depths are strongest. The grey bars are period-unit features (peak widths in days, curvature) that encode P by construction.

| feature | partial ρ(log P), train | partial ρ(log P), dev |
|---|---|---|
| r_var | 0.32 | 0.32 |
| flicker_std | 0.34 | 0.34 |
| flux_std | 0.22 | 0.25 |
| acf_std | 0.34 | 0.31 |
| mean_peak_trough_depth | 0.51 | 0.43 |
| min_peak_trough_depth | 0.58 | 0.58 |
| std_peak_trough_depth | 0.01 | −0.11 |

These features correlate more strongly with activity (partial ρ 0.48–0.70). Of the 117 features that are not period by construction, 64 have |partial ρ| > 0.3 with log P, mostly through period units.

![spot counts and features vs period](figures/fig_spots_features.png)
Look at the activity ≥ 2 curves. The median expected spot count rises from 13 (P < 1 d) to 1,900 (90–180 d), and the median r_var rises from 0.0044 to 0.014. At activity < 0.5, r_var is flat at 0.0025–0.0028, which is the noise floor.

### Ranker and decline-model use
![SHAP of amplitude features](figures/fig_shap_amplitude.png)
Left: the amplitude group's share of the correct-vs-alias push is small, 1.19% (vs P/2) and 0.90% (vs 2P). The top pushers are fold and ACF harmonic features (`fold_half_corr`, `acf_half_lag_contrast`, `fold_half_corr_at_2P`, `acf_height_at_P`) and wavelet features. Right: the amplitude push toward the correct row versus P/2 is slightly positive and grows with r_var, but stays at most 0.11 score units. The median correct-minus-alias score gap is 1.75 (P/2) and 1.98 (2P).

In the decline model, the amplitude group carries 4.1% of the mean |SHAP|. `h_top_score` carries 19.5% (`data/shap_head.csv`).

### (c) Retrains
![variants](figures/fig_variants.png)
Ranker-only per-bin success (always answering) is nearly identical across variants. The changes appear only at the operating point, through the decline model.

Two-set rule: the reference is base at precision target 0.85. Each variant's pick is judged on the other set (`data/compare/two_set.csv`).

| variant | tuned on → judged on | pick | full-year success / wrong | assigned success / wrong | passes wrong | no regression |
|---|---|---|---|---|---|---|
| base | dm → dmb | 0.85 | 0.346 / 0.017 | 0.227 / 0.013 | ✓ | ✓ |
| base | dmb → dm | 0.85 | 0.338 / 0.011 | 0.213 / 0.016 | ✓ | ✓ |
| base_s1 (seed 1) | dm → dmb | 0.85 | 0.347 / 0.016 | 0.234 / 0.012 | ✓ | ✓ |
| base_s1 (seed 1) | dmb → dm | 0.85 | 0.335 / 0.008 | 0.218 / 0.016 | ✓ | ✗ |
| drop_amp3 | dm → dmb | 0.88 | 0.315 / 0.009 | 0.204 / 0.008 | ✓ | ✗ |
| drop_amp3 | dmb → dm | 0.86 | 0.320 / 0.004 | 0.205 / 0.017 | ✗ | ✗ |
| drop_amp7 | dm → dmb | 0.87 | 0.334 / 0.012 | 0.221 / 0.008 | ✓ | ✗ |
| drop_amp7 | dmb → dm | 0.86 | 0.328 / 0.007 | 0.208 / 0.018 | ✗ | ✗ |
| ampdecorr | dm → dmb | 0.85 | 0.340 / 0.022 | 0.229 / 0.011 | ✗ | ✗ |
| ampdecorr | dmb → dm | 0.87 | 0.307 / 0.004 | 0.196 / 0.014 | ✓ | ✗ |

dm = `dev_medium_clean_v2`, dmb = `dev_medium_b_clean`.

Seed noise alone moves success by up to 0.007 and wrong by up to 0.0035. The seed-1 rerun of the default model already fails "no regression" in one direction, so that criterion is stricter than the noise. The losses of `drop_amp3` (−0.03 success) and `ampdecorr` (−0.031 on dm full-year) are 4–5× the noise.

`check_goals.py --baseline` (`data/compare/check_goals.txt`, base vs variant at the variant's own operating point):
- `drop_amp3` FAILS on 3 of 4 tables. For example, dm full-year overall success is 0.338 → 0.304 (−0.034, limit 0.020), and 1–3 d is −0.062.
- `drop_amp7` FAILS dm full-year.
- `ampdecorr` FAILS dm full-year and dmb full-year.
- `base_s1` PASSES all four.

### (b) Real TESS
![TESS vs SMARTS amplitude-period](figures/fig_amp_vs_period_tess.png)
Look at the slopes in the legend: SMARTS rises steadily, while the TESS rotators are flat or falling except for the hot stars.

| sample | slope d log r_var / d log P | 68% interval | n |
|---|---|---|---|
| SMARTS train | +0.078 | 0.071 to 0.085 | 3000 |
| SMARTS train, activity controlled | +0.077 | 0.071 to 0.083 | 3000 |
| TESS SAP | +0.042 | −0.011 to 0.097 | 190 |
| TESS SAP, Teff class controlled | −0.043 | −0.106 to 0.020 | 190 |
| TESS SAP, < 5000 K | −0.174 | −0.222 to −0.128 | 61 |
| TESS SAP, 5000–6000 K | −0.246 | −0.328 to −0.170 | 57 |
| TESS SAP, > 6000 K | +0.388 | 0.208 to 0.539 | 69 |
| TESS PDCSAP | −0.119 | −0.209 to −0.026 | 130 |
| TESS PDCSAP, Teff class controlled | −0.283 | −0.369 to −0.194 | 130 |

Caveats:
- The TESS rotators come from the literature, and their amplitudes run 3–5× the SMARTS amplitudes.
- PDCSAP suppresses long-period signal.
- SAP keeps systematics, so the hot-star rise may be systematics or selection.
- In cool stars, amplitude falling with period is the expected activity–rotation behaviour, the opposite of SMARTS.

### Recommendation
**Keep** the amplitude features with their current weights.
- The ranker's alias choice barely uses them, so the SMARTS spot-count trend is not a material shortcut for P vs P/2 vs 2P.
- The decline model uses them as an SNR or "is there a signal" proxy. Removing them costs 0.03 success at matched wrong rate, beyond seed noise.
- Reweighting (`ampdecorr`) costs about the same and gains nothing.
- The real risk is in the decline model on real stars, where amplitude will not rise with period. Recheck its r_var SHAP when the ranker is retrained on real-noise or butterpy training stars (P90). Keep spot counts independent of period in our own butterpy stars (D3).

P91's variants are therefore unchanged: they keep the amplitude features.

## What didn't work
- **Decorrelation weights.** Downweighting rotators whose r_var quintile is over-represented in their period decile did not remove a shortcut, because the ranker had no meaningful one. It only added variance to the decline model (wrong 0.022 vs 0.017 on dmb full-year).
- **TESS scorecard runs.** The `runs/tessval_v1_l0x_*` runs have no feature tables, so I used `runs/p64_tessval_*`, which have the same validation rotators.

## Open questions for Rae
- **Decline model on real stars.** The decline model leans on amplitude. On real TESS the amplitude–period relation is opposite in sign for cool stars, so that use could transfer badly. Do you want a quick check of the decline model's per-bin decline rate on the unlocked TESS rotators before P90, or fold it into P90?
- **Threshold calibration is unweighted.** It is unweighted in `ampdecorr` (and in P91's weighted variants). I left it that way so the operating point stays on the dev sets' own mix.
- **Period-unit features.** 64 non-by-construction features track log P through units of days (peak widths, curvature). That is P91's concern (period prior), not P81's (activity); see the P91 leakage test.

## Reproduce
```bash
PY=/opt/anaconda3/envs/ss_openblas/bin/python
R=runs/p81p91   # in the main checkout
nice -n 15 $PY tools/train_ranker_v1.py --outdir $R/default_check
nice -n 15 $PY tools/train_ranker_v1.py --outdir $R/base_s1 --seed 1
nice -n 15 $PY tools/train_ranker_v1.py --outdir $R/p81_drop_amp3 --drop-features r_var,flux_std,flicker_std
nice -n 15 $PY tools/train_ranker_v1.py --outdir $R/p81_drop_amp7 --drop-features r_var,flux_std,flicker_std,acf_std,mean_peak_trough_depth,min_peak_trough_depth,std_peak_trough_depth
nice -n 15 $PY tools/train_ranker_v1.py --outdir $R/p81_ampdecorr --query-weights ampdecorr
$PY tools/compare_ranker_variants.py --runs base=$R/default_check base_s1=$R/base_s1 drop_amp3=$R/p81_drop_amp3 drop_amp7=$R/p81_drop_amp7 ampdecorr=$R/p81_ampdecorr --ref base --ref-target 0.85 --out reports/2026-12-15_p81-spot-count-features/data/compare
$PY reports/2026-12-15_p81-spot-count-features/correlations.py
$PY reports/2026-12-15_p81-spot-count-features/shap_p81.py
$PY reports/2026-12-15_p81-spot-count-features/tess_amplitude.py
$PY reports/2026-12-15_p81-spot-count-features/figures.py
```
Each training run takes about 1.5 min at 3 workers. The `runs/` tables live in the main checkout.

## Citations
- Lundberg, Erion & Lee 2018 (TreeSHAP and SHAP interaction values; arXiv:1802.03888) and Lundberg et al. 2020 (Nature Machine Intelligence 2, 56), both in `docs/BIBLIOGRAPHY.md`.
- SMARTS spot emergence and lifetimes: `docs/SMARTS_REFERENCE.md`.
