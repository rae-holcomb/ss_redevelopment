# P94: seed averaging for two-set ranker judgements

**Date:** 2026-12-15 · **Author:** agent session (P94) · **Branch:** `claude/p94-ranker-seed-avg-003108` · **Status:** draft

## TL;DR
- `tools/compare_ranker_variants.py` now trains each variant with several seeds (default 3), applies the two-set rule to the mean, and flags differences smaller than the seed spread as "not resolved". Single-seed output is byte-identical to P91's.
- **Smallest success difference 3 seeds can resolve through the full rule: 0.013–0.022**, depending on set and mode (95% range of the default model against itself).
- **The seed-spread flag alone is too permissive**: it calls 11–28% of default-vs-default differences "resolved", because the target pick adds noise. Read it together with the numbers above.
- **"No regression" rejects an unchanged model about 98% of the time.** How to judge P90 is your call (first open question).
- Log-flat (B): −0.004 to −0.013 success, all four within the noise floor.

## Question / goal
Task P94 in `docs/TASKS_PROPOSED.md`, from P91: retraining the unchanged ranker with another seed already fails "no regression" in one direction, so the P90 retrain comparison needs seed averaging first. No `goals.json` goal is targeted and no model or default changes.

## What I did
- **Tool.** `--train "name=<trainer args>" --train-root <dir> --seeds 3` trains (and later reuses) `<dir>/<name>_s0..s2`; existing runs can be passed as `--runs name=dir0,dir1,dir2`. `train_ranker_v1.py` already had `--seed` and is unchanged. The seed sets both the XGBoost seed and the 5-fold split.
- **Rule on the mean.** For each direction, one precision target is picked for all seeds of a variant: most mean tuning-set success with mean wrong <= the reference's mean wrong (reference = default at 0.85) in both modes. Pass / no-regression use the judged-set means.
- **"Resolved"** = |variant mean − reference mean| larger than both variants' max − min over seeds. One seed is never resolved.
- **Runs.** Training only, existing feature tables, sets `dev_medium_clean_v2` (852 rotators) and `dev_medium_b_clean` (1000), full-year and assigned. Default x 8 seeds (3 for the comparison, all 8 for the noise floor) and P91's variant B (`--drop-features period --query-weights logflat`) x 3 seeds, ~1 min each. Seeds 0 and 1 of both variants reproduce P91's `summary.csv` byte for byte.
- **Null test** (`figures.py`). The 8 default seeds split into every ordered pair of disjoint 3-seed groups (560 splits) and 1-seed groups (56), each pair run through the same rule. The true difference is zero, so this measures how large a difference the setup produces by itself.

No `check_goals.py` run: nothing that produces a model or a period changed. Per-star failure plots don't apply to a change in how runs are compared.

## Results

### 1. Noise floor: only the seed differs
![8 seeds of the default model](figures/fig_noise_floor.png)
Look at the grey bands: at the shipped target, success alone moves by 0.010–0.018 across 8 seeds of the same model.

| judged on | mode | success mean | std | min–max | wrong mean | wrong min–max |
|---|---|---|---|---|---|---|
| dev_medium_clean_v2 | full-year | 0.338 | 0.0056 | 0.326–0.344 | 0.011 | 0.008–0.013 |
| dev_medium_clean_v2 | assigned | 0.212 | 0.0046 | 0.204–0.218 | 0.018 | 0.016–0.019 |
| dev_medium_b_clean | full-year | 0.345 | 0.0046 | 0.336–0.350 | 0.019 | 0.015–0.023 |
| dev_medium_b_clean | assigned | 0.229 | 0.0035 | 0.224–0.234 | 0.011 | 0.009–0.013 |

(`data/noise_floor_summary.csv`, which also has declined.)

### 2. The smallest difference this setup can resolve
![null test](figures/fig_null_test.png)
Dark blue is 3 seeds against 3 other seeds of the same model; anything a real variant does inside the dashed lines is indistinguishable from a reseed. Light blue (1 seed each) is wider in most panels.

| judged on | mode | 95% of \|Δ success\|, 1 seed | 95%, 3 seeds | called "resolved", 3 seeds |
|---|---|---|---|---|
| dev_medium_clean_v2 | full-year | 0.031 | **0.022** | 24% |
| dev_medium_clean_v2 | assigned | 0.019 | **0.013** | 11% |
| dev_medium_b_clean | full-year | 0.025 | **0.018** | 19% |
| dev_medium_b_clean | assigned | 0.016 | **0.014** | 28% |

(`data/null_test.csv`.) Three seeds cut the 95% range by roughly a fifth to a third. These ranges are wider than the fixed-target scatter in section 1 suggests, because each group also picks its own precision target on a 0.01 grid. For the same reason the max − min flag fires too often: seeds at a shared pick agree with each other better than two independent picks do.

The splits overlap (only 8 seeds exist), so the percentages are approximate.

### 3. Default vs log-flat (B), 3 seeds each
![operating points](figures/fig_operating_points.png)
Compare the grey and orange whiskers in the top row. On `dev_medium_b_clean` B is flagged resolved, but it was picked at a stricter target (0.87), with lower wrong and more declines: it has moved along the success–wrong curve, and its success drop (0.013) is inside the null range for both modes.

| judged on | mode | pick | success, default | success, B | Δ success | flag | 95% null range | wrong, default | wrong, B |
|---|---|---|---|---|---|---|---|---|---|
| dev_medium_clean_v2 | full-year | 0.85 | 0.337 [0.336, 0.338] | 0.332 [0.329, 0.338] | −0.005 | not resolved | 0.022 | 0.010 [0.008, 0.012] | 0.011 [0.011, 0.012] |
| dev_medium_clean_v2 | assigned | 0.85 | 0.212 [0.204, 0.218] | 0.208 [0.204, 0.212] | −0.004 | not resolved | 0.013 | 0.016 [0.016, 0.016] | 0.018 [0.016, 0.020] |
| dev_medium_b_clean | full-year | 0.87 | 0.346 [0.344, 0.347] | 0.332 [0.327, 0.335] | −0.013 | resolved | 0.018 | 0.018 [0.016, 0.021] | 0.012 [0.012, 0.012] |
| dev_medium_b_clean | assigned | 0.87 | 0.229 [0.227, 0.234] | 0.217 [0.213, 0.220] | −0.013 | resolved | 0.014 | 0.012 [0.011, 0.013] | 0.009 [0.009, 0.009] |

Mean [min, max] over seeds (`data/compare/two_set_seeds.csv`; per-seed values in `seed_runs.csv`). On the mean, B passes the wrong-rate condition judged on `dev_medium_b_clean` and fails it judged on `dev_medium_clean_v2`; it is "no regression" in neither direction. This agrees with P91's single-seed reading in sign, with a smaller cost on `dev_medium_clean_v2`.

### 4. How often the rule rejects an unchanged model
From the same null test, 3 seeds per side:

| judged on | passes "wrong <= reference" (both modes) | passes "no regression" |
|---|---|---|
| dev_medium_clean_v2 | 71% | 2.1% |
| dev_medium_b_clean | 66% | 1.8% |

"No regression" asks for four inequalities on means with no tolerance, so a model that is exactly as good almost never meets all four. A failed "no regression" is therefore weak evidence against a variant, at 3 seeds as at 1.

## What didn't work
The simple resolution criterion from the brief (difference larger than the seed spread) is not a calibrated test here: 11–28% false "resolved" on identical models. I kept it as specified and report the null ranges next to it; I did not invent a stricter one.

## Open questions for Rae
1. **Should "no regression" get a noise tolerance for ranker retrains?** As written it rejects an equal model ~98% of the time (section 4), so P90 would very likely fail it even if nothing got worse. One option: "no judged-set success mean below the reference by more than the 95% null range (0.013–0.022), and wrong mean not above the reference by more than its null range". I have not changed the rule.
2. **More seeds for P90?** A run is about a minute, so 8 seeds per variant is ~10 min. That shrinks the model-noise part; the pick noise and the finite number of dev stars (same stars for every seed, not measured here) remain.

## Reproduce
```bash
zsh reports/2026-12-15_p94-ranker-seed-averaging/run_seeds.sh    # 11 training runs, ~11 min, nice -n 15; finished runs are reused
```
```bash
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-15_p94-ranker-seed-averaging/figures.py
```
```bash
/opt/anaconda3/envs/ss_openblas/bin/python -m pytest -q tests/test_ranker_seed_averaging.py
```
Runs are in `runs/p94_seeds/` in the main checkout.

## Citations
No new sources.

---

## Addendum (2026-12-16): centred null test and the noise tolerance

Branch `claude/p94-null-tolerance`. After the merge Rae adopted a noise tolerance for ranker judgements (CLAUDE.md, threshold tuning rule). This addendum fixes the off-centre null test and puts the tolerance into the tool. **It supersedes the "resolved" flag, the null ranges and the no-regression rates above.** No new training runs.

### Why the null was off centre
The two sides were treated differently. The reference stayed at target 0.85, while the variant re-picked its target under a cap equal to the reference seeds' own noisy wrong rate in both modes. An unchanged model often misses that cap at 0.85 by chance, so the variant moved to a stricter target in about 65% of splits and lost success. With both sides held at 0.85 the mean difference is exactly zero.

**Fix:** both sides go through the same pick, against one fixed cap (the mean wrong rate at 0.85 of all 8 default seeds).

![null before and after](figures/fig_null_centred.png)
Top row is the old procedure, bottom the fixed one; the orange mean moves from −0.005…−0.009 to 0.000 in every panel. The symmetry is by construction (every ordered pair is included), so the informative part is the dashed width.

### New ranges and rates, 3 seeds against 3
| judged on | mode | mean Δ success, before | after | 95% range, success | 95% range, wrong | called resolved, success / wrong |
|---|---|---|---|---|---|---|
| dev_medium_clean_v2 | full-year | −0.0093 | 0.0000 | 0.0196 | 0.0055 | 5.0% / 4.3% |
| dev_medium_clean_v2 | assigned | −0.0047 | 0.0000 | 0.0106 | 0.0031 | 5.0% / 2.1% |
| dev_medium_b_clean | full-year | −0.0056 | 0.0000 | 0.0170 | 0.0057 | 5.0% / 4.6% |
| dev_medium_b_clean | assigned | −0.0051 | 0.0000 | 0.0127 | 0.0030 | 5.0% / 5.0% |

"Resolved" now means larger than the 95% range (it was 11–28% false with the min/max flag). The ~5% is in-sample: the ranges come from these same splits.

An unchanged model passes "no regression" in **92–93% of splits per direction and 85% in both directions at once** (about 2% per direction under the strict rule). `data/null_fix.csv`.

### Log-flat (B) under the new verdict
![log-flat against the tolerance](figures/fig_tolerance_verdict.png)
Grey bars are the null ranges; the one red point is the only cell that fails.

B is "no regression" judged on `dev_medium_b_clean` and fails the wrong-rate condition judged on `dev_medium_clean_v2`, on the assigned mode (+0.0035 against a range of 0.0031). That failure is marginal: in that direction the reference's own pick is 0.86 and B's is 0.85. No success drop exceeds its range. `data/compare_tolerance/two_set_seeds.csv`.

### How it is used
- `tools/compare_ranker_variants.py --runs base=s0,s1,s2 new=s0,s1,s2 --out <dir>` reads the committed table `benchmarks/baselines/ranker_seed_null_p94.csv` (ranges for 1–4 seeds per side, plus the cap). The null test is not rerun.
- **The table belongs to the current default model and feature tables.** When either changes (P90), rebuild it from 8 seeds of the new default with `--make-null` (~2 min after training).
- Single-seed invocations are unchanged (byte-identical on P91's runs).

### Notes for review
- The reference is judged at its own pick under the fixed cap, which need not be the shipped 0.85 (it is 0.86 in one direction here). That is what makes the comparison symmetric.
- The tolerance is applied on the judged set only. The tuning-set cap has no tolerance.
- CLAUDE.md quotes "0.013–0.022 success as of 2026-12-15". The corrected 3-seed ranges are **0.011–0.020**. I have not edited CLAUDE.md.
- The ranges come from 8 seeds (overlapping splits), so they are approximate.

### Reproduce
```bash
PY=/opt/anaconda3/envs/ss_openblas/bin/python; M=/Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs/p94_seeds; R=reports/2026-12-15_p94-ranker-seed-averaging
nice -n 15 $PY tools/compare_ranker_variants.py --make-null $M/base_s0,$M/base_s1,$M/base_s2,$M/base_s3,$M/base_s4,$M/base_s5,$M/base_s6,$M/base_s7
nice -n 15 $PY tools/compare_ranker_variants.py --runs base=$M/base_s0,$M/base_s1,$M/base_s2 B=$M/B_s0,$M/B_s1,$M/B_s2 --out $R/data/compare_tolerance
nice -n 15 $PY $R/figures_addendum.py
```
