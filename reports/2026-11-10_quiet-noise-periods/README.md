# Quiet-class noise periods: real signals or red noise?

**Date:** 2026-11-10 · **Author:** data-auditor session · **Branch:** `claude/quiet-noise-reclass-59bf5a` · **Status:** draft

## TL;DR
- **Part 1 (applied, commit `b442f6a`):** new T20 class `periodic_low_amplitude`, excluded from training. The rule is a quiet source with P_ref < 5 d and local LS S/N > 20 in *both* halves of the year. It is ported from the review's c07 test and reproduces the review's 34-source list exactly. Regenerating `noise_source_flags.csv.gz` changed only those 34 sources' `classification`/`periodic`/`exclude_from_training` (plus a new `tsplit_min_snr` column).
  - **34 sources / 19,554 files** were reclassified, of which 15 sources / 4,233 files are in the ≥800k pool.
  - New totals are **240 periodic sources / 141,056 files**.
  - In the ≥800k pool, **27,828 of 200,000 files** are now excluded (was 23,595).
- **Part 2: the remaining quiet-class P_ref values look like red-noise or common-mode peaks of the noise light curve, not missed contamination.** I recommend **no further exclusions**.
  - 10 of the 30 quiet-class wrongs (after reclassification) land within 10% of P_ref. The shuffled-source null gives mean 2.0 (max 9 in 5,000), so the matches are real.
  - But none of their 10 sources is coherent across the two halves of the year (min-half S/N 0.5–3.3; 14th–97th percentile of quiet sources at the same period).
  - None has a Gaia neighbour period match, none has an FFI check, and 1 is near the LMC.
- **Why the pipeline lands there:** every file built on a source carries the *same* noise realization, so its strongest red-noise peak is present identically in all of them. When the injected spot signal is weak, the comb fit locks onto that peak instead.
  - The matched stars' median `flux_amp` is 0.0051, vs 0.0076 for quiet-class successes and 0.011 for other wrongs.
  - The pipeline's LS candidate on the source's stack alone equals P_ref for all 11 matched sources, but the comb fit declines it there.
  - This is label noise intrinsic to SMARTS, not a contamination we failed to catch.
- **Long periods:**
  - Quiet P_ref values are 88% ≥ 5 d.
  - There is a mild excess within 3% of the TESS orbit (13.7/27.4 d): 125 observed vs 81 expected from log-shifted reference periods (max 120 in 40 shifts).
  - 33% of quiet P_ref ≥ 5 d lose more than half their power when T20's 8 common modes are removed; 3 of the 11 matched sources do. One example is TIC 10001477799: P_ref 23.27 d is common mode PC1's top peak (23.28 d), and it retains 0.14 of its power.
  - There is no stacking or injection artefact: the fraction of stack members whose injected PERIOD lies within 2% of P_ref is 0.0034, vs 0.0036 shuffled.

## Question / goal
The task brief from the coordinating session (follow-up to T20, the 2026-11-09 note review finding M1, and scorecard v5 T24). Part 1 applies Rae's 2026-11-10 decision. Part 2 asks whether quiet-class `P_ref` values are real, and why v5's 12 quiet-class `noise_period` wrongs happen. No goals in `benchmarks/goals.json` are touched.

## What I did
1. **Part 1.** In `tools/audit/galaxy_phase2_analysis.py`:
   - added `time_split_snr()` (the review's c07 statistic) and the constants `TSPLIT_T_SPLIT=182.5`, `TSPLIT_SNR_MIN=20`, `TSPLIT_P_MAX=5`;
   - added the class `periodic_low_amplitude` (evaluated before `quiet`) and added it to `EXCLUDE_FROM_TRAINING`.

   I reran the script to scratch, diffed the new flags against a backup of the old drive file and the report tables against the old ones, then copied the tables into the T20 report and re-executed its notebook. The T20 README got a dated update box.
2. **Part 2.** `tools/audit/quiet_noise_periods.py` (drive) plus `tools/audit/quiet_gaia_fetch.py` (Gaia DR3 variability periods for all 560 variable neighbours of quiet sources, via the ESA archive in the `codeastro` env). Inputs:
   - the v5 per-star table of dev_medium full-year (`runs/dev_medium_fullyear_v5/per_star.csv` from the v5 worktree, copied into `data/`; no new scorecard run);
   - the regenerated T20 `sources.csv`.

   `make_figures.py` makes the figures and the extra statistics from `data/` only.

## Results
![null](figures/null_test.png)
10 observed matches vs a null centred on 2. These are not coincidences: the wrong answer really is the source's LS peak. (Before reclassification: 12 of 33, null mean 2.0. Restricted to P_ref ≥ 5 d: 9 of 27, null mean 2.1.)

![periodograms](figures/matched_periodograms.png)
Each matched source's LS power in the first (blue) and second (orange) half of the year. In most panels the peak at P_ref (red) is present in only one half, or sits among many comparable red-noise peaks. The exceptions are 2.95 d, 5.52 d and 9.95 d, which look line-like by eye but have local S/N only 0.5–3.3 (see Open questions).

![time split](figures/time_split_population.png)
The 34 reclassified sources (blue) are cleanly separated from the rest. The matched sources (red circles) sit inside the bulk of the quiet population, which is what red-noise top peaks look like.

| quiet P_ref bin | n | median min-half S/N | 95th pct | 99th pct |
|---|---|---|---|---|
| 1.5–5 d | 170 | 2.48 | 6.07 | 7.91 |
| 5–10 d | 274 | 1.91 | 5.78 | 7.34 |
| 10–20 d | 563 | 1.41 | 3.63 | 4.86 |
| 20–61 d | 469 | 1.16 | 2.77 | 4.09 |

Caveat (the review's): above about 5 d a half-year spans only ~180/P independent cycles. The ±25% band then holds few independent frequencies, so a low S/N is weak evidence *against* a real signal. A true 20–30 d signal could be missed.

![systematics](figures/pref_systematics.png)
Top: the quiet P_ref distribution is a smooth 5–40 d continuum with a mild bump at 13.7 d. Bottom: a third of the long-period P_ref values are mostly common-mode (below the dashed line).

![amplitude](figures/amplitude_context.png)
The red points (wrong = noise P_ref) sit at the low-amplitude end. This is the mechanism: weak injected signal, so the pipeline measures the noise realization instead.

**Per matched source (10 quiet + 1 now `periodic_low_amplitude`):**

| | |
|---|---|
| pipeline on stack (comb fit) | declines all 11 |
| pipeline's LS candidate on stack = P_ref | 11 of 11 |
| common modes | `cm_retained` < 0.5 for 3 |
| near LMC | 1 (TIC 10001638723, 2.95 d) |
| Gaia neighbour periods | 1 source has any (3); 0 match |
| FFI | 0 tested |

Population checks:
- **Gaia:** 119 quiet sources have a neighbour with a Gaia period and 2 match (TIC 10001416914, 10001638782), vs a shuffled null of 2.3. That is consistent with chance.
- **Independent FFI:** 26 quiet controls were tested in T20 and 4 of them are "confirmed" (a background rate, not evidence).
- Full numbers are in `data/summary.json` and `data/extra_stats.json`.

## What didn't work
- The common-mode *peak-period* match is uninformative. The 24 PC peaks cover so much of 5–40 d that 685 of 1,307 long quiet P_ref values fall within 3% of one, vs 643 expected from shifted copies. `cm_retained` (the projection test) is the useful systematics measure.
- Time-split S/N can't resolve P ≳ 10 d (the caveat above). I have no stronger long-period coherence test.

## Open questions for Rae
1. **Recommendation: no further exclusions.** No documented rule separates the remaining quiet P_ref values from red noise.
   - If you want the long-period common-mode cases labelled, the rule would be: quiet & P_ref ≥ 5 d & `cm_retained` < 0.5 → `systematic_common_mode`, which is ~33% of long quiet sources.
   - That class is kept in training under your 2026-10-22 decision, so it would not change exclusions. Your call whether it's worth the churn.
2. **Three line-like peaks** (TIC 10001638723 at 2.95 d, near the LMC; 10001717113 at 5.52 d; 10001695140 at 9.95 d) have low local S/N but look narrow in both halves. Run an FFI check (T20's `ffi_lc_compare.py`) on just these three? It's cheap.
3. **Scorecard v5 open question 2:** given this, I'd keep counting quiet-class P_ref matches as `noise_period` but report them separately (as v5 does). Their excess over chance shows they are genuinely noise-realization lures, not coincidences.
4. **Training implication:** these "lures" exist for every quiet source, so the ranker will see weak-signal stars whose best candidate is the noise peak. A per-source feature (e.g. |log(P_candidate / P_ref of the noise source)|) is impossible in real data. A light-curve-level proxy might help, though: the candidate's coherence across halves of the light curve. Not pursued.

## Reproduce
```bash
PY=/opt/anaconda3/envs/ss_openblas/bin/python
$PY tools/audit/galaxy_phase2_analysis.py --outdir <scratch>   # rewrites noise_source_flags.csv.gz on the drive (~15 min)
/opt/anaconda3/envs/codeastro/bin/python -I tools/audit/quiet_gaia_fetch.py reports/2026-10-21_t20-noise-sources-phase2/data/sources.csv /Volumes/Data_Vault/smarts_data/extracted/tic_lookup/gaia_xmatch.csv reports/2026-11-10_quiet-noise-periods/data/gaia
$PY tools/audit/quiet_noise_periods.py --sources reports/2026-10-21_t20-noise-sources-phase2/data/sources.csv --per-star reports/2026-11-10_quiet-noise-periods/data/dev_medium_fullyear_v5_per_star.csv --gaia-dirs reports/2026-11-10_quiet-noise-periods/data/gaia <review worktree>/reports/2026-11-09_smarts-note-review/checks/gaia --outdir reports/2026-11-10_quiet-noise-periods/data
$PY tools/run_notebook.py reports/2026-11-10_quiet-noise-periods/notebook.ipynb
# addendum
/opt/anaconda3/envs/codeastro/bin/python -I tools/audit/ffi_lc_check.py --select reports/2026-11-10_quiet-noise-periods/data/ffi_selection_lines.csv --outdir /Volumes/Data_Vault/smarts_data/extracted/ffi_check
$PY tools/audit/ffi_lc_compare.py --ffi-dir /Volumes/Data_Vault/smarts_data/extracted/ffi_check --select reports/2026-11-10_quiet-noise-periods/data/ffi_selection_lines.csv --outdir reports/2026-11-10_quiet-noise-periods/data
$PY tools/audit/eval_half_coherence.py --tables /Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs/t10_dev_medium_fullyear --sources reports/2026-10-21_t20-noise-sources-phase2/data/sources.csv --outdir reports/2026-11-10_quiet-noise-periods/data --n-workers 2
$PY reports/2026-11-10_quiet-noise-periods/addendum_figures.py
$PY tools/build_noise_table.py
$PY tools/rescore_noise.py --metrics benchmarks/baselines/dev_medium_fullyear_v5.json --tables benchmarks/baselines/dev_medium_fullyear_v5_tables --manifest datasets/dev_medium.csv --noise-table benchmarks/noise_sources_dev.csv --out benchmarks/baselines/dev_medium_fullyear_v5.json --out-tables benchmarks/baselines/dev_medium_fullyear_v5_tables   # same for assigned
```

---

## Addendum 2026-11-11: Rae's three follow-ups + noise-table re-baseline
Branch `quiet-noise-followups` (cut from main 5893f34).

### 1. Long-period common-mode quiet sources → `systematic_common_mode` (applied)
- **Rule:** `galaxy_phase2_analysis.QUIET_CM_P_MIN` (non-periodic, P_ref ≥ 5 d, `cm_retained` < 0.5) → `systematic_common_mode`.
- **Changes:** **435 sources, 263,140 files** (161 sources / 44,954 files in the ≥800k pool).
- **Check:** I regenerated `noise_source_flags.csv.gz` on the drive (atomic write) and diffed it against a backup of the previous file. Only `classification` changed. `exclude_from_training` and `periodic` are identical on every row.
- **New source counts:**

  | class | sources |
  |---|---|
  | quiet | 1,044 |
  | systematic_common_mode (8 original + 435) | 443 |
  | contamination_known_variable | 90 |
  | contamination_candidate_crowded | 63 |
  | source_specific_unexplained | 44 |
  | periodic_low_amplitude | 34 |
  | misclassified_star | 1 |

- The T20 report's class table is updated.

![common-mode relabel](figures/common_mode_relabel.png)
Purple = relabelled (bottom-right box). The 34 periodic_low_amplitude sources (blue) keep their power (cm_retained ≈ 1), so the two new classes don't overlap.

### 2. Independent FFI check of the three line-like peaks: **not done, MAST unreachable**
- `ffi_lc_check.py` timed out twice on the MAST portal (600 s each), and a direct 30-s probe of the MAST API also timed out.
- The selection is ready: `data/ffi_selection_lines.csv`, covering TIC 10001638723 at 2.95 d, 10001717113 at 5.52 d and 10001695140 at 9.95 d. Rerun when MAST is back (commands in Reproduce).
- Only the 2.95-d source is testable (P < 5 d in single sectors); the 5.52 d and 9.95 d sources will come out untestable by construction.
- No reclassification is proposed.

### 3. Coherence-across-halves feature (prototype)
- **Function:** `ml_features.half_coherence_features(time, flux, P)` → `half_snr_min`, `half_snr_ratio`, `half_amp_ratio`.
  - Light curve split at its median time; per half, LS power at 1/P over the median at 3–25% frequency offset, plus the LS amplitude.
  - Documented in `FEATURE_DOCUMENTATION.txt`, with 2 new tests.
  - Not wired into `build_feature_tables.py`, and no tables were rebuilt.
- **Evaluation:** `tools/audit/eval_half_coherence.py`, run with 2 workers on all 24,129 candidates of `runs/t10_dev_medium_fullyear` (read-only).
  - Candidate groups: success = correct/diffrot; noise_lure = wrong within 10% of its noise source's P_ref; alias = half/double.

![half coherence](figures/half_coherence_feature.png)
Look at red vs blue: noise lures and successes have nearly the same distribution.

| feature | AUC success vs noise_lure | vs wrong_other | vs alias |
|---|---|---|---|
| half_snr_min | 0.543 | 0.674 | 0.637 |
| half_snr_ratio | 0.513 | 0.512 | 0.504 |
| half_amp_ratio | 0.499 | 0.516 | 0.512 |

- **Within period bins**, success vs lure AUC for `half_snr_min` is 0.44–0.62, so its small overall edge is mostly period mix.
- **Group medians** of `half_snr_min`: success 1.07, noise_lure 0.95, other wrongs 0.57, aliases 0.65.
- **Correlation:** Spearman with `strength` 0.08 and with `mean_height_snr` 0.11, i.e. nearly independent of existing features.
- **Why it fails on lures here although the stack test worked:**
  - The stack test asked whether the noise light curve's *own* top peak is present in both halves. In a star file that peak sits under the injected signal plus the same noise.
  - Most injected signals are weak, so success candidates are rarely strong in both halves either: the median success S/N is about 1.
- **Recommendation:** include `half_snr_min` only in ranker v1, as a weak, cheap, uncorrelated "wrong-vs-right" feature (AUC 0.67 against generic wrongs). Don't expect it to fix noise lures. Drop the two ratio features.

### 4. Noise table rebuilt from the flags; v5 baselines re-scored
- **Build:** `tools/build_noise_table.py` now derives `noise_quiet_coherent` from class `periodic_low_amplitude`. The review's CSV is still available via `--coherent`.
- **Table diff:** in the rebuilt `benchmarks/noise_sources_dev.csv`, only `noise_class` (260 stars: 24 → periodic_low_amplitude, 236 → systematic_common_mode), `noise_periodic` (24) and `noise_exclude` (24) changed.
- **Re-scoring:** with the new `tools/rescore_noise.py`, which recomputes the noise columns from saved per-star rows. I didn't re-run the pipeline, to spare CPU.
  - Sanity check: re-scoring against the *old* table reproduced both v5 baselines key for key (0 of 1,153 and 0 of 1,441 keys differ).
- **What moved:** only `final.noise*`, `final.quiet_noise*` and `final.periodic_noise*` keys (244 keys full-year, 337 assigned); no pipeline-outcome key moved. `check_goals` against the pre-change file: PASS, all deltas 0.

Three stages: before (5893f34), after the relabel alone (892e266), and after Rae's decision (b), where non-periodic `systematic_common_mode` sources count as quiet in the scorecard subsets (`scorecard.QUIET_NOISE_CLASSES`).

| key | before | after relabel | after (b) |
|---|---|---|---|
| full-year quiet_noise n / success / wrong | 872 / 0.251 / 0.038 | 621 / 0.261 / 0.031 | **850 / 0.254 / 0.035** |
| full-year quiet_noise_strict n | 850 | 621 | 850 (identical to quiet_noise) |
| full-year periodic_noise n / success / wrong | 128 / 0.227 / 0.430 | 379 / 0.227 / 0.18 | **150 / 0.213 / 0.387** |
| assigned quiet_noise success / wrong | 0.147 / 0.026 | 0.156 / 0.016 | **0.149 / 0.022** |
| assigned periodic_noise success / wrong | 0.156 / 0.242 | 0.135 / 0.116 | **0.140 / 0.233** |

![v5 before/after](figures/v5_rescore_before_after.png)

- After (b), `quiet_noise` = `quiet_noise_strict` = the old strict subset (850 stars), because the 22 stars on the coherent sources are now class `periodic_low_amplitude` (excluded) rather than flagged quiet. `periodic_noise` is the 150 stars on periodic/excluded sources, so the dilution in the middle bars is gone.
- (b) only moved `final.quiet_noise*` / `final.periodic_noise*` keys (221 full-year, 312 assigned); no non-noise key moved. `check_goals` against main's v5 baselines: PASS, 0 nonzero deltas, both coverages.
- Tests: `test_common_mode_counts_as_quiet_unless_periodic_or_excluded` added; no existing assertion changed.
- **`datasets/negatives_v0.csv`** (on main, from the non-rotator task) has a `source_class` column built before the relabel, so some rows say `quiet` where the flags now say `systematic_common_mode`. Membership is unaffected (it selects quiet OR common-mode, non-excluded), so I left the file alone.

### Open questions for Rae (addendum)
5. **Subset semantics after step 1. DECIDED (b), 2026-11-11, applied above.**
   - The scorecard (not edited: metric definitions are off-limits) defines quiet as `noise_class == quiet`. The judging subset therefore shrank to 621, and `periodic_noise` now mixes periodic and common-mode stars.
   - Options:
     - (a) keep this;
     - (b) change `in_noise_subset`/`_v5_noise_breakdowns` to treat non-periodic `systematic_common_mode` as quiet (that would restore 850 = the old strict subset, success 0.254);
     - (c) give the scorecard a separate `noise_common_mode` flag.
   - Your call, and decide before goals are set on `quiet_noise*`.
   - **The T10 strict-quiet training manifest** was built from the old flags. If it selects by class `quiet`, it would now lose the common-mode stars. Worth telling the ranker session.
6. **FFI rerun** of the three peaks when MAST recovers (still unreachable on a 2nd check after the drive remount; the FFI periodogram/fold figures come with that rerun) (commands below; a few minutes).
