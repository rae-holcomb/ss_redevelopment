# Preparing the _v10 baselines: four approved changes, one at a time

**Date:** 2026-12-22 · **Author:** Claude session "v10-refresh" · **Branch:** `claude/v10-refresh-7cc512` · **Status:** draft

## TL;DR
The four changes are made, tested and scored one at a time. **Nothing has replaced `_v9`; the `_v10` files are staged and wait for you.**

From `_v9` to the proposed `_v10`, the share of stars with a successful period rises in all four judging runs: 27.2% → 28.9% (set A,
`dev_medium_clean_v2`, full-year), 15.7% → 17.3% (A, assigned sectors), 27.2% → 28.9% (set B, `dev_medium_b_clean`, full-year) and 16.8% → 17.7%
(B, assigned). All of that comes from the check that tolerates evolving spots (P83).

**Decided (Rae, 2026-12-22): adopt the evolving-spots check**, knowing its cost on set B. On set B, that check also adds wrong answers: 32 → 35 stars full-year and 19 → 20 assigned. You approved it when the
cost was one star. By the strict two-set rule this is a regression on B. `check_goals.py` still says PASS, because it does not guard the wrong rate.
The three stars involved had no answer before, and now get a period at or near that of the real star whose noise was added.

The other three changes are neutral on the dev sets:
- **Shortest period (P106):** nothing below max(6 cadences, 1 hour) is searched or reported, which is 0.125 d on 30-min data. No success or wrong count moved
  on the dev sets; one of 200 synthetic stars lost a marginal answer.
- **Mission record (P92):** name, systematic periods and sector length. Every scored value and every feature checked is identical.
- **Wrong answers split (P98):** "systematic" (at the noise star's own period or 13.7 d) and "other"; the total is unchanged and is what the goals use.
  Matches to the noise star's period are well above chance in three of the four runs. Matches to 13.7 d are not.

Eight existing tests fail because they assert the old default name or the old 4-cadence limit. I was not allowed to edit them (question 2).

## Question / goal
Prepare the `_v10` baseline refresh queued in `docs/TASKS.md`: P83, P106, P92 and P98. Goals and guards from `benchmarks/goals.json` are unchanged.

## What I did
Order: unchanged code first, then P92 + P98 (to prove that nothing moved), then P83, then P106. Each step was scored from a frozen copy of its commit on
`dev_medium_clean_v2` and `dev_medium_b_clean`, each full-year (`--ignore-manifest-sectors`) and with assigned sectors, plus `synthetic:n=200,seed=0`.
Nothing was tuned. The holdout and the TESS validation stars were not used.

## Results

### Before and after
![steps](figures/steps.png)
Look at the fourth point in each panel: only the evolving-spots check moves anything, and only set B's wrong bars rise above the dotted `_v9` line.

| run | success `_v9` → `_v10` | wrong stars `_v9` | same code, this laptop | `_v10` | of which systematic / other |
|---|---|---|---|---|---|
| A full-year (852) | 232 → 246 | 15 | 15 | 15 | 5 / 10 |
| A assigned (852) | 134 → 147 | 19 | 20 | 20 | 5 / 15 |
| B full-year (1000) | 272 → 289 | 32 | 32 | 35 | 10 / 25 |
| B assigned (1000) | 168 → 177 | 19 | 19 | 20 | 4 / 16 |
| synthetic (200) | 150 → 150 | 1 | 1 | 1 | 0 / 1 |

The extra wrong star in "A assigned" (125098) is the one already known from the histogram tie-order fix, not from these changes. The same fix swaps two stars
in B full-year (078342 wrong → declined, 537443 declined → wrong). Every changed star is in `data/changed_stars.csv`.

![by bin](figures/by_bin.png)
The gains are mostly below 3 d; the new wrong answers are spread over the bins.

### Evolving-spots check as the default (P83)
No correct answer was lost in any run. 136454 (A, both modes) went from wrong to correct. These stars got worse:

![worse](figures/worse.png)
Compare the red lines (reported period) with the purple one (the noise star's own period). In every case the ACF peaks are weak (about 0.1) and the injected
period (green) is not visible.

| star | run | true | reported | noise star's own | outcome |
|---|---|---|---|---|---|
| 833625 | A full-year | 150.1 | 32.7 | 32.9 | wrong, systematic |
| 037479 | A assigned | 6.83 | 2.96 | 4.73 | wrong, other |
| 004334 | B full-year | 0.876 | 8.77 | 9.74 | wrong, systematic |
| 237806 | B full-year | 42.9 | 5.38 | 5.39 | wrong, systematic (the star P83 predicted) |
| 027734 | B, both modes | 5.06 | 20.0 | 22.7 | wrong, other (just outside the 10% tolerance) |
| 045631 | B full-year | 8.29 | 17.9 | 19.3 | double |

Why three more wrong stars instead of one: the candidates behind 004334 and 027734 were not in the old `_v9` runs' lists, but they are there with today's code.
They probably entered with the histogram tie-order fix; I did not isolate that with a separate run. P83 then relaxes the one gate that stopped them.

### Shortest period (P106)
![limit](figures/limit.png)
Left: the limit for each cadence. Right: candidates below 0.125 d no longer reach the fit, and the freed slots go to slightly longer ones.

- Defined once, in `coverage.shortest_period`. It applies to every candidate method, to the periods entering the fit and to the fitted period, so a fit cannot
  drift below it. A star whose every fit drifts below is declined with its own reason (`all_below_range`).
- The ACF peak floor stays at 3 cadences, so allowed periods lose no peaks.
- **Mixed cadences:** the limit follows the grid the ACF is on. The TESS loader regrids to 30 min, so 0.125 d applies. For data on a 10-min grid that is mostly
  30-min points, the fit alone gives 1 hour; passing `searchable_range()` gives 0.125 d, and the larger of the two is used.
- **How stars below the limit are counted:** they stay in the sample, and a decline counts as "none", so not as a success, exactly as in `_v9`. There are 6 in set A
  and 2 in set B. All were declined before and after, in both modes.

![short periods](figures/short_periods.png)
Stars with true periods below 0.5 d: rings are before, filled points after. For 0.1-0.5 d, successes go 9 → 10 and 10 → 11 of 56 on A (full-year, assigned),
and 13 → 15 and 14 → 15 of 63 on B, all from P83; wrong answers are unchanged (0, 1, 2, 1). About three quarters of these stars are still declined.
The shortest reported period in any dev run is 0.146 d.

The lost synthetic star is synth-s0-00008 (true 0.216 d; it used to report 0.157 d, which counts as a success only because of differential rotation). That answer came
from the tenth and last Lomb-Scargle slot, at a power of 0.0007. The slots are partly ranked against neighbouring peaks, and another weak peak now takes it.

### Wrong answers at a systematic's period (P98)
A match means within 10% (the scorecard's existing tolerance) of the noise star's own period, or of 13.7 d for TESS. Fractions and multiples do not count.

![chance](figures/chance.png)
Purple: matches found. Grey: expected by chance (bar: 95% limit). For the left panel I gave each wrong answer the noise period of a random other star; for the right
panel I placed the 13.7 d window anywhere between 5 and 40 d.

- **Noise star's period:** 5, 5 and 10 found against 1.0, 0.8 and 1.6 expected (A full-year, A assigned, B full-year). In B assigned, 1 against 1.3: chance level.
- **13.7 d orbit:** 1, 0, 0 and 3 found against 1.1, 0.4, 2.7 and 1.2: no sign of an excess. A single star in this class may well be a coincidence.
- The four runs share stars, so they are not independent.

### Mission record (P92)
- `claude_files/mission.py` holds three fields; loaders attach the record. All scored values of all five runs are identical to the unchanged code, and so is the
  full feature table of five stars (111 candidates, 169 columns). No figure: there is no difference to plot.
- The column keeps its name, `tess_timescale_rel_dist`: saved tables, trained rankers and existing tests use it. It now means "distance to this mission's systematic periods".
- One side effect: for Roman, `n_sectors_observed` now counts 71-day seasons instead of 27.4-day sectors. No Roman result here uses it.

### `check_goals.py`, `_v10` against `_v9`
OVERALL: PASS in all five runs. Draft goals that fail: G9 and G11 (A full-year), G2, G4 and G7 (synthetic).

<details><summary>B full-year (the run with the most new wrong stars)</summary>

```
Run: runs/v10/c2_b_fy/metrics.json  (dataset datasets/dev_medium_b_clean.csv,data_root=data/smarts_dev,sectors=ignored, commit ea494f9)
Baseline: benchmarks/baselines/dev_medium_b_clean_fullyear_v9.json  (commit 773754e-dirty)

goal  status  result  value    target   base  metric

Wrong answers (goals and guards judge on the total only):
          total system  other   baseline: total system  other
overall   0.035  0.010  0.025             0.032   n/a   n/a
1-3d      0.012  0.000  0.012             0.012   n/a   n/a
10-30d    0.018  0.012  0.006             0.023   n/a   n/a
3-10d     0.035  0.006  0.029             0.029   n/a   n/a
<1d       0.035  0.023  0.012             0.029   n/a   n/a
>30d      0.057  0.010  0.048             0.051   n/a   n/a

Regression guard (fail if a metric drops by more than its limit):
   base     new   delta  limit  metric
  0.272   0.289  +0.017  0.020  final.overall.success
  0.279   0.308  +0.029  0.060  final.by_bin.1-3d.success
  0.421   0.433  +0.012  0.060  final.by_bin.10-30d.success
  0.333   0.333  +0.000  0.060  final.by_bin.3-10d.success
  0.215   0.273  +0.058  0.060  final.by_bin.<1d.success
  0.185   0.185  +0.000  0.060  final.by_bin.>30d.success
  0.930   0.936  +0.006  0.060  union_recall.by_bin.1-3d
  0.971   0.971  +0.000  0.060  union_recall.by_bin.10-30d
  0.953   0.953  +0.000  0.060  union_recall.by_bin.3-10d
  0.826   0.831  +0.006  0.060  union_recall.by_bin.<1d
  0.898   0.898  +0.000  0.060  union_recall.by_bin.>30d

OVERALL: PASS
```
</details>
<details><summary>A full-year (the default judging run)</summary>

```
Run: runs/v10/c2_a_fy/metrics.json  (dataset datasets/dev_medium_clean_v2.csv,data_root=data/smarts_dev,sectors=ignored, commit ea494f9)
Baseline: benchmarks/baselines/dev_medium_clean_v2_fullyear_v9.json  (commit 773754e-dirty)

goal  status  result  value    target   base  metric
G9    draft   FAIL    0.289 >= 0.35    0.272  final.overall.success
                     Real-data overall success (baseline 0.248). Baseline from benchmarks/baselines/dev_medium_fullyear.json (T2, 2026-10-15). Real SMARTS noise; the achievable ceiling is unknown until T3 / T20 explain how much signal is recoverable, so these are first guesses.
G10   draft   PASS    0.018 <= 0.04    0.018  final.overall.wrong
                     Real-data confident-wrong rate (baseline 0.088; 0 on synthetic). Honest decline beats wrong. Baseline from benchmarks/baselines/dev_medium_fullyear.json (T2, 2026-10-15). Real SMARTS noise; the achievable ceiling is unknown until T3 / T20 explain how much signal is recoverable, so these are first guesses.
G11   draft   FAIL    0.253 >= 0.3     0.226  final.by_bin.<1d.success
                     Real-data success for P<1d (baseline 0.17). Baseline from benchmarks/baselines/dev_medium_fullyear.json (T2, 2026-10-15). Real SMARTS noise; the achievable ceiling is unknown until T3 / T20 explain how much signal is recoverable, so these are first guesses.
G12   draft   PASS    0.726 >= 0.6     0.726  union_recall.by_bin.<1d
                     Real-data Stage-1 recall for P<1d (baseline 0.44; 0.88 on synthetic). Relates to P16. Baseline from benchmarks/baselines/dev_medium_fullyear.json (T2, 2026-10-15). Real SMARTS noise; the achievable ceiling is unknown until T3 / T20 explain how much signal is recoverable, so these are first guesses.
RT1a  draft   PASS    0.232 <= base*1.25  0.930  runtime.median_seconds
                     Runtime, free on every scorecard: median s/star no more than 25% above the baseline's. Draft (reported only): parallel wall time moves with machine load.

Wrong answers (goals and guards judge on the total only):
          total system  other   baseline: total system  other
overall   0.018  0.006  0.012             0.018   n/a   n/a
1-3d      0.021  0.007  0.014             0.021   n/a   n/a
10-30d    0.013  0.013  0.000             0.020   n/a   n/a
3-10d     0.000  0.000  0.000             0.000   n/a   n/a
<1d       0.000  0.000  0.000             0.000   n/a   n/a
>30d      0.038  0.008  0.030             0.034   n/a   n/a

Regression guard (fail if a metric drops by more than its limit):
   base     new   delta  limit  metric
  0.272   0.289  +0.016  0.020  final.overall.success
  0.283   0.317  +0.034  0.060  final.by_bin.1-3d.success
  0.349   0.362  +0.013  0.060  final.by_bin.10-30d.success
  0.347   0.361  +0.014  0.060  final.by_bin.3-10d.success
  0.226   0.253  +0.027  0.060  final.by_bin.<1d.success
  0.208   0.211  +0.004  0.060  final.by_bin.>30d.success
  0.979   0.979  +0.000  0.060  union_recall.by_bin.1-3d
  0.980   0.980  +0.000  0.060  union_recall.by_bin.10-30d
  0.939   0.939  +0.000  0.060  union_recall.by_bin.3-10d
  0.726   0.726  +0.000  0.060  union_recall.by_bin.<1d
  0.913   0.917  +0.004  0.060  union_recall.by_bin.>30d

OVERALL: PASS
```
</details>

### Which baselines belong in the refresh
- The four dev-set baselines and `synth200_s0`, which `tests/test_coverage.py` reads; that test passes with the new code against the `_v9` tables.
- Not `profile15_fullyear_v8`: it is a runtime reference from the old laptop, and `goals.json` names it (question 4).
- Not `ranker_seed_null_p94`: it belongs to the ranker retrain.

## What didn't work
My first version of the shortest-period change started the wavelet method's trial grid at the new limit. The method takes its noise level from the whole grid, so removing the
quiet short end raised that level and it lost the correct candidate for 19-37 stars per dev run, at all periods. No reported period changed, because the wavelet is not one of
the fit's default sources, and the pass/fail summary did not show it. The grid now starts where it did, only the short candidates are dropped, and the losses are gone
(commit `ea494f9`, with a test). All numbers here are from the corrected code.

## Open questions for Rae
1. **Adopt the evolving-spots check despite set B?** **Answered (Rae, 2026-12-22): adopt it.** Across the four runs it gives 54 more successes than today's code and 4 more wrong stars, all on B. I recommend yes: no correct
   answer is lost, and the new wrong answers follow the noise star's slow signal, which the ranker or a systematic flag can address. A strict reading of the two-set rule says no.
2. **May I update five more test assertions?** `tests/test_p43_decayed_tail.py:55`, `tests/test_t31_variants.py:25`, `tests/test_t32_local_drift.py:40` (old default name),
   `tests/test_searchable_range.py:64` (old 4-cadence limit), and optionally `tests/test_scorecard_v4.py:100` (`SCORECARD_VERSION` 6 → 7 for the new keys). Merging before that leaves 8 failing tests (full suite now: 871 passed, 2 skipped, 8 failed, all 8 from these lines).
3. **Should 27.4 d count as systematic too?** Today only 13.7 d does. Three stars (four answers) between 25 and 30 d would move from "other": 014131, 621727 and 786907.
4. **Redo the runtime baseline on this laptop?** It needs an edit to `goals.json`, so I left it.
5. **Rename `tess_timescale_rel_dist` at the next ranker retrain?** That is the cheap moment.

**The 8 failing tests, by name** (left untouched until Rae approves; no other assertion contradicts an approved change):

- `test_p43_decayed_tail.py::test_p43_variants_registered_and_default_unchanged` (old default name)
- `test_t31_variants.py::test_resolve_comb_variant_default_env_and_unknown` (old default name)
- `test_t32_local_drift.py::test_t32_variants_registered_and_default_unchanged` (old default name)
- `test_searchable_range.py::test_reach_matches_reference_definition`, all five cases: `contiguous_1sector`, `1sector_orbit_gap`, `consecutive_2`, `gapped_2`, `1-2-13` (old 4-cadence limit)

`test_scorecard_v4.py:100` passes today; it would change only if the scorecard version is raised to 7.

## Reproduce
```bash
# From this worktree. runs/v10 is not in git, so install before the worktree is removed, or rescore first:
#   mkdir -p runs/v10 && cp reports/2026-12-22_v10-refresh/score4.sh runs/v10/ && runs/v10/score4.sh c2 ea494f9    (~2.5 min, 6 workers)
P=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python
$P reports/2026-12-22_v10-refresh/collect.py && $P reports/2026-12-22_v10-refresh/figures.py
$P tools/run_notebook.py reports/2026-12-22_v10-refresh/notebook.ipynb --kernel ss_arm64
```
**To install `_v10` after approval** (not run; the same files are staged in `runs/v10/proposed/`):
```bash
reports/2026-12-22_v10-refresh/stage_v10.sh benchmarks/baselines
git add benchmarks/baselines/*_v10.json benchmarks/baselines/*_v10_tables
git commit -m "Baselines _v10: P83, P92, P98, P106"
```
Then repoint `_v9` to `_v10` in `CLAUDE.md` (lines 41 and 137), `tools/compare_ranker_variants.py` (lines 63-66) and the queue in `docs/TASKS.md`. Keep the `_v9` files as history.

## Citations
No new sources. The 6-cadence limit is from our own test in `reports/2026-12-16_p103-periodic-vars-scope/` and your decision of 2026-12-21.
