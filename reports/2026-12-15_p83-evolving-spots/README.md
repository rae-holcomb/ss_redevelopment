# Comb checks that tolerate evolving spots (P83)

**Date:** 2026-12-15 · **Author:** P83 session (method-improver) · **Branch:** `claude/p83-comb-evolving-spots-74a105` · **Status:** draft

## TL;DR
- New comb variant `local_evo_l0x`: a candidate failing the half-lag or peak-position check still passes if its
  first 2 half-lag terms exceed 0.04 and at least 60% of its first 4 teeth sit on the comb. Wrong candidates fail at
  the first peak; true-period ones fail later, where evolving spots have moved and flattened the peaks.
- **Judging set (dev_medium_clean_v2):** success 27.2% → 28.9% (full-year) and 15.7% → 17.4% (assigned). Wrong is
  unchanged in both; check_goals passes.
- **Tuning set (dev_medium_b_clean):** +1.7 / +0.9 points. One extra wrong star in full-year (3.2% → 3.3%), which
  answered its noise source's own period.
- **Caveat:** the noise-free stars barely gain (137 → 141 of 300); there `mean_height_snr` blocks them (P97).
- Ranker gate values are unchanged; only pass flags move.
- **Rae decides:** adopt as default?

## Question / goal
`docs/TASKS_PROPOSED.md` P83 (`docs/TASKS.md` roadmap item 4). In the noise-free run (P77,
`reports/2026-12-14_noise-free-results/`), 32% of stars are declined, and 99% of those had the true period proposed.
All of them failed `half_lag_consistency`, and 93% also failed `frac_vertex_tol`, because ACF peaks drift and decay
when spots live only a few rotations. The goal is to make these checks tolerate evolving spots without letting wrong
answers in. It is judged by the CLAUDE.md threshold rule: tune on dev_medium_b_clean, judge on dev_medium_clean_v2,
both coverage modes, with no wrong-rate increase and no regression. Regression guards are in
`benchmarks/goals.json` (G9–G12 dev_medium).

## What I did
1. **Diagnosis on the tuning set's own candidates.** I re-ran Stage 2 on every candidate the v9 runs fitted for
   dev_medium_b_clean (full-year and assigned) and recorded, per candidate, the 6 half-lag terms
   h(kP) − h((k−½)P) and every tooth's vertex offset (`diag_halflag.py`, `diag_teeth.py`). "Before" is the v9 runs
   behind the `_v9` baselines (main checkout `runs/v9_*`, default variant `local_tol_trim_l0x`). No comb-stage code
   has changed since then, and the re-fit reproduced the v9 gate outcomes exactly (`frac_vertex_tol` agreed on 100% of
   candidates).
2. **Where the half-lag check fails.** Among candidates whose only failed checks are these two, 2922 of 2980 wrong
   ones fail at the first peak (k = 1), against 118 of 291 true-period ones.
3. **Design: an extra pass route, not a looser threshold.** A plain relaxation would let in far too much: about 830
   tuning-set stars have wrong candidates blocked only by these two checks, against about 100 stars with blocked
   true-period candidates. The early-peaks route (`claude_files/comb_fit.py`, spec keys `evo_half_lag_k`,
   `evo_half_lag_min`, `evo_first_teeth`; constants `P83_EVO_*`) is tried only when the old checks fail:
   - the other comb gates (n_peaks, frac_positive_heights, mean_height_snr, few_peaks_height) must still pass;
   - the first 2 half-lag terms must both be > 0.04 (ACF units);
   - `frac_vertex_tol` over the first 4 non-lag-0 teeth must be ≥ 0.6 (the existing threshold and tolerance
     0.05 P √n).

   If it passes, both checks are recorded as passed, with `early_peaks_route=True`. Their recorded **values** (the
   all-peak statistics) are unchanged. Any candidate that passed before still passes.
4. **Tuning.** I swept the margin (0–0.05), the number of early teeth (3–5) and the required fraction (0.6–1), with
   the star's answer simulated as the lowest-redchi passing candidate (`tune_sweep.py`). I chose the most permissive
   setting that kept wrong flat in assigned coverage on the tuning set. No setting kept it flat in full-year (one
   star, below).
5. **Judging.** Scorecards with `SS_COMB_VARIANT=local_evo_l0x` on both sets and both modes, 3 workers,
   `nice -n 15`, then `check_goals.py --baseline` against the `_v9` baselines. Dataset strings:
   `datasets/dev_medium_b_clean.csv,data_root=data/smarts_dev[,sectors=ignored]` and
   `datasets/dev_medium_clean_v2.csv,data_root=data/smarts_dev[,sectors=ignored]`.
6. **Noise-free diagnosis.** P77 stage A lifetime sweep (5, 15 and 40 d), old against new variant on the same
   Stage-1 candidates (`noise_free_check.py`). Used for diagnosis only, not tuning.
7. Unit tests: `tests/test_p83_evolving_spots.py` (8 tests). No existing assertion changed. Full suite: see Reproduce.

## Results

### Before / after (overall, fraction of stars)

| set, coverage | role | success | wrong | alias | declined |
|---|---|---|---|---|---|
| dev_medium_b_clean, full-year | tuning | 0.272 → **0.289** | 0.032 → 0.033 | 0.009 → 0.010 | 0.687 → 0.668 |
| dev_medium_b_clean, assigned | tuning | 0.168 → **0.177** | 0.019 → 0.019 | 0.002 → 0.002 | 0.811 → 0.802 |
| dev_medium_clean_v2, full-year | judging | 0.2723 → **0.2887** | 0.0176 → 0.0176 | 0.0082 → 0.0082 | 0.7019 → 0.6854 |
| dev_medium_clean_v2, assigned | judging | 0.1573 → **0.1737** | 0.0223 → 0.0223 | 0.0047 → 0.0047 | 0.8157 → 0.7993 |

`check_goals.py --baseline` (judging set, full-year; union_recall rows are unchanged and omitted):
```
Run: runs/p83_afy/metrics.json  (dataset datasets/dev_medium_clean_v2.csv,data_root=data/smarts_dev,sectors=ignored, commit 329a1db-dirty)
Baseline: benchmarks/baselines/dev_medium_clean_v2_fullyear_v9.json  (commit 773754e-dirty)
   base     new   delta  limit  metric
  0.272   0.289  +0.016  0.020  final.overall.success
  0.283   0.317  +0.034  0.060  final.by_bin.1-3d.success
  0.349   0.362  +0.013  0.060  final.by_bin.10-30d.success
  0.347   0.361  +0.014  0.060  final.by_bin.3-10d.success
  0.226   0.253  +0.027  0.060  final.by_bin.<1d.success
  0.208   0.211  +0.004  0.060  final.by_bin.>30d.success
OVERALL: PASS
```
Judging set, assigned: success 0.157 → 0.174; by bin <1d +0.041, 1-3d +0.041, 3-10d +0.000, 10-30d +0.013,
>30d +0.000; **PASS**. Tuning set: full-year 0.272 → 0.289 (<1d +0.058, 1-3d +0.029, 10-30d +0.012), **PASS**;
assigned 0.168 → 0.177, **PASS**. No bin regresses anywhere.

**Every star that changed outcome** (`data/transitions.csv`):

| set | declined → correct | declined → wrong | declined → alias | wrong → correct |
|---|---|---|---|---|
| judging, full-year | 13 | 1 | 0 | 1 |
| judging, assigned | 13 | 1 | 0 | 1 |
| tuning, full-year | 17 | 1 | 1 | 0 |
| tuning, assigned | 9 | 0 | 0 | 0 |

No correct answer was lost. The three new wrong answers:
- `…237806` (tuning, full-year): answer 5.384 d, true 42.9 d. **Its noise source's reference period is 5.392 d.**
- `…833625` (judging, full-year): answer 32.66 d, true 150 d. **Its noise source's reference period is 32.93 d.**
- `…037479` (judging, assigned): answer 2.96 d, true 6.83 d, noise period 4.74 d. A genuine error.

In the first two, the pipeline found a real periodic signal in the TESS star used as noise (flagged `quiet`, not
`periodic`), not the injected one. The wrong → correct star is `…136454` (21.97 → 24.41 d, true 24.63 d).

![outcomes by bin](figures/fig_outcomes_by_bin.png)
Success rises at every period below 30 d in both sets and both modes. The wrong-rate panels move by one star at a time;
the 10-30 d drop on the judging set is the wrong → correct star.

![declines by check](figures/fig_declines_by_check.png)
The declines that go away were blocked by the half-lag check (and usually also the peak-position check). Most
remaining declines also fail `mean_height_snr` or `frac_positive_heights`, which this task does not touch.

### Why this rule: the evidence
![first failing peak](figures/fig_first_failing_peak.png)
Among candidates failing the half-lag check, wrong candidates (red) fail at k = 1 in 75–83% of cases. True-period
candidates (green) fail at k = 1 in 39–45% of cases, and most of the rest at k = 2–4.

![tuning sweep](figures/fig_tune_sweep.png)
Each dot is one setting. The margin trades correct stars for wrong ones; the red circle is the pick. In full-year
coverage no setting gets below +1 wrong star (`…237806`, the noise-period star). In assigned coverage, margins of
0.04 or more reach 0 wrong.

### Noise-free stars: the motivating case is barely helped
![noise free](figures/fig_noise_free.png)
P77 stage A stars at 5, 15 and 40 d, with only the spot lifetime changed (decay in 0.5, 1, 2, 3 and 10 rotations;
20 stars each, 300 stars). Same Stage-1 candidates, old variant dashed and new solid. Recovery (within 10% of the
visible-spot period or its range) goes from 137 to 141 of 300. Declines go from 154 to 151 and misses from 9 to 8.
The early-peaks route picked the answer for 4 stars.

![why the route stays shut](figures/fig_nf_probe.png)
Why: for 17 declined stars (5 and 15 d, decay in 1–3 rotations) I took the candidate nearest the true period and
checked each part of the route (`nf_route_probe.py`). 16 of the 17 also fail `mean_height_snr` and/or
`frac_positive_heights` (red), which the route doesn't relax. Most also have fewer than 60% of their first 4 teeth
within tolerance, or a second half-lag term ≤ 0.04. When spots live 1–2 rotations, the second and third ACF peaks
are already gone or displaced, not only the late ones. P77's own test fit at the true period found the same:
mean_height_snr failed in 70% of declines. **So the dev-set gain comes from milder evolution (late peaks drifting),
and the noise-free extreme needs the other gates changed too** (follow-up P97). I tuned nothing on these stars.

![example ACFs](figures/fig_example_acfs.png)
Two noise-free stars that the route rescued. Peaks 1–2 are clean (bold green terms) and the later terms are weak or
negative (red, decayed and drifted). The old check required all six to be positive.

### Ranker inputs (for planning the P90 retrain)
![gate pass rates](figures/fig_gate_pass_rates.png)
Change in per-candidate pass rates, over every fitted candidate. The flags move on true-period candidates and
almost not at all on wrong ones.

| (judging set, full-year) | before | after |
|---|---|---|
| `half_lag_consistency` pass, true-period candidates | 0.454 | 0.479 |
| `half_lag_consistency` pass, other candidates | 0.0754 | 0.0757 |
| `frac_vertex_tol` pass, true-period candidates | 0.546 | 0.547 |
| `passed_gates`, true-period candidates | 0.254 | 0.280 |
| `passed_gates`, other candidates | 0.0028 | 0.0031 |

All four sets are in `data/gate_pass_rates.csv`. Every gate **value** column (`*_value`, `half_lag_contrast`) is
identical before and after, since the route records the all-peak statistics. The ranker sees the shift only through
the pass flags and `passed_gates`. A new diagnostic, `half_lag_min_early`, is stored in the candidate diagnostics but
is not yet a ranker feature. The ranker must be retrained with this variant (P90) if it becomes the default.

**Runtime:** median 0.958 s per star (judging, full-year), against 0.930 s for the v9 baseline from another day.
The route adds only a few array operations, and only for candidates that failed the old checks.

## What didn't work
- **Judging half-lag on the first K peaks with no margin (K = 1–4).** On the tuning set, K = 2 recovered +26
  correct for +6 wrong (full-year) and +22 / +15 (assigned). Two terms give much less evidence than six, so they
  need a margin.
- **Scaling by peak decay.** Counting only teeth or terms whose peak is still above half of the first peak gave
  about the same correct gains as the fixed first-K rule, with more wrong (K2 + "alive" teeth: +27 / +10,
  full-year).
- **Loosening the peak-position check on its own** (first-K teeth as an OR with the old check) added nothing. The
  first-K teeth test helps only as a *requirement* of the new route: it is stricter when the early teeth are off the
  comb.
- **A margin relative to the peak height** (min term > f × h1) was worse than the absolute margin at every f
  tested.

## Open questions for Rae
1. **Make `local_evo_l0x` the default?** It passes on the judging set in both modes (wrong unchanged, +1.6 points).
   On the tuning set it adds one wrong star in full-year, so it breaches the strict rule there by 0.001. That star
   answered its noise source's own period. Switching the default means changing
   `DEFAULT_COMB_VARIANT` and the `== "local_tol_trim_l0x"` assertions in `tests/test_p44_lag0_out.py` and
   `test_p59_lag0_gates.py`, plus new `_v10` baselines. I didn't touch either.
2. **Two of the three new wrong answers are the noise star's own period.** Should the scorecard report a "found the
   noise source's period" outcome apart from "wrong"? `noise_period_match` exists per star, but `final.overall.wrong`
   counts these. It matters for every future threshold decision under the two-set rule.
3. The early-peaks route helps short periods most (<1 d and 1-3 d: +3 to +6 points). Most remaining declines fail
   `mean_height_snr` or `frac_positive_heights`. Evolving spots probably weaken those too (late teeth are low); a
   follow-up could apply the same early-teeth idea to them (proposed as P97).

## Reproduce
```bash
P=/opt/anaconda3/envs/ss_openblas/bin/python
R=reports/2026-12-15_p83-evolving-spots
# diagnosis + tuning sweep (needs the main checkout's runs/v9_bfy, runs/v9_bas; ~1 min each)
for s in B_fy B_as; do nice -n 15 $P $R/diag_halflag.py $s --max-stars 5000; nice -n 15 $P $R/diag_teeth.py $s; done
$P $R/tune_sweep.py
# scorecards (~5 min each at 3 workers)
SS_COMB_VARIANT=local_evo_l0x nice -n 15 $P benchmarks/scorecard.py --manifest datasets/dev_medium_clean_v2.csv --data-root data/smarts_dev --ignore-manifest-sectors --n-workers 3 --outdir runs/p83_afy
SS_COMB_VARIANT=local_evo_l0x nice -n 15 $P benchmarks/scorecard.py --manifest datasets/dev_medium_clean_v2.csv --data-root data/smarts_dev --n-workers 3 --outdir runs/p83_aas
SS_COMB_VARIANT=local_evo_l0x nice -n 15 $P benchmarks/scorecard.py --manifest datasets/dev_medium_b_clean.csv --data-root data/smarts_dev --ignore-manifest-sectors --n-workers 3 --outdir runs/p83_bfy
SS_COMB_VARIANT=local_evo_l0x nice -n 15 $P benchmarks/scorecard.py --manifest datasets/dev_medium_b_clean.csv --data-root data/smarts_dev --n-workers 3 --outdir runs/p83_bas
$P benchmarks/check_goals.py runs/p83_afy/metrics.json --baseline benchmarks/baselines/dev_medium_clean_v2_fullyear_v9.json
# (likewise p83_aas vs dev_medium_clean_v2_assigned_v9, p83_bfy vs dev_medium_b_clean_fullyear_v9, p83_bas vs dev_medium_b_clean_assigned_v9)
nice -n 15 $P $R/noise_free_check.py --n-workers 3      # ~15 min
(cd $R && nice -n 15 $P nf_route_probe.py)               # ~1 min
$P $R/analysis.py collect && $P $R/analysis.py figures
nice -n 15 $P -m pytest -q
```
`data/diag_terms_*` and `data/diag_teeth_*` (7 MB) are gitignored; `diag_*.py` regenerates them.

## Citations
- McQuillan, Aigrain & Mazeh 2013, MNRAS 432, 1203 (the half-period rule that the T18 half-lag check generalizes);
  "Used for: P83" line added in `docs/BIBLIOGRAPHY.md`. No new sources.
