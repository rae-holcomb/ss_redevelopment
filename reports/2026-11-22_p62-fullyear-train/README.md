# P62: full-year training rows for the ranker v1 decline model

**Date:** 2026-11-22 · **Author:** Claude (ranking-model-builder session) · **Branch:** `claude/p62-fullyear-train-b86f0e` · **Status:** adopted by Rae 2026-12-14 (persistent-cut question open)

## TL;DR
- **Training on 1,000 full-year rotators and the full-year negatives raises success over v1 on all four dev tables (+0.009 to +0.022). Wrong stays within +0.002 of v1 and under hand. It passes the two-set rule at per-bin target 0.85.**

  | success / wrong | hand (`_v9`) | v1 (0.86) | **P62 (0.85)** |
  |---|---|---|---|
  | dev_medium full-year | 0.270 / 0.019 | 0.312 / 0.016 | **0.334 / 0.017** |
  | dev_medium assigned | 0.154 / 0.030 | 0.201 / 0.025 | **0.211 / 0.026** |
  | dev_medium_b full-year | 0.272 / 0.032 | 0.328 / 0.015 | **0.346 / 0.017** |
  | dev_medium_b assigned | 0.168 / 0.019 | 0.218 / 0.013 | **0.227 / 0.013** |

- **> 30 d full-year now beats hand:** 0.233 / 0.201 vs 0.211 / 0.185 (v1: 0.207 / 0.172).
- **Non-rotator FPs, dev_medium full-year:** 6 → 4 of 434 (hand: 1). On full-year *training* negatives (OOF) the rate rises, 1.6% → 2.3%.
- **Declined-right at > 30 d full-year** barely moves (64 → 59, 71 → 61): those scores overlap wrong top-1s.
- **The persistent-source cut makes no measurable difference.** Rae adopted P62 at 0.85 (2026-12-14).

## Question / goal
P62 in `docs/TASKS_PROPOSED.md`, Rae's P24 fallback, approved 2026-11-21. Ranker v1 (`reports/2026-11-21_ranker-v1/`) was trained only on assigned coverage, and had two full-year weak spots:
- 52 of its 58 losses to hand were correct top-1s that it declined, mostly > 30 d full-year;
- it answered on 6/434 full-year non-rotators, against hand's 1.

The task: build a full-year table for `nested_1k`, retrain with full-year rotators and full-year negatives, and judge with the two-set rule. No `goals.json` goal is targeted; G9–G11 are graded below for information.

## What I did
1. **Full-year feature table** for `train_v0.csv`'s `nested_1k` rows (`train_order` 0–999), on the default comb variant `local_tol_trim_l0x`.
   - Dataset string: `datasets/train_v0.csv,data_root=/Volumes/Data_Vault/smarts_data,sectors=ignored`.
   - The build read the Data_Vault drive at 1 worker under `nice -n 15`, with output on the drive at `.../extracted/p31_tables_l0x/train_1k_fullyear/`.
   - It took **17 min** (~1 s/star) for 1,000 stars and 22,939 candidate rows, with 0 errors and no drive drops.
   - The table was copied once to `<main>/runs/p31_l0x_train_tables/train_1k_fullyear/`.
   - Full-year means 9–13 sectors (mean 11.9), against 1–13 (mean 5.0) for the same stars assigned.
2. **Trainer change** (`tools/train_ranker_v1.py --train-full <table>`). It became the default on adoption; `--train-full none` reproduces v1 bit-for-bit (`summary.csv` and `thresholds.json` are byte-identical).
   - **Rotators.** Full-year rotators get a `-full` star_id suffix. They keep their `noise_tic`, so v1's `GroupKFold` folds are unchanged, and a star's assigned and full-year copies always share a fold.
   - **Ranker.** Trained on 3,000 assigned + 1,000 full-year rotators.
   - **Decline model.** Trained on those plus the negatives: 2,100 assigned draws and the **700 full-year draws** (one per kept source), minus the 43 persistent-period sources as in v1.
   - **Full-year negative ratio: 0.7 per rotator** (700 / 1,000), the same as assigned (2,100 / 3,000). With equal ratios, the global precision weighting (negatives at r = 1 per rotator) is also correct within each mode, so neither mode's precision is set by the other's negatives.
   - **Everything else is as in v1:** 138 features, `rank:ndcg` depth 3 / eta 0.1 / 150 rounds, per-bin thresholds from training OOF, the 0.80–0.98 target grid.
   - **Ablation run:** `--keep-persistent` trains on all 743 sources in both modes.
3. **Judging** on `dev_medium_clean` and `dev_medium_b_clean`, full-year and assigned (`runs/p31_l0x_dev_*` tables), with the dev_medium negatives (`neg_dev_medium`).
   - Two-set rule (`analysis.tuning`): each direction picks the target that maximizes the tuning set's success with wrong ≤ hand in both modes, then judges on the other set.
   - The operating point is the loosest target that passes on all four tables (how v1's 0.86 was chosen under Rae's rule).
4. **v1's full-year training OOF** comes from v1's fold models: each full-year copy is scored by the fold model that never saw its noise source. So the "train OOF full-year" panels compare like with like.

No holdout, no TESS validation stars.

## Results

### Two-set rule
![tuning](figures/fig_tuning.png)
Wrong (bottom row) against the per-bin target. P62 (green) crosses each hand line (dashed blue) at about the same place as v1 (orange), while its success (top row) sits above v1 at nearly every target up to 0.97.

| run | tuned on → judged on | pick | judged full-year success / wrong (hand) | judged assigned success / wrong (hand) | passes |
|---|---|---|---|---|---|
| v1 | dev_medium → dev_medium_b | 0.86 | 0.328 / 0.015 (0.272 / 0.032) | 0.218 / 0.013 (0.168 / 0.019) | yes / yes |
| v1 | dev_medium_b → dev_medium | 0.84 | 0.324 / 0.030 (0.270 / 0.019) | 0.209 / 0.029 (0.154 / 0.030) | **no** / yes |
| **P62** | dev_medium → dev_medium_b | **0.85** | 0.346 / 0.017 | 0.227 / 0.013 | yes / yes |
| P62 | dev_medium_b → dev_medium | 0.83 | 0.347 / 0.026 | 0.223 / 0.037 | **no / no** |
| P62 no cut | dev_medium → dev_medium_b | 0.85 | 0.340 / 0.013 | 0.225 / 0.010 | yes / yes |
| P62 no cut | dev_medium_b → dev_medium | 0.82 | 0.359 / 0.026 | 0.222 / 0.035 | no / no |

- As in v1, tuning on dev_medium_b, whose baseline wrong rate is looser, picks a target that fails dev_medium.
- The loosest target passing all four tables is **0.85 for P62** (0.86 for v1), and 0.85 for the no-cut run.
- The targets are not on the same scale: P62's training OOF pool now holds full-year rows. So the table below also shows P62 at v1's target, 0.86.

### Headline numbers
| table | rule | success | wrong | alias | declined | non-rotator FP |
|---|---|---|---|---|---|---|
| dev_medium full-year | hand | 0.270 | 0.019 | 0.008 | 0.703 | 1/434 |
| | v1 (0.86) | 0.312 | 0.016 | 0.007 | 0.665 | 6/434 |
| | **P62 (0.85)** | **0.334** | 0.017 | 0.003 | 0.645 | **4/434** |
| | P62 at 0.86 | 0.320 | **0.011** | 0.003 | 0.665 | 4/434 |
| dev_medium assigned | hand | 0.154 | 0.030 | 0.005 | 0.811 | 35/1,302 |
| | v1 | 0.201 | 0.025 | 0.002 | 0.771 | 12/1,302 |
| | **P62 (0.85)** | **0.211** | 0.026 | 0.002 | 0.761 | 15/1,302 |
| | P62 at 0.86 | 0.205 | 0.023 | 0.002 | 0.770 | 14/1,302 |
| dev_medium_b full-year | hand | 0.272 | 0.032 | 0.009 | 0.687 | n/a |
| | v1 | 0.328 | 0.015 | 0.006 | 0.651 | |
| | **P62 (0.85)** | **0.346** | 0.017 | 0.008 | 0.629 | |
| | P62 at 0.86 | 0.340 | 0.014 | 0.007 | 0.639 | |
| dev_medium_b assigned | hand | 0.168 | 0.019 | 0.002 | 0.811 | n/a |
| | v1 | 0.218 | 0.013 | 0.002 | 0.767 | |
| | **P62 (0.85)** | **0.227** | 0.013 | 0.001 | 0.759 | |
| | P62 at 0.86 | 0.222 | 0.011 | 0.001 | 0.766 | |

- **At v1's own target (0.86), P62 has higher success *and* lower wrong than v1 on all four tables.**
- **At its two-set pick (0.85),** it trades a little of that wrong-rate margin for success. The wrong rate rises by at most 0.002 over v1, and stays under hand everywhere.

Star by star (dev rotators, P62 at 0.85 vs v1 at 0.86):

| table | P62 gains | P62 loses |
|---|---|---|
| dev_medium full-year | 22 | 3 |
| dev_medium assigned | 11 | 3 |
| dev_medium_b full-year | 19 | 1 |
| dev_medium_b assigned | 13 | 4 |

Of the 11 losses, 10 are now declined and 1 is now answered wrong.

`check_goals.py` on P62's pick (ranker answers as the scorecard's `final` block, `data/ranker_metrics_*.json`) against `_v9`. All four tables PASS the regression guard:
```
dev_medium full-year: G9 0.334 (FAIL >=0.35, base 0.270) | G10 wrong 0.017 PASS | G11 <1d 0.331 PASS (>=0.30, base 0.223)
  guard: overall +0.064; <1d +0.108; 1-3d +0.114; 3-10d +0.079; 10-30d +0.033; >30d +0.022   OVERALL: PASS
dev_medium assigned / dev_medium_b full-year / dev_medium_b assigned: OVERALL: PASS (every bin >= base; data/check_goals.txt)
```
G11 (< 1 d success ≥ 0.30) now passes; v1 missed it by 0.003. G9 still misses.

### Purity–completeness
![purity-completeness](figures/fig_purity_completeness.png)
- **Dev and full-year OOF panels:** the P62 curve (green) lies on or above v1's (orange) almost everywhere. The curves touch or cross briefly near answer rates of 0.2–0.25 on dev_medium assigned and 0.35 on full-year OOF.
- **Train OOF assigned:** the two curves overlap.
- **Largest gap:** dev_medium full-year, at answer rates of 0.3–0.5.
- **Diamonds** mark each run's operating point; P62's sits to the right of v1's on every panel.
- **Matched precision 0.88:** success rises 0.332 → 0.366 (dev_medium full-year) and 0.365 → 0.385 (dev_medium_b full-year).
- **The no-cut run** (dashed grey) is indistinguishable from P62.

### Per period bin (hand, v1, P62)
![per bin](figures/fig_per_bin.png)
- **Top row (success):** P62 is at or above v1 in 19 of 20 bin-table cells. The one exception is dev_medium_b assigned > 30 d, 0.041 vs 0.045 (1 star).
- **> 30 d full-year success** is now above hand on both sets: 0.233 vs 0.211 and 0.201 vs 0.185. v1 was below hand in both.
- **Middle row (wrong):** P62's > 30 d full-year wrong rate rises over v1's (0.025 vs 0.018 and 0.029 vs 0.019), but stays below hand (0.040 and 0.051).
- **Other wrong-rate changes are 1-star moves either way.** For example, dev_medium full-year 1–3 d goes 0.020 → 0.027 and 10–30 d 0.026 → 0.013.

### Declined with a right top-1
![declined right](figures/fig_declined_right.png)
- **The pool shrinks only a little.** In the > 30 d full-year bars it goes 64 → 59 (dev_medium) and 71 → 61 (dev_medium_b).
- **Totals** go 158 → 153 and 171 → 161 full-year, and 115 → 120 and 136 → 129 assigned.
- **Full-year training OOF:** > 30 d goes 57 → 60. The ranker now puts more right periods at top-1, and some of them land in the declined pool.

![long-period scores](figures/fig_long_period_scores.png)
**The failure mode that remains.** For > 30 d full-year rotators whose top-1 is right (solid lines), many still get low decline scores, mixed in with the not-right top-1s (dashed).
- Between scores of 0.2 and the 0.72 threshold, P62 has 45 right and 55 not-right top-1s on dev_medium, and 44 and 66 on dev_medium_b.
- P62 separates the two groups only slightly better than v1: AUC 0.848 → 0.868 and 0.839 → 0.850.
- So lowering the threshold would admit about as many bad answers as good ones. Better separation probably needs new features (P67); whether more full-year rows would also help is untested (P70).

### Non-rotator false positives by mode
![fp](figures/fig_fp_by_mode.png)

| non-rotators answered | hand | v1 | P62 | P62 no cut |
|---|---|---|---|---|
| dev_medium full-year | 1/434 | 6/434 | **4/434** | 4/434 |
| dev_medium assigned | 35/1,302 | 12/1,302 | 15/1,302 | 14/1,302 |
| train OOF full-year | 1.7% (hand, 743) | 12/743 = 1.6% | **16/700 = 2.3%** | 18/743 = 2.4% |
| train OOF assigned | 3.0% (2,100) | 29/2,100 = 1.4% | 37/2,100 = 1.8% | 41/2,229 = 1.8% |

- **dev_medium full-year improves from 6 to 4 answered,** but 4 is still above hand's 1.
- **The training-pool rates go up in both modes.** The precision calibration now counts the many full-year rotators that are right at high score, so P62 answers more stars of all kinds at the same target. Its full-year training-OOF precision at the pick is 0.849, against v1's 0.880 on the same stars.
- Dev and training pools disagree in direction; both counts are small (4–6 and 12–16 stars). See Open question 3.

### Persistent-source cut (Rae's v1 decision 5: run once without it)
At its own two-set pick (0.85), the no-cut run gives the following success / wrong rates and FPs:

| table | no cut | P62 (with cut) |
|---|---|---|
| dev_medium full-year | 0.324 / 0.014 | 0.334 / 0.017 |
| dev_medium assigned | 0.205 / 0.023 | 0.211 / 0.026 |
| dev_medium_b full-year | 0.340 / 0.013 | 0.346 / 0.017 |
| dev_medium_b assigned | 0.225 / 0.010 | 0.227 / 0.013 |
| dev FPs (full-year, assigned) | 4/434, 14/1,302 | 4/434, 15/1,302 |

- Without the cut, the run is a little more conservative: −0.002 to −0.010 success and −0.003 wrong.
- Its curves overlap P62's on every panel. These are a handful of stars per table, so **the cut does not measurably matter.**

## What didn't work
- **First build launch:** it stopped at once because this shell had no `SMARTS_DATA_ROOT`, so relative manifest paths resolved against the repo. Passing `--data-root /Volumes/Data_Vault/smarts_data` fixed it. `train_3k`'s config has `data_root: null` because the variable was set when it was built.
- **Tuning on dev_medium_b** picks 0.83, which fails dev_medium in both modes. v1 had the same problem in one mode. dev_medium_b's looser baseline wrong rate (0.032 full-year) makes it the weaker tuning set.
- **Declined-right at > 30 d full-year:** extra training rows recover only 5–10 stars per table. The score overlap in `fig_long_period_scores` is the reason.

## Open questions for Rae
Answered by Rae on 2026-12-14, except question 2.
1. **Adopt P62 at per-bin target 0.85: yes.** `--train-full` is now the trainer's default; `--train-full none` gives v1.
   - Caveat, as for v1: 0.85 passes on all four tables, but tuning on dev_medium_b alone picks 0.83, which fails dev_medium. So 0.85 was chosen using both dev sets, and neither is a fully independent test of it.
2. **Persistent-source cut: keep or drop? Still open.** It makes no measurable difference (above). I'd keep it, as decided for v1.
3. **Training-pool FP rates rose** (full-year 1.6% → 2.3%, assigned 1.4% → 1.8%), while dev_medium full-year fell (6 → 4) and dev_medium assigned rose (12 → 15). A likely but untested cause is that both modes share one set of thresholds. **Rae: accept for now;** per-mode thresholds stay proposed as P69.
4. **The remaining > 30 d full-year declined-right pool (59 and 61 stars).** **Rae: not now;** the learning curve stays proposed as P70, and the pool belongs with P67.

**Correction (2026-12-14).** The first version of the star-by-star table and of `fig_long_period_scores` counted only `correct` as right and left out `diffrot`, which the project counts as success. Both are fixed. Headline, per-bin, declined-right and FP numbers always used the right definition.

## Reproduce
```bash
PY=/opt/anaconda3/envs/ss_openblas/bin/python
MAIN=/Users/raeholcomb/Documents/GitHub/ss_redevelopment
# full-year table (drive, 1 worker, ~17 min); then copy candidates/stars/config to $MAIN/runs/p31_l0x_train_tables/train_1k_fullyear/
nice -n 15 $PY tools/build_feature_tables.py --manifest datasets/train_v0.csv --data-root /Volumes/Data_Vault/smarts_data \
    --only nested_1k --ignore-manifest-sectors --n-workers 1 --resume \
    --outdir /Volumes/Data_Vault/smarts_data/extracted/p31_tables_l0x/train_1k_fullyear
F=$MAIN/runs/p31_l0x_train_tables/train_1k_fullyear
nice -n 15 $PY tools/train_ranker_v1.py --train-full $F --outdir $MAIN/runs/ranker_p62/base                    # ~60 s
nice -n 15 $PY tools/train_ranker_v1.py --train-full $F --keep-persistent --outdir $MAIN/runs/ranker_p62/keeppers
nice -n 15 $PY tools/train_ranker_v1.py --train-full none --outdir $MAIN/runs/ranker_p62/v1_repro   # byte-identical to runs/ranker_v1/nohalf
nice -n 15 $PY reports/2026-11-22_p62-fullyear-train/analysis.py --v1 $MAIN/runs/ranker_v1/nohalf \
    --p62 $MAIN/runs/ranker_p62/base --p62kp $MAIN/runs/ranker_p62/keeppers
$PY reports/2026-11-22_p62-fullyear-train/figures.py
$PY benchmarks/check_goals.py reports/2026-11-22_p62-fullyear-train/data/ranker_metrics_dev_medium_fullyear.json \
    --baseline benchmarks/baselines/dev_medium_clean_fullyear_v9.json   # same for the other three
$PY tools/run_notebook.py reports/2026-11-22_p62-fullyear-train/notebook.ipynb
```
