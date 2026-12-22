# Eclipsing binaries: a larger sample, and a second look at declined stars that should not be adopted

**Date:** 2026-12-22 · **Branch:** `claude/eb-second-look-d3b0c1` · **Status:** draft

## Key Question/Problem
In a small sample, the pipeline proposed the right period for most eclipsing binaries (EBs) but then declined them. Does that hold in a larger sample, and can the
easy ones be recovered from the declined stars without adding wrong answers for rotators or quiet stars?

## TL;DR
**Yes to the first, no to the second. The second look finds EBs well, but it fails both safety limits we fixed in advance, so it should not be adopted.** It stays off
and nothing in the pipeline calls it.

- **Rotators:** wrong answers rise in all four dev runs (15 to 26, 20 to 27, 35 to 50, 20 to 32 stars) and no right period is added. The limit was zero extra.
- **Quiet stars:** 18 of 2,841 gain a period (0.63%). The limit was 0.1%.
- **EBs, judging half (run once, everything frozen first):** 14 EBs gain a period: 10 right, 4 at twice the label period, none wrong. For EBs with unequal eclipses, the share
  at the right period goes from 17 to 25 of 57. No pulsator gains a period.
- **The earlier result holds, more mildly.** For unequal eclipses the right period is proposed for 100 of 115 stars but passes the checks for only 42.
  The first study had 28 and 8 of 33. The new evolving-spots default does not explain the difference: switching it off changes no final answer in this sample.
- **Why it fails:** shallow dips and ramps in real TESS noise line up by chance and look like weak eclipses. Most are far less significant than the EBs found.
  A stricter limit might work, but we only saw this after judging, so it needs new stars.
- **Relaxing the existing checks is worse:** 64 to 157 wrong periods added per dev run for 30 to 48 right ones, in its mildest form.
- **Two by-products:** an obvious EB sits in the quiet-star pool (TIC 233738966), and one noise source used in the dev sets shows eclipses at 2.817 d.

**Rae decided (2026-12-22):** leave EBs to the ranker; keep P_orb/2 as the near-equal label; TIC 233738966 leaves the quiet pool; flag the noise source; guard wrong answers in `check_goals.py`.

## Task and goals
P114 (sample; done as P135) and P115 (second look; done as P136). No goal in `benchmarks/goals.json` covers EBs. Limits and rules were committed before any result in
`tools/eb_second_look/DESIGN.md`. Rotators come first; a complete EB catalogue is not a goal.

## What I did
1. Drew 295 stars with checked periods, split into a tuning half (148) and a judging half (147) before downloading anything.
2. Tuned on the tuning half only, then froze the code and limits (commit `4c6e565`).
3. Ran the four dev scorecards, the judging half once, and 2,926 stars from the quiet-star recheck. Nothing was changed after seeing them.

Dataset strings: `datasets/dev_medium_clean_v2.csv` and `datasets/dev_medium_b_clean.csv`, `data_root=data/smarts_dev`, each full-year (`sectors=ignored`) and assigned.

## Results
### Rotators: fails
![dev](figures/dev_wrong.png)
Look at the orange: every bit of it is a rule violation. Existing answers did not move in any run.

| Run | wrong, before to after | systematic | other | new periods | right | half or double |
|---|---|---|---|---|---|---|
| A full-year | 15 to 26 | 5 to 5 | 10 to 21 | 15 | 0 | 4 |
| A assigned | 20 to 27 | 5 to 6 | 15 to 21 | 8 | 0 | 1 |
| B full-year | 35 to 50 | 10 to 10 | 25 to 40 | 16 | 0 | 1 |
| B assigned | 20 to 32 | 4 to 6 | 16 to 26 | 14 | 0 | 2 |

`check_goals.py --baseline` first printed `OVERALL: PASS` for all four, because its guards watched only success and recall. With the guard Rae approved afterwards, all four FAIL. For example, B full-year:
```
          total system  other   baseline: total system  other
overall   0.050  0.010  0.040             0.035  0.010  0.025
```
Full outputs: `data/check_goals_*.txt`.

### Quiet stars: fails
18 of 2,841 quiet stars gain a period. Leaving out the obvious EB (below) leaves 17, still far over the limit of 2. The unchanged pipeline itself gives 109 of them a period,
which is a separate matter: some may be real slow or faint variables.

- **Which stars:** every star the 2026-12-22 SPOC recheck (P113, v2) calls `quiet`, on the same sectors, SAP flux. They were chosen for being quiet, by other sessions, and
  none is in the EB sample. They played no part in the tuning.
- **Caveat:** they were pre-screened with a box-dip search, so this test is easier than a random field.
- **Stars that screen removed for dips (85, not counted):** 1 gains a period. TIC 137389526 has clean 0.3% dips every 3.912 d, so that one looks real.

![quiet](figures/quiet_pool.png)
The four most significant cases. Second row: TIC 233738966, a clear EB (6% primary and a secondary, 9.271 d) that the screen left in the quiet pool because it counted only
one dip event. Rows 1 and 3 look like instrumental dips and glitches, not eclipses.

### Eclipsing binaries
![recovery](figures/eb_recovery.png)
Compare open with filled circles. The gain is at 3-10 d; contact systems were already fine, and beyond 10 d most stay out of reach. Bars are 95% intervals, and they are wide.

| Judging half | n | right before | right after | at the other factor of 2, before / after | wrong, before / after |
|---|---|---|---|---|---|
| Unequal eclipses | 57 | 17 (20-43%) | 25 (32-57%) | 13 / 13 | 4 / 4 |
| Near-equal | 22 | 12 (35-73%) | 14 (43-80%) | 0 / 4 | 0 / 0 |
| Contact | 18 | 14 (55-91%) | 14 (55-91%) | 3 / 3 | 0 / 0 |

- **Near-equal label:** with P_orb as the label instead of P_orb/2, near-equal systems go from 0 to 4 right of 22, and 12 to 14 sit at half of it. The four doubles become right.
- **Without the 13 stars whose catalogue periods disagree** (both halves, unequal): 34 to 48 right of 107, against 36 to 52 of 115 with them.
- **Weighted to the parent catalogues** (judging half, unequal): 33% to 36%, against 30% to 44% unweighted. The gain sits in bins we oversampled, so it would be small in practice.
- **Tuning half:** 12 new periods: 10 right, 1 double, 1 wrong. The wrong one matches the period in VSX, so the main catalogue may be in error; it still counts as wrong.
- **EBs still declined:** 38 of 195. 21 have a period longer than the light curve can test, and 3 more were never proposed.
- One pulsator had no usable data (every orbit flagged).

![examples](figures/eb_examples.png)
Two recovered, two still missed. The misses have obvious eclipses but fail on strong slow variability (third row) and on one burst of bad data (fourth row).

### Why it fails
![why](figures/why_it_fails.png)
Orange crosses (dev) and grey squares (quiet) sit at low S/N, blue dots (EBs) at high S/N. The tuning half held only known variables, so it could not warn us that the limit of 12 was too low.

![false](figures/false_periods.png)
Rows 2 to 4 are ramps and dips that line up. Row 1 is different: real primary and secondary eclipses at 2.817 d in the TESS star that supplied the noise (TIC 10002408980). The same signal
appears in all three dev stars built on it. In total 47 dev stars, on 40 noise sources, gained a period in at least one run, none of them right.

**A lead, not a result:** every EB period added has S/N of 100 or more. Above 85, no dev star and 3 quiet stars remain, one of them the real EB. This cut was chosen after seeing the answers, and most
of our EBs are bright, so it can only be judged on new stars.

### Relaxing the existing checks instead
![relaxed](figures/relaxed_gates.png)
Every point lies far right of the dotted line: each version adds more wrong periods than right ones. Waiving only `mean_height_snr` adds 134, 64, 157 and 85 wrong periods for 46, 30, 48 and 30 right.

### Sample
![sample](figures/sample.png)
Depths run from below 1% to near-total, and both halves cover the same range. 195 EBs (115 unequal, 45 near-equal, 35 contact) and 100 pulsators; none is in `tess_validation_v1`.
Bins are filled evenly, so use `stratum_weight` for totals. 150 EBs come from Prsa+2022 (2-min targets, brighter than typical). Gaia stars were kept only if a second source gives the same period.

## What didn't work
- **Tuning on EBs and pulsators alone.** Neither free limit changed any result there, so the tuning could not see the real danger. A future version needs quiet stars in the tuning half.
- **First version:** returned 3 and 5 times the right period for two tuning stars; trying P/2 to P/6 fixed one.
- **The tie-break written in `evaluate.py`** would have picked the strictest limits (S/N 30, scatter 0.15) from equal results. I kept the starting values, as `DESIGN.md` recorded before
  any judging, but I had not written down that the two rules conflict.
  By the S/N values above, S/N 30 alone would still have failed on the dev sets.

## Open questions for Rae
All answered on 2026-12-22:
1. **Leave EBs to the ranker?** Yes. The eclipse measurements are proposed as ranker features (P137).
2. **Near-equal eclipses:** P_orb/2, as used here. Rae asked for whatever matches past work: the first EB study (P103) counted these systems as right at P_orb/2, and the rule is to label the period
   the light curve repeats at. P_orb stays in `p_orb`.
3. **TIC 233738966:** leaves the quiet pool. The SPOC training trial already drops it; the merged P113 list does not yet (P138).
4. **TIC 10002408980:** flagged. The dev lists became `dev_small_clean_v3` (44), `dev_medium_clean_v3` (851) and `dev_medium_b_clean_v2` (996), and the `_v10` baselines were rescored on them. Wrong-star counts
   are unchanged (15, 20, 35, 20). The numbers in this report are on the older lists.
5. **`check_goals.py`:** now fails if the total wrong rate rises at all.

Existing tests changed: names and baselines point at the new lists, and the two "no flagged star" checks of `test_dev_medium_b.py` look at the four-star-shorter copy.

## Data on disk
`data/p114/lc` in the main checkout: 2,120 files, 1.29 GB, none missing. It can be moved to the drive or deleted once Rae has accepted this report; `files_plan.csv` allows a new download.
`data/p114/quiet` holds only links and results (55 MB) and can be deleted then too.

## Reproduce
```bash
PY=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python; R=reports/2026-12-22_p135-eb-sample; D=<main checkout>/data
$PY tools/eb_second_look/build_sample.py --check
$PY tools/eb_second_look/fetch.py --go                      # 1.29 GB
$PY tools/eb_second_look/run_stars.py --stars datasets/proposed/p135_periodic_vars.csv --root $D/p114/lc --split judge --out $D/p114/runs/judge.jsonl   # and --split tune
$PY tools/eb_second_look/scorecard_on.py --manifest datasets/dev_medium_clean_v2.csv --data-root data/smarts_dev --outdir runs/p136/a_as   # a_fy: --ignore-manifest-sectors; b_*: dev_medium_b_clean
$PY tools/eb_second_look/compare_dev.py <main checkout>/runs/v10 runs/p136 $R/data
$PY tools/eb_second_look/quiet_check.py prepare $D/p113/bulk_checks/classes_all_spoc_v2.csv $D/p114/quiet    # needs Data_Vault
$PY tools/eb_second_look/run_stars.py --stars $D/p114/quiet/stars.csv --root $D/p114/quiet/lc --out $D/p114/quiet/rows.jsonl    # 53 min, 2 workers
$PY tools/eb_second_look/quiet_check.py summary $D/p114/quiet $R/data
$PY tools/eb_second_look/report_tables.py $D/p114 runs/p136 $R/data
$PY tools/eb_second_look/relaxed.py <main checkout>/runs/v10 $R/data/relaxed_dev.csv
$PY tools/eb_second_look/examples.py $D/p114/lc $R/data
$PY tools/run_notebook.py $R/notebook.ipynb --kernel ss_arm64
```
The old spot setting: `SS_COMB_VARIANT=local_tol_trim_l0x` in front of `run_stars.py`.

## Citations
Prsa et al. 2022 (TESS EB catalogue), Gaia DR3 variability tables, VSX, Hey & Aerts 2024. Full entries: `docs/BIBLIOGRAPHY.md`, lines marked P135.
