# Fixed order for tied histogram candidates

**Date:** 2026-12-21 · **Author:** Claude session (new workstation) · **Branch:** main, uncommitted · **Status:** draft

## TL;DR
The histogram method (`guess_pairwise_histogram`) ranks candidate periods by how many pairs of ACF peaks support them. Those counts are small
integers, so ties are common, and the code left their order to NumPy, whose sort can differ between processors. Moving from the old Intel laptop to the M5 Pro
therefore changed the candidate count for 278 of the 852 stars in dev_medium_clean_v2 (full year), and the final answer for two.

I gave ties a fixed order and tested both choices on both dev sets in both coverage modes. **Longer period first is better** and is what the code now does.
Against the current code on the same machine it gives 1 fewer success and 1 more success on the two full-year sets, the same number in both assigned
sets, and never more wrong answers. The right period appears in some method's candidate list for 1 to 7 more stars in every test. Shorter first lost up to 8 there.

Longer first also reproduces the committed `_v9` success and wrong rates on this machine, except for one star: 125098 (assigned coverage) goes from correct to wrong.

The effects on final answers are a few stars, so the case for the change is reproducibility, not performance.

## Question / goal
Follow-up to F2 (re-validate on the new workstation): why did candidates change with unchanged code, and which tie order should be fixed?

## What I did
- Datasets: `datasets/dev_medium_clean_v2.csv` and `datasets/dev_medium_b_clean.csv`, `data_root=data/smarts_dev`, `sectors=ignored` (full year) and
  `sectors=manifest` (assigned).
- Scored three code versions from frozen copies of commit 020a12b: current, shorter first, longer first. Env `ss_arm64`, 3 workers.
- The code now in the repo differs from the scored longer-first copy only in comments and a docstring.
- New test: `test_pairwise_histogram_ties_are_ordered_longer_period_first`. It passes on the fix and fails on the old code.

## Results
**Ties explain the machine difference.** The same env under Rosetta and the native env agree on every star on the new machine, so the environment is not the cause.

![Tie check](figures/tie_check.png)
All 278 changed stars have a tie at the top-10 cutoff; none of the 241 stars without one changed.

**Longer first does better than shorter first.**

![Options](figures/options_vs_current.png)
Look at the right panel: longer first keeps the right period in some list more often in all four tests, shorter first loses it in both full-year tests.

| Longer first vs `_v9` | success | wrong |
|---|---|---|
| dev_medium_clean_v2 full year | 0.272 → 0.272 | 0.018 → 0.018 |
| dev_medium_clean_v2 assigned | 0.157 → 0.156 | 0.022 → 0.023 |
| dev_medium_b_clean full year | 0.272 → 0.272 | 0.032 → 0.032 |
| dev_medium_b_clean assigned | 0.168 → 0.168 | 0.019 → 0.019 |

`check_goals.py --baseline` reports OVERALL: PASS for all four, against both `_v9` and the current code on this machine.

**Examples where the tie order decided the answer.**

![Examples](figures/example_ties.png)
Red circles are candidates tied at the cutoff; which of them entered the top 10 used to depend on the machine.

## What didn't work
- Star 125098 (assigned): on the old laptop a tied 20.89 d candidate made the list and led to a correct answer. Longer first drops it, and the fit
  lands at 20.25 d, just outside the 10% tolerance of 22.57 d.
- Twelve exact-match tests failed in `ss_arm64` before and after this change, from last-digit rounding. With Rae's OK (2026-12-21) they now accept a
  relative difference of 1e-12 (`tools/table_match.py` for tables); integers, IDs, text and row counts must still match exactly.

## Open questions for Rae
1. **Answered (Rae, 2026-12-21): keep longer first.** Under the strict two-set rule it costs one star against `_v9` (assigned) and one success against the current code (full year).
2. **Answered (Rae, 2026-12-21): yes**, a 1e-12 tolerance in the 12 exact-match tests.
3. Ties straddling the cutoff mean the top-10 limit is partly arbitrary. Is a larger limit for this method worth testing?

## Reproduce
```bash
# scoring runs: benchmarks/scorecard.py --manifest datasets/<set>.csv --data-root data/smarts_dev [--ignore-manifest-sectors] --n-workers 3 --outdir runs/tie/<variant>_<a|b>_<fy|as>
~/micromamba/envs/ss_arm64/bin/python reports/2026-12-21_histogram-tie-order/check_ties.py
~/micromamba/envs/ss_arm64/bin/python reports/2026-12-21_histogram-tie-order/compare_ties.py
~/micromamba/envs/ss_arm64/bin/python tools/run_notebook.py reports/2026-12-21_histogram-tie-order/notebook.ipynb --kernel ss_arm64
```

## Citations
None: no external source was used.
