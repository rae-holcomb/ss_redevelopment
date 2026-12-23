# Real eclipsing binaries and pulsators for TESS training: draft star list and download plan

**Date:** 2026-12-22 · **Branch:** `claude/p142-variables-list-e33b72` · **Status:** draft; download approved by Rae and complete (2026-12-22)

**Decision (Rae, 2026-12-22):** the 19 swaps are made and the 21 red giants left out: `datasets/proposed/p142_training_vars_final.csv`.

## Key Question/Problem
Our TESS ranker trains on fake spot signals in quiet stars, so it has never seen a real eclipsing binary (EB) or pulsator. Which real ones, with periods we can trust, should we download to teach it that their
periods count too?

## TL;DR
**The list is ready: 300 EBs and 200 pulsators, plus 106 spares. Rae approved all 606 on 2026-12-22, and they are downloaded.**

- **Size:** 2,224 files, 1.338 GB for the 500 stars; 2,707 files, 1.624 GB with the spares. Every file's size was read from the archive.
- **Truth:** every period agrees with a second catalogue, and no catalogue we checked disagrees. Both values are in the list.
- **No overlap** with the P135 test sample, P103's test stars, the validation set, the quiet stars, the Kepler rotators or the fresh rotators.
- **Main weakness:** only 22 of the 300 EBs have eclipses shallower than 1%, because shallow ones rarely have a second period. 77 are shallower than 5%.
- **Labels checked in the light curves (P171):** 565 of 606 confirmed. Without the red giants it is 561 of 581; only 4 of 25 red giants repeat at their label. Nineteen main stars would be swapped for spares, which
  leaves 300 EBs and 184 pulsators, with 16 red giants from the main list on hold.
- **Something to fix elsewhere:** 13 of the 45 "near-equal" EBs in the P135 test sample have eclipses that are not half an orbit apart, so their half-orbit label looks wrong (P170).

**Downloaded:** all 2,707 files are in `data/p142/lc/` in the main checkout. Each has its planned size, the right star and sector, and both SAP and PDCSAP flux.

## The mix
| Class | Stars | Label | Label periods | Spares |
|---|---|---|---|---|
| EB, unequal eclipses | 170 | orbit | 0.25-1 d: 30, 1-3 d: 50, 3-10 d: 55, 10-30 d: 35 | 34 |
| EB, near-equal eclipses | 55 | half the orbit | 0.13-0.5 d: 8, 0.5-1.5 d: 20, 1.5-5 d: 26, above 5 d: 1 | 12 |
| EB, contact or ellipsoidal | 75 | half the orbit | 0.13-0.25 d: 30, 0.25-0.5 d: 24, 0.5-1.5 d: 17, 1.5-15 d: 4 | 16 |
| gamma Dor | 60 | strongest pulsation | 0.4-0.8 d: 25, 0.8-1.3 d: 27, 1.3-3 d: 8 | 13 |
| delta Sct | 51 | strongest pulsation | 0.125-0.15 d: 24, 0.15-0.2 d: 27 | 11 |
| RR Lyrae | 40 | pulsation | 0.2-1 d (25 RRab, 15 RRc) | 7 |
| Cepheids | 25 | pulsation | 1-30 d (20 classical, 5 type II) | 7 |
| Red giants | 20 | pulsation | 30-60 d: 12, 60-100 d: 8 | 5 |
| SPB (hot pulsators) | 4 | strongest pulsation | 0.4-3 d | 1 |

**Why:** unequal EBs get the most places, because the pipeline fails on them most (P135) and they are over half of the TESS EB catalogue. Pulsators follow your Tier 1 list. Within each bin the draw spreads depth or amplitude
and leans towards faint stars, to look like our quiet stars. Four kinds are too rare to fill their planned share (contact above 3 d, near-equal above 10 d, slow gamma Dor, SPB); their places went to neighbouring bins.

![period](figures/period_strength.png)
Look at the space below 1% on the left: few shallow eclipses, and none that are near-equal.

![brightness](figures/brightness_sectors.png)
EBs come close to our quiet stars in brightness (medians 11.4 and 11.9). Pulsators are 1.3 mag brighter than the quiet stars. A quarter of our quiet stars have one sector; these all have two or more, as asked.

![agreement](figures/period_agreement.png)
Most EB periods agree to better than 0.01%. Only the red giants differ by several percent, which is normal for them.

## Label check in the light curves (P171, after the download)
Each star was folded on its label in SAP and PDCSAP and compared with 60 other periods. For binaries I also measured whether the curve really repeats at half the orbit; for pulsators, whether the label is the strongest period.

![check](figures/label_check.png)
Look at the last bar: red giants are the one class that fails.

![examples](figures/label_examples.png)
Folded SAP light curves, binaries on the full orbit. A half-orbit label is right only when the two dips match.

- **Binaries: 346 of 362 confirmed.** Every one shows its signal. The 16 others have the wrong kind of label for their shape: 6 "unequal" systems are nearly equal in TESS (depth ratio 0.81-0.97), 2 "near-equal" ones are not (0.64, 0.69), and 8
  contact systems have clearly unequal minima (question 3 below).
- **Pulsators other than red giants: 215 of 219 confirmed.** In the other 4, two gamma Dor and two delta Sct, a different period is stronger.
- **Red giants: 4 of 25.** They vary strongly, but not with a steady period. Our loader also scales each sector separately by default, which destroys periods above about 27 d; I kept the levels here and most still failed.
- **Swaps proposed, not applied:** `role_checked` in `datasets/proposed/p142_label_check.csv`. The approved list is unchanged.
- **The rules changed after the first look.** By the first rules, 545 stars passed. Plots showed faults in the test: narrow eclipses came out too shallow, spots and drifts hid eclipses, and strong pulsators failed the comparison. The
  revised rules confirm 561, and I accepted 4 more by eye (`by_eye` gives the reason). The first verdicts are kept in `verdict_v1`. The nine weakest non-pulsator passes are all real when plotted.
- **One bad sector:** TIC 120893542, sector 81, has a flux level near zero, so dividing by it gives values in the thousands. Our loader only refuses levels at or below zero, so training must leave this file out.

## Exclusions
Checked on 11,562 candidates before the draw:

| Set | Found and removed |
|---|---|
| P135 sample | 181 |
| TESS validation set (v0 and v1) | 23 |
| P103 test stars | 6 |
| Quiet-star pool, Kepler rotators, fresh rotators | 0 each |

None of the files is on the laptop, and none of the stars is in our lists of what the quiet-star sets on Data_Vault hold (the drive itself was not read).

**Neighbours.** Of the stars that passed every other test, 197 were dropped: 44 have a brighter star within 63", 164 get over 30% extra light from neighbours, 1 has a neighbour with the same period, and 17 have fewer than two
observed periods (some fail more than one). Three stars on the main list have another catalogued variable within 42", with a different period; they are flagged in `variable_neighbour_42`.

## Set aside, not guessed
Among the 4,118 candidates with two or more sectors:

| Reason | Stars |
|---|---|
| Catalogues disagree on the period, or by a factor of 2 | 854 |
| Depth ratio within 0.05 of the 0.8 near-equal limit | 172 |
| Contact, but the two minima are clearly unequal | 153 |
| Contact, second minimum not measured | 89 |
| Another catalogue gives another type | 88 |
| Transiting planets, planet candidates or their hosts | 56 |
| Near-equal, but not half an orbit apart | 26 |
| Heartbeat stars (out of scope) | 11 |
| Two fits disagree on equal or unequal | 4 |

`datasets/proposed/p142_ambiguous.csv` holds 354 examples with reasons, including stars dropped for neighbours; it is a sample, not all of them.

## Open questions for Rae
1. **Download all 606 stars, or only the 500?** Answered (Rae, 2026-12-22): all 606.
2. **Near-equal eclipses not half an orbit apart:** the light curve does not repeat at half the orbit, so I suggest labelling them with the full orbit. They are left out for now, and the same choice affects P135 (P170).
3. **Contact systems with clearly unequal minima:** the rule says half the orbit, but alternate minima differ. Left out. Adding them needs a label from you.
4. **Shallow eclipses:** is 22 enough? The 56 planet systems could fill the gap, since their periods are real, but they are not binaries.
5. **Red giants:** drop the 21 that do not repeat at their label? I suggest yes, or use them only as "no trustworthy period". The 18 other stars with labels above 13.7 d are fine.
6. **Accept the 19 swaps?** I suggest yes.

## Task and goals
The list part of P142 in `docs/TASKS_PROPOSED.md`. No goal in `goals.json` applies; no pipeline code, frozen list or baseline was touched.

## What I did
1. Took candidates from the P135 script, and added Gaia contact systems because the TESS catalogue has few above 0.5 d.
2. Compared each period with VSX, ASAS-SN and Gaia (1% limit; 15% for red giants; 3% between Gaia and TESS for gamma Dor, SPB and delta Sct). A VSX entry copied from the same source does not count. VSX does not always say where a period
   came from, so some may still rest on TESS data.
3. Applied the label rules, exclusions and neighbour checks, then a seeded draw.
4. Chose sectors: at most 8 per star, 13 if the label is above 10 d, longest unbroken run first. Without the cap: 3,418 files, about 2.11 GB.

## What didn't work
- The first draw contained 11 planets, a few stars with contradicting types and two heartbeat stars. All are now screened out by type and against the TESS planet-candidate list.
- **Over the 100 MB guide:** the three catalogue tables came to 128 MB on disk, because VSX was larger than I expected. They are logged in `docs/DATA_LOG.md`.

## Reproduce
```bash
PY=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python
$PY tools/periodic_training/build_list.py      # list; offline once cached
$PY tools/periodic_training/plan.py            # files and exact sizes
$PY tools/periodic_training/figures.py reports/2026-12-22_p142-variables-list
$PY tools/run_notebook.py reports/2026-12-22_p142-variables-list/notebook.ipynb --kernel ss_arm64
```
The label check: `check_labels.py`, then `apply_check.py <report folder>`, both in `tools/periodic_training/`.

Files: `datasets/proposed/p142_training_vars.csv` (list), `p142_files_plan.csv.gz` (plan; also `data/p142/files_plan.csv`), `p142_ambiguous.csv`, `p142_build_summary.json` (all counts).
Download and file check: `tools/periodic_training/download.py --go`, then `--check`.

## Citations
Prsa et al. 2022; Gaia DR3 variability papers (Mowlavi, Clementini, Ripepi, Lebzelter and De Ridder et al. 2023); Hey & Aerts 2024; VSX (Watson et al. 2006); ASAS-SN (Jayasinghe et al. 2018, 2019). Full entries: `docs/BIBLIOGRAPHY.md`, lines marked P142.
