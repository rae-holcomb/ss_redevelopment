# Where our own ranker loses real rotators

**Date:** 2026-12-22 · **Author:** own-ranker session · **Branch:** `claude/nice-haslett-94dd7b` · **Status:** draft, for Rae's review

## Key Question/Problem
Our own ranker, trained on fake spot signals in real quiet TESS stars, scores better on fakes than on real rotators. At which step does the pipeline lose the real ones, and which kind of change could win back the most?

## TL;DR
**Most missed rotators are too slow for the range we search. The largest gain that is within reach now is using SAP and PDCSAP together.** I followed all 325 known rotators (130 validation, 195 Kepler) through both light curves.

- **Right in at least one flux: 176 of 325** (PDCSAP alone 145, SAP alone 156).
- **Of the 149 missed in both,** 83 rotate too slowly for the length of light curve we require. In 40 the right period was proposed but ranked too low or declined, in 19 no signal is visible, and in 7 it was never proposed or was lost in the comb fit.
- **The fakes are not easier once compared like for like.** With the same period, amplitude and number of sectors, PDCSAP gets 47% of fakes and 45% of real stars right. The higher score on all fakes (57%) comes from their mix of periods and amplitudes.
- **What real stars have and fakes lack is confident wrong answers:** 11% against 3% in PDCSAP. For 22 of the 57 stars with a wrong answer, the other flux or TARS gives the same period, so the light curve itself probably shows it.
- **Agreement is a strong check.** When both fluxes give the same period, 125 of 143 are right, and only 1 of 1,493 quiet stars passes.

**One ranker per flux is saved** as the working model.

**You need to decide** which trials come first (I recommend SAP and PDCSAP in one ranking, then longer periods) and whether to complete the fresh judging set (49 stars, 0.14 GB). Nothing was tuned or adopted.

## Task and goals
First part of P141 and step 1 of P147 (`docs/TASKS_PROPOSED.md`). No pipeline code, goal, dataset list or existing test changed. The locked 30% was not scored.

## What I did
- **Rules first:** the decline limit and the stages were committed before any real star was scored (`tools/own_ranker/PROTOCOL.md`, 41cfa56).
- **One rule changed afterwards.** My first test for "is the signal visible" failed its own check: it called 91 of 95 right SAP answers on Kepler stars invisible. I had seen that result when I replaced it. The replacement was chosen on fake signals only.
- **Stars:** the same 130 and 195 as in P139, so these are not fresh. That is fine for diagnosis, not for judging a fix.

## The saved rankers
In the main checkout: `runs/own_ranker_v0/sap/` and `runs/own_ranker_v0/pdcsap/` (18 MB in total; not in git). `model.json` holds the settings, limits and checksums of the training tables. Rebuilding takes about 80 s for both.

- **Training:** 1,493 quiet stars with 4,662 fake signals; in PDCSAP the signals are weakened as measured. Average of 3 seeds.
- **Decline limit:** no more quiet stars get a period than with the hand rules: 59 in SAP (confidence 0.261), 21 in PDCSAP (0.631). A stricter limit (1% of quiet stars) is saved too.

| Right / wrong | SAP | PDCSAP |
|---|---|---|
| 130 real rotators | 61 / 18 | 63 / 20 |
| 195 Kepler rotators | 95 / 21 | 82 / 17 |
| *each seed alone, 130* | *56-59 / 17-19* | *63-66 / 18-20* |
| *each seed alone, 195* | *91-95 / 19-27* | *81-84 / 17-21* |
| *stricter limit, 130 and 195* | *52 / 14 and 85 / 14* | *63 / 20 and 77 / 11* |
| For reference, SMARTS-trained ranker, its own limit | 44 / 9 and 82 / 11 | 64 / 15 and 80 / 19 |

"Wrong" includes half and double periods. The last row comes from the P139 reports.

## Where the stars are lost
![stages](figures/fig_stages.png)
Each star is counted once, at the first step that fails. Grey is the largest loss in three of the four rows.

- **Too short:** we search only up to half the lag range that the light curve covers well, so a gap between sectors resets the limit.
- **Not visible:** the known period explains no more of the light curve's variation than in 95% of quiet stars of the same brightness. In SAP this misses about 1 in 6 right answers, so 34 and 23 are upper limits.
- **Comb checks:** our ranker also sees candidates that fail a check, so a failed check alone cannot lose a star. For the **hand rules** it is a major loss: 21 and 35 stars in PDCSAP, 10 and 43 in SAP (`data/stage_hand_rules.csv`).

![period](figures/fig_period.png)
Beyond 20 d nearly everything is grey. At 5-20 d, PDCSAP mostly loses stars in the ranking and declining.

**Half and double periods** are a small part: 9 half and 4 double in SAP, 4 and 5 in PDCSAP.

**How firm is this?** With a looser or stricter visibility test (90% or 99% of quiet stars), "not visible" moves between 46 and 67 of 325 in SAP and between 16 and 36 in PDCSAP. "Too short" and "right" don't depend on it (`data/stages.csv`).

## Real stars against matched fakes
![matched](figures/fig_matched.png)
Compare each pair of bars. In PDCSAP they are nearly the same; in SAP the real stars do better.

| Real minus fake, points (95% interval) | SAP | PDCSAP |
|---|---|---|
| Right | +22 (17 to 27) | -3 (-6 to 1) |
| Too short | +6 (3 to 9) | +6 (3 to 9) |
| Wrong, not half or double | +3 (0 to 7) | **+7 (4 to 10)** |

- **PDCSAP depends on how I match.** Using Kepler's own amplitude for the 195 Kepler stars gives -4 (-9 to 2). Matching on brightness as well gives -9 (-14 to -3). So real stars may be somewhat harder, but not dramatically.
- **SAP fakes are too hard, not too easy.** At the same amplitude, the quiet stars we inject into have about 2.4 times more other variation than these real rotators.
- **Fakes never contain a second real period or a doubtful known period.** Real stars do.

## What the light curves show
Three stars per group, chosen by a fixed rule (spread evenly in period). Black bar: known period. Red bar: the ranker's first choice. Right-hand panels: how much of the variation each period explains; the dotted line is the level reached by 95% of quiet stars.

**1. Too slow for our search range (83 stars).**
![short](figures/fig_ex_short.png)
SAP shows large swings, but they look like the drifts of quiet stars. In PDCSAP the slow wave is mostly gone and a bump remains at half the period or less. **So many of these stars are hard, not just excluded:** 54 pass the visibility test, but only 22 pass a strict one (above 99% of quiet stars).

**2. Hidden in SAP, visible in PDCSAP (40 stars).**
![sap](figures/fig_ex_sap.png)
Jumps and ramps at the start of each orbit swamp a small, regular wave.

**3. Both fluxes agree on a period that is not the known one (18 stars).**
![other](figures/fig_ex_other.png)
The reported wave is plainly there. Either the star has a second signal, a neighbour contributes, or the known period is wrong or has changed. I did not test which.

![wrong](figures/fig_wrong.png)
Red squares are wrong answers backed by the other flux or by TARS. Bottom right: slow rotators reported at 0.15-1.3 d. Of the 35 wrong-answer stars that are in TARS, TARS gives our period for 13 and the known one for 20. TARS uses the same TESS data, so it can't say which is the rotation.

**4. PDCSAP: another period ranked first (31 stars; the 23 where SAP does not repeat the mistake are shown).**
![low](figures/fig_ex_low.png)
The first star shows almost nothing. In the other two, the part at about half the period competes with the full period, and both were declined.

**5. PDCSAP: right, but declined (24 stars).**
![declined](figures/fig_ex_declined.png)
**These are good signals.** The waves are clear, but their size and shape change as spots evolve. 20 of the 24 are above 99% of quiet stars, 18 failed at least one comb check, and 23 are at 5-16 d.

## Which direction could gain most?
![gains](figures/fig_gains.png)
Dark: clearly within reach in principle. Light: the whole group. The two-flux bar counts from PDCSAP alone; the others count stars missed in both fluxes. These are ceilings, not forecasts.

| Direction | At most | Risk of new wrong answers |
|---|---|---|
| **Second look: SAP and PDCSAP together** | **+31** over PDCSAP alone, +20 over SAP | **Low where they agree.** SAP-only periods: 26 of 36 right. PDCSAP-only: 10 of 23. Accepting either lets through 79 of 1,493 quiet stars, against 21 for PDCSAP |
| **New features** | +40 | Medium. Simply lowering the PDCSAP limit to 0.32 gives 15 more right, 19 more wrong and 27 more quiet stars |
| **Longer periods** (a structural change) | +22 clear, +54 by the looser test, 83 in all | High: drifts at 13.7 and 27 d, and halved periods. 1,272 of 1,493 quiet stars would be searched further than now |
| Pre-treatment | +19 where nothing is visible; it may also help rows above, not counted | Medium: stronger cleaning removes slow rotation |
| Second look at P/2 and 2P | +8 | High: nearly every right answer (287 of 301) also has a half or double candidate that could replace it |
| Candidate selection | +7 | Low, but little to win |

![limit](figures/fig_limit.png)
Why the limit alone is not the answer: moving right along the curves, wrong periods rise as fast as right ones.

### Three designs worth trying
**A. One ranking from both fluxes (first).**
- Pool the candidates of SAP and PDCSAP, and measure each candidate in both.
- New inputs: strength in each flux, whether both propose it, and the size ratio between them, which shows PDCSAP's loss at 10 d and beyond.
- Train on the existing fake stars, which have both fluxes with the same signals. No download needed.

**B. Features for changing spots (with A or right after).**
- How far the period stands above quiet stars of the same brightness: the visibility measure from this report.
- In how many sectors it shows, and how well single sectors agree on it.
- These aim at the 24 declined and 31 badly ranked PDCSAP stars.

**C. A separate search for slow rotators (after A).**
- For periods beyond the present limit, fit all sectors at once with a free level per sector, and ask for at least 3 observed rotations.
- Compare each peak with quiet stars at the same period. Report these with a flag.
- 15 of the 22 clear stars have 3 or more rotations, so expect about 15 at most.
- It could also remove errors: 14 of PDCSAP's 37 wrong answers are stars too slow for the current range.

**Also worth having:** after a confident period below about 1 d, remove it and look again, then report both. Eleven slow rotators have such an answer, 7 of them in both fluxes.

**For the training set:** add second signals, and choose SAP hosts whose noise matches typical targets.

## Fresh test stars
**`docs/DATA_LOG.md` has no unused set of real rotators.** Proposal: two sets of 285 stars, split at random within each period bin before any light curve is read. One is for development, one only for judging.

| Period (d) | Per set | Source | Unused stars available |
|---|---|---|---|
| Below 1 | 15 | Pleiades | 32 |
| 1-3 | 25 | clusters; few Kepler | 56 cluster, about 50 Kepler |
| 3-5 | 35 | clusters and Kepler | 55, about 140 |
| 5-8, 8-12, 12-16 | 45 each | clusters and Kepler | 308, about 1,000 |
| 16-24 | 45 | Kepler | 15, about 500 |
| 24-40 | 30 | Kepler | 1, about 290 |

- **Periods:** Kepler stars where McQuillan and Santos agree within 10%; clusters with K2 or ground-based periods (Pleiades, Hyades, Praesepe, Blanco 1). None come from TESS.
- **Chosen (Rae approved about 1.4 GB, 2026-12-22):** 285 and 285 as in the table, all with two or more TESS-SPOC sectors. List and split: `tools/own_ranker/fresh_stars.csv`, committed before any light curve was downloaded.
- **More weak stars than planned:** 204 of the 333 Kepler stars are below 0.3% (planned: a quarter), because the earlier 195 used most of the strong ones. More real misses are therefore likely than in the 195; compare methods on the same stars, not with the older counts.
- **Clusters:** every star below 3 d, 53 of 70 at 3-5 d, a third of each bin from 5 to 16 d, and 14 of 90 at 16-24 d.
- **Overlap:** none with the validation set (both splits), the 195, quiet stars, EB lists or stars with cutouts. SMARTS noise stars lie near the southern ecliptic pole; the southernmost star here is at ecliptic latitude -28.
- **Size:** the exact list is 2,967 files, 1.54 GB, a little above the approved 1.4 GB. Downloaded to `data/p147/` up to 1.4 GB: the whole development set and 236 judging stars. The other 49 judging stars (0.14 GB) wait for Rae.
- **False periods:** use quiet stars kept aside in P139 for tuning and judging. They are on Data_Vault, so no download is needed.
- **Weakness:** the Kepler stars all lie in one field, so they see the same sectors.

## What didn't work, and caveats
- **The first visibility test** (above). The present one still can't tell a real slow wave from a drift of the same length.
- **Ceilings overlap,** and one change can move a star into another loss group.
- **Agreement between the fluxes is not independent proof:** both come from the same pixels.
- **The 325 stars are not a catalog.** The period mix was chosen, so the share of slow stars says nothing about TESS as a whole.

## Open questions for Rae
1. **Which trial first?** *Recommend A, then B, then C.* A has the best ratio of gain to risk and needs no download. If slow rotators matter most to you, start with C.
2. **Download the last 49 judging stars (0.14 GB, about 2 min)?** *Recommend yes.* Without them the judging set is 236 stars.
3. **Which known periods count as wrong?** *Recommend that the new sets keep all stars, and that a wrong answer seen in both fluxes is reported as its own group.* Otherwise we'd train the ranker to reject periods the star really shows.

## Reproduce
```bash
PY=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python; R=reports/2026-12-22_p147-real-star-losses
$PY tools/own_ranker/train.py train && $PY tools/own_ranker/train.py check
for w in quiet real fake; do $PY tools/own_ranker/visible.py $w; done
$PY tools/own_ranker/trace_loss.py trace && $PY tools/own_ranker/trace_loss.py seeds
$PY $R/analyze.py && $PY $R/fresh_stars.py && $PY $R/make_figures.py
```
Per-star tables: `data/per_star_real.csv.gz` (no star IDs), `data/per_star_fake.csv.gz`, `data/wrong_stars.csv`. The table with IDs stays in `runs/p147/`.

## Citations
McQuillan et al. 2014 and Santos et al. 2019, 2021 (Kepler periods); Boyle et al. 2026 (TARS periods); Caldwell et al. 2020 (TESS-SPOC light curves). All in `docs/BIBLIOGRAPHY.md`.
