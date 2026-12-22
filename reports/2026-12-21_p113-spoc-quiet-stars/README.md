# P113: a SPOC-only quiet-star list

**Date:** 2026-12-21, updated 2026-12-22 · **Author:** SPOC quiet-star session (started by the coordinator) · **Branch:** `claude/p113-spoc-quiet-stars-35b3f9` · **Status:** draft

> **Update 2026-12-22, after the merge:** TIC 233738966 is an eclipsing binary (6% eclipses every 9.27 d) that the screen missed, so Rae dropped it. The list now has **2,807** passing stars, 943 with 4+ sectors and 372 with 13+. The numbers below are from before.

## Key Question/Problem
Which stars have SPOC light curves quiet enough to serve as real TESS noise when we train a ranker for a SPOC catalog? The quiet-star pool we already had kept only 622 stars on SPOC, and very few of them were observed in many sectors.

## TL;DR
- **The list now has 2,808 quiet stars, out of 3,785 checked (74%).** 944 of them have 4 or more SPOC sectors and 373 have 13 or more. The first version, on 2026-12-21, had 499 and 45. File: `datasets/proposed/p113_spoc_quiet_stars.csv.gz`.
- **The changes Rae approved are in:**
  - A period now counts only if it appears in at least 30% of a star's sectors. The old rule rejected many-sector stars by chance: 68% of "stars" built from 32 unrelated sectors, now none. This returned 81 stars.
  - 121 stars were dropped because the period seen in their QLP data also shows in their SPOC data: 104 that QLP called periodic and 17 that it called variable.
  - 522 more stars with 4+ sectors were downloaded (6.46 GB) and checked; 391 pass.
- **384 of those 391 new stars could not have the QLP-period test,** because we have no QLP data for them. Rae accepted them (2026-12-22). I expect 20 to 30 of them would have failed it, because 5-7% of the comparable original stars did.
- **SAP flux is not quiet for 54% of the passing stars (1,512).** Neighbouring stars share the signal in 1,357 of them, which fits TESS systematics; 155 are not explained that way. Above about 4 d this cannot separate systematics from rotation, because real rotators look "shared" in SAP too.
- **For Rae to decide:** SAP or PDCSAP for the ranker's training noise.

## Task and goals
SPOC quiet stars (**P113**), the 30% rule (**P116**) and the multi-sector top-up (**P117**), `docs/TASKS_PROPOSED.md`. "SPOC" means the full-frame light curves (Rae, 2026-12-22). No goal in `benchmarks/goals.json` applies: there is no change to the period-finding pipeline and no scorecard.

## What I did
1. **SPOC-only checks** (`tools/quiet_stars/bulk_checks.py --pipeline spoc`): every SPOC sector of a star, never its QLP data. Thresholds, neighbour-leak test and catalogue classes are pool v3.1's. The default mode is unchanged.
   - **Common mode** compares a star with SPOC neighbours when at least 3 share a sector. Otherwise it uses SPOC and QLP neighbours together (`cm_nb_source`).
2. **30% rule** (`--persist-min-frac 0.3`). It needed a second reading of all light curves: the saved results hold only the best two-sector period, so a weaker period present in 30% of the sectors would have been missed.
3. **Top-up** (`tools/quiet_stars/spoc_topup.py`): 11,037 files with no failures, in `/Volumes/Data_Vault/p113_spoc_topup`. Download 2.5 h, checks of all 3,785 stars 1.4 h.
4. **QLP-period test** (`spoc_list.py qlptest`): a period counts as found when it reaches S/N 8 in 30% of the SPOC sectors, in PDCSAP or SAP.
5. **Chance-match control** (`chance_persistence.py`): 150 "stars" for each of 6 sector counts, each sector from a different star, cone and sector number.
6. **Check against the first run:** 2,669 stars should not have changed (6 or fewer sectors, same neighbours). Their classes and measurements are identical.

## Results

### How many pass
![pass rate](figures/fig_pass_rate.png)
Fraction passing (a) by Tmag, (b) by number of SPOC sectors, (c) by coverage class. Black: this list. Orange: the pool v3.1 result for the 776 stars it had on SPOC. Grey numbers are stars per bin; bars are 95% intervals. The steep fall with sector number in the first version is gone.

| | original stars | top-up stars | all |
|---|---|---|---|
| checked | 3,263 | 522 | 3,785 |
| `quiet` | 2,453 | 388 | 2,841 |
| `systematic_common_mode` | 84 | 4 | 88 |
| dropped: QLP period in SPOC | -120 | -1 | -121 |
| **pass** | **2,417** | **391** | **2,808** (74.2%; 71.0% with sky weights) |
| `periodic_low_amplitude` | 475 | 85 | 560 |
| `variable` | 240 | 44 | 284 |
| `contaminated_neighbour` | 11 | 1 | 12 |

| Tmag | stars | pass | rate | | SPOC sectors | stars | pass | rate |
|---|---|---|---|---|---|---|---|---|
| 8-10 | 507 | 266 | 52% | | 1 | 962 | 718 | 75% |
| 10-11 | 711 | 444 | 62% | | 2 | 962 | 744 | 77% |
| 11-12 | 1,140 | 845 | 74% | | 3 | 538 | 402 | 75% |
| 12-13 | 1,148 | 988 | 86% | | 4-6 | 561 | 389 | 69% |
| 13-14 | 246 | 234 | 95% | | 7-12 | 267 | 182 | 68% |
| 14-15 | 33 | 31 | 94% | | 13-25 | 261 | 202 | 77% |
| | | | | | 26+ | 234 | 171 | 73% |

- **Bright stars fail more often,** because weaker signals become detectable in them.
- **The list is short of faint stars:** 265 pass at Tmag 13-15. TESS-SPOC targets bright stars.
- **The common-mode cap removes nobody,** so `in_pool` equals `passed`.
- **Weights:** `sky_weight` says how many eligible stars on the sky a row stands for; `pool_weight` is the same, scaled to mean 1. Every eligible star with 4+ SPOC sectors in our sky cones is now in the list, so the top-up stars have weights too. Stars with 13+ sectors are 13% of the list but 3.6% of the sky it stands for.

### The 30% rule
![chance](figures/fig_chance.png)
(a) Original stars rejected as periodic (dots), and the chance rate from sectors of unrelated stars (dashed). Red: any two sectors, the old rule. Blue: 30% of sectors. (b) Fraction whose class passes under each rule. (c) Period and amplitude of all stars rejected now.

| sectors | chance rejection, any two sectors | with the 30% rule |
|---|---|---|
| 2, 3 | 0% | 0% |
| 5 | 1.3% | 1.3% |
| 9 | 10% | 0% |
| 16 | 26% | 0% |
| 32 | 68% | 0% |

- **81 periodic stars now pass the class rules,** 79 of them with 7 or more sectors. I had estimated 87. 14 of the 81 have a QLP period of their own; it was found in SPOC for 7, which are dropped.
- **4 stars went the other way:** with more SPOC neighbours, their signal no longer counts as shared.
- **Known cost:** a rotator whose spots show in under 30% of its sectors would be let in.
- **The P102 pool still uses the old rule.** 172 of its 712 periodic rejections with 7+ segments fall below 30%.

### The top-up
![top-up](figures/fig_topup.png)
(a) Passing stars by number of sectors: first list (grey), now (blue: original stars, orange: top-up). (b) Pass rates of the two groups for the same number of sectors. (c) Tmag of passing stars with 4+ sectors.

- **Stars with 13+ sectors went from 45 to 373.** I had expected about 400 new passing stars with the 30% rule; 391 pass.
- **The top-up behaves like the original stars** at the same number of sectors (b).
- **It also improves the other checks:** 473 original stars gained SPOC neighbours, and every star with 13+ sectors now has at least 3.
- **Most top-up stars are near the ecliptic poles** (458 of 522), so all-sky numbers need the weights.

### Stars whose QLP period shows in SPOC
![QLP drops](figures/fig_qlp_drops.png)
(a) For stars that pass on SPOC and have their own period in QLP: the share of SPOC sectors that show it. The dashed line is the 30% cut. (b) Period and strength in QLP.

- **Periodic in QLP: 214 tested, 104 found and dropped** (`drop_reason` = `qlp_period_in_spoc`). These are the 96 of the first version, 7 that the 30% rule had returned, and 1 top-up star. Their rows stay in the list. The other 110 are kept; most show the period in no SPOC sector.
- **"Variable" in QLP: 25 tested, 17 found and dropped** (`drop_reason` = `qlp_variable_period_in_spoc`; Rae, 2026-12-22). All 17 are original stars with 1 to 4 sectors.
- **How often this happens by chance:** P102 measured about 15% for unrelated periods, so some of the 121 are probably quiet stars. Dropping them is the cautious choice.
- **Top-up:** 384 of the 391 passing stars have no QLP data on disk (`qlp_test` = `no_qlp_on_disk`). **Rae accepted them (2026-12-22).** Of the original many-sector stars that QLP had covered, 5% (4+ sectors) to 7% (13+ sectors) were dropped by this test, which would be about 20 to 28 of the 384.

![QLP examples](figures/fig_qlp_periodic.png)
A kept star (top) and a dropped one (bottom): SPOC light curve, and median S/N against period (SPOC blue, QLP orange). The kept star has QLP peaks above S/N 100 near 0.25 d and none in its single SPOC sector. Light from another star in QLP's aperture would explain it; I did not check.

### SAP or PDCSAP: how quiet is the SAP flux?
The checks judge PDCSAP. Our pipeline reads SAP for real stars, because PDCSAP distorts signals longer than about 10-13 d. This figure is for Rae's choice between them.

![SAP](figures/fig_sap.png)
(a) SAP period of the 1,512 passing stars with a persistent SAP signal, coloured by explanation. (b) Fraction of passing stars with such a signal, by number of sectors. (c) How often a signal is called "shared": passing stars (green) against stars with the same period in PDCSAP (black), whose signal is probably their own.

| passing stars with a persistent SAP signal | stars | share |
|---|---|---|
| shared with neighbours | 1,357 | 90% |
| not shared, within 5% of 13.7 d / 2, 3 or 4 | 41 | 3% |
| not tested, fewer than 2 neighbours | 21 | 1% |
| not explained | 93 | 6% |

- **Most SAP signals look like TESS systematics.** Neighbours share them, and they pile up around 13.7 d / 2: 512 of the 1,512 are within 5% of 13.7 d / 2, 3 or 4, against 153 in control windows placed between those fractions (13.7 d / 2.5, 3.5 and 4.5). The median semi-amplitude is about 1,040 ppm.
- **Being near a fraction of 13.7 d proves nothing for a single unshared star.** 41 of the 155 unshared signals are near one, but the control windows hold 52.
- **74 of the 93 unexplained stars have a single sector,** and 64 of the 93 have periods of 3-4.6 d. For one sector the test compares its two halves, which allows periods up to about 4.4 d. Slow trends in each half would pile up there, so many of these are probably trends too. I did not confirm that.
- **"Shared" does not prove "not rotation".** Among stars with the same period in PDCSAP, 0 of 121 are called shared below 2 d, but 8 of 13 at 4-5 d and 37 of 38 above 5 d. SAP systematics are so common at those periods that a real rotator's neighbours show them as well.
- **13.7 d itself could not be tested.** The test needs three cycles in a sector, so it stops near 9 d.
- **What it means for the choice:** 31% of passing stars with 1-2 sectors have a persistent SAP signal, and 95% of those with 7 or more. SAP training noise would therefore contain strong 4-9 d systematics in nearly every many-sector star. That is right if the catalog runs on SAP, and wrong if it runs on PDCSAP.

### Which stars changed class
![transitions](figures/fig_transitions.png)
Class in pool v3.1 (rows) against class on SPOC sectors only (columns), before the QLP-period drops. Orange lines separate passing classes (top and left) from rejected ones.

- **The 2,487 stars that were on QLP:** 439 rejected stars now have a passing class, and 251 passing stars are now rejected. Common mode to quiet is the largest group (1,127 stars): SPOC's PDCSAP flux has most of the orbit systematics removed, and QLP's keeps them.
- **The 776 stars that were already on SPOC:** 48 change class with the same light curves, because of the new neighbours and the 30% rule. 32 of the 43 common-mode stars lose that label: 22 become quiet and 10 periodic.
- **Why 75% and not 85%.** We expected the 85% that the 776 SPOC stars had in the pool. They still pass at 85%, but the 2,487 others at 71% (76% before the drops). In the first version, matching the groups in Tmag and sector count closed little of the gap. I did not find the full cause.

### Common-mode neighbours
![neighbours](figures/fig_neighbours.png)
(a) SPOC neighbours per star. (b) Fraction needing the fallback, by number of sectors. (c) Common-mode and pass fractions for the two kinds of comparison.

- **3,551 stars (94%) have at least 3 SPOC neighbours.** 234 use the fallback.
- **14 stars pass only because of the fallback:** they have a persistent period excused by a comparison that includes QLP neighbours. Filter: `cm_nb_source` = `mixed`, `persistent`, `common_mode` and `passed` true.
- **31 of the 196 stars rejected for excess noise have fewer than 3 SPOC neighbours,** so a noisy sector could not be excused for them.

### Rejected and borderline stars
![rejected](figures/fig_rejected.png)
A typical star for each rejection reason (30-min averages of one SPOC sector; right: median S/N against period, dashed line at 12). The box-dip star shows no obvious eclipse, and the "flares" of the fourth star include jumps at the start of an orbit, which look instrumental. Both flags reject some stars that are probably quiet.

![borderline](figures/fig_borderline.png)
Stars at the edge. The first two sit on either side of S/N 12 and look alike. The third varies clearly, but only the noise threshold catches it, because no period reaches S/N 12. The fourth was returned by the 30% rule: nothing stands out at its former period of about 3 d over 25 sectors.

![thresholds](figures/fig_thresholds.png)
Where the stars sit against each threshold. 444 stars are within 25% of the S/N 12 periodicity cut. Blue stars beyond it are common mode. A box-dip rejection also needs S/N 12 and two events, so blue stars to the right of that line are expected.

## What didn't work
- **Adding stars moved the noise threshold for the others.** "Too noisy" means 3 times the noise expected at that Tmag, and the expected noise was fitted to all stars in the run. The top-up doubled the sectors in that fit, and 16 unrelated stars changed class. The fit now uses the original stars only, and those 16 are back to their first class.
- **Reclassifying from the saved results** would have missed periods (above), so the light curves were read again.
- **Reading is the slow part.** One process must read the drive, so six workers were mostly idle.
- **Four stars have the wrong file for Sector 69.** P102 downloaded a multi-sector data-validation file (Sectors 56-69) instead of the light curve. They were checked without that sector. The first version of this report said Sector 56, which was wrong.

## Open questions for Rae
1. **Should the training noise be SAP or PDCSAP?** It should match the flux the catalog will use, which is Rae's choice. The list is quiet in PDCSAP. With SAP, nearly every many-sector star brings 4-9 d systematics (SAP figure).

**Decided by Rae (2026-12-22):** the 17 stars that QLP called variable are dropped, and the 384 top-up stars without a QLP-period test are kept.

## Reproduce
The download, `bulk_checks.py`, `qlptest` and `export` need the Data_Vault drive.
```bash
PY="nice -n 15 /Users/raeholcomb/micromamba/envs/ss_arm64/bin/python"
R=reports/2026-12-21_p113-spoc-quiet-stars
$PY tools/quiet_stars/spoc_list.py topup --sizes $R/data/topup_sizes.csv
$PY tools/quiet_stars/spoc_topup.py pairs
$PY tools/quiet_stars/spoc_topup.py download          # 6.5 GB, resumable
$PY tools/quiet_stars/bulk_checks.py --all --pipeline spoc --n-workers 6   # first version, for the before/after columns
$PY tools/quiet_stars/bulk_checks.py --all --pipeline spoc --persist-min-frac 0.3 --topup --n-workers 6   # 1.4 h, resumable
$PY tools/quiet_stars/spoc_list.py qlptest
$PY tools/quiet_stars/spoc_list.py list
$PY $R/chance_persistence.py
$PY $R/make_figures.py export
$PY tools/run_notebook.py $R/notebook.ipynb --kernel ss_arm64
```
(In zsh, use `${=PY}` in place of `$PY`.)

## Citations
Full entries in `docs/BIBLIOGRAPHY.md`: Caldwell et al. 2020 (TESS-SPOC full-frame light curves). The checks reuse P102's sources.
