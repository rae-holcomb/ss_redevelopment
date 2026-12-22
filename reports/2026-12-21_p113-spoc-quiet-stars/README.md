# P113: a SPOC-only quiet-star list

**Date:** 2026-12-21 · **Author:** SPOC quiet-star session (started by the coordinator) · **Branch:** `claude/p113-spoc-quiet-stars-35b3f9` · **Status:** draft

## TL;DR
- **2,460 of 3,263 stars pass (75.4%)**, up from 622 SPOC stars in the current pool. We expected about 2,700, from the 85% pass rate of the stars the quiet-star pool already had on SPOC. The list is `datasets/proposed/p113_spoc_quiet_stars.csv.gz`. The checks and thresholds are those of pool v3.1, on SPOC sectors only.
- **The pass rate depends on brightness and on the number of sectors.** It is 53% at Tmag 8-10 and 98% at 13-14; it is about 80% for stars with 1-3 sectors and 26% for stars with 26 or more.
- **Much of the multi-sector loss is a flaw in the periodicity test.** The test rejects a star when any two sectors agree on a period, so more sectors give more chance matches. "Stars" built from sectors of unrelated stars are rejected 1% of the time with 5 sectors, 26% with 16 and 68% with 32. Requiring the period in at least 30% of the sectors removes these chance matches and would return 87 stars, taking those with 13+ sectors from 45 to 102. I did not apply it, because the brief asked for unchanged thresholds.
- **Multi-sector top-up:** 522 more stars with 4+ SPOC sectors are already in our catalogue sample and passed the catalogue checks. Downloading their SPOC files would take about 6.4 GB and 1.1 hours, plus up to an hour to check them. Nothing was downloaded.
- **For Rae to decide:** the 30% rule, the top-up, what to do with 199 stars that pass on SPOC but look periodic in QLP, which SPOC flux the training noise should use, and whether "SPOC" means the full-frame light curves (assumed here).

## Question / goal
The SPOC quiet-star task (**P113**, `docs/TASKS_PROPOSED.md`): real noise for a SPOC training set and SPOC ranker. The quiet-star pool (P102, v3.1) gave a star to SPOC only if SPOC covered every one of its sectors. A SPOC-only catalogue does not need that rule. No goal in `benchmarks/goals.json` applies: there is no pipeline change and no scorecard.

## What I did
1. **SPOC-only option** (`tools/quiet_stars/bulk_checks.py --pipeline spoc`). It uses every SPOC sector of a star and never its QLP data. Thresholds, neighbour-leak test and catalogue classes are pool v3.1's, including the 82 neighbour pairs added when 14 cones were re-vetted.
   - **Common mode** compares a star with SPOC neighbours only when at least 3 of them share a sector. Otherwise it falls back to the v3.1 rule, SPOC and QLP neighbours together. `cm_nb_source` records which.
   - **Default mode is unchanged:** on one cone (9 stars, 50 rows) the old and new code give exactly equal tables.
2. **Timing:** 120 stars took 2 minutes, which predicted about 45 minutes. The full run took **58 minutes**, almost all of it one process reading the drive.
3. **Check of the run:** all 23,006 star-sector-flux rows are present, and their noise, box-dip and flare measurements match P102's to rounding.
4. **Chance-match control** (`chance_persistence.py`): 150 mixed "stars" for each of 6 sector counts, each sector from a different star, cone and sector number.
5. **QLP periods in SPOC data** (`qlp_period_in_spoc.py`), for stars that are periodic in QLP and pass on SPOC.
6. **List and top-up** (`tools/quiet_stars/spoc_list.py`). Both outputs are checked against `tess_validation_v1`; no star of it is in either.

## Results

### How many pass
![pass rate](figures/fig_pass_rate.png)
Fraction passing (a) by Tmag, (b) by number of SPOC sectors, (c) by coverage class of the SPOC sectors. Black: this recheck. Orange: P102's result for the 776 stars it had on SPOC. Grey numbers are stars per bin; bars are 95% intervals; the dotted line is P102's 85%.

| | stars | share |
|---|---|---|
| `quiet` | 2,369 | 72.6% |
| `systematic_common_mode` | 91 | 2.8% |
| **pass** | **2,460** | **75.4%** (72.6% with sky weights) |
| `periodic_low_amplitude` | 552 | 16.9% |
| `variable` | 240 | 7.4% |
| `contaminated_neighbour` | 11 | 0.3% |

| Tmag | stars | pass | rate | | SPOC sectors | stars | pass | rate |
|---|---|---|---|---|---|---|---|---|
| 8-10 | 444 | 235 | 53% | | 1 | 962 | 749 | 78% |
| 10-11 | 611 | 393 | 64% | | 2 | 962 | 788 | 82% |
| 11-12 | 973 | 733 | 75% | | 3 | 538 | 424 | 79% |
| 12-13 | 965 | 835 | 87% | | 4-6 | 497 | 361 | 73% |
| 13-14 | 239 | 235 | 98% | | 7-12 | 175 | 93 | 53% |
| 14-15 | 31 | 29 | 94% | | 13-25 | 83 | 33 | 40% |
| | | | | | 26+ | 46 | 12 | 26% |

| coverage class (SPOC sectors) | stars | pass | rate |
|---|---|---|---|
| single sector | 500 | 440 | 88% |
| single sector, 200 s only | 462 | 309 | 67% |
| single year, several sectors | 111 | 86 | 77% |
| single year, several sectors, 200 s only | 197 | 131 | 66% |
| multi-year | 1,929 | 1,475 | 76% |
| CVZ multi-year | 64 | 19 | 30% |

- **The common-mode cap removes nobody.** P102 limits common-mode stars to a third (or half) of each coverage class. They are only 3.7% of the stars that pass here, so `in_pool` equals `passed`.
- **The list is short of faint stars:** 264 pass at Tmag 13-15, against 2,196 brighter than 13. TESS-SPOC targets bright stars.

**Why 75% and not 85%.** The 85% came from the 776 stars SPOC covered completely, and they are not typical. In this recheck they pass at 83.8%, and the other 2,487 at 72.8%. Matching the two groups in Tmag and sector count closes little of the gap (74.7% against 83.8%). The gap is largest for stars with only 200 s data (67% against 88% for stars with one or two sectors). Those stars are also brighter (median Tmag 10.6, against about 12), and bright stars fail more often because weaker signals become detectable. I did not find the full cause.

### Which stars changed class
![transitions](figures/fig_transitions.png)
Class in pool v3.1 (rows) against class on SPOC sectors only (columns). The orange lines separate passing classes (top and left) from rejected ones.

**The 2,487 stars that were on QLP:** 418 rejected stars now pass, and 298 passing stars are now rejected.
- **Common mode to quiet (1,078 stars):** SPOC's PDCSAP flux has most of the orbit systematics removed; QLP's flux keeps them.
- **Variable to passing (218):** the QLP reasons were mostly box dips (144) and flares (52), and SPOC does not show them.
- **Periodic to passing (199):** the QLP period is found in the SPOC data of 96 of them (S/N 8 in 30% of sectors, in PDCSAP or SAP), too weakly for the S/N 12 rule. P102 measured about 15% for unrelated periods with this test, so many of the 96 are probably real. The other 103 show it only in QLP.
- **Passing to rejected (298):** 220 become periodic and 74 variable. Only 22 of the 220 have the period QLP found; the rest are weaker signals that QLP's systematics had hidden or excused. 67 of the 220 have 7 or more SPOC sectors, where chance matches matter (next section).

**The 776 stars that were already on SPOC:** 35 change class with the same light curves, only because their neighbours are now SPOC stars. 29 of the 43 common-mode stars lose that label: 20 become quiet and 9 periodic. QLP neighbours share orbit systematics that SPOC stars do not have, so they had been excusing signals too easily.

![QLP periodic](figures/fig_qlp_periodic.png)
Two stars that pass on SPOC and are periodic on QLP (left: SPOC light curve; right: median S/N against period, SPOC blue, QLP orange). The lower one has S/N above 100 near 0.25 d in QLP over 20 sectors and nothing in its single SPOC sector. Light from another star in QLP's aperture would explain it, but I did not check.

### The periodicity test gets less reliable with many sectors
![chance](figures/fig_chance.png)
(a) Fraction rejected as periodic. Purple: this recheck. Black: "stars" made of unrelated sectors, so every detection is chance. Blue: the recheck if 30% of sectors had to show the period. (b) For rejected stars with 7+ sectors, the share of sectors showing the period; the dashed line is 30%. (c) Period and amplitude of all rejected stars.

| sectors | chance rejection, current rule | with the 30% rule |
|---|---|---|
| 2, 3 | 0% | 0% |
| 5 | 1.3% | 1.3% |
| 9 | 10% | 0% |
| 16 | 26% | 0% |
| 32 | 68% | 0% |

- **The current rule** asks for S/N 12 at one period in any two sectors, however many there are.
- **With 13 or more sectors, 57 of the 69 periodic rejections show the period in fewer than 30% of sectors.** Half of those have periods of 1-5 d, and their typical amplitude is 90 ppm.
- **Chance does not explain everything.** At 13-25 sectors 51% of stars are rejected, against 26% by chance. Slow or intermittent real signals, and systematics shared between sectors, may make up the rest.
- **The 30% rule** is the one P102 already uses for common mode and neighbour leaks. It would return 87 stars: 2,547 pass in total, and 102 with 13+ sectors instead of 45.
- **Its cost:** a real rotator whose spots come and go could show its period in under 30% of sectors and be let in.
- **This corrects P102's report,** which said the test holds up with many segments. The current pool has the same problem on the QLP side: 172 of its 712 periodic rejections with 7+ segments fall below 30%.

### Common-mode neighbours
![neighbours](figures/fig_neighbours.png)
(a) SPOC neighbours per star. (b) Fraction needing the fallback, by number of sectors. (c) Common-mode and pass fractions for the two kinds of comparison.

- **2,942 stars (90%) have at least 3 SPOC neighbours.** 320 use the fallback, and one star has no neighbour at all.
- **The fallback is most common where it matters most:** 57 of the 129 stars with 13+ sectors need it.
- **23 stars pass only because of the fallback.** They have a persistent period that is excused by a comparison including QLP neighbours. Filter: `cm_nb_source` = `mixed`, `persistent` and `common_mode` true, `passed` true.
- **Shared excess noise** also needs 3 SPOC neighbours. 37 of the 179 stars rejected for excess noise have fewer, so a noisy sector could not be excused for them.

### Rejected and borderline stars
![rejected](figures/fig_rejected.png)
A typical star for each rejection reason (30-min averages of one SPOC sector; right: S/N against period, dashed line at 12). The box-dip star shows no obvious eclipse, and the "flares" of the fourth star include a jump at the start of an orbit, which looks instrumental. Both flags reject some stars that are probably quiet.

![borderline](figures/fig_borderline.png)
Stars at the edge. The first two sit on either side of S/N 12 and look alike. The third is clearly periodic as well as noisy. The fourth is a likely chance match: no peak at its 4.26 d period stands out in the median of its 16 sectors.

![thresholds](figures/fig_thresholds.png)
Where the stars sit against each threshold. The periodicity cut has the most stars near it: 480 within 25% of S/N 12. A box-dip rejection also needs S/N 12 and two events, so blue stars to the right of that line are expected.

### The multi-sector gap
![top-up](figures/fig_topup.png)
(a) Stars that pass now (blue), and those expected from downloading all 522 candidates at today's pass rates (orange). (b) Download size and time for each cut. (c) Tmag of the candidates and of the 4+ sector stars that pass now.

- **The gap:** 499 passing stars have 4 or more SPOC sectors, and 45 have 13 or more.
- **Where to get more:** 522 stars in our catalogue sample have 4+ SPOC sectors and were never downloaded. 505 are catalogue-quiet and 17 have a variable neighbour, to be tested on the light curve as before. They are in cones we already use. List: `datasets/proposed/p113_spoc_topup_candidates.csv`.

| cut | stars | files | GB | hours |
|---|---|---|---|---|
| 4+ sectors | 522 | 11,039 | 6.4 | 1.1 |
| 7+ sectors | 458 | 10,729 | 6.3 | 1.0 |
| 13+ sectors | 366 | 9,938 | 5.6 | 0.9 |
| 26+ sectors | 188 | 6,392 | 3.5 | 0.6 |

- **I suggest all 522.** The 13+ stars are most of the download, so the rest cost only 0.9 GB more.
- **Expected yield:** about 215 new passing stars at today's pass rates, 120 of them with 13+ sectors. With the 30% rule it would be about 400, with 287 at 13+.
- **They also help the stars we have:** all 57 stars with 13+ sectors that lack SPOC neighbours would then have at least 3.
- **Not representative of the sky:** 458 of the 522 are near the ecliptic poles. Stars with 13+ sectors are only 3.4% of the SPOC stars our sample stands for, so all-sky numbers need the weights, and the top-up stars have none yet.
- **More than 522** would need new sky cones near the poles, at about 10 stars with 13+ sectors per cone.
- **How the time was estimated:** file sizes are means of the 11,507 SPOC files on the drive, and the speed is from P102's pilot (1.7 MB/s, 0.27 s per file).

## What didn't work
- **Expecting 85%:** that rate came from an easier group of stars (above).
- **Reading was the slow part.** Six workers were mostly idle, because one process must read the drive. The full run took 58 minutes, not the 45 I predicted from the small batch.
- **Four stars have the wrong file for Sector 56.** P102 downloaded a multi-sector data-validation file instead of the light curve. They were checked without that sector.
- **The recorded top-peak S/N per sector (`top_snr`) differs from P102's in 3,029 of 23,006 rows,** by up to 17%, with the same period. This run used the new computer and environment. No class uses that column.

## Open questions for Rae
1. **Should a period have to appear in at least 30% of a star's sectors before it counts?** I recommend yes, before the top-up is checked. It returns 87 stars all of them with 7+ sectors (figure: chance matches).
2. **Download the 522 top-up stars?** About 6.4 GB and 1.1 hours. I recommend all of them (figure: top-up).
3. **Keep the 199 stars that pass on SPOC but are periodic on QLP?** At least 96 show some trace of the period in SPOC data. For a training set that must hold no hidden signal, I would drop those 96, listed in `data/qlp_period_in_spoc.csv`.
4. **Which SPOC flux will the ranker train on?** The classes come from PDCSAP. Our pipeline reads SAP for real stars, because PDCSAP distorts signals longer than about 10-13 d. In SAP, 1,144 of the 2,460 passing stars (47%) have a persistent signal, with a median period of 7.1 d, about half of TESS's 13.7 d orbit. That is realistic noise if the catalogue uses SAP, but these stars are only "quiet" in PDCSAP.
5. **Is "SPOC" the full-frame light curves?** I assumed TESS-SPOC full-frame products, not the 2-minute SPOC targets. The 2-minute set would be a different star list and a new download.

## Reproduce
The first command, `chance_persistence.py`, `qlp_period_in_spoc.py` and the `export` step need the Data_Vault drive.
```bash
PY="nice -n 15 /Users/raeholcomb/micromamba/envs/ss_arm64/bin/python"
R=reports/2026-12-21_p113-spoc-quiet-stars
$PY tools/quiet_stars/bulk_checks.py --all --pipeline spoc --n-workers 6   # 1 h, resumable; writes data/p113/
$PY tools/quiet_stars/spoc_list.py list
$PY tools/quiet_stars/spoc_list.py topup --sizes $R/data/topup_sizes.csv
$PY $R/chance_persistence.py
$PY $R/qlp_period_in_spoc.py
$PY $R/make_figures.py export
$PY tools/run_notebook.py $R/notebook.ipynb --kernel ss_arm64
```
(In zsh, use `${=PY}` in place of `$PY`.)

## Citations
Full entries in `docs/BIBLIOGRAPHY.md`: Caldwell et al. 2020 (TESS-SPOC full-frame light curves). The checks reuse P102's sources.
