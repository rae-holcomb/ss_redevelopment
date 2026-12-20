# P102: quiet TESS stars as real noise for our own ranker training set

**Date:** 2026-12-16 · **Author:** P102 session (started by the coordinator) · **Branch:** `claude/p102-quiet-stars-1270d3` · **Status:** draft

## TL;DR
- **Noise pool: 4,256 stars** (v3.1, 2026-12-20) after capping common mode at 1/3 of each coverage stratum, 1/2 in CVZ and single-year 200 s (Rae, 2026-12-17). v3 had 4,257; the re-vet below removed one star that turned out to be a catalogued variable. Before the cap, 9,445 of the 14,147 drawn stars passed the checks (66.8%). Table: `datasets/proposed/p102_noise_pool_v3_1.csv.gz` (`in_pool`, `pool_weight`, `revetted`, `nb_leak_pending`); v3 is kept unchanged for the record.
- **Pipelines:** the pool is 3,635 QLP and 622 SPOC stars. Rae now leans away from QLP for the final catalogue, so a final noise pool will need redrawing from the chosen pipeline.
- **Contaminated neighbours, from the light curve:** 566 stars show a variable neighbour's period; 153 stay `contaminated_neighbour`. 740 stars the old ΔG < 4 cut removed now pass.
- **Thin strata:** CVZ keeps 8 stars and single-year 200 s keeps 32, because they have only 4 and 16 quiet stars.

## Question / goal
`docs/TASKS_PROPOSED.md` **P102** (the first step of P99; P90 option (a)): choose real quiet TESS stars to use as injection noise.
Label, don't just cut; Rae's decisions of 2026-12-15 (Tmag 8–15, giants as a flagged subset, SPOC SAP + PDCSAP and the matching QLP
fluxes, stars only, a star's own weak periodicity recorded). No goal in `benchmarks/goals.json` applies (no pipeline change, no scorecard).

## What I did
Code: `claude_files/noise_pool.py` (survey-agnostic logic: coverage signatures, sky strata, allocation and restoring weights,
persistent periodicity, neighbour common mode, BLS with dip-vs-bump, flares, excess RMS, classes; 19 unit tests in
`tests/test_noise_pool.py`) and `tools/quiet_stars/` (TESS/catalogue glue).

1. **Parent sample** (`build_parent.py`). The sky is cut into 28 cells: ecliptic band (0–6, 6–30, 30–54, 54–78, 78–90°) × ecliptic hemisphere × galactic band (|b| < 10, 10–30, > 30°). There are 500 random cones, area-proportional with a floor of 12 per cell. Cones have radius 0.2°, or 0.1° in the plane. Every TIC v8.2 star with 8 ≤ Tmag ≤ 15 in a cone is a parent star, with weight = cell area / cone area in that cell.

   ![sky cells](figures/fig_sky_cells.png)
   The 28 cells in ecliptic coordinates: colour is the ecliptic band, shade the galactic band. The plane cells are the dark S-shaped strip, and the CVZs are the red caps. Cone centres cover every cell; the plane cells get their floor of 12 or more.
   - **Removed:** non-stars (the SMARTS galaxies among them), TIC duplicates, artifacts and splits, every `tess_validation_v1` TIC (as an ID list; no light curve opened), and TOIs and planet hosts.
   - **Flags:**
     - Gaia DR3 variability class, rotation modulation and unclassified variable flag;
     - VSX;
     - Prša+2022 EBs;
     - TIC contamination ratio > 0.2;
     - Gaia neighbours within 42″ (2 px): brighter than ΔG 2.5, or variable (Gaia or VSX) and brighter than ΔG 4, which gives `contaminated_neighbour`;
     - RUWE > 1.4, giants, LMC/SMC.
   - **TARS:** Table 2 only (the default catalogue, 136 MB; Rae, 2026-12-16). Each star's adopted period and quality flags are recorded. 689 candidates are TARS stars, and 445 of them were not already `variable`. Table 4 (the looser per-sector layer, 8.4 GB) was not used, so the brief's "any quality layer" is only partly met. The light-curve persistence check is the backstop for faint rotators that only Table 4 would list.
2. **Products and coverage** (`products.py`). Candidates' exact sector lists come from their MAST SPOC and QLP observations. The parent's geometric coverage comes from TESScut at each cone centre. tess-point turned out not to be needed: the installed 0.8.0 stops at S83, and nothing was installed.
3. **Draw** (`plan_draw.py`, `noise_pool.stratified_draw`). Strata = sky cell × coverage stratum (single sector, single sector 200-s only, single-year multi, multi-year, CVZ multi-year). Each stratum's share is proportional to the all-sky candidates it represents, with a floor of 30, and records `restore_weight`. Drawn from `quiet` + `contaminated_neighbour`. Sized for noise-pool targets of 2k, 5k and 10k stars (each drawn as target / 0.707, the pilot's survival rate); the 5k draw (7,074 stars) is the default `draw.csv`.
4. **Pilot** (`pilot.py`).
   - **Selection:** 40 cones (one per cell, the rest by population), 5 stars per cone: 4 catalogue-quiet stars spread in Tmag, plus 1 control (`contaminated_neighbour` or `variable`) where the cone has one. Same-cone stars share a CCD, which gives the neighbour test.
   - **Sectors:** up to 3 per cone, one per cadence era where possible.
   - **Download:** 547 files (SPOC `*_lc.fits`, QLP `*_llc.fits`), 245 MB, to `/Volumes/Data_Vault/p102_quiet_pilot` (resumable, atomic).
5. **Light-curve checks** (`lc_checks.py`), at native cadence with no regridding.
   - **Flux used:** the class comes from the primary flux: SPOC PDCSAP, else QLP SAP with a per-orbit quadratic removed. The SAP flux is recorded too.
   - **Persistent periodicity:** joint S/N ≥ 12, the second-largest S/N across independent sectors or orbits at one frequency.
   - **Common mode:** S/N ≥ 8 at the star's period in ≥ 30% of the same-cone neighbour star-sectors.
   - **Excess RMS:** ≥ 3× the peer fit per product and cadence.
   - **Box dips:** BLS S/N ≥ 12, ≥ 2 events, dip/bump ≥ 2.
   - **Flares:** ≥ 0.15 per day.
6. **Calibration** of the periodicity test (`calibrate_periodicity.py`) on the T20 SMARTS noise stacks (development use only), cut into 27.4-d "sectors".
7. **Bulk download** (`pilot.py bulk --target 10000`, Rae's OK 2026-12-16): every SPOC and QLP file, all sectors, of the 14,147 stars drawn for a 10k pool. 88,495 files, 37 GB, in `/Volumes/Data_Vault/p102_quiet_noise`, no failures.
8. **One pipeline per star** (Rae, 2026-12-16; `noise_pool.choose_pipeline`): SPOC (PDCSAP primary, SAP recorded) only when SPOC covers every sector the star has; otherwise QLP for all its sectors. Pipelines are never mixed within a light curve. The pilot keeps its original rule (SPOC wherever it exists) so its numbers above stand.
9. **Batch 1** (`bulk_checks.py --batch 1000`): the light-curve checks of step 5 on whole cones in a seeded random order (seed 1023) until ≥ 1,000 stars, giving 31 cones and 1,002 stars, on every sector. It was run under both rules: `v1` (pilot rule) and `v2` (one pipeline per star; the result used below). Common mode uses at most 12 neighbours per star, those sharing the most sectors. ~26 min at 3 workers.
10. **Variable-neighbour leak test** (`nb_variables.py`): for every drawn star, every Gaia DR3 `VARIABLE` source within 42″ with ΔG < 7, and every VSX entry within 3–42″. The neighbour's period comes from the Gaia DR3 variability table of its type (EB, RR Lyrae, Cepheid, LPV, rotation, MS oscillator, short timescale), else VSX. For the 1,899 pairs (994 stars) with a period of 0.04–13 d, the star's own S/N is measured at that period (and at P/2 for EBs) in every sector of its pipeline. "Found" means S/N ≥ 8 in ≥ 30% of sectors, the common-mode rule. Control: the same star at the period of a random other pair.
11. **Full run, v3** (`bulk_checks.py --all`, Rae's decisions of 2026-12-16), with two changes from batch 1's v2:
    - **`contaminated_neighbour` from the light curve** (`noise_pool.neighbour_leak`): the star shows a catalogued variable neighbour's period (Gaia `VARIABLE` within 42″ and ΔG < 7, or VSX within 3–42″, period 0.04–13 d; P/2 too for eclipsing neighbours) at S/N ≥ 8 in ≥ 30% of its sectors. The class keeps its old precedence, so a neighbour signal that is persistent and strong still makes the star `periodic_low_amplitude` or `variable`.
    - **Shared excess noise** (`noise_pool.shared_noise`): a sector ≥ 3× noisy, where ≥ 50% of the cone's other stars (at least 3) are ≥ 2× noisy in that sector, doesn't count against the star. It makes the star `systematic_common_mode` (`lc_shared_noise`).
    - 476 cones, 14,147 stars, 4.8 h at 3 workers (`caffeinate -i`, resumable per cone).

```
nice -n 15 python tools/quiet_stars/build_parent.py            # ~1 h of catalogue queries (cached)
nice -n 15 python tools/quiet_stars/products.py
nice -n 15 python tools/quiet_stars/pilot.py draw && nice -n 15 python tools/quiet_stars/pilot.py download
nice -n 15 python tools/quiet_stars/lc_checks.py
nice -n 15 python tools/quiet_stars/plan_draw.py
nice -n 15 python reports/2026-12-16_p102-quiet-stars/calibrate_periodicity.py
nice -n 15 python reports/2026-12-16_p102-quiet-stars/make_figures.py
```

## Results

### Funnel
![funnel](figures/fig_funnel.png)
Left: catalogue stages as all-sky estimates, with a 95% bootstrap over cones. Right: what the light-curve checks did to each catalogue class in the pilot.

| stage | sample | all-sky estimate (95%) |
|---|---|---|
| TIC Tmag 8–15 | 56,968 | 62.4M (57.5–67.5M) |
| after removals | 55,358 | 60.4M |
| with a SPOC or QLP light curve | 18,978 | 20.0M (18.6–21.4M) |
| catalogue class not `variable` | 17,161 | 18.0M (16.9–19.3M) |
| catalogue `quiet` | 15,272 | 15.0M (14.2–15.7M) |

- **Removals:** 1,442 TIC duplicates, artifacts or splits; 156 non-stars; 11 TOIs or hosts; 1 validation star.
- **The all-sky TIC count may be high.** QLP's T < 13.5 count suggests roughly 1.5× fewer stars. The estimate rests on only 12–15 cones per plane cell, so treat it as rough. The weights matter only for the *mix*.
- **QLP covers 99.9% of candidates; SPOC (with PDCSAP) covers 25%.** Products reach S104 for QLP and S86 for SPOC. 27% of candidates have a sector after S96.

**Pilot classes** (rows: catalogue class; columns: light-curve class):

| | contaminated_neighbour | periodic_low_amplitude | quiet | systematic_common_mode | variable |
|---|---|---|---|---|---|
| contaminated_neighbour (18) | 10 | 4 | 0 | 0 | 4 |
| quiet (156) | 0 | 24 | 62 | 51 | 19 |
| variable (26) | 0 | 0 | 0 | 0 | 26 |

- **TARS moved 8 pilot stars from catalogue-quiet to `variable`.** Before TARS, the light-curve checks had put 3 of them in `systematic_common_mode`, 1 in `periodic_low_amplitude` and 4 in `variable`.
- **The catalogues are not redundant:** the light-curve tests alone flag only 17 of the 26 catalogue variables as persistent.
- **Giants:** 41 of 76 pilot giants (54%) stay in the pool, against 72 of 124 dwarfs (58%).
- **EBs and pulsators** (`variable` and `periodic_low_amplitude`) stay out of the noise pool. They are future *labelled periodic variables with their true period* (EBs: orbital), not decline negatives: the ranker should report any periodic signal, and a type flag runs after it (Rae, 2026-12-16; P103).

### The kept set is not unrealistically clean
![stacked periodograms](figures/fig_stacked_periodograms.png)
Mean normalised LS power per star-sector, kept versus all non-variable pilot stars.
- **SAP and QLP:** the kept curves lie on top of the parent's, and the 13.7 d orbit hump and the 6.85 d feature are fully there. This is the systematics content the ranker must learn.
- **PDCSAP:** the kept curve is lower at 3–15 d, where the excluded variables had their power.
- **QLP:** the narrow parent spikes at 0.16–0.3 d are `periodic_low_amplitude` stars, which are removed.

![noise level](figures/fig_noise_level.png)
- **Noise:** the kept stars follow the same RMS–magnitude locus as the non-variable parent. RMS relative to the peer fit has median **0.89** (kept) vs **1.01** (parent), and 90th percentile 1.69 vs 2.66. The cut trims the noisy tail and slightly lowers the typical star (~13%). It does not select flat stars.
- **Magnitudes:** the pilot spread its picks in Tmag on purpose. The draw restores the real mix.

### Persistent periodicity catches the T20 misses
![calibration](figures/fig_calibration.png)
- **Recall on the 34 coherent quiet sources** (~300 ppm, 0.1–2.2 d) at the adopted joint S/N 12 and P < 3 d: **76%** on 3 sectors, 53% on a single sector split into its two orbits.
- **The first version missed most of them.** It matched only each segment's *top* peak and caught 26% (see What didn't work).
- **T20 "quiet" sources** are flagged at 8.7% (3 sectors). That is an upper bound on false positives:
  - P65 found coherent signals in many T20-quiet sources (one here has S/N 313 at 0.24 d);
  - many of the rest sit at 2.74 d, the Year-1 momentum-dump spacing that all stacks share. In real data the neighbour test sends such signals to `systematic_common_mode`.
- **Pilot `periodic_low_amplitude` stars:** median P_persist 0.27 d (range 0.05–3.3 d), median amplitude 1,000 ppm. They are mostly δ Sct / γ Dor-like pulsators and ellipsoidal or blended signals. Two same-cone neighbours share a 0.167-d signal (a blend).

### Coverage
![coverage](figures/fig_coverage.png)
- **The draw with restore weights reproduces the candidates' coverage** in every panel: sectors, years, longest run, cadence mix.
- **The unweighted draw oversamples single-sector and 30-min-only stars** (via the strata floors). The CVZ multi-year stratum also gets 178 stars in the default 7,074-star draw (restore weights 0.06–1.21).
- **Candidates have fewer years than the geometric parent** (e.g. 0.5% vs 2% at ≥ 6 years). Not every on-silicon sector has a product, and SPOC stops at S86.
- **Cadence mix of the candidates:** 46% have all three cadences, 21% only 200 s, 3% only 30 min.

![sky](figures/fig_sky.png)
Pilot classes per cone; each cone's five stars are drawn in a row. Common-mode stars cluster by cone, as expected for a CCD-level effect.

![examples](figures/fig_examples.png)
One pilot star per class, on its primary flux; the class reasons are in each title.

### Sizing (bulk download: needs Rae's OK)
**What is downloaded:** SPOC (SAP + PDCSAP in one file) plus QLP for every sector.
- **File sizes** (pilot medians, 30 min / 10 min / 200 s): SPOC 0.15 / 0.41 / 1.18 MB; QLP 0.08 / 0.21 / 0.67 MB.
- **Throughput:** 1.7 MB/s and 0.27 s per file, measured on the pilot download.

**Pool size.** Rae (2026-12-16): the ranker's learning curve will be retested up to ~8k stars, so the noise pool must not cap it. Sizes are therefore given for several noise-pool targets, counted *after* the light-curve checks. Each target is drawn as target / 0.707, the share of downloaded quiet + contaminated pilot stars that end up `quiet`, `systematic_common_mode` or `contaminated_neighbour`.

![sizing](figures/fig_sizing.png)
Download size by coverage stratum for each target, uncapped (left) and with a 12-sector cap (right). CVZ stars carry most of the uncapped excess.

| noise pool wanted | stars drawn | GB uncapped | GB cap 12 | files (cap 12) | drive time uncapped / cap 12 |
|---|---|---|---|---|---|
| 2,000 | 2,830 | 8.5 | 6.0 | 14,040 | 1.4 h / 1.0 h |
| 5,000 | 7,074 | 19.3 | 16.5 | 36,775 | 3.1 h / 2.7 h |
| 10,000 | 14,147 | 39.3 | 33.8 | 74,806 | 6.4 h / 5.5 h |
| all eligible (quiet + contaminated) | 17,161 | 66.5 | 44.6 | — | — |

- **The 10k target uses 14,147 of the 17,161 eligible stars** in the 500-cone sample. Some strata are nearly exhausted, e.g. CVZ multi-year gets 314 because of the floors.
- **Beyond ~12k, add cones first.** That is cheap: ~1 h of cached-catalogue queries per 500 cones, then products and the draw.
- **Per stratum and target:** `data/sizing_by_target.csv`.

Pool by coverage stratum (from `data/sizing_pool_by_coverage.csv`):

| stratum | stars | median sectors | frac SPOC/PDCSAP | GB uncapped | GB cap 12 |
|---|---|---|---|---|---|
| cvz_multiyear | 1,508 | 41 | 0.40 | 30.3 | 9.9 |
| multiyear | 11,840 | 5 | 0.28 | 33.7 | 32.2 |
| single_sector | 659 | 1 | 0.19 | 0.12 | 0.12 |
| single_sector_200s | 2,535 | 1 | 0.02 | 1.8 | 1.8 |
| single_year_multi(+_200s) | 619 | 2 | 0.00–0.06 | 0.65 | 0.65 |

**The 12-sector cap.** CVZ stars are 9% of the pool but 46% of its uncapped bytes, and the cap cuts them by two thirds. It keeps the multi-year baseline: it goes round-robin over years, taking each year's latest sector first.

### Full run: the noise pool (14,147 stars, v3)
![full run](figures/fig_full.png)
(a) Classes by coverage stratum. (b) Kept fraction against Tmag for each pipeline. (c) Batch 1's stars under batch 1's rules (v2) and the final rules (v3).

| class (v3) | stars | share |
|---|---|---|
| `systematic_common_mode` | 6,454 | 46% |
| `quiet` | 2,991 | 21% |
| **kept** | **9,445** | **66.8%** (restore-weighted 63.0%) |
| `periodic_low_amplitude` | 2,471 | 17% |
| `variable` | 2,076 | 15% |
| `contaminated_neighbour` | 153 | 1% |
| `no_data` | 2 | |

- **Before the cap:** 9,445 stars pass, above the ~9,300 Rae accepted; the cap below brings the pool to 4,257.
- **By coverage:** kept 78% of `single_sector`, 68% of `multiyear`, 63% of `cvz_multiyear`, 58% of `single_sector_200s` (still the lowest).
- **By pipeline:** 85% of the 776 SPOC stars are kept, 66% of the 13,369 QLP stars. Almost all the difference is common mode. SPOC's kept fraction climbs with Tmag (0.57 at Tmag 8–10, ~0.95 at 13–14); QLP's is flat near 0.63–0.67 and 0.75 at 14–15.
- **By Tmag:** kept 56% at 8–10, rising to 75% at 14–15.
- **Giants** (6,166 stars, a flagged subset): 63.5% kept, against 69.3% of the rest.
- **Why stars are `variable`** (a star can have several light-curve reasons): excess noise 912, box dips 847, flaring 405, strong periodic 276, neighbour leak 158.
- **Variable neighbours (option c):** 566 stars show a neighbour's period at S/N ≥ 8 in ≥ 30% of sectors. 153 become `contaminated_neighbour`; the other 413 already fall as `periodic_low_amplitude` (255) or `variable` (158). Of the 1,691 stars that the ΔG < 4 catalogue cut flagged, 740 are now kept (130 `quiet`, 610 `systematic_common_mode`). 55 catalogue-quiet stars become `contaminated_neighbour`.
- **Shared excess noise:** 1,834 stars have at least one shared noisy sector; 873 `systematic_common_mode` stars carry `lc_shared_noise`, 77 of them for that reason alone.
- **Batch 1 under the new rules** (panel c): 64 of its 71 `contaminated_neighbour` stars return (19 `quiet`, 45 `systematic_common_mode`); 34 `variable` stars return (32 of them as `systematic_common_mode`), and 15 more become `periodic_low_amplitude`. Kept 657 → 679 (65.6% → 67.8%).

### Common-mode cap: the pool (Rae, 2026-12-17)
![pool cap](figures/fig_pool_cap.png)
(a) Per coverage stratum, the stars that pass the checks (pale) and the pool after the cap (solid). (b) The pool by pipeline.

- **Rule** (`noise_pool.cap_class_share`, seed 102): every `quiet` star enters. `systematic_common_mode` stars enter, chosen at random, up to half the stratum's quiet count, so they are at most 1/3 of the stratum's pool. In `cvz_multiyear` and `single_year_multi_200s` the limit is 1/2 (as many common-mode stars as quiet ones). No floor.
- **History:** a first version had a floor of 100 stars per stratum. Rae dropped it (2026-12-17) because common mode then made up 96% and 84% of those two strata.
- **Pool: 4,257 stars,** 30% common mode overall.

| coverage stratum | passed | pool | quiet | common mode |
|---|---|---|---|---|
| multiyear | 7,425 | 2,641 | 1,761 | 880 |
| single_sector_200s | 993 | 993 | 728 | 265 |
| single_sector | 465 | 465 | 403 | 62 |
| single_year_multi | 124 | 118 | 79 | 39 |
| single_year_multi_200s | 239 | 32 | 16 | 16 |
| cvz_multiyear | 199 | 8 | 4 | 4 |

- **Two strata are thin:** CVZ and single-year 200 s have so few quiet stars (4 and 16) that the pool keeps only 8 and 32 stars there. Long QLP baselines almost always pick up orbit systematics. Their `pool_weight`s are large (CVZ: ~17 each), so all-sky numbers rest on few stars there.
- **Weights:** `pool_weight` rescales each pool star's `restore_weight` so that each stratum carries the same total weight as before the cap. Use it in place of `restore_weight` for all-sky numbers.
- **By pipeline:** 3,635 QLP (2,375 quiet, 1,260 common mode) and 622 SPOC (616 quiet, 6 common mode).
- **By Tmag:** 138 / 249 / 611 / 1,458 / 1,503 / 298 at Tmag 8–10 / 10–11 / 11–12 / 12–13 / 13–14 / 14–15.

### P110: ~1,000-star TIC list for Robby's pipeline (Rae, 2026-12-17)
![robby list](figures/fig_robby_list.png)
(a) Stars per Tmag bin, light-curve checked or catalogue only. (b) Coverage group of the list against the stars that passed the P102 checks. (c) Sectors per star in each bin: the uniform spread draw (hatched) against the list (solid). (d) The list on the sky.

**Delivered in two parts, now one list of 986 stars** in `datasets/proposed/p110_robby_tic_list.csv` and `p110_robby_tics.txt`. Part 1 (Tmag 8–15, 861 stars, `71d8068`) went out first. Part 2 (Tmag 15–16, 125 stars) was added on 2026-12-20, after outages on the CfA VizieR mirror; see the bug note below. Adding it left the 8–15 selection exactly unchanged (same 861 TICs).

**How it was drawn** (`tools/quiet_stars/robby_list.py`, `noise_pool.spread_draw`, seed 110):
- **Eligible, 8–15:** every star that passed the P102 checks (`quiet` + `systematic_common_mode`, before the common-mode cap; `lc_checked` True). Where a bin runs short (only 8–9), the gap is filled with catalogue-`quiet` stars from the same cones that were never drawn for light-curve checks (`lc_checked` False). Rae accepted about 112 in this bin.
- **Never included:** any `tess_validation_v1` star, and any star with a catalogue or light-curve variability class. Known rotators (TARS Table 2, Gaia rotation), EBs and pulsators are therefore all out.
- **More sectors first** (Rae, 2026-12-17): within each bin, every star with 13 or more sectors is taken first. The rest are drawn with probability proportional to the number of sectors (`n_sectors_used` from the P102 checks).
- **Eligible, 15–16:** catalogue-`quiet` TIC stars at 15 < T ≤ 16 in all 476 cones (`faint_extension.py`: the P102 catalogue vetting, with TIC from VizieR or, during outages, MAST). Their sector count is the cone's on-sky sectors (TESScut), since they have no light curves; `lc_checked` is False. 44,176 are eligible.
- **Sky spread:** round-robin over the 28 sky cells within each bin. At most 5 stars per cone, or 10 in CVZ cones. 203 checked stars with 13+ sectors were left out because their cones were full.
- **Per-cell minimum for catalogue-only stars:** at 15–16 nearly all stars with 13+ on-sky sectors lie in the CVZ cells, and taking them first put the whole bin in 7 cells. So in the catalogue-only fill (15–16, and the 8–9 top-up) every cell first gets up to 2 stars, then the many-sector tier, then sector-weighted. The 8–15 selection did not change.
- **`selection_weight`:** the star's population weight (P102 restore weight, else the cone weight) divided by its inclusion probability in its (bin, cell, tier). Weighted, the list restores the eligible all-sky mix within a bin. The probability ignores the per-cell minimum pass, so for catalogue-only stars it is approximate.
- **Recorded, not targeted:** `coverage_group`, `within_500pc` (TIC distance; TARS's volume), and `giant`.

| Tmag | stars | light-curve checked | sky cells | median sectors | within 500 pc | giants |
|---|---|---|---|---|---|---|
| 8–9 | 111 | 66 | 26 | 5 | 53 | 84 |
| 9–10 | 125 | 125 | 27 | 5 | 52 | 82 |
| 10–11 | 125 | 125 | 27 | 6 | 45 | 84 |
| 11–12 | 125 | 125 | 28 | 9 | 44 | 55 |
| 12–13 | 125 | 125 | 28 | 36 | 35 | 45 |
| 13–14 | 125 | 125 | 28 | 9 | 23 | 25 |
| 14–15 | 125 | 125 | 28 | 5 | 109 | 1 |
| 15–16 | 125 | 0 | 28 | 42 | 12 | 13 |
| **all** | **986** | **816** | **28** | **7** | **373** | **389** |

**Sectors per star, list vs the uniform spread draw it replaces** (all 986):

| draw | 1 | 2–3 | 4–12 | 13–26 | 27+ |
|---|---|---|---|---|---|
| uniform | 168 | 243 | 425 | 40 | 109 |
| sector-weighted (list) | 77 | 164 | 406 | 86 | 253 |

At 15–16 alone the list has 3 / 7 / 32 / 11 / 72 stars in these sector groups, against 16 / 30 / 53 / 8 / 18 for the uniform draw.

Per bin: `data/p110_sector_mix.csv`. The gain is largest at Tmag 11–14. At 8–9 and 9–10 there are few many-sector stars to take.

- **Class mix:** 612 `systematic_common_mode`, 204 `quiet` and 170 `catalogue_quiet` (unchecked: 45 at 8–9, 125 at 15–16). Many-sector stars are mostly common mode in QLP, because long baselines pick up orbit systematics. These classes come from QLP light curves, so Robby's light curves will need their own checks.
- **Coverage mix:** 620 multi-year, 243 CVZ multi-year, 52 single-sector 200 s, 16 single-sector, 11 single-year 200 s, 9 single-year.
- **15–16 leans on the CVZ:** 72 of its 125 stars are in CVZ cells (2 or more in every other cell). That follows from preferring many sectors; a larger per-cell minimum would even it out. The many-sector preference shifts the list toward CVZ and multi-year stars, against the passed stars as a whole.
- **Within 500 pc:** 373 of 986 (38%); only 12 of the 125 stars at 15–16. At 14–15 the share is 109 of 125: stars that faint passed the checks mainly where QLP covers them, which favours nearby dwarfs.

**Bug found: cached VizieR error pages (P102 parent build).** On 2026-12-16 and 17 the CfA VizieR mirror's database went down at times. It answered with an error header that parsed as an empty table, and the empty result was cached. In the 2026-12-16 parent build this hit 38 cone queries across 29 cones (15 TIC, 11 Gaia, 12 VSX).
- **Consequences:** 10 cones lost their stars. Stars in up to 19 cones may lack Gaia or VSX variability and neighbour flags.
- **Fix:** `catalogs.check_asu` now rejects such pages; queries retry, and an error is never cached. The cache tmp file is also made unique per process.
- **For this list:** the 29 cones were re-vetted (`faint_extension.py --tmin 8 --tmax 15 --cones ...` → `data/p102/revet_8_15.csv.gz`). Stars from those cones enter only if they come out catalogue-`quiet` on the re-vet.
- **Pool re-vet, v3.1** (2026-12-20, `tools/quiet_stars/revet_pool.py` → `datasets/proposed/p102_noise_pool_v3_1.csv.gz`). 14 of the 29 cones hold drawn stars: 345 stars (column `revetted`).
  - **Catalogue flags:** their `catalog_class` and `catalog_reasons` are replaced by the re-vetted ones. The added flags are mostly informational: `bright_neighbour` 31, `high_ruwe` 22. One star (TIC 189804843) is now a Gaia and VSX variable, so it moves from `quiet` to `variable`. One more is now catalogue `contaminated_neighbour`, which under the v3 rule changes nothing.
  - **Classes:** `lc_class` is recomputed with the v3 rule. The same function reproduces v3's class and reasons for 3,000 of 3,000 randomly chosen unaffected stars.
  - **Neighbours the leak test never saw:** the refreshed cones add 82 Gaia or VSX variable neighbours on 57 stars; 39 have a testable period (0.04–13 d), on 37 stars. 30 of those 37 are already out (`periodic_low_amplitude` 15, `variable` 10, `contaminated_neighbour` 5). All 37 were then leak-tested on their light curves (`revet_pool.py --leak`, drive mounted, 2026-12-20; every testable neighbour, old and new, with the v3 rule). None changed class. The 7 kept stars show their new neighbour's period in at most 22% of sectors (threshold 30%), so they stay `systematic_common_mode`; 25 of the other 30 do show a leak but were already out. `nb_leak_pending` is now False for every star.
  - **Pool membership:** v3's membership minus the newly ineligible stars, rather than a fresh seeded draw. A fresh draw would have reshuffled 889 memberships, because the random selection depends on the whole group. Result: 4,256 stars (v3: 4,257); the only star removed is TIC 189804843. The per-stratum caps still hold; `pool_weight` is recomputed.
  - **Not fixed:** the 10 cones whose TIC query failed never had stars drawn, so they stay out of the pool; adding them needs light-curve downloads. Robby's list contains none of the changed or pending stars.

### Batch 1: the checks on every sector (1,002 stars)
![batch 1](figures/fig_batch1.png)
(a) Light-curve classes of catalogue-quiet stars in the pilot and in batch 1. (b) The kept fraction does not fall as the number of segments grows. (c) How many segments reach S/N 12 at the persistent period. (d) Persistent periods by class; common-mode periods sit near half the 13.7-d orbit.

| class (v2, one pipeline per star) | stars | share |
|---|---|---|
| `systematic_common_mode` | 334 | 33% |
| `quiet` | 252 | 25% |
| `contaminated_neighbour` | 71 | 7% |
| **kept** | **657** | **65.6%** (restore-weighted 61.2%) |
| `periodic_low_amplitude` | 174 | 17% |
| `variable` | 171 | 17% |

- **Kept fraction:** 65.6%, against 70.7% on the pilot, so the 14,147-star draw would give about 9,300 noise stars rather than 10,000.
- **The persistence test holds up with many segments.** The worry was that "2 agreeing segments" is a low bar when a star has 40. It isn't one in practice:
  - The kept fraction is flat with segment count: 64% (2 segments), 79% (3), 71% (4–5), 61% (6–12), 67% (13+).
  - The signals that remove stars are present in every segment (median share of segments at S/N ≥ 12: 100% for `periodic_low_amplitude` and `variable`). Common-mode signals reach S/N 12 in about half (48%).
  - So the threshold of 12 stands.
- **Common mode** finds what it should: periods cluster at 5–8 d (median 6.9 d), half the 13.7-d orbit.
- **`periodic_low_amplitude`:** median period 0.43 d (10–90%: 0.10–4.2 d), median amplitude 1,400 ppm.
- **Why stars are `variable`** (non-catalogue variables, a star can have several reasons): excess noise 117, box dips 54, strong periodic signal 22, flaring 6.
- **Effect of the pipeline rule** (v1 → v2, same stars): 155 batch-1 stars switched from SPOC to QLP. 56 stars move from `quiet` to `systematic_common_mode`, because QLP SAP flux keeps more orbit systematics than PDCSAP. 14 move from `quiet` to `variable`. The kept fraction barely changes (66.3% → 65.6%).
- **By pipeline:** 79% of the 34 SPOC stars are kept, against 65% of the 968 QLP stars.

![batch 1 noise](figures/fig_batch1_noise.png)
(a) Share of sectors whose 1-h noise is ≥ 3× that of stars of the same Tmag. QLP sectors reach this 10–11% of the time, against 3% for SPOC 30-min. (b) Whether other stars in the same cone are also noisy in that sector.

- **The excess-noise flag is partly a sector systematic, not the star.** Noisy sectors cluster: cone 199 in sector 80 has 43 noisy stars. For a sector ≥ 3× noisy, the median share of same-cone neighbours also ≥ 2× in that sector is 27%, against 9% for normal sectors.
- **The `single_sector_200s` stratum keeps only 47%,** and 61 of the 117 excess-noise flags are in it.
- **Proposal (not applied):** ignore a sector's excess noise when ≥ 50% of the cone's other stars are also ≥ 2× noisy in that sector, and keep the star as `systematic_common_mode`. 48 of the 90 stars that are `variable` only through excess noise would return, lifting the kept fraction to about 70%.

### One pipeline per star
![pipeline](figures/fig_pipeline.png)
Pipeline per drawn star, by Tmag (left) and coverage stratum (right). SPOC covers every sector for only 753 of the 14,147 drawn stars (5%).

| | stars | SPOC (every sector) | QLP | switched SPOC → QLP | stars losing sectors |
|---|---|---|---|---|---|
| Tmag 8–10 | 501 | 102 | 399 | 343 | 4 |
| Tmag 10–11 | 848 | 115 | 733 | 496 | 6 |
| Tmag 11–12 | 2,202 | 207 | 1,995 | 765 | 18 |
| Tmag 12–13 | 5,009 | 242 | 4,767 | 723 | 20 |
| Tmag 13–13.5 | 4,285 | 69 | 4,216 | 156 | 1 |
| Tmag 13.5–14 | 586 | 5 | 581 | 9 | 6 |
| Tmag 14–15 | 716 | 13 | 703 | 18 | 15 |
| cvz_multiyear | 314 | 11 | 303 | 110 | 40 |
| multiyear | 10,985 | 580 | 10,405 | 2,399 | 30 |
| single_sector | 597 | 104 | 493 | 0 | 0 |
| single_sector_200s | 1,704 | 48 | 1,656 | 0 | 0 |
| single_year_multi | 176 | 9 | 167 | 1 | 0 |
| single_year_multi_200s | 371 | 1 | 370 | 0 | 0 |
| **all** | **14,147** | **753** | **13,394** | **2,510** | **70** |

- **Most SPOC stars switch:** 2,510 of the 3,263 drawn stars with any SPOC light curve switch to QLP because SPOC is missing in at least one of their sectors.
- **No new download is needed.** The bulk download has QLP for every sector of all but 88 stars. 18 of those 88 are SPOC stars anyway. The other 70 QLP stars lose 93 sectors in total that only SPOC has (`n_sectors_dropped` in `data/pipeline_per_star.csv`).
- **A SPOC-only pool would be small:** about 750 drawn stars, so roughly 500–600 noise stars at batch 1's kept fraction (79% of 34 SPOC stars, a small sample). Getting 10k SPOC stars would take about 19 times as many cones.

### Variable neighbours: how far do they leak?
![leak share](figures/fig_nb_leak.png)
(a) Share of star–neighbour pairs where the neighbour's period appears in the star, by ΔG and separation. The red line is the current cut, ΔG < 4. (b) The same stars tested at an unrelated period. (c) Split by neighbour type; dotted: the control.

| ΔG | pairs | neighbour's period found | control |
|---|---|---|---|
| < 2 | 208 | 75% | 18% |
| 2–4 | 458 | 63% | 16% |
| 4–5.5 | 644 | 52% | 15% |
| 5.5–7 | 461 | 38% | 14% |

- **Leaks reach well beyond the cut.** Half of the pairs at ΔG 4–5.5 still show the neighbour's period, against 15% by chance. Eclipsing neighbours leak more than other types (panel c). Separation within 42″ has no consistent effect.
- **Robust to orbit systematics:** dropping neighbour periods near the TESS orbit (5–9 d or > 12 d; 106 pairs) changes no ΔG bin by more than 2 points.
- **Catalogue-quiet stars outside the cut:** 143 drawn ones have a Gaia variable at ΔG 4–7 with a testable period, and 87 of them show it.
- **The light-curve checks catch most of these.** In batch 1, 18 catalogue-quiet stars show a neighbour's period. 13 of them were already removed (`periodic_low_amplitude` or `variable`); 5 stayed in the pool (1 `quiet`, 4 `systematic_common_mode`).
- **Caveats:**
  - ΔG for VSX entries uses the catalogue maximum, in mixed bands.
  - Stars with several variable neighbours count once per neighbour.

![gallery](figures/fig_nb_gallery.png)
Twelve flagged stars across ΔG and separation (where possible, one where the period is found and one where it isn't), then four catalogue-quiet stars just outside the cut (Gaia variable at ΔG 4–5.5). Each row shows the star's longest sector in 30-min bins and its S/N periodogram, with the neighbour's period in red. What to look at:
- **Clear leaks:** some flagged stars are dominated by the neighbour, e.g. a 1.71-d eclipsing binary 26″ away, or an RR Lyrae 15″ away.
- **Not found:** several flagged stars show no trace of the neighbour, e.g. a 0.84-d BY Dra star or a VSX "VAR" at 0.04 d.
- **Just outside the cut:** one catalogue-quiet star at ΔG 4.8 and 41″ shows a 0.83-d eclipsing binary's P/2 peak.
- **A systematic, not a leak:** one Gaia `VARIABLE` with a period of 6.88 d (orbit/2) counts as "found", which is a reminder that a few matches are systematics.

### Mixed cadences and `tess_lc`
- **What `tess_lc` does:** `load_tess_star` puts every sector on one even grid (default 1800 s) by averaging all points in each bin. So 10-min and 200-s sectors are binned down, which is D3's "bin to a common cadence".
- **Proposal for P99:** inject at native cadence on the star's real timestamps (spot model × raw flux), and only then load through `tess_lc` like a real star, so binning happens the same way for real and injected stars. `noise_pool.LightCurveRecord` records product, flux column, flux kind (`sap_like` / `pdc_like`), sector and cadence for every light curve.
- **Sub-patterns:** multi-sector stars can also yield sparser sub-patterns (drop sectors). Those must stay in the same train/validation split as the parent star.

## What didn't work
- **Top-peak matching for persistence:** 26% recall on the 34 T20 misses. In a 27-d sector the top peak is red noise or an orbit ramp. Replaced by the joint S/N spectrum (76%).
- **BLS depth S/N alone:** it sent 79 of 164 catalogue-quiet pilot stars to `variable` (median S/N 12 on quiet stars, because of red noise). The dip-vs-bump ratio fixed it (4 stars still flagged for dips). For the record, no catalogue EB fell in the pilot, so the dip test's recall on real EBs is untested here.
- **Common mode at ≥ 50% of neighbours:** a 7.66-d signal shared by 3–4 of a cone's 8–10 neighbour star-sectors stayed `periodic_low_amplitude`, because fainter neighbours reach lower S/N. Lowered to 30%.
- **MAST TIC cone search (~45 s/cone) and CDS TAP (hung):** both replaced by the CfA VizieR mirror (~2–5 s/cone).
- **Per-observation MAST product lists for the pilot plan:** ~30 s per 40 observations. Replaced by the data URIs from the observation query.

## Open questions for Rae
1. **Answered (Rae, 2026-12-16):**
   - **Pool, cap and pipeline:** 10k stars, no sector cap, one pipeline per star.
   - **`contaminated_neighbour`:** option (c), flagged per star from the light curve rather than by the ΔG cut.
   - **Excess-noise rule:** adopted.
   - **Pool size:** about 9,300 noise stars is enough (before the common-mode cap).
   - **Common-mode cap (2026-12-17):** at most 1/3 per coverage stratum, 1/2 in CVZ and single-year 200 s, no floor: pool 4,257.
   - **Full run:** the checks on all 14,147 stars, with these rules (`bulk_checks.py --all`, version v3), done 2026-12-17: 9,445 kept.
2. **Pipeline for the final catalogue** (Rae, 2026-12-17: leaning away from QLP, keeping some QLP in the investigation). Common mode is almost entirely a QLP feature (SPOC: 43 of 659 passing stars). The noise stars should come from the same pipeline as the light curves the catalogue will use, so this pool is for the investigation; the final pool needs a redraw once the pipeline is chosen. SPOC alone gives 622 pool stars here; about 10k SPOC stars would take about 19 times as many cones.
3. **Stars with a catalogued variable neighbour but no testable period** (Gaia `VARIABLE` flag only, a VSX entry without a period, or a period outside 0.04–13 d) can no longer be `contaminated_neighbour`. Under option (c) they are classed on their own light curve, and the catalogue flag stays in `catalog_reasons`.
4. **SPOC and QLP mixed across neighbours:** the common-mode test compares a SPOC star with neighbours that may be QLP. The light curves themselves are never mixed.
5. **TARS Table 4 was not used** (Table 2 only, as approved). Faint rotators only Table 4 lists rely on the light-curve persistence check.

## Reproduce
```bash
# from the repo root, env ss_openblas; Data_Vault mounted for the pilot steps
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python tools/quiet_stars/build_parent.py
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python tools/quiet_stars/products.py
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python tools/quiet_stars/pilot.py draw
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python tools/quiet_stars/pilot.py download
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python tools/quiet_stars/lc_checks.py
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python tools/quiet_stars/plan_draw.py
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-16_p102-quiet-stars/calibrate_periodicity.py
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python tools/quiet_stars/pilot.py bulk --target 10000      # ~7 h, resumable
caffeinate -i nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python tools/quiet_stars/bulk_checks.py --batch 1000 --tag batch1   # ~26 min
caffeinate -i nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python tools/quiet_stars/nb_variables.py pairs
caffeinate -i nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python tools/quiet_stars/nb_variables.py test   # ~15 min
caffeinate -i nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python tools/quiet_stars/bulk_checks.py --all   # ~4.8 h, resumable
# in make_figures: export_tables(), export_pipeline(), export_batch1(), export_nb(), export_full() refresh data/ from the local runs
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python tools/quiet_stars/faint_extension.py --tmin 8 --tmax 15 --cones 59,64,65,145,146,147,148,149,150,151,152,172,173,174,175,242,243,246,384,385,387,415,417,418,419,421,423,425,426 --out revet_8_15.csv.gz
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python tools/quiet_stars/faint_extension.py   # T 15-16 in all cones (VizieR, MAST fallback)
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python tools/quiet_stars/robby_list.py       # P110 list
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python tools/quiet_stars/revet_pool.py       # pool v3.1
caffeinate -i nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python tools/quiet_stars/revet_pool.py --leak   # leak test, drive mounted (then make_figures export_v31)
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-16_p102-quiet-stars/make_figures.py   # --skip-lc without the drive
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python -m pytest -q tests/test_noise_pool.py
```
Catalogue queries are cached in the main checkout's `data/p102_cache/`, intermediate tables in `data/p102/` (both gitignored). Committed: `datasets/proposed/p102_noise_candidates.csv.gz`, `datasets/proposed/p102_noise_pool_v3.csv.gz` (catalogue values, classes and per-star summary statistics only; no light-curve values) and `data/` here.

## Citations
Boyle et al. 2026 (TARS); Brasseur et al. 2019 (TESScut); Caldwell et al. 2020 (TESS-SPOC); Christiansen et al. 2025 (NASA
Exoplanet Archive); Distefano et al. 2023, Eyer et al. 2023, Rimoldini et al. 2023, Gaia Collaboration 2023 (Gaia DR3); Guerrero
et al. 2021 (TOIs); Huang et al. 2020, Kunimoto et al. 2021 (QLP); Kovács et al. 2002 (BLS); Lindegren et al. 2021 (RUWE);
Ochsenbein et al. 2000 (VizieR); Paegert et al. 2021, Stassun et al. 2019 (TIC); Prša et al. 2022 (TESS EBs); Watson et al. 2006
(VSX; also neighbour periods and types); Astropy Collaboration 2022; Ginsburg et al. 2019 (astroquery). All in `docs/BIBLIOGRAPHY.md`.
