# P107 phase 1: light-curve pipeline census, TARS light curves, and the cost of our own reductions

**Date:** 2026-12-17 · **Author:** Claude session (P107 phase 1, started by the pipeline-selection session) · **Branch:** `claude/hungry-kapitsa-3bd17c` · **Status:** draft

## TL;DR
**Coverage.** TARS is the only FFI product that covers nearly all of its own target population. That population is TIC stars with T < 16 and parallax > 2 mas (within 500 pc).
- In a random-cone sample of 7,247 such stars, 94.9% have TARS files, 48.6% have at least 4 sectors and 5.3% at least 13.
- QLP covers 50% of these stars and TESS-SPOC 23%. TGLC, eleanor-lite, T16, TASOC and CDIPS cover 3–41%, and only for parts of the mission (TGLC S1–11, eleanor-lite S1–13, T16 S1–10).
- Among the 1,046,317 TARS catalog stars, QLP covers 62% and TESS-SPOC 27%.
- The sample reproduces TARS's own totals to within ~5%: 7.10M stars and 37.3M star-sectors estimated, against 7.48M and 39.06M published.

**What TARS light curves are like.** We compared TARS with TESS-SPOC and QLP on 8 stars (5 unlocked validation stars and 3 public stars, 166 star-sectors).
- **Masking:** TARS keeps 98.9% of the cadences SPOC leaves unflagged. It drops 87% of the cadences that SPOC's default bitmask flags, including every coarse-point, momentum-dump and bad-calibration cadence. It keeps 93% of the cadences SPOC flags for scattered light.
- **Stitching:** on quiet stars, the jump our per-sector normalisation leaves at a sector boundary has a median of 0.54 ppt in TARS, against 2.10 ppt in SPOC SAP and 1.33 ppt in QLP SAP.
- **White noise:** TARS has twice the point-to-point noise of SPOC SAP (1.42 vs 0.67 ppt) on these bright (T ≈ 10–11.6) quiet stars. Every header says `APERTURE = 1`.
- **Long periods:** on quiet stars, TARS's long-timescale power (15–100 d) is 9–16× below that of SAP and QLP, though still about 3× above PDCSAP's. That removes systematics, and it may also weaken real long periods. Only the phase-2 test can tell which.

**Compute.** The reductions themselves are cheap, at 0.1–1.9 s per star-sector for our CPM proxy and for aperture photometry with PCA. Data access dominates: 50×50 TESScut cutouts are 61, 197 and 541 MB at 30-min, 10-min and 200-s cadence.
- The validation set needs about 1.7 TB moved through TESScut, about 6 h with 5 streams.
- The P102 quiet-star pool needs about 24 TB (about 77 h).
- A TARS-sized run needs FFI-level processing on a cluster or next to the cloud copy of the data.

**Decision for Rae:** 78% of the P102 noise pool lies beyond 500 pc, so it has no TARS light curves. Using TARS for the catalog means redrawing the noise pool inside 500 pc or extracting our own.

**Deviations from the brief:**
- `unpopular`, `tglc` and `astrocut` are not installed (and I didn't ask to install them). The CPM timing is our own numpy proxy, and the TGLC cost comes from its paper.
- The same-star figure uses a public star, so that no validation light curve enters git.

## Question / goal
Task P107 in `docs/TASKS_PROPOSED.md` ("How much does the light-curve pipeline matter?"), **phase 1 only**. It has three parts: (1) a coverage census of the available light-curve products, (2) what TARS light curves are like, and (3) the compute cost of doing our own reductions. No goal in `benchmarks/goals.json` applies (no pipeline scorecards).

## What I did
1. **Census** (`scripts/census_cones.py`, `census_obs.py`, `census_assemble.py`).
   - **Target sample:** 1,200 cones of radius 0.1° placed at random, uniformly on the sky (seed 107). From each cone I took the TIC v8.2 stars with T < 16 and parallax > 2 mas, which is TARS's selection. That gave 7,247 stars, none of them in `tess_validation_v1`.
   - **Catalog sample:** a random 20,000 stars from TARS catalog table 2 (Zenodo v2). 3 validation stars were dropped, leaving 19,997.
   - For every star I pulled all MAST timeseries records with `target_name` = TIC. All nine products use the TIC there, which I checked on the cone records.
   - The provenances are `TARS`, `TESS-SPOC`, `SPOC` (2-min/20-s), `QLP`, `TGLC`, `GSFC-ELEANOR-LITE`, `TASOC`, `CDIPS` and `T16`, queried in batches of 100 TICs.
   - Counting: one (product, TIC, sector) record is one star-sector, sectors 1–96 only. Error bars on the target fractions are a bootstrap over cones.
   - No bulk downloads. The only file downloaded was TARS table 2 (136 MB CSV zip), kept in the main checkout's `data/p107/`.
2. **TARS light curves** (`scripts/fetch5.py`, `lcstats.py`, `run5.py`, `make_lc_products.py`).
   - Five unlocked (`split == validation`) stars from `tess_validation_v1`: three rotators (about 2.4, 10 and 35 d) and two quiet stars. They span T = 8.3–12.0 and have 6–43 sectors.
   - Three public, non-validation stars for the figures: one TARS-catalog rotator (P = 10.06 d) and two quiet NCVZ stars with no TARS period, 25–40 sectors each.
   - For each star I fetched the TARS, TESS-SPOC, QLP, TGLC and eleanor-lite light curves: 454 files, 71 MB, in `data/p107/lc/` of the main checkout, which is gitignored.
   - **Masking:** I matched TARS time stamps to the TESS-SPOC file of the same star-sector, per SPOC quality bit.
   - **Jumps:** for every pair of consecutive stretches (orbit to orbit, and sector to sector when the next sector starts within 3 d), the jump is the median of the first day of the next stretch minus the median of the last day of the previous one. Each sector is median-normalised first, as `tess_lc` does.
   - **Noise and periodograms:** a robust point-to-point noise per sector, and the Lomb–Scargle periodogram of the stitched light curve on a 30-min grid.
   - Validation results enter git only as aggregates: no TICs and no sector lists.
3. **TARS reader.** `claude_files/tess_lc.py` now reads TARS files: it recognises them from `HLSPID = 'TARS'` or the file name and reads `FLUX`. `PDCSAP_FLUX` is refused, and mixing TARS with SPOC or QLP in one star is refused. The new test is `tests/test_tess_lc.py::test_tars_two_column_reader`. I checked the reader on real files: the 2-column layout, `SECTOR` in HDU 0, and float32 `FLUX`.
4. **Compute** (`scripts/cutbench.py`, `reduce_bench.py`, under `nice -n 15` with one BLAS thread).
   - I downloaded three 50×50 TESScut cutouts of one public star: S24 (30 min), S40 (10 min) and S57 (200 s).
   - I timed, three times each: reading the cutout, our CPM proxy with the TARS settings, a naive CPM that refits every segment, and aperture photometry plus 3-PC regression.
   - **CPM proxy settings:** background from the 300 faintest pixels, a 1-pixel target, 100 predictors of similar brightness more than 5 px away, ridge λ = 0.1, 100 leave-one-segment-out segments.
   - I extrapolated with the TARS population's cadence mix, measured from the census: 26.5% of star-sectors at 30 min, 28.6% at 10 min and 44.8% at 200 s.

## Results

### 1. Coverage census
![coverage vs Tmag and distance](figures/fig1_coverage_vs_tmag.png)

How to read it:
- TARS (blue) stays near 95% at every magnitude and distance. QLP falls off past T = 13.5 and TESS-SPOC past T ≈ 12.
- 60% of TARS targets are fainter than T = 13.5. That is why QLP covers only half of them.
- The dashed products cover too few sectors for a multi-sector search.
- Bins at T < 6 hold a handful of stars.

**Coverage table.** Fraction of stars with at least 1, 4 or 13 sectors (S1–96). The target-sample fractions carry 68% bootstrap errors of about ±0.01 (`census_coverage_fractions.csv`).

| product | TARS catalog ≥1 | ≥4 | ≥13 | TARS targets ≥1 | ≥4 | ≥13 | stars in TARS population (est.) | star-sectors (est.) | sectors with records | cadences |
|---|---|---|---|---|---|---|---|---|---|---|
| TARS | 1.000 | 0.631 | 0.067 | 0.949 | 0.486 | 0.053 | 7.10M | 37.3M | 1–96 | 30 min, 10 min, 200 s |
| QLP | 0.622 | 0.352 | 0.042 | 0.503 | 0.232 | 0.024 | 3.76M | 18.0M | 1–96 (and beyond) | FFI |
| TESS-SPOC | 0.267 | 0.098 | 0.016 | 0.233 | 0.076 | 0.010 | 1.74M | 6.9M | 1–86 | FFI |
| SPOC 2-min | 0.078 | 0.020 | 0.004 | 0.053 | 0.010 | 0.002 | 0.40M | 1.2M | 1–96 | 2 min, 20 s |
| TGLC | 0.372 | 0.028 | 0.000 | 0.323 | 0.024 | 0.000 | 2.42M | 4.2M | 1–11 | 30 min |
| eleanor-lite | 0.482 | 0.030 | 0.007 | 0.414 | 0.026 | 0.003 | 3.10M | 5.4M | 1–13 | 30 min |
| T16 | 0.317 | 0.026 | 0.000 | 0.274 | 0.019 | 0.000 | 2.05M | 3.6M | 1–10 | 30 min |
| TASOC | 0.181 | 0.013 | 0.000 | 0.157 | 0.009 | 0.000 | 1.18M | 1.9M | 9 sectors within 1–26 | 30 min |
| CDIPS | 0.099 | 0.024 | 0.002 | 0.026 | 0.005 | 0.000 | 0.20M | 0.5M | 1–55 | 30, 10 min |

Notes on the table:
- **QLP or TESS-SPOC.** The P102 rule (SPOC, with QLP where SPOC is missing) reaches 50.7% of TARS targets and 62.8% of TARS catalog stars at ≥ 1 sector, and 23% and 36% at ≥ 4 sectors.
- **Sector ranges** are those present in MAST records for the sampled stars, so a product may hold later sectors for other stars.
- **Whole-archive counts:** `query_criteria_count` gave 39,044,628 TARS records and 13,776,624 TESS-SPOC records. The same query never returned for SPOC, QLP or the others, so the totals above are inside the TARS population only.

**Flux columns, selection and access** (from the files we opened, plus the bibliography entries; selection rules not re-read here except TARS's):

| product | flux columns in the file | detrended column (refused by `tess_lc`) | quality flags | selection | median file size (30 min / 10 min / 200 s) | access |
|---|---|---|---|---|---|---|
| TARS | `FLUX` only: CPM-corrected, median ≈ 1, `APERTURE = 1` | (FLUX is itself regression-corrected) | none (bad cadences already removed) | TIC T < 16, Gaia DR2 parallax > 2 mas (HLSP readme) | 26 / 55 / 144 kB | MAST portal or astroquery `provenance_name="tars"`; no bulk script or cloud copy found |
| TESS-SPOC | `SAP_FLUX`, `PDCSAP_FLUX` | PDCSAP (distorts > 10–13 d) | `QUALITY` (SPOC bits) | SPOC FFI target lists (Caldwell et al. 2020) | 156 / 409 / 1,181 kB | MAST |
| QLP | `SAP_FLUX` | `KSPSAP_FLUX` (older files), `DET_FLUX` (newer files) | `QUALITY` | per-sector magnitude limits (Huang et al. 2020; Kunimoto et al. 2021) | 78 / 213 / 680 kB | MAST |
| TGLC | `aperture_flux`, `psf_flux` (not detrended) | `cal_aper_flux`, `cal_psf_flux` (1-d window) | `TESS_flags`, `TGLC_flags` | Gaia DR3 stars (Han & Brandt 2023) | 52 kB (30 min) | MAST |
| eleanor-lite | `RAW_FLUX`, `CORR_FLUX`, `PCA_FLUX` | `CORR_FLUX`/`PCA_FLUX` not checked for rotation | `QUALITY` | Powell et al. 2022 | 104 kB (30 min) | MAST |

**Finding: the TARS volume.** At these sizes, all 39.06M TARS files come to about 3.4 TB (from the per-cadence medians times the census cadence mix). The 2,307 files for the validation set come to 198 MB.

**Finding: TARS and the P102 noise pool.** Only 20.8% of the P102 pool (2,944 of 14,147 stars; 22.5% of its quiet stars) has a parallax above 2 mas (`data/p102_pool_in_tars_selection.csv`), so TARS has no light curves for the other ~79%. The validation set is similar: 274 of its 480 stars have TARS files (195 unlocked, 79 holdout). Most of the missing ones are Kepler-field stars beyond 500 pc. Ten Hyades and Praesepe members are missing too, which the 500-pc cut does not explain (question 7 for the TARS lead author below).

### 2. What TARS light curves are like
![same star in each pipeline](figures/fig2_same_star_each_pipeline.png)

The figure shows one public TARS-catalog star (P = 10.06 d) as our stitcher would see each product. What to look at:
- SPOC SAP carries the S47 ramps and the sawtooth orbit starts that the training noise has to mimic.
- PDCSAP flattens them, along with part of the star's signal.
- TARS is flat between sectors and keeps the ~10-d spot modulation visibly, though at lower amplitude than SAP and QLP in S50–S53.
- QLP SAP shows a large dip structure in S52 that the other products don't share.

![sector offsets](figures/fig3_sector_offsets_tars_vs_spoc.png)

Each curve is the cumulative distribution of jumps at junctions. On the two quiet panels, TARS sits about 4× left of SPOC SAP: a median of 0.54 vs 2.10 ppt between sectors, and 0.50 vs 1.64 ppt between orbits. Its 90th percentile between sectors is 1.41 ppt, against 10.7 ppt for SAP. PDCSAP is smallest (0.13 ppt), as expected from a product that removes long trends. On rotators the jumps include real stellar variability, so that panel is context only.

![TARS masking vs SPOC flags](figures/fig4_tars_masking_vs_spoc_flags.png)

TARS has no `QUALITY` column, but its files are already cleaned: it has no cadence that SPOC lacks, and it keeps 98.9% of SPOC-unflagged cadences. Per SPOC flag:
- coarse point (bit 4), momentum dump (32) and bad calibration (16384): every cadence removed.
- manual exclude (128): 13% kept.
- Earth point (8): 32% kept.
- scattered light (4096): 93% kept.
- insufficient targets (32768): 98% kept.
- planet-search exclude (8192): 87% kept.

So our `quality` argument has nothing to act on for TARS. Scattered-light stretches stay in, already CPM-corrected.

**Point-to-point noise** (median per sector, quiet stars, ppt; `data/p2p_noise.csv`):

| series | p2p (ppt) |
|---|---|
| SPOC SAP | 0.67 |
| PDCSAP | 0.68 |
| QLP SAP | 0.99 |
| TARS | 1.42 |

Every TARS header we saw has `APERTURE = 1` ("Aperture size (TESS pixels)"). A 1-pixel aperture would explain the higher white noise on these bright stars (T ≈ 10–11.6). We have not checked fainter stars, where the balance can differ.

![quiet-star periodograms](figures/fig5_quiet_periodograms.png)

The figure shows the median periodogram of 4 quiet stars and the two public ones on their own.
- SPOC SAP and QLP SAP carry their systematics as excess power at 13.7 d, 27 d and beyond, the orbit-locked ramps behind P64's QLP failures.
- TARS (blue) lies far below SAP and QLP beyond ~10 d: its median power over 15–100 d is 15.7× below SPOC SAP's and 9.0× below QLP's, though still about 3× above PDCSAP's.
- For training noise this means fewer systematic false periods. For real long rotators it may mean weaker signal. That is the phase-2 long-period test, and nothing here says which effect dominates.

**TARS header periods** for the 3 validation rotators (`data/tars_header_per1_vs_truth.csv`, counts of sectors):
- For the two rotators with P < 20 d, `PER1` (their single-sector 0.1–20 d peak) lands at P in 5 sectors, at P/2 in 6 and elsewhere in 1.
- For the 35-d rotator it lands at P/2 in 3 sectors and elsewhere in 9.

These are raw single-sector header values. The TARS catalog applies its harmonic classifier and doubling on top, so they are not the TARS catalog's answer.

### 3. Compute cost of our own reductions
![compute cost](figures/fig6_compute_cost.png)

Left panel: measured times per star-sector on one core. Right panel: the extrapolation.

**Measured per star-sector** (`data/reduce_bench.json`):

| | 30 min (1,224 cadences) | 10 min (3,917) | 200 s (10,791) |
|---|---|---|---|
| TESScut download | 7.5 s, 61 MB | 13.4 s, 197 MB | 27.0 s, 541 MB |
| read the cutout | 0.63 s | 2.1 s | 5.7 s |
| CPM proxy (TARS settings) | 0.13 s | 0.51 s | 1.92 s |
| naive CPM (refit per segment) | 0.21 s | 0.75 s | 2.53 s |
| aperture + 3-PC regression | 0.10 s | 0.41 s | 1.37 s |
| peak memory | 135 MB | 355 MB | 868 MB |

**Extrapolated** (`data/compute_extrapolation.csv`), with the TARS cadence mix: on average 17.9 s download, 315 MB, 3.4 s read, 1.0 s CPM and 0.76 s aperture+PCA per star-sector.

| run | star-sectors | TESScut volume | download, 1 stream / 5 streams | read + CPM proxy CPU | hardware |
|---|---|---|---|---|---|
| validation set (480 stars) | 5,548 | 1.7 TB moved (stream and delete) | 28 h / 5.5 h | 6.8 h | laptop, overnight, never storing the cutouts |
| P102 quiet-star pool (14,147 stars) | ~77,100 | 24 TB moved | 384 h / 77 h | 94 h | too slow on the laptop; a cluster or cloud batch close to the data |
| TARS-sized (7.48M stars) | 39.06M | 12.3 PB if done by cutouts | 22 yr / 4.4 yr | ~47,600 h (~5.4 core-yr) | cutouts not viable; process whole-CCD FFI cubes on a cluster or in AWS next to the FFIs |

The TESScut limits are 10,000 pixels per cutout (50×50 = 2,500 is fine), 5 requests per second, and at most 10 simultaneous requests (MAST TESScut docs; astroquery docs).

**TGLC** (published cost, not run here): about 350 CPU-h per primary-mission (30-min) sector to build the ePSFs for every star on all 16 CCDs (Han & Brandt 2023, Sec. III.4). Scaled by frame count to S1–96, that is about 169,000 CPU-h for a full local TGLC run. A per-star run (`tglc_lc`) downloads its own 90–150 px cutouts and queries Gaia, so it costs more per star than our CPM proxy, by an amount not measured.

**Collaborator's "TGLC-like" pipeline:** this is a placeholder until Rae hears about access (asked 2026-12-17). The same benchmark script (`scripts/reduce_bench.py`) can time it on the same three cutouts.

**Caveats.**
- The CPM proxy is our own ~40-line numpy version of the published settings, not `unpopular`. The real package does more bookkeeping, so the proxy is a lower bound on its cost.
- The reductions are not the bottleneck: data access is, by 10–20×.

## TARS download proposal for the validation set (Rae's job, not run)
- **What:** all TARS light curves of `tess_validation_v1` stars. 274 of the 480 stars have them (195 unlocked, 79 holdout), **2,307 files**: 501 at 30 min, 839 at 10 min and 967 at 200 s.
- **Volume:** about **198 MB** (median file size per cadence).
- **Time:** about **38 min** in one stream (0.22 s per file plus 6.5 s per star for the query, both measured).
- **Destination:** `$TESS_VALIDATION_ROOT/tars/TIC<tic>/`, next to `spoc/` and `qlp/`.
- **How:** add `tars` as a product to `tools/download_tess_validation.py`, which is already resumable and atomic and has `--dry-run`. Plan from MAST with `provenance_name='TARS'` and `target_name` = TIC, keeping only products ending `_lc.fits` (skipping the `_preview.jpeg`). The plan I made with exactly this query is `data/p107/validation_tars_obs.csv` in the main checkout (not in git: it lists validation TICs).
- **Open question:** whether to include the 79 holdout stars. The SPOC/QLP download included them, and the scorecards never select them.

## Questions for the TARS lead author (Andrew Boyle)
Asked as colleagues: we would like to build on TARS rather than duplicate it.
1. Every header we read says `APERTURE = 1`. Is the photometry from a single pixel for every star, or does this keyword mean something else? Was a larger aperture tried for bright stars? On T ≈ 10–11.6 quiet stars, TARS's point-to-point noise is about 2× SPOC SAP's.
2. Which cadences are removed before or after the CPM? We see every coarse-point, momentum-dump and bad-calibration cadence removed, and most scattered-light cadences kept. Is it a SPOC quality bitmask, a sigma clip, or both?
3. Has the CPM (100 predictors, λ = 0.1, 100 segments) been tested for how much it weakens injected signals at 10–30 d and beyond? On quiet stars we see long-timescale power 9–16× below SAP and QLP.
4. Could the uncorrected aperture flux, or the CPM model itself, be released alongside `FLUX`, so that users can inject signals before the correction?
5. Is the extraction code public (github.com/awboyle/TARS?), and what compute did the run take (CPU-hours, cluster or cloud, FFIs from MAST or from AWS)?
6. Is there a bulk-download route, such as per-sector tarballs or a cloud copy, for 39M files? And are sectors after S96 planned?
7. Ten Hyades and Praesepe members in our validation set, all well within 500 pc, have no TARS files. Is that the Gaia DR2 parallax requirement, the DR2→DR3 cross-match, crowding, or something else?
8. Would they be interested in comparing notes on multi-sector stitching and per-star completeness? Our pipeline works on stitched multi-sector light curves, and TARS's per-sector design is a natural complement.

## What didn't work
- **Whole-archive MAST counts.** `Observations.query_criteria_count` returned for TARS and TESS-SPOC, but ran for more than an hour without answering for SPOC, QLP and the rest. The census therefore reports totals inside the TARS population.
- **TIC cone queries.** `Catalogs.query_criteria(catalog='TIC', coordinates=..., Tmag=..., plx=...)` took about 150 s per cone, against 1–20 s for `query_region` with filtering on our side.
- **Looking TARS up by TIC.** My first test star had no TARS files at all. It is one of the Hyades members in question 7, not a naming problem: TARS `target_name` is the plain TIC.
- **TARS table 2 as feather.** pyarrow isn't in `ss_openblas`, so I used the CSV zip instead.

## Open questions for Rae
1. **Phase-2 candidates.** My suggestion:
   - (a) TARS as delivered.
   - (b) TESS-SPOC SAP with QLP SAP filling in, the P102 baseline.
   - (c) Our own CPM and aperture+PCA from TESScut cutouts on a few hundred stars. Only our own extraction allows injecting signals before the correction, which the long-period test needs.
   - Drop TGLC, eleanor-lite, T16, TASOC and CDIPS as catalog inputs: they cover S1–13 at most or only clusters (fig. 1). TGLC could come back as a local `tglc` run if the collaborator's pipeline is not available.
2. **The noise pool and TARS.** If TARS is the catalog input, about 79% of the P102 pool has no TARS light curve. The options are to redraw the quiet-star pool inside TARS's selection, or to extract our own CPM light curves for the existing pool. The latter is about 77 h of TESScut at 5 streams, not a laptop job.
3. **Packages.** May I install `unpopular` (PyPI name `tess-cpm`?), `tglc`, `astrocut` and `pyarrow` into `ss_openblas`, or into a separate env so the pinned OpenBLAS stack stays untouched? With them, the CPM timing and the TGLC cost could be measured rather than proxied or taken from the paper.
4. **The TARS validation download.** It is 2,307 files, 198 MB and about 40 min. Should it include the 79 holdout stars?
5. **White noise vs stitching.** TARS has 2× the white noise and 4× smaller sector jumps than SPOC SAP on bright quiet stars. Phase 2 should measure both on fainter stars (T 13–16), where most TARS targets are, before choosing.

## Reproduce
```bash
# from the repo root, env ss_openblas; data go to the main checkout's data/p107/ (gitignored)
P=/opt/anaconda3/envs/ss_openblas/bin/python; R=reports/2026-12-17_p107-pipeline-phase1/scripts
D=/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p107
# 1. census (~30 min of MAST queries; resumable)
nice -n 15 $P -I $R/census_cones.py 1200 0 3
curl -L -o $D/tars_table_2.csv.zip https://zenodo.org/api/records/19917941/files/tars_table_2.csv.zip/content
# catalog_sample.csv = 20,000 rows of table 2, random_state=107 (see census_assemble.py docstring); target_sample.csv = cone TICs
nice -n 15 $P -I $R/census_obs.py $D/census/target_sample.csv $D/census/obs_targets 100
nice -n 15 $P -I $R/census_obs.py $D/census/catalog_sample.csv $D/census/obs_catalog 100
$P -I $R/census_assemble.py
# 2. light curves of the 5 validation stars (TICs in data/p107/val5/val5_stars.csv of the main checkout, not in git) and the 3 public stars
#    (run fetch5.py and run5.py on the validation TICs too, writing run5 output to data/p107/val5/v5)
nice -n 15 $P -I $R/fetch5.py 188767865,229608472,224596152
$P -I $R/run5.py 188767865,229608472,224596152 reports/2026-12-17_p107-pipeline-phase1/data/public3
$P -I $R/make_lc_products.py
# 3. compute benchmark
$P -I $R/cutbench.py 24,40,57 && nice -n 15 $P -I $R/reduce_bench.py $D/cutouts
# figures
$P tools/run_notebook.py reports/2026-12-17_p107-pipeline-phase1/notebook.ipynb
```

## Citations
- Boyle, Bouma & Mann 2026, ApJS 284, 75 (TARS catalog), and the TARS HLSP, doi:10.17909/2sff-fn29.
- Hattori et al. 2022 (`unpopular`).
- Caldwell et al. 2020 (TESS-SPOC); Jenkins et al. 2016 (SPOC).
- Huang et al. 2020 and Kunimoto et al. 2021 (QLP).
- Han & Brandt 2023 (TGLC); Powell et al. 2022 (eleanor-lite); Handberg et al. 2021 (TASOC); Bouma et al. 2019 (CDIPS); Hartman et al. 2025 (T16).
- Claytor et al. 2024 (aperture + PC-regression noise recipe); Brasseur et al. 2019 (astrocut/TESScut); Ginsburg et al. 2019 (astroquery).

All are in `docs/BIBLIOGRAPHY.md`.
