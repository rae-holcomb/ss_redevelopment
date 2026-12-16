# P102: quiet TESS stars as real noise for our own ranker training set

**Date:** 2026-12-16 · **Author:** P102 session (started by the coordinator) · **Branch:** `claude/p102-quiet-stars-1270d3` · **Status:** draft

## TL;DR
- **Candidate table built:** 18,978 TIC stars (Tmag 8–15, SPOC or QLP light curves) from a stratified 500-cone sky sample. Each has a class, reasons, coverage signature and all-sky weight (`datasets/proposed/p102_noise_candidates.csv.gz`). Catalogue classes: 15,664 `quiet`, 1,942 `contaminated_neighbour`, 1,372 `variable`.
- **Pilot (200 stars, light curves checked):** 71% of catalogue-quiet stars stay in the noise pool, 38% `quiet` and 33% `systematic_common_mode`. 15% are `periodic_low_amplitude` and 14% `variable`. The kept set still shows the 13.7 d orbit hump; its noise is close to the parent's (median RMS ratio 0.89 vs 1.02).
- **Periodicity test** catches 76% of the 34 T20 misses on 3 sectors.
- **Sizing:** a 5,000-star draw is 14.1 GB (11.5 GB at a 12-sector cap), ~2 h on the drive.
- **For Rae:** the bulk download, the TARS download (136 MB, not yet applied), the sector cap, the draw size.

## Question / goal
`docs/TASKS_PROPOSED.md` **P102** (the first step of P99; P90 option (a)): choose real quiet TESS stars to use as injection noise.
Label, don't just cut; Rae's decisions of 2026-12-15 (Tmag 8–15, giants as a flagged subset, SPOC SAP + PDCSAP and the matching QLP
fluxes, stars only, a star's own weak periodicity recorded). No goal in `benchmarks/goals.json` applies (no pipeline change, no scorecard).

## What I did
Code: `claude_files/noise_pool.py` (survey-agnostic logic: coverage signatures, sky strata, allocation and restoring weights,
persistent periodicity, neighbour common mode, BLS with dip-vs-bump, flares, excess RMS, classes; 19 unit tests in
`tests/test_noise_pool.py`) and `tools/quiet_stars/` (TESS/catalogue glue).

1. **Parent sample** (`build_parent.py`). The sky is cut into 28 cells: ecliptic band (0–6, 6–30, 30–54, 54–78, 78–90°) × ecliptic hemisphere × galactic band (|b| < 10, 10–30, > 30°). There are 500 random cones, area-proportional with a floor of 12 per cell. Cones have radius 0.2°, or 0.1° in the plane. Every TIC v8.2 star with 8 ≤ Tmag ≤ 15 in a cone is a parent star, with weight = cell area / cone area in that cell.
   - **Removed:** non-stars (the SMARTS galaxies among them), TIC duplicates, artifacts and splits, every `tess_validation_v1` TIC (as an ID list; no light curve opened), and TOIs and planet hosts.
   - **Flags:**
     - Gaia DR3 variability class, rotation modulation and unclassified variable flag;
     - VSX;
     - Prša+2022 EBs;
     - TIC contamination ratio > 0.2;
     - Gaia neighbours within 42″ (2 px): brighter than ΔG 2.5, or variable (Gaia or VSX) and brighter than ΔG 4, which gives `contaminated_neighbour`;
     - RUWE > 1.4, giants, LMC/SMC.
   - **TARS:** wired in, but not applied (open question 2).
2. **Products and coverage** (`products.py`). Candidates' exact sector lists come from their MAST SPOC and QLP observations. The parent's geometric coverage comes from TESScut at each cone centre. tess-point turned out not to be needed: the installed 0.8.0 stops at S83, and nothing was installed.
3. **Draw** (`plan_draw.py`, `noise_pool.stratified_draw`). Strata = sky cell × coverage stratum (single sector, single sector 200-s only, single-year multi, multi-year, CVZ multi-year). Each stratum's share is proportional to the all-sky candidates it represents, with a floor of 30, and records `restore_weight`. Default: 5,000 stars from `quiet` + `contaminated_neighbour`.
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
| catalogue class not `variable` | 17,606 | 18.4M |
| catalogue `quiet` | 15,664 | 15.3M |

- **Removals:** 1,442 TIC duplicates, artifacts or splits; 156 non-stars; 11 TOIs or hosts; 1 validation star.
- **The all-sky TIC count may be high.** QLP's T < 13.5 count suggests roughly 1.5× fewer stars. The estimate rests on only 12–15 cones per plane cell, so treat it as rough. The weights matter only for the *mix*.
- **QLP covers 99.9% of candidates; SPOC (with PDCSAP) covers 25%.** Products reach S104 for QLP and S86 for SPOC. 27% of candidates have a sector after S96.

**Pilot classes** (rows: catalogue class; columns: light-curve class):

| | contaminated_neighbour | periodic_low_amplitude | quiet | systematic_common_mode | variable |
|---|---|---|---|---|---|
| contaminated_neighbour (18) | 10 | 4 | 0 | 0 | 4 |
| quiet (164) | 0 | 25 | 62 | 54 | 23 |
| variable (18) | 0 | 0 | 0 | 0 | 18 |

- The light-curve tests alone flag 9 of the 18 catalogue variables as persistent. The catalogues are not redundant.
- **Giants:** 42 of 76 pilot giants (55%) stay in the pool, against 74 of 124 dwarfs (60%).

### The kept set is not unrealistically clean
![stacked periodograms](figures/fig_stacked_periodograms.png)
Mean normalised LS power per star-sector, kept versus all non-variable pilot stars.
- **SAP and QLP:** the kept curves lie on top of the parent's, and the 13.7 d orbit hump and the 6.85 d feature are fully there. This is the systematics content the ranker must learn.
- **PDCSAP:** the kept curve is lower at 3–15 d, where the excluded variables had their power.
- **QLP:** the narrow parent spikes at 0.16–0.3 d are `periodic_low_amplitude` stars, which are removed.

![noise level](figures/fig_noise_level.png)
- **Noise:** the kept stars follow the same RMS–magnitude locus as the non-variable parent. RMS relative to the peer fit has median **0.89** (kept) vs **1.02** (parent), and 90th percentile 1.71 vs 2.70. The cut trims the noisy tail and slightly lowers the typical star (~13%). It does not select flat stars.
- **Magnitudes:** the pilot spread its picks in Tmag on purpose. The draw restores the real mix.

### Persistent periodicity catches the T20 misses
![calibration](figures/fig_calibration.png)
- **Recall on the 34 coherent quiet sources** (~300 ppm, 0.1–2.2 d) at the adopted joint S/N 12 and P < 3 d: **76%** on 3 sectors, 53% on a single sector split into its two orbits.
- **The first version missed most of them.** It matched only each segment's *top* peak and caught 26% (see What didn't work).
- **T20 "quiet" sources** are flagged at 8.7% (3 sectors). That is an upper bound on false positives:
  - P65 found coherent signals in many T20-quiet sources (one here has S/N 313 at 0.24 d);
  - many of the rest sit at 2.74 d, the Year-1 momentum-dump spacing that all stacks share. In real data the neighbour test sends such signals to `systematic_common_mode`.
- **Pilot `periodic_low_amplitude` stars:** median P_persist 0.30 d (range 0.05–3.3 d), median amplitude 1,170 ppm. They are mostly δ Sct / γ Dor-like pulsators and ellipsoidal or blended signals. Two same-cone neighbours share a 0.167-d signal (a blend).

### Coverage
![coverage](figures/fig_coverage.png)
- **The draw with restore weights reproduces the candidates' coverage** in every panel: sectors, years, longest run, cadence mix.
- **The unweighted draw oversamples single-sector and 30-min-only stars** (via the strata floors). The CVZ multi-year stratum also gets 178 stars in the 5,000-star draw (restore weights 0.04–1.15).
- **Candidates have fewer years than the geometric parent** (e.g. 0.5% vs 2% at ≥ 6 years). Not every on-silicon sector has a product, and SPOC stops at S86.
- **Cadence mix of the candidates:** 46% have all three cadences, 21% only 200 s, 3% only 30 min.

![sky](figures/fig_sky.png)
Pilot classes per cone; each cone's five stars are drawn in a row. Common-mode stars cluster by cone, as expected for a CCD-level effect.

![examples](figures/fig_examples.png)
One pilot star per class, on its primary flux; the class reasons are in each title.

### Sizing (bulk download: needs Rae's OK)
Downloads are SPOC (SAP + PDCSAP in one file) plus QLP for every sector. Median file sizes from the pilot: SPOC 0.15 / 0.41 / 1.18 MB and QLP 0.08 / 0.21 / 0.67 MB (30 min / 10 min / 200 s). Measured throughput 1.7 MB/s, 0.27 s per file.

| set | stars | GB uncapped | GB with 12-sector cap | files (cap) |
|---|---|---|---|---|
| default draw | 5,000 | 14.1 | 11.5 | 25,850 |
| whole candidate pool (quiet + contaminated) | 17,606 | 69.7 | 46.4 | — |

Pool by coverage stratum (from `data/sizing_pool_by_coverage.csv`):

| stratum | stars | median sectors | frac SPOC/PDCSAP | GB uncapped | GB cap 12 | h cap 12 |
|---|---|---|---|---|---|---|
| cvz_multiyear | 1,592 | 41 | 0.41 | 32.3 | 10.6 | 1.7 |
| multiyear | 12,164 | 5 | 0.29 | 34.8 | 33.3 | 5.4 |
| single_sector | 665 | 1 | 0.19 | 0.12 | 0.12 | 0.02 |
| single_sector_200s | 2,559 | 1 | 0.02 | 1.8 | 1.8 | 0.3 |
| single_year_multi(+_200s) | 626 | 2 | 0.01–0.06 | 0.65 | 0.65 | 0.1 |

- **CVZ stars are 9% of the pool but 46% of its uncapped bytes.** A 12-sector cap cuts them by two thirds. The cap keeps the multi-year baseline: it goes round-robin over years, taking each year's latest sector first.
- **Only ~71% of catalogue-quiet stars survive the light-curve checks**, so plan ~1.4× the wanted noise-pool size.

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
1. **Bulk download:** which size? The 5,000-star draw is 14 GB uncapped (~2.3 h); the whole 17.6k pool is 70 GB (46 GB capped). Each also needs the light-curve checks afterwards. **Cap at 12 sectors?** Alternatives: 13 (one SMARTS-like year) or uncapped for a CVZ subset only. If the training set needs more than ~17k noise stars, more cones are cheap (~1 h of queries per 500 cones).
2. **TARS (P79):** OK to download Table 2 (136 MB, Zenodo 19917941) for the `known_rotator` flag? It is not applied yet (`tars_checked = False`). Gaia rotation modulation flags only 0.2% of candidates, so known rotators are under-flagged now; the light-curve checks catch the strong ones.
3. **QLP for every sector, or only where SPOC is missing?** 70 vs 62 GB for the pool. The brief said both products, so the sizes above assume every sector.
4. **`contaminated_neighbour` share:** 11% of candidates, 16% of the default draw. Gaia or VSX variable within 42″ and ΔG < 4: is that the subset size you want, or a tighter ΔG?
5. **Thresholds** were set on the T20 stacks (persistence) and the pilot (common-mode fraction 0.3, dip/bump 2). The pilot is small; worth re-checking on the first bulk batch before the classes are frozen.
6. **Bright stars with SPOC only and no SPOC neighbours** are compared with their neighbours' QLP flux in the common-mode test. That compares different apertures and detrending.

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
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-16_p102-quiet-stars/make_figures.py   # --skip-lc without the drive
nice -n 15 /opt/anaconda3/envs/ss_openblas/bin/python -m pytest -q tests/test_noise_pool.py
```
Catalogue queries are cached in the main checkout's `data/p102_cache/`, intermediate tables in `data/p102/` (both gitignored). Committed: `datasets/proposed/p102_noise_candidates.csv.gz` (catalogue values, classes and per-star summary statistics only; no light-curve values) and `data/` here.

## Citations
Boyle et al. 2026 (TARS); Brasseur et al. 2019 (TESScut); Caldwell et al. 2020 (TESS-SPOC); Christiansen et al. 2025 (NASA
Exoplanet Archive); Distefano et al. 2023, Eyer et al. 2023, Rimoldini et al. 2023, Gaia Collaboration 2023 (Gaia DR3); Guerrero
et al. 2021 (TOIs); Huang et al. 2020, Kunimoto et al. 2021 (QLP); Kovács et al. 2002 (BLS); Lindegren et al. 2021 (RUWE);
Ochsenbein et al. 2000 (VizieR); Paegert et al. 2021, Stassun et al. 2019 (TIC); Prša et al. 2022 (TESS EBs); Watson et al. 2006
(VSX); Astropy Collaboration 2022; Ginsburg et al. 2019 (astroquery). All in `docs/BIBLIOGRAPHY.md`.
