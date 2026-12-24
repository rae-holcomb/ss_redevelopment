# Annotated bibliography

Papers, software and data with insights we use, for citing in the eventual paper. Started 2026-12-14 (Rae).

## How to maintain this
- **Add an entry whenever a source informs a decision, a design choice, a number we quote, or a comparison.** Do it in the same commit as the work that used it.
- **Each entry has:** the full citation (with DOI or arXiv ID), what we used, where in the source it came from (section, table, figure or equation), what it was used for (task ID and decision), and how much of it was read.
- **Be honest about read depth:** "full text", "sections X–Y", "abstract only", or "secondary" (cited by another paper and not read by us). Upgrade the depth before the paper cites a source read only partly.
- **Don't write citations from memory.** Check authors, journal, volume and DOI against arXiv, ADS, Crossref or the publisher.
- **Keep sections in alphabetical order by first author** (particles such as "van" and "von" ignored, so van Saders sorts under S). When a later task uses a source again, add a line under "Used for" rather than a new entry.
- Sources not yet obtained or verified go in the last section until they are.

## Our method and data

**Boyle, A. W., Bouma, L. G., & Mann, A. W. 2026, ApJS, 284, 75.** "The TESS All-Sky Rotation Survey: Periods for 1,046,317 Stars within 500 pc" (TARS). [doi:10.3847/1538-4365/ae6657](https://doi.org/10.3847/1538-4365/ae6657), arXiv:2603.05586. Data: [doi:10.5281/zenodo.19917941](https://doi.org/10.5281/zenodo.19917941) (use v2).
- **Used:** 1,046,317 TESS periods for stars with T < 16 within 500 pc; the authors estimate 93% are rotation periods (abstract). Stricter quality layers and a half-period correction come with the tables (P79 text; not yet checked by us).
- **Used for:** P79 and D3 (Rae, 2026-12-14): star-by-star comparison including P/2 and 2P, choosing real fast rotators, removing known rotators from the quiet-star list, and a benchmark for our catalogue. It is another pipeline's answer from the same TESS data, so it is kept apart from the independent truth in `tess_validation_v1`. P174 stage 2 (2026-12-22): periods of neighbours, matched with second periods.
- **Used for (P102, 2026-12-16):** the known-rotator flag (`known_rotator`) on quiet-star candidates, from **Table 2 only** (the default catalogue, `tars_table_2.csv.zip`, 136 MB; Rae's OK 2026-12-16), with its adopted period and quality flags recorded per star. Table 4 (the looser per-sector layer, 8.4 GB) was not used, so the brief's "any quality layer" is only partly met; the light-curve persistence check is the backstop for rotators only Table 4 would list. 445 more candidates (2.3%) became `variable`. Read: Zenodo `HOW_TO_USE.md` (table roles, quality columns) and the Table 2 column header.
- **Used for (P151, 2026-12-22):** Table 2 adopted periods of the 30 fresh rotators for which both fluxes give the same wrong period: ours for 6, the known one for 8, another for 3, 13 not listed. Same TESS data, so not independent.

- **Used for (P107 phase 1, 2026-12-17):** the TARS selection (T < 16, Gaia DR2 parallax > 2 mas; 7,481,412 targets, 39,061,674 star-sectors, S1-96) as the reference population of the light-curve coverage census; table 2 (Zenodo v2: TICs, parallaxes, `n_secs`/`n_sec_ratio`) for the random 20k catalog sample; `HOW_TO_USE.md` (Zenodo) for the 0.1-20 d grid and the harmonic handling. Read: Zenodo record description and `HOW_TO_USE.md`; paper body still not read.
- **Used for (P99 SPOC design, 2026-12-22):** Table 2 periods and `median_amplitude` (percent; Sec. IV.4 of arXiv:2603.05586v2) of 538,137 stars with Tmag < 13.5, to check that the proposed ranges are wide enough. We read the amplitude as a sinusoid's (Appendix A defines the sector fit so; Table 2 does not say it) and multiply by 1.975 for a 5-95% range.
- **Used for (P112 preparation, 2026-12-21):** the published light curves are stored near a median of 1 in every sector (checked on files), so sector levels cannot be recovered from them.
- **Used for (P147, 2026-12-22):** Table 2 adopted periods of our 325 test rotators, to see whether a wrong answer of ours is what another pipeline also finds in the TESS data (13 of 35 cases). Same TESS data, so not independent truth.
- **Used for (P174 stage 1, 2026-12-22):** `flag_multiple_periods`, `flag_possible_binary` and `final_n_contams` of Table 2, recounted for the two-signal rates; flag definitions from the quality-flag section. Read for this: that section, plus the recount check (314,650 stars with no flags, as published).
- **Used for (P164, 2026-12-23):** Table 2 amplitudes of stars below 1 d, for the same check. TARS matches between neighbours were not counted as evidence, because it uses the same pixels.
- **Read:** abstract (2026-12-14 backfill). P79's first step is to read the validation section and the column definitions.

**Boyle, A., Bouma, L., & Mann, A. 2026,** "The TESS All-Sky Rotation Survey (TARS)", MAST High Level Science Product. [doi:10.17909/2sff-fn29](https://doi.org/10.17909/2sff-fn29) (checked on DataCite; STScI/MAST; CC BY 4.0).
- **Used:** the TARS light-curve files: one FITS per star-sector, HDU `LIGHTCURVE` with only `TIME` (BTJD) and `FLUX` (CPM-corrected, median ~1), header `APERTURE = 1` and per-sector 0.1-20 d periodogram keywords (`PER1`-`PER5`, `SNR`, ...); the `unpopular` settings (50x50 cutout, background from the 300 faintest pixels, 100 regressors >5 px away, regularisation 0.1, 100 segments), selection (TIC v8.2 T < 16, Gaia DR2 parallax > 2 mas), 7,481,412 targets and 39,061,674 star-sectors (HLSP landing page and readme `hlsp_tars_readme.txt`).
- **Used for:** P107 phase 1 (2026-12-17): the `tess_lc` TARS reader (`HLSPID = 'TARS'`), the masking, stitching-jump, noise and periodogram comparison with TESS-SPOC and QLP, the census, and the 480-star download proposal.
- **Read:** the HLSP landing page and readme (via a web read), and the headers of 300+ files we downloaded.

**Claytor, Z. R., van Saders, J. L., Llama, J., & Sadowski, P. 2022,** "Stellar Magnetism, Activity, and Rotation with Time Series (SMARTS)", MAST High Level Science Product. [doi:10.17909/davg-m919](https://doi.org/10.17909/davg-m919) (checked on DataCite; not indexed by ADS).
- **Used:** the SMARTS-TESS DR1 light curves themselves: every training, dev and holdout light curve, and the FITS header keys documented in `docs/SMARTS_REFERENCE.md`.
- **Used for:** the whole SMARTS training set (T1, T2 and later). Cite it as the data product alongside Claytor et al. 2022.
- **Read:** the MAST HLSP page and the data's FITS headers (T1 audit), not a paper.

**Claytor, Z. R., van Saders, J. L., Llama, J., Sadowski, P., et al. 2022, ApJ, 927, 219.** "Recovery of TESS Stellar Rotation Periods Using Deep Learning." [doi:10.3847/1538-4357/ac498f](https://doi.org/10.3847/1538-4357/ac498f), arXiv:2104.14566
- **Used:** the SMARTS simulation recipe (Sec. 2.1.1–2.1.3, Eqs. 3–8, Table 1).
  - Spot emergence rate scales with the activity level A, at a fixed rate per day through the activity cycle (Sec. 2.1.1).
  - A single spot's peak flux drop is 3×10⁻⁴ A (Δβ/⟨Δβ⟩)² (Eq. 7).
  - Spot decay time is τ_spot × P_eq, and growth time is max(2 d, τ_spot P_eq / 5) (Eqs. 3, 8; Sec. 2.1.3).
  - Period and activity are drawn independently (Sec. 2.2).
- **Used for:**
  - The SMARTS parameter reference (`docs/SMARTS_REFERENCE.md`).
  - P77: we keep the 2-day minimum growth time.
  - P81: estimated SMARTS spot counts and covering fractions grow with period, because spots appear at a fixed daily rate but last a fixed number of rotations.
  - P77: no burn-in is mentioned in Sec. 2.1–2.3.
  - T9: prior art for a learned period estimator with an uncertainty (a CNN on wavelet images).
- **Read:** Sec. 1–2.3 and the start of Sec. 3, as full text.

**Claytor, Z. R., van Saders, J. L., Cao, L., Pinsonneault, M. H., et al. 2024, ApJ, 962, 47.** "TESS Stellar Rotation up to 80 Days in the Southern Continuous Viewing Zone." [doi:10.3847/1538-4357/ad159a](https://doi.org/10.3847/1538-4357/ad159a), arXiv:2307.05664
- **Used:** SMARTS-TESS uses the same parameter distributions as Claytor et al. 2022 (Sec. 3.1.1). Each one-year light curve is split into 13 sectors of 27 days (Sec. 3.1.3). No burn-in is mentioned.
- **Used for:**
  - The SMARTS training set; P77 burn-in check.
  - P27: Sec. 3.1.2 defines the 5800–6000 K TASOC "quiescent" noise-template sample that Zach Claytor's 23,332 TIC IDs reproduce (`datasets/external/README.md`); we label them `expected_undetectable`.
  - T9: its CNN gives a period uncertainty, a decline signal our pipeline lacks.
- **Used for (P107 phase 1, 2026-12-17):** the aperture-photometry plus principal-component-regression recipe behind the SMARTS noise, reimplemented (3 PCs of the 300 faintest pixels) to time our own reduction on TESScut cutouts.
- **Read:** Sec. 1–3.1.2 and the start of 3.1.3, as full text.

**Claytor, Z. R., & Tayar, J. 2025, ApJ, 987, 8.** "New Rotation Periods from the Kepler Bonus Background Light Curves." [doi:10.3847/1538-4357/add5f0](https://doi.org/10.3847/1538-4357/add5f0), arXiv:2506.03248
- **Used:**
  - It describes SMARTS DR2 (Kepler/KBONUS simulations with red-clump noise), which we do not use (`docs/SMARTS_REFERENCE.md`).
  - Kepler red-clump light curves (−0.5 < M_G < 1.5; 27,709 stars) as noise templates; the CNN reports 608 seismic frequencies as "periods"; up to 63% of periodic background sources may still be blended (P27 scoping report, citation 1).
- **Used for:** the SMARTS reference (what DR2 is, and why we use DR1); P27: the case for red-clump giants as a quiet, non-rotator block, and the warning that oscillations look like periods.
- **Read:** abstract (2026-12-14 backfill). The P27 session quoted numbers beyond the abstract, but did not record which sections it read.

**Holcomb, R. J., Robertson, P., Hartigan, P., Oelkers, R. J., et al. 2022, ApJ, 936, 138.** "SpinSpotter: An Automated Algorithm for Identifying Stellar Rotation Periods with Autocorrelation Analysis." [doi:10.3847/1538-4357/ac8990](https://doi.org/10.3847/1538-4357/ac8990), arXiv:2206.10629
- **Used:** the original SpinSpotter method that this project rewrites. It finds rotation periods from the ACF, up to one-third of the baseline, and reports ACF diagnostics that set how strict a detection is (abstract). It found periods of 0.4–14 d for 13,504 of ~130,000 TESS 2-min stars in Sectors 1–26.
- **What the rewrite keeps, changes and drops** (from `docs/PROJECT_CONTEXT.md` Sec. 1–2 and `docs/METHODOLOGY_NOTES.md` Sec. 1, 4–6):
  - **Keeps:** the ACF as the core signal, fitting downward-opening parabolae to ACF peaks, and ACF-shape diagnostics as the basis for accepting a period.
  - **Changes:** one parabola fitted to an ACF cutout around an initial guess becomes a joint comb of evenly spaced parabolae, with P and t0 shared by every window (lmfit expressions, robust `soft_l1` loss, RANSAC-style window rejection). The gap-aware ACF uses masked FFTs. Period acceptance uses reliability gates (peak count, positive heights, height S/N, half-lag consistency, factor-of-2 guard), and the XGBoost ranker is to replace them.
  - **Drops:** the need for a good a priori period. A pool of candidates from several cheap methods (ACF peak-spacing histogram, Lomb–Scargle, FFT of the ACF; wavelet and short-period variants opt-in) is fitted uniformly, and fit quality arbitrates. Candidate methods no longer cross-check themselves against the ACF (METHODOLOGY_NOTES Sec. 6.1). When no candidate passes the gates, the fit returns no period rather than a forced answer (decision log in PROJECT_CONTEXT).
  - **New scope:** year-long SMARTS and multi-sector TESS light curves, so periods beyond 14 d, and Roman GBTDS.
- **Used for:** the whole project.
- **Read:** full text (Rae is the first author); abstract re-read in the 2026-12-14 backfill. The keep/change/drop list comes from the project docs, not from a re-read of the paper's method sections.

## Period-finding methods

**Aigrain, S., Llama, J., Ceillier, T., das Chagas, M. L., et al. 2015, MNRAS, 450, 3211.** "Testing the recovery of stellar rotation signals from Kepler light curves using a blind hare-and-hounds exercise." [doi:10.1093/mnras/stv853](https://doi.org/10.1093/mnras/stv853), arXiv:1504.04029
- **Used:** in a blind test with evolving spots and differential rotation, shear is poorly recovered from light curves, and periods come out within 10% for about 70% of stars (T9 table row).
- **Used for:** T9: supports scoring "diffrot" as a success and warns that measuring shear (future F1) will be hard. P34: evolving-spot simulations as context for `romrot_v0`.
- **Used for (P174 stage 1, 2026-12-22):** blind test: shear is poorly recovered, and reported where there is none; in the causes table. Read for this: abstract and the differential rotation section.
- **Read:** abstract (2026-12-14 backfill). The ~70% figure came from the T9 session, which did not record where it read it. Check it before quoting.

**Angus, R., Morton, T., Aigrain, S., Foreman-Mackey, D., et al. 2018, MNRAS, 474, 2094.** "Inferring probabilistic stellar rotation periods using Gaussian processes." [doi:10.1093/mnras/stx2109](https://doi.org/10.1093/mnras/stx2109), arXiv:1706.05459
- **Used:** the period as a hyperparameter of a quasi-periodic GP kernel, with a posterior width (T9 table).
- **Used for:** T9: rejected as a per-star feature because it is far too slow for ~1M stars. P34: background for the quasi-periodic GP light curves in `romrot_v0`.
  - P91 (2026-12-15): precedent for an uninformative period prior that is flat in log P. Sec. 3.2 tests "an uninformed (log-flat) prior between 0.5 d and 100 d" against their ACF-informed prior; the text read gives no justification for the log-flat choice. Our own reason (harmonics are fixed offsets in log P) is in `reports/2026-12-15_p91-period-prior/`.
- **Read:** abstract (2026-12-14 backfill); Sec. 3.2 up to the prior sentence (arXiv HTML v2, 2026-12-15, via a fetch agent). Fig. 5 caption and Table 4 bounds not checked.

**Baluev, R. V. 2008, MNRAS, 385, 1279.** "Assessing the statistical significance of periodogram peaks." [doi:10.1111/j.1365-2966.2008.12689.x](https://doi.org/10.1111/j.1365-2966.2008.12689.x), arXiv:0711.0330
- **Used:** the analytic false-alarm probability for Lomb–Scargle peaks, as astropy implements it (`LombScargle.false_alarm_probability`, default method).
- **Used for:** the ML feature `ls_nearest_peak_fap` (T9; `FEATURE_DOCUMENTATION.txt`). It saturates for year-long light curves.
- **Read:** abstract (2026-12-14 backfill). We rely on astropy's implementation, not on the paper's derivation.

**Breton, S. N., Santos, A. R. G., Bugnet, L., Mathur, S., et al. 2021, A&A, 647, A125.** "ROOSTER: a machine-learning analysis tool for Kepler stellar rotation periods." [doi:10.1051/0004-6361/202039947](https://doi.org/10.1051/0004-6361/202039947), arXiv:2101.10152
- **Used:**
  - The wavelet stage of the Santos/ROOSTER pipeline: Global Wavelet Power Spectrum peaks extracted by iteratively fitting and subtracting Gaussians.
  - G_ACF (ACF height at the period) and H_ACF (mean height above the two flanking minima).
  - ROOSTER's random-forest selection among wavelet, ACF and composite-spectrum periods, as the closest prior art to our ranker.
- **Used for:** `guesses.guess_wavelet` (METHODOLOGY_NOTES Sec. 4.4); the ML features `acf_height_at_P` and the peak-trough depths (T9); `comb_fit.acf_peak_prominence_diagnostics`.
- **Read:** abstract (2026-12-14 backfill). The wavelet and G_ACF details reached the code through the T9 session and earlier work, which did not record which sections were read. Read Sec. 2–3 before the methods section cites it.

**García, R. A., Ceillier, T., Salabert, D., Mathur, S., et al. 2014, A&A, 572, A34.** "Rotation and magnetism of Kepler pulsating solar-like stars. Towards asteroseismically calibrated age-rotation relations." [doi:10.1051/0004-6361/201423888](https://doi.org/10.1051/0004-6361/201423888), arXiv:1403.7155
- **Used:** the combined wavelet (GWPS) and ACF rotation analysis that our wavelet method follows; Gaussian widths of GWPS peaks; S_ph.
- **Used for:** `guesses.guess_wavelet` (METHODOLOGY_NOTES Sec. 4.4); the `*_nearest_peak_width` features (T9).
- **Read:** abstract (2026-12-14 backfill). Methods sections not read.

**Lomb, N. R. 1976, Ap&SS, 39, 447.** "Least-Squares Frequency Analysis of Unequally Spaced Data." [doi:10.1007/BF00648343](https://doi.org/10.1007/BF00648343)
- **Used:** the Lomb–Scargle periodogram, one of the three default candidate methods (`guess_lombscargle`; METHODOLOGY_NOTES Sec. 4.2), computed with astropy.
- **Used for:** the method citation the paper needs. The repo doesn't cite it yet; added in the 2026-12-14 backfill.
- **Read:** not read.

**McQuillan, A., Aigrain, S., & Mazeh, T. 2013, MNRAS, 432, 1203.** "Measuring the rotation period distribution of field M dwarfs with Kepler." [doi:10.1093/mnras/stt536](https://doi.org/10.1093/mnras/stt536), arXiv:1303.6787
- **Used:**
  - Introduces the ACF method for rotation periods and argues that it is robust to phase and amplitude changes and to residual systematics (abstract).
  - The ACF local peak height h_P, and the half-period rule: if the second ACF peak is higher than the first and third, the first is P/2.
  - Spot-modulated light curves are typically non-Gaussian (motivation for the skew and kurtosis features).
- **Used for:** the ACF basis of the whole pipeline; T9 features `acf_odd_even_contrast`, `acf_half_lag_contrast` and the peak-trough depths; `alias_metrics.py`; the T18 half-lag consistency gate.
  - P83 (2026-12-15): the evolving-spot route of the half-lag gate judges only the first two half-lag terms. This sits closer to their rule, which compares the first few ACF peaks; no new reading was done for P83.
- **Read:** abstract (2026-12-14 backfill). The half-period rule and h_P came through the T9 session, which did not record which sections it read. Read Sec. 2–3 before the paper cites them.

**McQuillan, A., Mazeh, T., & Aigrain, S. 2014, ApJS, 211, 24.** "Rotation Periods of 34,030 Kepler Main-sequence Stars: The Full Autocorrelation Sample." [doi:10.1088/0067-0049/211/2/24](https://doi.org/10.1088/0067-0049/211/2/24), arXiv:1402.5694
- **Used:**
  - ACF periods of 0.2–70 d for 34,030 of 133,030 Kepler main-sequence targets below 6500 K (abstract), and the 99,000 non-periodic stars.
  - The full-sample version of the ACF peak-height and half-period logic (with McQuillan et al. 2013).
  - Periods and amplitudes (`Rper`, VizieR table 1) of 195 stars as the independent reference for how much signal PDCSAP removes (P140b, 2026-12-22).
  - Periods and amplitudes versus Teff (P34); 14% of 5800–6000 K dwarfs have a detected period (`datasets/external/README.md`).
- **Used for:**
  - T9 ACF features (as above).
  - P27 `tess_validation_v1`: the Kepler-field rotator block (the long-period truth, including 14 extra stars at 20–71 d in the P27 freeze) and the "no detection" pool, cleaned with Santos et al. 2019, 2021.
  - P34: amplitudes of slow rotators for `romrot_v0`.
- **Used for (P147, 2026-12-22):** known periods and amplitudes of the 195 Kepler rotators, and counts of unused stars for the proposed test sets (P154).
- **Used for (P151, 2026-12-22):** known periods and amplitudes of the 333 Kepler stars among the 570 fresh rotators (SAP and PDCSAP in one ranking).
- **Used for (P164, 2026-12-23):** periods and Rper of 670 stars below 1 d, to see how many real fast rotators a limit on the wave size would mark (Table 1).
- **Read:** abstract (2026-12-14 backfill), plus the VizieR tables (P27).
- **Used for (P96, 2026-12-15):** Table 1 (Teff, Prot, Rper for all 34,030 stars, from VizieR J/ApJS/211/24) compared with the romrot per-type period and amplitude priors; basis for the type-free ranges proposed in P104. Read: the table and its column descriptions.

**Rutkowski, K., & Poleski, R. 2026, arXiv:2611.20300.** "Faster χ² periodogram: Accelerating linear algebra with fast Toeplitz solvers" (Toeplitz-LS). [doi:10.48550/arXiv.2611.20300](https://doi.org/10.48550/arXiv.2611.20300); code at github.com/kkrutkowski/Toeplitz-LS. Not yet in a journal (ADS, 2026-12-14).
- **Used:** a fast exact χ² periodogram. In P50 it reproduced the exact periodogram, showing that our astropy `fast` path is the approximate one. It was not faster at our periodogram sizes (≤ 21k frequencies).
- **Used for:** P50 (Rae, 2026-11-19): evaluated and not adopted (`reports/2026-11-19_toeplitz-ls-eval/`).
- **Read:** full text (arXiv HTML v2) and the code, in P50.

**Scargle, J. D. 1982, ApJ, 263, 835.** "Studies in astronomical time series analysis. II. Statistical aspects of spectral analysis of unevenly spaced data." [doi:10.1086/160554](https://doi.org/10.1086/160554)
- **Used:** with Lomb (1976), the periodogram behind `guess_lombscargle`.
- **Used for:** the method citation the paper needs. Not cited in the repo yet; added in the 2026-12-14 backfill.
- **Read:** not read.

**Stellingwerf, R. F. 1978, ApJ, 224, 953.** "Period determination using phase dispersion minimization." [doi:10.1086/156444](https://doi.org/10.1086/156444)
- **Used:** the PDM statistic θ (pooled within-bin variance over total variance).
- **Used for:** `comb_fit.phase_dispersion_stat`, an independent check computed on the light curve rather than the ACF. It separates P from P/2 in the unequal double-dip case (METHODOLOGY_NOTES Sec. 6.4).
- **Read:** abstract (2026-12-14 backfill). Our θ formula (METHODOLOGY_NOTES) has not been checked against the paper's equations.

**Tan, J., & Basri, G. 2020, AN, 341, 513.** "Double-dipping to refine stellar rotation periods." [doi:10.1002/asna.202013728](https://doi.org/10.1002/asna.202013728), arXiv:2306.02315
- **Used:** dip durations, measured in units of the ACF period, pick the plausible harmonic; about 10% of McQuillan et al. (2014) periods look doubtful, usually twice as long as plausible (abstract).
- **Used for:** T9: motivation for the fold-based odd/even features `fold_half_corr` and `fold_half_corr_at_2P`. The T9 report and `FEATURE_DOCUMENTATION.txt` give only the title and arXiv ID ("authors not verified"); this is the verified reference. It was posted to arXiv in 2023 but published in 2020.
- **Read:** abstract (2026-12-14 backfill).

**Torrence, C., & Compo, G. P. 1998, BAMS, 79, 61.** "A Practical Guide to Wavelet Analysis." [doi:10.1175/1520-0477(1998)079<0061:APGTWA>2.0.CO;2](https://doi.org/10.1175/1520-0477(1998)079%3C0061:APGTWA%3E2.0.CO;2)
- **Used:** the standard reference for the Morlet continuous wavelet transform and the global wavelet spectrum, which our `_cwt_morlet` and `guess_wavelet` compute (ω₀ = 6 by default).
- **Used for:** the method citation the paper needs. Not cited in the repo yet; added in the 2026-12-14 backfill. Whether our normalisation and scale-to-period conversion match theirs has not been checked.
- **Read:** not read.

**VanderPlas, J. T. 2018, ApJS, 236, 16.** "Understanding the Lomb-Scargle Periodogram." [doi:10.3847/1538-4365/aab766](https://doi.org/10.3847/1538-4365/aab766), arXiv:1703.09824
- **Used:** background for the astropy implementation and for our choice of coarse frequency sampling (`samples_per_peak=1`, METHODOLOGY_NOTES Sec. 4.2 and 6.3).
- **Used for:** the method citation the paper needs. Not cited in the repo yet; added in the 2026-12-14 backfill.
- **Used for (P157, 2026-12-22):** periodogram peaks are about 1/T wide for a season of length T, 5-10 samples per peak are usual, and a grid coarser than that can miss peaks (Sec. 7.1, Eq. 44). Supports sampling Roman's long periods 5-10 times finer than `samples_per_peak=1`.
- **Read:** Sec. 7.1 only, through a machine summary of the ar5iv version; the wording was not checked in the paper. The rest not read.

**Zechmeister, M., & Kürster, M. 2009, A&A, 496, 577.** "The generalised Lomb-Scargle periodogram. A new formalism for the floating-mean and Keplerian periodograms." [doi:10.1051/0004-6361:200811296](https://doi.org/10.1051/0004-6361:200811296), arXiv:0901.2573
- **Used:** the floating-mean (generalised) periodogram, which astropy's `LombScargle(normalization="standard")` with a fitted mean computes.
- **Used for:** P50: the Toeplitz-LS paper states the equivalence, which is how P50 matched the two backends.
- **Read:** secondary (via Rutkowski & Poleski 2026).

## ML features and ranking

**Basri, G., Walkowicz, L. M., & Reiners, A. 2013, ApJ, 769, 37.** "Comparison of Kepler Photometric Variability with the Sun on Different Timescales." [doi:10.1088/0004-637X/769/1/37](https://doi.org/10.1088/0004-637X/769/1/37), arXiv:1304.0136
- **Used:** the photometric "range" (R_var) as an activity proxy (abstract; the range itself was defined in earlier Basri et al. papers).
- **Used for:** T9: the ML feature `r_var`, with Reinhold & Gizon (2015). The T9 table cites "Basri+2013" with no journal; this is our identification of it, made in the backfill. Confirm it is the paper meant.
- **Read:** abstract (2026-12-14 backfill).

**Basri, G., & Nguyen, H. T. 2018, ApJ, 863, 190.** "Double Dipping: A New Relation between Stellar Rotation and Starspot Activity." [doi:10.3847/1538-4357/aad3b6](https://doi.org/10.3847/1538-4357/aad3b6), arXiv:1805.04587
- **Used:** light curves switch between one and two dips per rotation; the single/double ratio (SDR) (abstract; the 0.75 P dip-spacing rule is from the T9 table).
- **Used for:** T9: `fold_half_corr` and `fold_half_corr_at_2P`; the double-dip case study for PDM (METHODOLOGY_NOTES Sec. 6.4).
- **Read:** abstract (2026-12-14 backfill).

**Bastien, F. A., Stassun, K. G., Basri, G., & Pepper, J. 2013, Nature, 500, 427.** "An observational correlation between stellar brightness variations and surface gravity." [doi:10.1038/nature12419](https://doi.org/10.1038/nature12419), arXiv:1308.4728
- **Used:** the idea of "flicker", variability on timescales under 8 hours.
- **Used for:** the ML feature `flicker_std`, inspired by flicker but not a reproduction of their 8-hour-binned algorithm (`FEATURE_DOCUMENTATION.txt`).
- **Read:** not read (ADS has no abstract). Citation verified only.

**Breimann, A. A., Matt, S. P., & Naylor, T. 2021, ApJ, 913, 75.** "Statistical Fitting of Evolutionary Models to Rotation Rates of Sun-like Stars." [doi:10.3847/1538-4357/abf0a3](https://doi.org/10.3847/1538-4357/abf0a3), arXiv:2103.13410
- **Used:** nothing. A T9 table row first described it, from an unverified recollection, as a comparison of ACF, LS and GP period detection. Rae identified the paper (2026-10-14), and it turned out to be a fit of gyrochronology models to cluster period–mass data.
- **Used for:** T9; recorded so it is not cited for period-detection methods by mistake.
- **Read:** abstract and arXiv listing (Rae and the T9 session, 2026-10-14).

**Bugnet, L., García, R. A., Davies, G. R., Mathur, S., et al. 2018, A&A, 620, A38.** "FliPer: A global measure of power density to estimate surface gravities of main-sequence solar-like stars and red giants." [doi:10.1051/0004-6361/201833106](https://doi.org/10.1051/0004-6361/201833106), arXiv:1809.05105
- **Used:** FliPer, the integrated power density above several cutoffs minus shot noise, also used as an input to ROOSTER's classifiers.
- **Used for:** the simplified `fliper_band_*` ML features (T9). `FEATURE_DOCUMENTATION.txt` once gave this paper's DOI as 10.3847/1538-4365/ac033f (Santos et al. 2021); fixed 2026-12-15.
- **Read:** abstract (2026-12-14 backfill).

**Ceillier, T., van Saders, J., García, R. A., Metcalfe, T. S., et al. 2016, MNRAS, 456, 119.** "Rotation periods and seismic ages of KOIs – comparison with stars without detected planets from Kepler observations." [doi:10.1093/mnras/stv2622](https://doi.org/10.1093/mnras/stv2622), arXiv:1510.09023
- **Used:** the composite spectrum (the product of the normalised GWPS and the ACF) and its peak height H_CS (T9 table).
- **Used for:** T9: compared with our `combined_method_strength`, which is a mean of per-method powers rather than a product.
- **Read:** abstract (2026-12-14 backfill). The composite-spectrum definition came through T9; the abstract doesn't describe it.

**Ceillier, T., Tayar, J., Mathur, S., Salabert, D., et al. 2017, A&A, 605, A111.** "Surface rotation of Kepler red giant stars." [doi:10.1051/0004-6361/201629884](https://doi.org/10.1051/0004-6361/201629884), arXiv:1707.05989
- **Used:**
  - Rotation measured, with combined ACF and wavelet methods, in 361 of 17,377 oscillating Kepler red giants (2.08%) (abstract).
  - Their list of rotating or polluted giants.
  - The composite-spectrum and G_ACF/H_ACF conventions (with Ceillier et al. 2016).
- **Used for:**
  - P27 `tess_validation_v1`: quiet red-clump stars are Yu et al. 2018 HeB giants that are not on Ceillier's rotating list.
  - `comb_fit.acf_peak_prominence_diagnostics` (METHODOLOGY_NOTES Sec. 6.4) and T9.
- **Read:** abstract (2026-12-14 backfill), plus the VizieR table (P27).

**Lu, Y. L., Angus, R., Agüeros, M. A., Blancato, K., et al. 2020, AJ, 160, 168.** "Astraea: Predicting Long Rotation Periods with 27 Day Light Curves." [doi:10.3847/1538-3881/abada4](https://doi.org/10.3847/1538-3881/abada4), arXiv:2008.03351
- **Used:** a random-forest regression of periods longer than one TESS sector from short-light-curve statistics plus Gaia parameters; ~9% uncertainty up to 150 d on Kepler, ~55% on real TESS (T9 table).
- **Used for:** T9 and T16 (coverage) prior art; D-discussions on flagging possible long periods from single sectors (`docs/TASKS.md`, `TASKS_DISCUSSIONS.md`).
- **Read:** abstract (Rae and T9, verified 2026-10-14 via Crossref and arXiv).

**Lu, Y. L., Curtis, J. L., Angus, R., David, T. J., et al. 2022, AJ, 164, 251.** "Bridging the Gap – The Disappearance of the Intermediate Period Gap for Fully Convective Stars, Uncovered by New ZTF Rotation Periods." [doi:10.3847/1538-3881/ac9bee](https://doi.org/10.3847/1538-3881/ac9bee), arXiv:2210.06604
- **Used:** a ground-based (ZTF) rotation pipeline: 40,553 periods, with light-curve cleaning that cuts scatter by 26% (T9 table).
- **Used for:** T9: prior art for gapped ground-based photometry; no feature taken.
- **Read:** abstract only (T9, 2026-10-14).

**Lundberg, S. M., Erion, G. G., & Lee, S.-I. 2018,** "Consistent Individualized Feature Attribution for Tree Ensembles", arXiv e-prints, arXiv:1802.03888. [doi:10.48550/arXiv.1802.03888](https://doi.org/10.48550/arXiv.1802.03888) (checked on ADS, 2018arXiv180203888L).
- **Used:** TreeSHAP, the exact polynomial-time SHAP values for tree ensembles, and SHAP interaction values (the main effect of a feature on the diagonal, each pairwise interaction split equally between the two off-diagonal entries), as implemented in XGBoost's `pred_contribs` and `pred_interactions`.
- **Used for:** P81: how much the ranker uses the amplitude features (SHAP push between a star's correct row and its P/2 or 2P row). P91 step 2: splitting the period features' SHAP into main effect (a prior) and interactions (context). P145 (2026-12-22): feature importance of the Roman ranker.
- **Read:** abstract on ADS (2026-12-15), and the interaction-value convention as XGBoost documents it; the algorithms were not re-derived.

**Lundberg, S. M., Erion, G., Chen, H., DeGrave, A., et al. 2020, Nature Machine Intelligence, 2, 56.** "From local explanations to global understanding with explainable AI for trees." [doi:10.1038/s42256-019-0138-9](https://doi.org/10.1038/s42256-019-0138-9) (checked on Crossref; 10 authors; not found in ADS).
- **Used:** the published version of TreeSHAP and of SHAP interaction values (as above).
- **Used for:** P81, P91 (as above). Cite this one with the 2018 preprint.
- **Read:** Crossref metadata only (title, authors, volume; 2026-12-15). Read before citing it for anything beyond "TreeSHAP".

**Mathur, S., García, R. A., Ballot, J., Ceillier, T., et al. 2014, A&A, 562, A124.** "Magnetic activity of F stars observed by Kepler." [doi:10.1051/0004-6361/201322707](https://doi.org/10.1051/0004-6361/201322707), arXiv:1312.6997
- **Used:** the photometric activity index ⟨S_ph⟩: the mean of standard deviations over subseries five times the rotation period long (abstract).
- **Used for:** the ML feature `s_ph`, which uses 1·P segments rather than 5·P (T9; `docs/TASKS.md` proposes adding `s_ph_5P`). Santos et al. use S_ph as a ROOSTER feature.
- **Read:** abstract (2026-12-14 backfill). See also Mathur, Salabert et al. 2014 (JSWSC), which tests the same index on the Sun.

**Mathur, S., Salabert, D., García, R. A., & Ceillier, T. 2014, JSWSC, 4, A15.** "Photometric magnetic-activity metrics tested with the Sun: application to Kepler M dwarfs." [doi:10.1051/swsc/2014011](https://doi.org/10.1051/swsc/2014011), arXiv:1404.3076
- **Used:** S_ph defined as the mean standard deviation over subseries whose length is set by the rotation period, and tested on the Sun (abstract).
- **Used for:** not cited in the repo. Added in the 2026-12-14 backfill because it is the paper that introduces S_ph; cite it with A&A 562, A124 for `s_ph`.
- **Read:** abstract (2026-12-14 backfill).

**von Neumann, J., Kent, R. H., Bellinson, H. R., & Hart, B. I. 1941, Ann. Math. Stat., 12, 153.** "The Mean Square Successive Difference." [doi:10.1214/aoms/1177731746](https://doi.org/10.1214/aoms/1177731746)
- **Used:** the ratio of the mean square successive difference to the variance (von Neumann's η).
- **Used for:** the ML feature `von_neumann_eta` (`FEATURE_DOCUMENTATION.txt`, which cites "von Neumann (1941)"; the four-author paper above is the 1941 one on ADS).
- **Read:** not read. Citation verified only.

**Reinhold, T., Reiners, A., & Basri, G. 2013, A&A, 560, A4.** "Rotation and differential rotation of active Kepler stars." [doi:10.1051/0004-6361/201321970](https://doi.org/10.1051/0004-6361/201321970), arXiv:1308.1508
- **Used:** two close LS peaks after pre-whitening as a measure of differential rotation (T9 table).
- **Used for:** T9: a proposed future feature (F1) to flag diffrot stars; not implemented.
- **Used for (P174 stage 1, 2026-12-22):** 24,124 active stars with a period, 18,616 with a second one in the VizieR table; rates and period ratios. Read for this: method and results sections; the VizieR table.
- **Read:** not read (T9 cited it from the literature; no abstract read in the backfill).

**Reinhold, T., & Gizon, L. 2015, A&A, 583, A65.** "Rotation, differential rotation, and gyrochronology of active Kepler stars." [doi:10.1051/0004-6361/201526216](https://doi.org/10.1051/0004-6361/201526216), arXiv:1507.07757
- **Used:** R_var, the range between the 5th and 95th flux percentiles, computed per Kepler quarter and averaged, and used as a variability pre-filter.
- **Used for:** the ML feature `r_var` (per-segment-then-average option). `FEATURE_DOCUMENTATION.txt` once gave arXiv:1410.8048 (Silva et al. 2014, ApJ 796, 69); fixed 2026-12-15.
- **Read:** abstract (2026-12-14 backfill). The per-quarter treatment came from earlier work, which didn't record the section.

**Santos, A. R. G., García, R. A., Mathur, S., Bugnet, L., et al. 2019, ApJS, 244, 21.** "Surface Rotation and Photometric Activity for Kepler Targets. I. M and K Main-sequence Stars." [doi:10.3847/1538-4365/ab3b56](https://doi.org/10.3847/1538-4365/ab3b56), arXiv:1908.05222
- **Used:** periods for 26,521 Kepler M and K dwarfs from combined wavelet and ACF analysis, with S_ph (abstract); the ROOSTER G_ACF/H_ACF conventions.
- **Used for (P140b, 2026-12-22):** second source for the periods of the Kepler stars in the PDC-loss test, and the `Fl1` column (possible close binary or pulsator) of VizieR table 3.
- **Used for:** T9 features (G_ACF, S_ph); P27: removing stars with a Santos period from McQuillan's non-periodic pool (with Santos et al. 2021, 3,158 of 61,793 removed).
- **Used for (P147, 2026-12-22):** the 10% period agreement and the binary / pulsator flag when counting unused Kepler rotators (P154).
- **Used for (P151, 2026-12-22):** second source for the known periods of the fresh Kepler rotators (agreement within 10%).
- **Used for (P174 stage 1, 2026-12-22):** 270 stars with several signals (Table 5) against 15,910 with periods; rates and period ratios. VizieR labels the columns of that table wrongly: `Sph1` holds the second period. Read for this: the sections on polluted and multiple signals; Table 5 from VizieR.
- **Used for (P164, 2026-12-23):** the same flags for the cooler stars.
- **Read:** abstract (2026-12-14 backfill), plus the VizieR table (P27).

**Santos, A. R. G., Breton, S. N., Mathur, S., & García, R. A. 2021, ApJS, 255, 17.** "Surface Rotation and Photometric Activity for Kepler Targets. II. G and F Main-sequence Stars and Cool Subgiant Stars." [doi:10.3847/1538-4365/ac033f](https://doi.org/10.3847/1538-4365/ac033f), arXiv:2107.02217
- **Used:** Kepler F and G rotation periods and photometric activity.
- **Used for (P140b, 2026-12-22):** as Santos et al. 2019, with `flag1` of VizieR table 1.
- **Used for:** P27: cleaning the non-periodic pool (as above); P34: amplitudes of slow F/G rotators for `romrot_v0`.
- **Used for (P147, 2026-12-22):** as Santos et al. 2019, for the hotter stars (P154 counts).
- **Used for (P151, 2026-12-22):** as Santos et al. 2019, for the hotter stars.
- **Used for (P174 stage 1, 2026-12-22):** Table 2 flags: 727 stars with multiple signals and 1,947 polluted; no periods given. Read for this: the section on flags; Table 2 from VizieR.
- **Used for (P164, 2026-12-23):** flags for possible binaries and pulsators among Kepler stars below 1 d.
- **Used for (P180, 2026-12-23):** VizieR table, with Santos et al. 2019 and McQuillan et al. 2014: counts of real rotators at 0.1-1 d in the Kepler field, for the test sample of P181, whose periods and variation (`Sph`) come from these tables.
- **Read:** not read beyond the VizieR table (P27). Citation verified only.

**Wilson, E. B. 1927, J. Am. Stat. Assoc., 22, 209.** "Probable Inference, the Law of Succession, and Statistical Inference." [doi:10.1080/01621459.1927.10502953](https://doi.org/10.1080/01621459.1927.10502953) (checked on Crossref).
- **Used:** the score interval for a proportion.
- **Used for (P151, 2026-12-22):** 95% intervals on the share of right periods for each SAP / PDCSAP flag.
- **Read:** not read; the formula is the standard one and the citation was verified only.

## Software

**Astropy Collaboration, Price-Whelan, A. M., Lim, P. L., Earl, N., et al. 2022, ApJ, 935, 167.** "The Astropy Project: Sustaining and Growing a Community-oriented Open-source Project and the Latest Major Release (v5.0) of the Core Package." [doi:10.3847/1538-4357/ac7c74](https://doi.org/10.3847/1538-4357/ac7c74), arXiv:2206.14220. We use astropy 7.1.0.
- **Used:** `LombScargle` (periodogram and Baluev FAP), FITS I/O, tables, coordinates.
- **Used for:** `guess_lombscargle`, loaders for SMARTS and TESS FITS, the validation-set tools. Also cite the earlier Astropy papers (2013, 2018) when the paper is written; not verified here.
- **Used for (P102):** `LombScargle` (S/N spectra, persistent periodicity) and `BoxLeastSquares` (box-dip search) in `claude_files/noise_pool.py`; coordinates for the sky strata.
- **Read:** documentation.

**Burke, C. J., Levine, A., Fausnaugh, M., Vanderspek, R., et al. 2020,** "TESS-Point: High precision TESS pointing tool", Astrophysics Source Code Library, ascl:2003.001.
- **Used:** which TESS sectors observe each star, and the definition of observing cycles (tess-point 0.9.2).
- **Used for:** T16a: the coverage library (`datasets/coverage/`, built from a 8,156-star table whose sectors were computed with tess-point).
- **Read:** documentation (via `datasets/coverage/README.md`).

**Chen, T., & Guestrin, C. 2016,** "XGBoost: A Scalable Tree Boosting System", in Proc. 22nd ACM SIGKDD International Conference on Knowledge Discovery and Data Mining, 785–794. [doi:10.1145/2939672.2939785](https://doi.org/10.1145/2939672.2939785), arXiv:1603.02754 (checked on Crossref and ADS). We use xgboost 3.4.1.
- **Used:** gradient-boosted learning to rank (`rank:ndcg`, one query per star).
- **Used for:** the candidate ranker (T11 v0, ranker v1, P62, P64; `claude_files/ranking_model.py`, `tools/train_ranker.py`); the preliminary Roman ranker (P145, 2026-12-22; `tools/roman_ranker/`).
- **Used for (P151, 2026-12-22):** the two-flux ranker and its decline model (`tools/own_ranker/two_flux.py`).
- **Read:** documentation. The paper is not read.

**Claytor, Z. R., Lucas, M., & Llama, J. 2021, butterpy** (Zenodo, v0.1.0). [doi:10.5281/zenodo.4722052](https://doi.org/10.5281/zenodo.4722052). We use v1.1.0 (GitHub tag).
- **Used:**
  - Spot emergence (`Surface.emerge_regions`: Schrijver & Harvey 1994 rates, emergence probability per latitude strip and per day).
  - The light-curve formula (`calc_i`).
  - `alpha_med`, documented as spot area × contrast (`evolve_spots` docstring).
- **Used for:** P77 simulator (`claude_files/spot_sim.py`). We set spot counts directly by stretching butterpy's clock (P77, 2026-12-14). Its quirks are listed in `reports/2026-12-14_noise-free-experiment-plan/`.
- **Used for:** P34 `romrot_v1` (2026-12-14): every star's spots (through `spot_sim.butterpy_spots`, no butterfly, a constant number of spots present).
- **Used for:** P85 (2026-12-15): the noise-free stars of the decay-time → τ_ACF mapping and `romrot_v1b`. Its emergence slows sharply beyond a few thousand spots per call, so the mapping cuts long runs into independent segments of ≤ 3,000 spots.
- **Read:** source code of v1.1.0.
- **Also has band-dependent light curves** (`Surface.filter_flux`, with `tsurf` and `tspot`): each band's flux is a blackbody mix of photosphere and spot, with no limb darkening, using Roman effective-area curves (`photometry/core.py`, `Roman_effarea_v8_median_20240301.csv`). That data file is missing from our install. Noted for P82, the Roman multi-band idea.

**Foreman-Mackey, D., Agol, E., Ambikasaran, S., & Angus, R. 2017, AJ, 154, 220.** "Fast and Scalable Gaussian Process Modeling with Applications to Astronomical Time Series." [doi:10.3847/1538-3881/aa9332](https://doi.org/10.3847/1538-3881/aa9332), arXiv:1703.09710
- **Used:** celerite, the O(N) Gaussian process method behind celerite2.
- **Used for:** P34 `romrot_v0`: every Roman rotator's spot signal is a draw from celerite2's `RotationTerm` (v0.3.2, pinned).
- **Read:** not read. We checked our kernel against celerite2's own code (to 1e-8, `tests/test_make_roman_rotators.py`). Read it before the paper cites it.

**Foreman-Mackey, D. 2018, RNAAS, 2, 31.** "Scalable Backpropagation for Gaussian Processes using Celerite." [doi:10.3847/2515-5172/aaaf6c](https://doi.org/10.3847/2515-5172/aaaf6c), arXiv:1801.10156
- **Used:** the celerite2 software citation that its documentation asks for.
- **Used for:** P34, as above.
- **Read:** not read.

**Ginsburg, A., Sipőcz, B. M., Brasseur, C. E., Cowperthwaite, P. S., et al. 2019, AJ, 157, 98.** "astroquery: An Astronomical Web-querying Package in Python." [doi:10.3847/1538-3881/aafc33](https://doi.org/10.3847/1538-3881/aafc33), arXiv:1901.04520. We use astroquery 0.4.11.
- **Used:** MAST and VizieR queries.
- **Used for:** P27 validation-set downloads (Rae OK, 2026-11-12); T20 noise-source catalogue lookups (`tools/audit/tic_lookup.py`).
- **Used for (P102):** MAST observation queries for TESS-SPOC and QLP products of ~55k parent stars and the pilot download (`tools/quiet_stars/products.py`, `pilot.py`).

- **Used for (P107 phase 1, 2026-12-17):** all MAST queries and downloads of the P107 census, light curves and TESScut cutouts; its docs give the TESScut limit of 10 simultaneous requests.
- **Read:** documentation.

**Harris, C. R., Millman, K. J., van der Walt, S. J., Gommers, R., et al. 2020, Nature, 585, 357.** "Array programming with NumPy." [doi:10.1038/s41586-020-2649-2](https://doi.org/10.1038/s41586-020-2649-2), arXiv:2006.10256. We use numpy 1.26.4 (OpenBLAS build, T14).
- **Used:** everywhere, including the FFT-based gap-aware ACF.
- **Used for:** the whole pipeline. T14: the OpenBLAS build makes the comb fit bit-reproducible (`environment.yml`).
- **Read:** documentation.

**Hunter, J. D. 2007, CSE, 9, 90.** "Matplotlib: A 2D Graphics Environment." [doi:10.1109/MCSE.2007.55](https://doi.org/10.1109/MCSE.2007.55). We use matplotlib 3.10.3.
- **Used for:** every figure in the reports.
- **Read:** documentation.

**McKinney, W. 2010,** "Data Structures for Statistical Computing in Python", in Proc. 9th Python in Science Conference, 56–61 (pages not checked). [doi:10.25080/Majora-92bf1922-00a](https://doi.org/10.25080/Majora-92bf1922-00a). We use pandas 2.3.1.
- **Used for:** manifests, feature tables and scorecard outputs.
- **Read:** documentation.

**Morris, B. M. 2020, JOSS, 5, 2103.** "fleck: Fast approximate light curves for starspot rotational modulation." [doi:10.21105/joss.02103](https://doi.org/10.21105/joss.02103)
- **Used:** an independent spotted-star light-curve code with quadratic limb darkening.
- **Used for:** P77: `spot_flux` matches fleck to <1e-9. fleck takes one spot contrast and one set of limb-darkening coefficients per call, so bands mean one call per band (P82). Like butterpy, it places spots by their centres and ignores overlap (`core.py`, `light_curve`). Limb darkening (0.4, 0.2) enlarges the signal by 14% (`reports/2026-12-14_noise-free-experiment-plan/fleck_check.py`).
- **Read:** package code and documentation.

**Newville, M., Stensitzki, T., Allen, D. B., & Ingargiola, A. 2014,** "LMFIT: Non-Linear Least-Square Minimization and Curve-Fitting for Python", Zenodo. [doi:10.5281/zenodo.11813](https://doi.org/10.5281/zenodo.11813). We use lmfit 1.3.4.
- **Used:** parameter expressions that tie every comb window's centre to the shared P and t0, and the `least_squares` backend with `soft_l1` loss.
- **Used for:** the joint comb fit (`comb_fit._fit_single_candidate`; METHODOLOGY_NOTES Sec. 5.2). Zenodo also has later concept records (doi:10.5281/zenodo.598352); cite the version used.
- **Read:** documentation.

**Ochsenbein, F., Bauer, P., & Marcout, J. 2000, A&AS, 143, 23.** "The VizieR database of astronomical catalogues." [doi:10.1051/aas:2000169](https://doi.org/10.1051/aas:2000169), arXiv:astro-ph/0002122
- **Used:** VizieR as the source of every catalogue table in P27 (clusters, Kepler, Gaia DR3 variability) and T20.
- **Used for:** P27, T20. The usual acknowledgement for VizieR use.
- **Used for (P103):** Gaia DR3 variability tables (`I/358/*`, CfA mirror) and the Prša+2022 EB table, to choose probe stars and to measure the EB mix.
- **Read:** not read.

**Pedregosa, F., Varoquaux, G., Gramfort, A., Michel, V., et al. 2011, JMLR, 12, 2825.** "Scikit-learn: Machine Learning in Python." arXiv:1201.0490. We use scikit-learn 1.9.1.
- **Used:** grouped cross-validation splits and metrics around the XGBoost ranker.
- **Used for:** `claude_files/ranking_model.py` (T11 on); `tools/audit/detectability_analysis.py` (T26).
- **Read:** documentation.

**Virtanen, P., Gommers, R., Oliphant, T. E., Haberland, M., et al. 2020, Nature Methods, 17, 261.** "SciPy 1.0: fundamental algorithms for scientific computing in Python." [doi:10.1038/s41592-019-0686-2](https://doi.org/10.1038/s41592-019-0686-2), arXiv:1907.10121. We use scipy 1.16.0 (OpenBLAS wheel).
- **Used:** `signal.find_peaks` for ACF peaks, `optimize.least_squares` under lmfit, FFTs.
- **Used for:** the pipeline throughout; T14 reproducibility. `scipy.signal.cwt` was removed in recent versions, which is why `guesses._cwt_morlet` exists.
- **Used for:** P85 (2026-12-15): `optimize.curve_fit` for the Giles Eq. 2 ACF fit and `optimize.brentq` to invert the τ_ACF mapping per star (`tools/make_romrot_v1b.py`).
- **Read:** documentation.

## TESS mission, coverage and light-curve products

**Bouma, L. G., Curtis, J. L., Hartman, J. D., Winn, J. N., & Bakos, G. Á. 2021, AJ, 162, 197.** "Rotation and Lithium Confirmation of a 500 pc Halo for the Open Cluster NGC 2516." [doi:10.3847/1538-3881/ac18cd](https://doi.org/10.3847/1538-3881/ac18cd), arXiv:2107.08050
- **Used:** TESS (CDIPS) rotation periods in NGC 2516, as an independent check of the ground-based ones (agreement within 10% required).
- **Used for:** P112: choosing the pilot's 10 rotators.
- **Read:** abstract and the VizieR table (J/AJ/162/197).

**Bouma, L. G., Hartman, J. D., Bhatti, W., Winn, J. N., et al. 2019, ApJS, 245, 13.** "Cluster Difference Imaging Photometric Survey. I. Light Curves of Stars in Open Clusters from TESS Sectors 6 and 7." [doi:10.3847/1538-4365/ab4a7e](https://doi.org/10.3847/1538-4365/ab4a7e), arXiv:1910.01133
- **Used:** CDIPS image-subtraction light curves (raw, PCA- and TFA-detrended), for G_RP < 16 cluster and young stars only (P27 scoping table).
- **Used for:** P27: compared as a light-curve source for the validation set; not chosen.
- **Used for (P107 phase 1, 2026-12-17):** CDIPS coverage of the TARS population from MAST records (`provenance_name='CDIPS'`); dropped as a catalog input (clusters only).
- **Used for (P112, 2026-12-21):** the published light curves as a comparison in the light-curve pilot. Its pipeline (github.com/waqasbhatti/cdips-pipeline) is not run:
  whole-CCD image subtraction, tested only on Linux.
- **Used for (P112 preparation, 2026-12-21):** the raw (IRM1) and PCA-corrected magnitudes for the pilot's 10 cluster rotators; both are scaled to a reference per sector, so sector levels are not kept (checked on downloaded files).
- **Read:** not recorded (P27 scoping); the pipeline's README, sections 0-1.5 (2026-12-21).

**Bell, K. J., & Higgins, M. E. 2022,** "TESS_PRF: Display the TESS pixel response function", Astrophysics Source Code Library, ascl:2207.008 (checked on ADS, 2022ascl.soft07008B).
- **Used:** where the official TESS pixel response functions live (MAST, separate sets from sectors 1 and 4), and that they are sampled 9 times per pixel by camera, CCD and position.
- **Used for (P126, 2026-12-22):** an independent check of our PRF reader (`pixel_injection.TessPRF`): same images to 0.1% of the star's light at 60 random places. The models themselves come from MAST (SPOC, `prf_fitsfiles`, version UPDATED_2.0 for sector 4 on; the two `00README.txt` files read in full).
- **Read:** the ADS record and the source code of version 0.1.3.

**Brasseur, C. E., Phillip, C., Fleming, S. W., Mullally, S. E., & White, R. L. 2019,** "Astrocut: Tools for creating cutouts of TESS images", Astrophysics Source Code Library, ascl:1905.007 (checked on ADS, 2019ascl.soft05007B).
- **Used:** the MAST TESScut service built on astrocut: 50x50 FFI cutouts, limits of 10,000 pixels per cutout and 5 requests per second (MAST TESScut docs, read via a web read).
- **Used for:** P107 phase 1 (2026-12-17): the cutout download benchmark (7.5 / 13.4 / 27 s and 61 / 197 / 541 MB per 30-min / 10-min / 200-s sector) and the extrapolation of our own reductions.
- **Read:** the ASCL record and the TESScut documentation pages, not a paper.

**Caldwell, D. A., Tenenbaum, P., Twicken, J. D., Jenkins, J. M., et al. 2020, RNAAS, 4, 201.** "TESS Science Processing Operations Center FFI Target List Products." [doi:10.3847/2515-5172/abc9b3](https://doi.org/10.3847/2515-5172/abc9b3), arXiv:2011.05495
- **Used:** TESS-SPOC FFI light curves. PDCSAP removes or distorts signals longer than ~10–13 d, so we use `SAP_FLUX`.
- **Used for:** P27 `tess_validation_v1` light curves (`claude_files/tess_lc.py`).
- **Used for (P102):** quiet-star candidates' SPOC FFI light curves (`SAP_FLUX` and `PDCSAP_FLUX`; S1-S86 at MAST on 2026-12-16).
- **Used for (P113, 2026-12-21):** the SPOC-only quiet-star list: classes from `PDCSAP_FLUX`, with `SAP_FLUX` recorded, on every SPOC FFI sector of 3,263 stars.
- **Used for (P151, 2026-12-22):** SAP and PDCSAP of the 570 fresh rotators, all candidates measured in both.

- **Used for (P138, 2026-12-22):** SAP, PDCSAP, background and QUALITY of the 2,808 pool stars (16,634 star-sectors) in the eclipse recheck.

- **Used for (P107 phase 1, 2026-12-17):** TESS-SPOC coverage of the TARS population (23% of targets, 27% of catalog stars at >= 1 sector), file layout and sizes; the SPOC QUALITY bits matched against TARS cadences.
- **Used for (P140b, 2026-12-22):** SAP and PDCSAP of 195 Kepler rotators; PDCSAP keeps 0.27 of the signal at 12-16 d and 0.22 at 16-24 d (our measurement).
- **Used for (P99 SPOC design, 2026-12-22):** the target list includes all 2-minute targets, at most 10,000 per CCD, and trend vectors made from the full-frame targets are delivered (abstract); the MAST page (archive.stsci.edu/hlsp/tess-spoc, read by a web read) adds the limits H <= 10, within 100 pc, or Tmag <= 13.5.
- **Used for (P112 preparation, 2026-12-21):** `SAP_FLUX` corrected with the headers' CROWDSAP and FLFRCSAP is our source of levels between sectors (`tess_lc.load_tess_star(keep_levels=True)`); checked on files, not taken from this paper.
- **Read:** not recorded (P27 scoping).

**Fausnaugh, M. M., Vallely, P. J., Kochanek, C. S., Shappee, B. J., et al. 2021, ApJ, 908, 51.** "Early-time Light Curves of Type Ia Supernovae Observed with TESS." [doi:10.3847/1538-4357/abcd42](https://doi.org/10.3847/1538-4357/abcd42), arXiv:1904.02171
- **Used:** the TESS zero point, 20.44 ± 0.05 mag for 1 e-/s, averaged over the four cameras and measured in commissioning from bright isolated stars. They cite the TESS Instrument Handbook (Vanderspek et al. 2018), which we have not read.
- **Used for (P131, 2026-12-22):** judging our measured excess of 9% over 15,000 e-/s at Tmag 10.
- **Read:** Sect. 3, the paragraph on converting flux to magnitudes (via a web read of the arXiv version on ar5iv; citation checked on ADS). Read the handbook before the paper cites this.

**HEASARC, "TESS Telescope Information"** (NASA web page, https://heasarc.gsfc.nasa.gov/docs/tess/telescope_information.html, read 2026-12-22).
- **Used:** 15,000 e-/s for a star of Tmag 10; central pixel expected to saturate at I_C = 7.5 mag ("Instrument Performance"). No aperture stated.
- **Used for (P131, 2026-12-22):** the official value our brightness measurement is compared with. **Read:** that section.

**Feinstein, A. D., Montet, B. T., Foreman-Mackey, D., Bedell, M. E., et al. 2019, PASP, 131, 094502.** "eleanor: An Open-source Tool for Extracting Light Curves from the TESS Full-frame Images." [doi:10.1088/1538-3873/ab291c](https://doi.org/10.1088/1538-3873/ab291c), arXiv:1903.09152
- **Used for:** P27: compared as a light-curve source; not chosen.
- **Read:** not recorded (P27 scoping).

**Han, T., & Brandt, T. D. 2023, AJ, 165, 71.** "TESS-Gaia Light Curve: A PSF-based TESS FFI Light-curve Product." [doi:10.3847/1538-3881/acaaa7](https://doi.org/10.3847/1538-3881/acaaa7), arXiv:2301.03704
- **Used:** TGLC's `cal_*` fluxes are detrended with a 1-day biweight window, which erases rotation.
- **Used for:** P27: `tess_lc.load_tess_star` refuses TGLC `cal_*` columns.
- **Used for (P107 phase 1, 2026-12-17):** the ePSF cost, about 0.4 s per cutout and about 350 CPU-h per primary-mission sector (Sec. III.4, via a web read of the arXiv HTML), scaled to a full local TGLC run (~169k CPU-h); the 150x150 cutout grid (Sec. III, summary only); TGLC HLSP coverage (S1-11 in MAST records). Read: Sec. III.4 quoted; Sec. IV onward only as a summary.
- **Used for (P109, 2026-12-21):** the `tglc` 0.8.1 package, timed on 50x50 cutouts; `aperture_flux` and `psf_flux` (not detrended) compared on one star. Source code read.
- **Used for (P112 preparation, 2026-12-21):** TGLC shifts each sector's median to the catalogue Tmag; confirmed on published files, whose sector levels cannot be recovered. Files from tglc >= 0.8 keep the raw flux.
- **Used for (P112 pilot, 2026-12-22):** the package run on three crowded rotators and compared with `unpopular`; recommended to stop there.
- **Used for (P126, 2026-12-22):** 15 effective PSFs the package had fitted to our cutouts, as measured TESS star images for signal injection. Grid layout and interpolation from `effective_psf.py` (0.8.1), source code read.
- **Read:** not recorded (P27 scoping; checked against the paper or product documentation).

**Handberg, R., Lund, M. N., White, T. R., Hall, O. J., et al. 2021, AJ, 162, 170.** "TESS Data for Asteroseismology: Photometry." [doi:10.3847/1538-3881/ac09f1](https://doi.org/10.3847/1538-3881/ac09f1), arXiv:2106.08341
- **Used:** TASOC photometry, which Claytor et al. (2024) used for their quiescent noise templates.
- **Used for:** P27 scoping (light-curve products; the provenance of Zach Claytor's TIC list).
- **Used for (P107 phase 1, 2026-12-17):** TASOC coverage of the TARS population from MAST records (9 sectors within S1-26); dropped as a catalog input.
- **Read:** not read. Citation verified only.

**Hartman, J. D., Bakos, G. Á., Bouma, L. G., Csubry, Z., et al. 2025, PASP, 137, 024501.** "The T16 Project: Image Subtraction Light Curves from TESS Cycle 1 Full-frame Images for Stars with T < 16." [doi:10.1088/1538-3873/adad42](https://doi.org/10.1088/1538-3873/adad42), arXiv:2502.13792 (checked on ADS).
- **Used:** the T16 HLSP (MAST provenance `T16`), image-subtraction light curves for T < 16 from Cycle 1 (title).
- **Used for:** P107 phase 1 (2026-12-17): T16 coverage of the TARS population (S1-10 in MAST records); dropped as a catalog input.
- **Read:** title and ADS record only.

**Hattori, S., Foreman-Mackey, D., Hogg, D. W., Montet, B. T., et al. 2022, AJ, 163, 284.** "The unpopular Package: A Data-driven Approach to Detrending TESS Full-frame Image Light Curves." [doi:10.3847/1538-3881/ac625a](https://doi.org/10.3847/1538-3881/ac625a), arXiv:2106.15063
- **Used for:** P27: a causal pixel model that can keep long signals, considered as a light-curve source; not chosen.
- **Used for (P107 phase 1, 2026-12-17):** `unpopular` is TARS's extraction; our numpy CPM proxy reimplements the TARS settings (from the TARS HLSP readme, not from this paper) to time the reduction. Still not read.
- **Used for (P109, 2026-12-21):** the package itself (github.com/soichiro-hattori/unpopular @ `5653498`), timed and compared with TARS, SPOC, QLP and TGLC on one star. Source code read; paper still not read.
- **Used for (P124, 2026-12-22):** the tuned settings tested on evolving spots with our fast solver of the package's regression. Paper still not read.
- **Used for (P112 preparation, 2026-12-21):** the package itself, run on one public cutout with injected slow signals, with and without its polynomial term.
- **Used for (P112 pilot, 2026-12-22):** three settings run on 40 stars with injected 15-120 d signals; the polynomial term protects 30 d and longer but fails at 15 d (`reports/2026-12-21_p112-lc-pilot-results/`).
- **Used for (P126, 2026-12-22):** the first adapter of the reusable pixel-injection module; the way the package opens a cutout (`cutout_data.py`) read in the source to serve pixels from memory.
- **Used for (P122, 2026-12-22):** the settings tuned for 7-30 d signals; the ridge fit and its per-block hold-out were read from the package source (`model.py`, `cpm_model.py`, `poly_model.py`).
- **Read:** paper not read; the package's source code, as installed (2026-12-21).

**Huang, C. X., Vanderburg, A., Pál, A., Sha, L., et al. 2020, RNAAS, 4, 204.** "Photometry of 10 Million Stars from the First Two Years of TESS Full Frame Images: Part I." [doi:10.3847/2515-5172/abca2e](https://doi.org/10.3847/2515-5172/abca2e), arXiv:2011.06459
- **Used:** QLP light curves. `KSPSAP_FLUX` is spline-detrended for transit searches and removes rotation beyond ~1 d; raw `SAP_FLUX` is kept.
- **Used for:** P27 `tess_validation_v1` light curves; `tess_lc` refuses `KSPSAP_FLUX`. P64/P90: orbit-locked systematics on QLP-only stars.
- **Used for (P102):** quiet-star candidates' QLP `SAP_FLUX` (S1-S104 at MAST on 2026-12-16); QLP covers 99.9% of the candidates.

- **Used for (P107 phase 1, 2026-12-17):** QLP coverage of the TARS population (50% of targets, 62% of catalog stars); newer QLP files carry `DET_FLUX` instead of `KSPSAP_FLUX`.
- **Read:** not recorded (P27 scoping).

**Jenkins, J. M., Twicken, J. D., McCauliff, S., Campbell, J., et al. 2016,** "The TESS science processing operations center", Proc. SPIE 9913, Software and Cyberinfrastructure for Astronomy IV, 99133E. [doi:10.1117/12.2233418](https://doi.org/10.1117/12.2233418) (checked on ADS).
- **Used:** the SPOC pipeline reference for the 2-min/20-s target light curves (MAST provenance `SPOC`) and the SPOC calibrated FFIs that TESS-SPOC, TESScut and TARS start from.
- **Used for:** P107 phase 1 (2026-12-17): SPOC 2-min coverage of the TARS population (5% of targets).
- **Read:** ADS record only.

**Kunimoto, M., Huang, C., Tey, E., Fong, W., et al. 2021, RNAAS, 5, 234.** "Quick-look Pipeline Lightcurves for 9.1 Million Stars Observed over the First Year of the TESS Extended Mission." [doi:10.3847/2515-5172/ac2ef0](https://doi.org/10.3847/2515-5172/ac2ef0), arXiv:2110.05542
- **Used for:** as Huang et al. 2020 (QLP, extended mission).
- **Used for (P107 phase 1, 2026-12-17):** as Huang et al. 2020 (QLP coverage, P107 census).
- **Read:** not recorded (P27 scoping).

**Paegert, M., Stassun, K. G., Collins, K. A., Pepper, J., et al. 2021, arXiv:2108.04778.** "TESS Input Catalog versions 8.1 and 8.2: Phantoms in the 8.0 Catalog and How to Handle Them." [doi:10.48550/arXiv.2108.04778](https://doi.org/10.48550/arXiv.2108.04778)
- **Used:** TIC v8.2, the version of every TIC lookup (Teff, Tmag, `contratio`, `lumclass`).
- **Used for:** T20 noise-source audit; P27 cuts (Tmag ≤ 14, `contratio` < 0.2) and the check of Zach Claytor's list.
- **Used for (P102):** the parent sample: TIC v8.2 cones (CfA VizieR mirror of IV/39/tic82), Tmag 8-15, `objType`, `Disp` (duplicates/artifacts/splits removed), `Rcont` (contamination ratio > 0.2 flagged), `LClass` (giants flagged until 2026-12-21, then dropped).
- **Read:** not read. Citation verified only.

**Powell, B. P., Kruse, E., Montet, B. T., Feinstein, A. D., et al. 2022, RNAAS, 6, 111.** "The NASA GSFC TESS Full Frame Image Light Curve Data Set." [doi:10.3847/2515-5172/ac74c4](https://doi.org/10.3847/2515-5172/ac74c4)
- **Used for:** P27: GSFC-eleanor-lite, compared as a light-curve source; not chosen.
- **Used for (P107 phase 1, 2026-12-17):** GSFC-eleanor-lite coverage (S1-13 in MAST records) and columns (`RAW_FLUX`, `CORR_FLUX`, `PCA_FLUX`); dropped as a catalog input.
- **Read:** not recorded (P27 scoping).

**Ricker, G. R., Winn, J. N., Vanderspek, R., Latham, D. W., et al. 2015, JATIS, 1, 014003.** "Transiting Exoplanet Survey Satellite (TESS)." [doi:10.1117/1.JATIS.1.1.014003](https://doi.org/10.1117/1.JATIS.1.1.014003), arXiv:1406.0151
- **Used:** the TESS mission reference.
- **Used for:** the paper's mission citation. Not cited in the repo; added in the 2026-12-14 backfill.
- **Used for (P112 preparation, 2026-12-21):** the central pixel saturates near I_C = 7.5 in a 2-s exposure, a cross-check of the saturation limit from Sullivan et al. (2015).
- **Read:** the passage on saturation just before Sec. 8.2 (arXiv HTML v3) only.

**Rodel, T., Bayliss, D., Gill, S., & Hawthorn, F. 2024, MNRAS, 529, 715.** "TIARA TESS 1: estimating exoplanet yields from Years 1 and 3 SPOC light curves." [doi:10.1093/mnras/stae474](https://doi.org/10.1093/mnras/stae474), arXiv:2402.07800
- **Used:** their Fig. 4, the TESS window function and phase coverage, which we recreated with current pointings.
- **Used for:** the 2026-09-01 window-function figures (`docs/CHANGELOG_ARCHIVE.md`): per-sector duty cycle rose from 0.919 (Cycle 1) to 0.967 (Cycles 5–8).
- **Read:** Fig. 4 at least (the figure was recreated); the rest not recorded.

**Smith, J. C., Stumpe, M. C., Van Cleve, J. E., Jenkins, J. M., et al. 2012, PASP, 124, 1000.** "Kepler Presearch Data Conditioning II - A Bayesian Approach to Systematic Error Correction." [doi:10.1086/667697](https://doi.org/10.1086/667697), arXiv:1203.1383 (checked on ADS)
- **Used:** PDC fits each star with trend (co-trending basis) vectors built from correlated, quiet stars; a Bayesian prior reduces the signal distortion of plain least squares (abstract).
- **Used for:** P99 SPOC design (2026-12-22): why a plain least-squares fit of the trends is an upper bound on the slow signal PDCSAP loses.
- **Read:** abstract only.

**Stassun, K. G., Oelkers, R. J., Paegert, M., Torres, G., et al. 2019, AJ, 158, 138.** "The Revised TESS Input Catalog and Candidate Target List." [doi:10.3847/1538-3881/ab3467](https://doi.org/10.3847/1538-3881/ab3467), arXiv:1905.10694
- **Used:** Eq. 1 (T from Gaia G and BP-RP); Sec. 3.1 and Fig. 10 (the Teff-dependent radius cut that separates red giants from the target list).
- **Used for:** the TIC reference, with Paegert et al. 2021 (as above); P102/P110: checking that a Gaia match has the right brightness, and dropping the TIC giant label (2026-12-21).
- **Used for (P180, 2026-12-23):** Eq. 1 again, to turn Gaia magnitudes of neighbours into TESS brightness.
- **Read:** Eq. 1 and the giant passages of Sec. 3.1 in the arXiv HTML version (2026-12-21); the rest not read.

**Stumpe, M. C., Smith, J. C., Catanzarite, J. H., Van Cleve, J. E., et al. 2014, PASP, 126, 100.** "Multiscale Systematic Error Correction via Wavelet-Based Bandsplitting in Kepler Data." [doi:10.1086/674989](https://doi.org/10.1086/674989) (checked on ADS)
- **Used:** later PDC versions correct several timescales separately (title). The number of trend vectors we assume (8) is ours, not from this paper.
- **Used for:** P99 SPOC design (2026-12-22): context for the PDC-loss bound.
- **Read:** ADS record only (it has no abstract). Read before quoting any setting.

**Sullivan, P. W., Winn, J. N., Berta-Thompson, Z. K., Charbonneau, D., et al. 2015, ApJ, 809, 77.** "The Transiting Exoplanet Survey Satellite: Simulations of Planet Detections and Astrophysical False Positives." [doi:10.1088/0004-637X/809/1/77](https://doi.org/10.1088/0004-637X/809/1/77), arXiv:1506.03845
- **Used:** stars brighter than about T = 6.8 saturate the innermost pixels in a 2-s exposure (Sec. 6.4.3).
- **Used for:** P112: the pilot stars (Tmag 11.5-13.5) are more than 4 mag fainter than saturation.
- **Read:** Sec. 6.4.3 only (arXiv).

**TESS Science Office,** "TESS orbit times", https://tess.mit.edu/public/files/TESS_orbit_times.csv (fetched 2026-10-15). A data file, not a paper.
- **Used:** sector and year lengths and orbit boundaries.
- **Used for:** T16a coverage library and the `coverage_*` ML features (`FEATURE_DOCUMENTATION.txt` Sec. H).
- **Read:** the file itself.

**Twicken, J. D., Caldwell, D. A., Jenkins, J. M., et al. 2020,** "TESS Science Data Products Description Document: EXP-TESS-ARC-ICD-0014 Rev F", NASA Technical Memorandum NASA/TM-20205008729 (checked on ADS, 2020ntrs.rept08729T; the title page lists more authors).
- **Used:** the light-curve columns (`SAP_BKG` is the background already taken off the aperture's flux; `MOM_CENTR1/2` the flux-weighted centre) and the aperture-mask values: 2 = optimal aperture, 4 = used in the background calculation.
- **Used for:** P180 (2026-12-23): the TESS-SPOC entry of `claude_files/neighbour_settings.py` and the prediction of how a neighbour's light enters. How the background is averaged is not stated in the parts read; we use a plain mean (talk slides say a trimmed mean of dim pixels).
- **Read:** the light-curve column table and the aperture-mask flag table.

**NASA GSFC, Roman WFI technical page, v1.4 (March 2026),** https://science.nasa.gov/mission/roman-space-telescope/wfi-technical, and **STScI Roman documentation, "Description of the WFI",** https://roman-docs.stsci.edu.
- **Used:** F146 image width 0.105 arcsec (FWHM, simulated near the field centre, including jitter); pixel size 0.11 arcsec.
- **Used for:** P180 (2026-12-23): the provisional Roman entry of `neighbour_settings.py`. The check does not run for Roman yet.
- **Read:** the NASA value through a search summary only, so **check it on the page before using it**; the STScI page through a web read.

## TESS validation set (P27)

**Bouma, L. G., Palumbo, E. K., & Hillenbrand, L. A. 2023, ApJL, 947, L3.** "The Empirical Limits of Gyrochronology." [doi:10.3847/2041-8213/acc589](https://doi.org/10.3847/2041-8213/acc589), arXiv:2303.08830
- **Used:** gyro-interp, a calibrated empirical gyrochronology model, as a better check than Mamajek & Hillenbrand (2008), especially for M dwarfs.
- **Used for:** P27: proposed for the cluster sanity check; not installed.
- **Read:** not recorded (P27 scoping).

**Curtis, J. L., Agüeros, M. A., Douglas, S. T., & Meibom, S. 2019, ApJ, 879, 49.** "A Temporary Epoch of Stalled Spin-down for Low-mass Stars: Insights from NGC 6811 with Gaia and Kepler." [doi:10.3847/1538-4357/ab2393](https://doi.org/10.3847/1538-4357/ab2393), arXiv:1905.06869
- **Used:** NGC 6811 (1 Gyr) Kepler periods, taken through Godoy-Rivera et al. 2021.
- **Used for:** P27 cluster rotator block.
- **Read:** not recorded (P27 scoping); periods used through the VizieR table.

**Curtis, J. L., Agüeros, M. A., Mamajek, E. E., Wright, J. T., et al. 2019, AJ, 158, 77.** "TESS Reveals that the Nearby Pisces-Eridanus Stellar Stream is only 120 Myr Old." [doi:10.3847/1538-3881/ab2899](https://doi.org/10.3847/1538-3881/ab2899), arXiv:1905.10588
- **Used:** Psc–Eri periods from TESS FFIs (Lomb–Scargle).
- **Used for:** P27 cluster rotator block. Note these periods are TESS-derived, not independent of TESS.
- **Read:** not recorded (P27 scoping); VizieR table.

**Curtis, J. L., Agüeros, M. A., Matt, S. P., Covey, K. R., et al. 2020, ApJ, 904, 140.** "When Do Stalled Stars Resume Spinning Down? Advancing Gyrochronology with Ruprecht 147." [doi:10.3847/1538-4357/abbf58](https://doi.org/10.3847/1538-4357/abbf58), arXiv:2010.02272
- **Used:** Ruprecht 147 (2.7 Gyr) periods from K2 C7 and PTF; Prot = 0 means no period and negative values are candidate periods, so we keep Prot > 0.
- **Used for:** P27 cluster rotator block (the oldest cluster).
- **Read:** not recorded (P27 scoping); VizieR table and its notes.

**Delorme, P., Collier Cameron, A., Hebb, L., Rostron, J., et al. 2011, MNRAS, 413, 2218.** "Stellar rotation in the Hyades and Praesepe: gyrochronology and braking timescale." [doi:10.1111/j.1365-2966.2011.18299.x](https://doi.org/10.1111/j.1365-2966.2011.18299.x), arXiv:1101.1222
- **Used:** SuperWASP periods, adopted for some Hyades stars in Douglas et al. 2019 (code "D").
- **Used for:** P27 Hyades rotators (per-star data-set column).
- **Read:** secondary (via Douglas et al. 2019, Table 3).

**Distefano, E., Lanzafame, A. C., Brugaletta, E., Holl, B., et al. 2023, A&A, 674, A20.** "Gaia Data Release 3. Rotational modulation and patterns of colour variation in solar-like variables." [doi:10.1051/0004-6361/202244178](https://doi.org/10.1051/0004-6361/202244178), arXiv:2206.05500
- **Used:** the Gaia DR3 rotation-modulation table (474,026 stars, queried in P27).
- **Used for:** P27: flagging rotators in Zach Claytor's quiet list (34 rotation-modulation matches); T20 noise-source audit.
- **Used for (P102):** the `gaia_rotation_modulation` flag (Gaia DR3 `vari_rotation_modulation`, ESA archive) on quiet-star candidates.
- **Read:** not read. Citation verified only.

**Douglas, S. T., Agüeros, M. A., Covey, K. R., Cargile, P. A., et al. 2016, ApJ, 822, 47.** "K2 Rotation Periods for Low-mass Hyads and the Implications for Gyrochronology." [doi:10.3847/0004-637X/822/1/47](https://doi.org/10.3847/0004-637X/822/1/47), arXiv:1603.00419
- **Used:** K2 C4 Hyades periods (code "2" in Douglas et al. 2019, Table 3).
- **Used for:** P27 Hyades rotators.
- **Read:** secondary (via Douglas et al. 2019).

**Douglas, S. T., Agüeros, M. A., Covey, K. R., & Kraus, A. 2017, ApJ, 842, 83.** "Poking the Beehive from Space: K2 Rotation Periods for Praesepe." [doi:10.3847/1538-4357/aa6e52](https://doi.org/10.3847/1538-4357/aa6e52), arXiv:1704.04507
- **Used:** K2 C5 Praesepe periods, most of the adopted periods in Douglas et al. 2019, Table 4.
- **Used for:** P27 Praesepe rotators.
- **Used for (P151, 2026-12-22):** known periods of the Praesepe stars among the fresh rotators, through Douglas et al. 2019.
- **Used for (P174 stage 1, 2026-12-22):** 67 of 677 periodic K2 Praesepe stars have a second period more than 20% from the first; published rates and the definition. Read for this: the sections on several periods and binaries.
- **Read:** secondary (via Douglas et al. 2019).

**Douglas, S. T., Curtis, J. L., Agüeros, M. A., Cargile, P. A., et al. 2019, ApJ, 879, 100.** "K2 Rotation Periods for Low-mass Hyads and a Quantitative Comparison of the Distribution of Slow Rotators in the Hyades and Praesepe." [doi:10.3847/1538-4357/ab2468](https://doi.org/10.3847/1538-4357/ab2468), arXiv:1905.06736
- **Used:** Table 3 (Hyades: K2 C4/C13 periods and compiled ground periods, with a code for the adopted source) and Table 4 (Praesepe adopted periods); Gaia membership.
- **Used for:** P27 Hyades and Praesepe rotators (`tools/validation_set/build_rotators.py`).
- **Used for (P151, 2026-12-22):** known periods of the Hyades and Praesepe stars among the fresh rotators.
- **Used for (P164, 2026-12-23):** Table 3, all period columns of two Hyades stars: our short periods are their K2 periods (0.90 d; 0.43 d as second period).
- **Read:** the VizieR tables and their column notes (P27); the text not recorded.

**Eyer, L., Audard, M., Holl, B., Rimoldini, L., et al. 2023, A&A, 674, A13.** "Gaia Data Release 3. Summary of the variability processing and analysis." [doi:10.1051/0004-6361/202244242](https://doi.org/10.1051/0004-6361/202244242), arXiv:2206.06416
- **Used:** the Gaia DR3 variability tables (11.75M sources in `vari_summary`, queried in P27).
- **Used for:** P27 and T20, with Rimoldini et al. 2023. P174 stage 2 (2026-12-22): DR3 variability flag of stars within 3 arcmin of 52 rotators.
- **Used for (P102):** Gaia DR3 `phot_variable_flag` of candidates and of their neighbours within 42″ (`variable_neighbour`), with Rimoldini et al. 2023.
- **Used for (P102, 2026-12-16, contaminated-neighbour evidence):** periods of Gaia DR3 `VARIABLE` neighbours from the per-type variability tables (`vari_eclipsing_binary` frequency = orbital, `vari_rrlyrae` pf, `vari_cepheid` pf, `vari_long_period_variable`, `vari_rotation_modulation`, `vari_ms_oscillator` frequency1, `vari_short_timescale`; `tools/quiet_stars/nb_variables.py`). Each type's own DR3 paper was not read; column meanings are taken from the archive's table descriptions.
- **Read:** not read. Citation verified only.

**Fetherolf, T., Pepper, J., Simpson, E., Kane, S. R., et al. 2023, ApJS, 268, 4.** "Variability Catalog of Stars Observed during the TESS Prime Mission." [doi:10.3847/1538-4365/acdee5](https://doi.org/10.3847/1538-4365/acdee5), arXiv:2208.11721
- **Used:** ~46k periodic TESS 2-min variables (S1–26).
- **Used for:** P27: listed as a cross-check; not used for truth.
- **Used for (P174 stage 1, 2026-12-22):** Table 2: 10,887 stars fitted with two sines; rates, period ratios and strength ratios. The second peak needs power above 0.1 and a 25% better fit; harmonics are kept. Read for this: method and results sections; Table 2 from VizieR.
- **Read:** not recorded (P27 scoping).

**Fritzewski, D. J., Barnes, S. A., James, D. J., & Strassmeier, K. G. 2020, A&A, 641, A51.** "The rotation period distribution of the rich Pleiades-age southern open cluster NGC 2516. Existence of a representative zero-age main sequence distribution." [doi:10.1051/0004-6361/201936860](https://doi.org/10.1051/0004-6361/201936860), arXiv:2112.03299
- **Used:** NGC 2516 (150 Myr) ground-based CTIO periods, through Godoy-Rivera et al. 2021.
- **Used for:** P27 cluster rotators.
- **Used for (P112 preparation, 2026-12-21):** the published periods of the pilot's 10 rotators (VizieR J/A+A/641/A51).
- **Read:** not recorded (P27 scoping); VizieR table.

**Fritzewski, D. J., Barnes, S. A., James, D. J., & Strassmeier, K. G. 2021, A&A, 652, A60.** "Rotation periods for cool stars in the open cluster NGC 3532. The transition from fast to slow rotation." [doi:10.1051/0004-6361/202140894](https://doi.org/10.1051/0004-6361/202140894), arXiv:2112.03300
- **Used:** NGC 3532 (300 Myr) ground-based periods (Table 2).
- **Used for:** P27 cluster rotators.
- **Read:** not recorded (P27 scoping); VizieR table.

**Gaia Collaboration, Vallenari, A., Brown, A. G. A., Prusti, T., et al. 2023, A&A, 674, A1.** "Gaia Data Release 3. Summary of the content and survey properties." [doi:10.1051/0004-6361/202243940](https://doi.org/10.1051/0004-6361/202243940), arXiv:2208.00211
- **Used:** Gaia DR3 sources and photometry (VizieR I/355).
- **Used for:** T20 noise-source audit (neighbours within a radius of each SMARTS noise source); P27 colours and cross-matches.
- **Used for (P102):** Gaia DR3 neighbours (G < 19, CfA VizieR mirror of I/355/gaiadr3) within 42″ (2 TESS pixels) of each candidate: brightness (`bright_neighbour`, ΔG < 2.5), summed flux ratio, variability flag; and RUWE (flag > 1.4, Lindegren et al. 2021).
- **Read:** not read. Citation verified only.

**Gaulme, P., Jackiewicz, J., Spada, F., Chojnowski, D., et al. 2020, A&A, 639, A63.** "Active red giants: Close binaries versus single rapid rotators." [doi:10.1051/0004-6361/202037781](https://doi.org/10.1051/0004-6361/202037781), arXiv:2004.13792
- **Used:** ~8% of ~4,500 Kepler giants show rotational modulation; low-mass giants appear spun up.
- **Used for:** P27: the caution that some red-clump "non-rotators" do rotate.
- **Read:** not recorded (P27 scoping).

**Gentile Fusillo, N. P., Tremblay, P.-E., Cukanovaite, E., Vorontseva, A., et al. 2021, MNRAS, 508, 3877.** "A catalogue of white dwarfs in Gaia EDR3." [doi:10.1093/mnras/stab2672](https://doi.org/10.1093/mnras/stab2672), arXiv:2106.07669
- **Used:** the white-dwarf probability P_WD; the brightest high-probability white dwarfs.
- **Used for:** P27: the white-dwarf non-rotator block (selection only; `tools/validation_set/build_manifest.py`).
- **Read:** not recorded (P27 scoping); VizieR table.

**Gillen, E., Briegal, J. T., Hodgkin, S. T., Foreman-Mackey, D., et al. 2020, MNRAS, 492, 1008.** "NGTS clusters survey – I. Rotation in the young benchmark open cluster Blanco 1." [doi:10.1093/mnras/stz3251](https://doi.org/10.1093/mnras/stz3251), arXiv:1911.09705
- **Used:** Blanco 1 (115 Myr) adopted periods from NGTS, from GP, LS and G-ACF methods (Table 1, `Padop`).
- **Used for:** P27 cluster rotators.
- **Used for (P151, 2026-12-22):** known periods of the Blanco 1 stars among the fresh rotators.
- **Read:** not recorded (P27 scoping); VizieR table.

**Godoy-Rivera, D., Pinsonneault, M. H., & Rebull, L. M. 2021, ApJS, 257, 46.** "Stellar Rotation in the Gaia Era: Revised Open Clusters' Sequences." [doi:10.3847/1538-4365/ac2058](https://doi.org/10.3847/1538-4365/ac2058), arXiv:2101.01183
- **Used:** homogeneous Gaia DR2 membership plus literature periods for benchmark clusters (table F1; probable and possible members). We take the Pleiades, NGC 2516, NGC 2547 and NGC 6811 from it.
- **Used for:** P27 cluster rotators.
- **Used for (P151, 2026-12-22):** known periods of the Pleiades stars among the fresh rotators.
- **Read:** abstract (2026-12-14 backfill), plus the VizieR table (P27).

**Hernandez, M. S., Schreiber, M. R., Landstreet, J. D., Bagnulo, S., et al. 2024, MNRAS, 528, 6056.** "Rotation plays a role in the generation of magnetic fields in single white dwarfs." [doi:10.1093/mnras/stae307](https://doi.org/10.1093/mnras/stae307), arXiv:2401.15158
- **Used:** TESS spin periods of magnetic white dwarfs within 40 pc; magnetic white dwarfs spin faster.
- **Used for:** P27: the caution that some white dwarfs vary on hour timescales. The scoping report lists it by arXiv ID only; this is the verified reference.
- **Read:** not recorded (P27 scoping).

**Hon, M., Huber, D., Kuszlewicz, J. S., Stello, D., et al. 2021, ApJ, 919, 131.** "A 'Quick Look' at All-sky Galactic Archeology with TESS: 158,000 Oscillating Red Giants from the MIT Quick-look Pipeline." [doi:10.3847/1538-4357/ac14b1](https://doi.org/10.3847/1538-4357/ac14b1), arXiv:2108.01241
- **Used for:** P27: the route to a TESS-native seismic red-clump classification; not used yet.
- **Read:** not read. Citation verified only.

**Irwin, J., Hodgkin, S., Aigrain, S., Bouvier, J., et al. 2008, MNRAS, 383, 1588.** "The Monitor project: rotation of low-mass stars in the open cluster NGC 2547." [doi:10.1111/j.1365-2966.2007.12669.x](https://doi.org/10.1111/j.1365-2966.2007.12669.x), arXiv:0711.0329
- **Used:** NGC 2547 (38 Myr) ground-based periods, through Godoy-Rivera et al. 2021.
- **Used for:** P27 cluster rotators.
- **Read:** secondary (via Godoy-Rivera et al. 2021).

**Kiraga, M. 2012, AcA, 62, 67.** "ASAS Photometry of ROSAT Sources. I. Periodic Variable Stars Coincident with Bright Sources from the ROSAT All Sky Survey." arXiv:1204.3825
- **Used:** ASAS periods adopted for some Hyades stars in Douglas et al. 2019 (code "K").
- **Used for:** P27 Hyades rotators.
- **Read:** secondary (via Douglas et al. 2019).

**Kounkel, M., Stassun, K. G., Bouma, L. G., Covey, K., et al. 2022, AJ, 164, 137.** "Untangling the Galaxy. IV. Empirical Constraints on Angular Momentum Evolution and Gyrochronology for Young Stars in the Field." [doi:10.3847/1538-3881/ac866d](https://doi.org/10.3847/1538-3881/ac866d), arXiv:2206.13545
- **Used:** TESS rotation periods for ~100k young-population stars.
- **Used for:** P27: rejected as truth because the periods are TESS-derived, not independent.
- **Read:** not recorded (P27 scoping).

**Mamajek, E. E., & Hillenbrand, L. A. 2008, ApJ, 687, 1264.** "Improved Age Estimation for Solar-Type Dwarfs Using Activity-Rotation Diagnostics." [doi:10.1086/591785](https://doi.org/10.1086/591785), arXiv:0807.1686
- **Used:** the gyrochronology relation (valid for 0.5 < (B−V)₀ < 1.4), with Mamajek's dwarf colour table to convert (BP−RP)₀ to (B−V)₀.
- **Used for:** P27: a sanity check of cluster periods against cluster age; the `slow_seq` flag marks stars outside ×0.6–×1.6 of the relation.
- **Read:** abstract (2026-12-14 backfill). The relation's equation has not been checked against the paper by us; check it before the paper quotes the check.

**Mathur, S., Hekker, S., Trampedach, R., Ballot, J., et al. 2011, ApJ, 741, 119.** "Granulation in Red Giants: Observations by the Kepler Mission and Three-dimensional Convection Simulations." [doi:10.1088/0004-637X/741/2/119](https://doi.org/10.1088/0004-637X/741/2/119), arXiv:1109.1194
- **Used:** the granulation timescale scales as 1/ν_max, which puts red-clump granulation at ~0.1–1 d.
- **Used for:** P27: what a red-clump "non-rotator" light curve should contain.
- **Read:** not read (the P27 report marks it as not re-fetched).

**Oliveira da Rosa, G., Kepler, S. O., Soethe, L. T. T., Romero, A. D., et al. 2024, ApJ, 974, 314.** "Photometric White Dwarf Rotation." [doi:10.3847/1538-4357/ad6987](https://doi.org/10.3847/1538-4357/ad6987), arXiv:2407.05214
- **Used:** 318 rotation periods among 9,285 TESS white dwarfs, median ~3.9 h.
- **Used for:** P27: white dwarfs as non-rotators at our period floor (0.1 d), with this caution.
- **Read:** not recorded (P27 scoping).

**Prša, A., Kochoska, A., Conroy, K. E., Eisner, N., et al. 2022, ApJS, 258, 16.** "TESS Eclipsing Binary Stars. I. Short-cadence Observations of 4584 Eclipsing Binaries in Sectors 1–26." [doi:10.3847/1538-4365/ac324a](https://doi.org/10.3847/1538-4365/ac324a), arXiv:2110.13382
- **Used:** 4,584 TESS eclipsing binaries with orbital periods.
- **Used for:** P27 `tess_validation_v1`: the EB contaminant block (`truth_kind = orbital`, P_orb).
- **Used for (P135, 2026-12-22):** period, `Morph`, eclipse depths and widths of 150 EBs in the larger periodic-variable sample (`datasets/proposed/p135_periodic_vars.csv`).
- **Used for (P103):** `Morph` and polyfit eclipse depths (`Dp-pf`, `Ds-pf`) of the VizieR table `J/ApJS/258/16/tess-ebs` give the share of detached-unequal vs contact/ellipsoidal vs near-equal TESS EBs (Rae's label rule). Recommended as the main source of real training EBs for P99.
- **Used for (P142, 2026-12-22):** period, `Morph`, depths and eclipse phases of the brighter eclipsing binaries of the training list; only systems with an independent agreeing period.

- **Used for (P138, 2026-12-22):** periods and depths of the known binaries that set and tested the eclipse check, and a look-up of the 91 flagged quiet stars (none listed).
- **Read:** abstract (2026-12-14 backfill), plus the catalogue.

**Radick, R. R., Thompson, D. T., Lockwood, G. W., Duncan, D. K., et al. 1987, ApJ, 321, 459.** "The Activity, Variability, and Rotation of Lower Main-Sequence Hyades Stars." [doi:10.1086/165645](https://doi.org/10.1086/165645)
- **Used:** Lowell photometric periods adopted for some Hyades stars in Douglas et al. 2019 (code "R").
- **Used for:** P27 Hyades rotators.
- **Read:** secondary (via Douglas et al. 2019).

**Radick, R. R., Lockwood, G. W., Skiff, B. A., & Thompson, D. T. 1995, ApJ, 452, 332.** "A 12 Year Photometric Study of Lower Main-Sequence Hyades Stars." [doi:10.1086/176305](https://doi.org/10.1086/176305)
- **Used for:** as Radick et al. 1987 (code "R").
- **Read:** secondary (via Douglas et al. 2019).

**Rebull, L. M., Stauffer, J. R., Bouvier, J., Cody, A. M., et al. 2016, AJ, 152, 113.** "Rotation in the Pleiades with K2. I. Data and First Results." [doi:10.3847/0004-6256/152/5/113](https://doi.org/10.3847/0004-6256/152/5/113), arXiv:1606.00052
- **Used:** Pleiades K2 C4 periods (LS plus by-eye vetting), through Godoy-Rivera et al. 2021.
- **Used for:** P27 cluster rotators.
- **Used for (P151, 2026-12-22):** known periods of the Pleiades stars among the fresh rotators, through Godoy-Rivera et al. 2021.
- **Used for (P164, 2026-12-23):** both periods of TIC 440694910 (0.4722 and 0.3702 d, catalogue table through VizieR).
- **Read:** not recorded (P27 scoping).

**Rimoldini, L., Holl, B., Gavras, P., Audard, M., et al. 2023, A&A, 674, A14.** "Gaia Data Release 3. All-sky classification of 12.4 million variable sources into 25 classes." [doi:10.1051/0004-6361/202245591](https://doi.org/10.1051/0004-6361/202245591), arXiv:2211.17238
- **Used:** the classifier's best class (VizieR I/358/vclassre). It is itself built with XGBoost and random forests (abstract).
- **Used for:** P27 v1: pulsators come from the Gaia DR3 class, not from a Teff cut (Rae, 2026-11-19); Zach Claytor's list checked against it (294 matches); T20 noise-source audit.
- **Used for (P102):** the `gaia_variable_class` flag (any `vari_classifier_result` class) that puts a quiet-star candidate in `variable`.
- **Used for (P102, 2026-12-16):** the class of each variable neighbour in the leak test and its gallery (EB neighbours are also tested at P/2).
- **Read:** abstract (2026-12-14 backfill).

**Romero, A. D., Kepler, S. O., Hermes, J. J., Amaral, L. A., et al. 2022, MNRAS, 511, 1574.** "Discovery of 74 new bright ZZ Ceti stars in the first three years of TESS." [doi:10.1093/mnras/stac093](https://doi.org/10.1093/mnras/stac093), arXiv:2201.04158
- **Used:** ZZ Ceti pulsation periods are 100–1400 s, below our 0.1 d floor.
- **Used for:** P27: white-dwarf pulsations don't threaten the non-rotator block.
- **Read:** not read (the P27 report marks it as not re-fetched).

**Steen, M., Hermes, J. J., Guidry, J. A., Paiva, A., et al. 2024, ApJ, 967, 166.** "Measuring White Dwarf Variability from Sparsely Sampled Gaia DR3 Multi-epoch Photometry." [doi:10.3847/1538-4357/ad3e60](https://doi.org/10.3847/1538-4357/ad3e60), arXiv:2404.02201
- **Used:** 105 confirmed Gaia-variable white dwarfs (binaries, spotted, pulsators), median amplitude 1.4%.
- **Used for:** P27 white-dwarf block caution.
- **Read:** not recorded (P27 scoping).

**Tayar, J., Ceillier, T., García-Hernández, D. A., Troup, N. W., et al. 2015, ApJ, 807, 82.** "Rapid Rotation of Low-mass Red Giants Using APOKASC: A Measure of Interaction Rates on the Post-main-sequence." [doi:10.1088/0004-637X/807/1/82](https://doi.org/10.1088/0004-637X/807/1/82), arXiv:1505.03536
- **Used:** rapid rotators among low-mass Kepler red giants (APOGEE v sin i).
- **Used for:** P27 red-clump caution.
- **Read:** not read (the P27 report marks it as not re-fetched).

**Yu, J., Huber, D., Bedding, T. R., Stello, D., et al. 2018, ApJS, 236, 42.** "Asteroseismology of 16,000 Kepler Red Giants: Global Oscillation Parameters, Masses, and Radii." [doi:10.3847/1538-4365/aaaf74](https://doi.org/10.3847/1538-4365/aaaf74), arXiv:1802.04455
- **Used:** evolutionary phase (RGB or HeB) for 16,094 Kepler giants.
- **Used for:** P27: the quiet red-clump pool (HeB giants not on Ceillier's rotating list).
- **Read:** not recorded (P27 scoping); VizieR table.

## Roman Galactic Bulge Time Domain Survey

**Albrow, M. D. 2025, AJ, 169, 297.** "Dazzle: Oversampled Image Reconstruction and Difference-imaging Photometry for the Nancy Grace Roman Space Telescope." [doi:10.3847/1538-3881/adc9a1](https://doi.org/10.3847/1538-3881/adc9a1), arXiv:2412.06905
- **Used for:** P49 noise survey: a candidate GBTDS photometry pipeline; no noise model to reuse.
- **Read:** partial, through a web-fetch summary (P49).

**Claytor, Z., & Tayar, J. 2026,** "Stellar Rotation with Roman as a Map to Galactic Archaeology", poster at the 23rd Cambridge Workshop on Cool Stars, Stellar Systems, and the Sun (2026csss.confE.162C). [doi:10.5281/zenodo.20586804](https://doi.org/10.5281/zenodo.20586804)
- **Used:**
  - ~1.65–1.7M expected GBTDS rotation periods; the bulge main sequence from F to late K.
  - F146 saturation near 16 and semi-saturation near 18; spot contrasts per Roman band.
- **Used for:** P34 `romrot_v0` (bulge main-sequence forecast; the band contrast factor in D-discussions); the P34 decision that OGLE ROT is the wrong training population (PROJECT_CONTEXT changelog).
- **Read:** full text (poster; P34).

**Gaudi, B. S., Akeson, R., Anderson, J., Bachelet, E., et al. 2019, BAAS, 51(3), 211.** "'Auxiliary' Science with the WFIRST Microlensing Survey." arXiv:1903.08986
- **Used:** about 0.01 mag precision at W149 ≈ 21; six 72-day seasons.
- **Used for:** P49 noise survey.
- **Read:** partial, through a web-fetch summary (P49).

**Huber, D., Pinsonneault, M., Beck, P., Bedding, T. R., et al. 2023, arXiv:2307.03237.** "Asteroseismology with the Roman Galactic Bulge Time-Domain Survey." (white paper)
- **Used:** ≤ 1 mmag per 15 min is needed for saturated giants.
- **Used for:** P49 noise survey.
- **Read:** partial, through a web-fetch summary (P49).

**Iwanek, P., Soszyński, I., Skowron, J., Udalski, A., et al. 2019, ApJ, 879, 114.** "12,660 Spotted Stars toward the OGLE Galactic Bulge Fields." [doi:10.3847/1538-4357/ab23f6](https://doi.org/10.3847/1538-4357/ab23f6), arXiv:1903.05651
- **Used:** 11,812 giants and 848 dwarfs; rapidly rotating dwarfs (P ≤ 2 d) have I amplitudes below 0.2 mag (abstract).
- **Used for:** P34: OGLE bulge rotators are mostly giants (`tools/make_roman_rotators.py`, subgiant and giant component).
- **Read:** abstract (2026-12-14 backfill). P34 consulted it without recording the depth.

**Iwanek, P., Soszyński, I., Stępień, K., Kozłowski, S., et al. 2024, AcA, 74, 1.** "The OGLE Collection of Variable Stars: Over 18 000 Rotating Variables toward the Galactic Bulge." [doi:10.32023/0001-5237/74.1.1](https://doi.org/10.32023/0001-5237/74.1.1), arXiv:2406.18728
- **Used:** the OGLE `rot.dat` catalogue (periods, I amplitudes, magnitudes).
- **Used:** 18,443 stars toward the bulge; periods peak near 50 d and I amplitudes near 0.13 mag; P < 2 d stars are mostly dwarfs (P34 citation list).
- **Used for:**
  - The P34 scoping: OGLE bulge rotators are mostly giants and too bright for Roman (~72% estimated saturated in F146), so they are the wrong training population.
  - P35: truth periods for the 3,172 WG6 ROT templates (OCVS `rot`; `docs/WG6_REFERENCE.md`).
- **Read:** the catalogue file and, in P34, the paper at a depth that wasn't recorded (the quoted facts are abstract- and catalogue-level). Checked in the 2026-12-14 backfill: treat it as abstract only until someone reads it.

**Lin, Z., & Daylan, T. 2026, arXiv:2609.09481.** "Detecting White Dwarf Exoplanets in the Roman Era." [doi:10.48550/arXiv.2609.09481](https://doi.org/10.48550/arXiv.2609.09481)
- **Used:** another group using pandeia for GBTDS per-exposure noise, injected as white noise.
- **Used for:** P49 noise survey (no correlated-noise model exists to reuse).
- **Read:** partial, through a web-fetch summary (P49).

**Paine, J., Choi, A., Merchant, C., Brandt, T. D., et al. 2026, arXiv:2610.03882.** "The Nancy Grace Roman Space Telescope Wide Field Instrument: Characterization of the Brighter-Fatter Effect in a Roman H4RG-10 Detector using the Talbot Effect."
- **Used for:** P49 noise survey: detector brighter-fatter effect, background only.
- **Read:** partial, through a web-fetch summary (P49).

**Penny, M. T., Gaudi, B. S., Kerins, E., Rattenbury, N. J., et al. 2019, ApJS, 241, 3.** "Predictions of the WFIRST Microlensing Survey. I. Bound Planet Detection Rates." [doi:10.3847/1538-4365/aafb69](https://doi.org/10.3847/1538-4365/aafb69), arXiv:1808.02490
- **Used:**
  - Star counts brighter than W149 = 15, 17, 19, 21, 23 and 25 (AB) over the 1.96 deg² survey area (Table 2).
  - The 3×3-pixel photometric aperture (Sec. 3) and 0.11″ pixels (Table 1).
  - Most simulated microlensing sources are heavily blended, f_s < 0.5 (Sec. 4.2).
  - The 1 mmag per-point floor (via the P49 noise survey).
- **Used for:** P34 `romrot_v0`: the per-star blend fraction that dilutes each rotator's signal (P56; `tools/make_roman_rotators.py`), and its sanity check.
- **Used for:** P34 `romrot_v1` (2026-12-14): the same blending as `romrot_v0`, unchanged (each v1 star keeps its v0 neighbours).
- **Read:** Tables 1–2 and the passages above, in the ar5iv HTML, as full text. The rest only through a machine summary.

**Plazas Malagón, A. A., Shapiro, C., Choi, A., & Hirata, C. 2024, JINST, 19, P03015.** "Spot-based measurement of the brighter-fatter effect on a Roman Space Telescope H4RG detector and comparison with flat-field data." [doi:10.1088/1748-0221/19/03/P03015](https://doi.org/10.1088/1748-0221/19/03/P03015), arXiv:2310.01920
- **Used for:** P49 noise survey: detector brighter-fatter effect, background only.
- **Read:** partial, through a web-fetch summary (P49).

**Poleski, R., Penny, M., Gaudi, B. S., Udalski, A., et al. 2019, A&A, 627, A54.** "Photometry of K2 Campaign 9 bulge data." [doi:10.1051/0004-6361/201834544](https://doi.org/10.1051/0004-6361/201834544), arXiv:1805.05734
- **Used:** real space photometry in the bulge: crowding and a ~6.5 h pointing drift gave trends much larger than the signals, fixed with pixel-level decorrelation (MCPM).
- **Used for:** P49: the one real analogue of time-correlated bulge systematics.
- **Used for (P158, 2026-12-22):** why trends and correlated noise on hours to days are plausible for Roman bulge photometry (`tools/roman_ranker/NOISE_PLAN.md`). The noise sizes are our guesses, not from this paper.
- **Read:** partial, through a web-fetch summary (P49).

**Pont, F., Zucker, S., & Queloz, D. 2006, MNRAS, 373, 231.** "The effect of red noise on planetary transit detection." [doi:10.1111/j.1365-2966.2006.11012.x](https://doi.org/10.1111/j.1365-2966.2006.11012.x), arXiv:astro-ph/0608597 (checked on ADS)
- **Used:** correlated ("red") noise cannot be neglected in transit surveys, although yield predictions usually assume white noise (abstract).
- **Used for:** P158 (2026-12-22): testing the Roman ranker on correlated noise. No number was taken from it.
- **Read:** abstract only.

**Roman Observations Time Allocation Committee & Core Community Survey Definition Committees 2025, arXiv:2505.10574.** "Roman Observations Time Allocation Committee: Final Report and Recommendations." [doi:10.48550/arXiv.2505.10574](https://doi.org/10.48550/arXiv.2505.10574)
- **Used:** the GBTDS design: six fields (~1.7 deg²), 12.1-min cadence in F146, 67 s exposures.
- **Used for:** `docs/ROMAN_REFERENCE.md`; P34, P35 and P49.
- **Used for (P158, 2026-12-22):** interruptions within a season (snapshot passes, calibration), the reason for the jump and missing-block noise types; their sizes and lengths are our guesses.
- **Read:** partial (ar5iv HTML, the GBTDS sections; P49 and the Roman reference).

**Tamburo, P., Muirhead, P. S., & Dressing, C. D. 2023, AJ, 165, 251.** "Predicting the Yield of Small Transiting Exoplanets around Mid-M and Ultracool Dwarfs in the Nancy Grace Roman Space Telescope Galactic Bulge Time Domain Survey." [doi:10.3847/1538-3881/acd1de](https://doi.org/10.3847/1538-3881/acd1de), arXiv:2303.09959
- **Used:** a white-noise GBTDS light-curve forecast that inherits the Penny Cycle-7 noise budget; ~100,000 mid-M and ultracool dwarfs brighter than F146 = 21 (abstract).
- **Used for:** P49 noise survey.
- **Read:** abstract (2026-12-14 backfill); partial web-fetch summary in P49.

**Weiss, T. J., Downing, N. J., Pinsonneault, M. H., Zinn, J. C., et al. 2025, ApJ, 987, 181.** "Modeling Asteroseismic Yields for the Roman Galactic Bulge Time-domain Survey." [doi:10.3847/1538-4357/adde5b](https://doi.org/10.3847/1538-4357/adde5b), arXiv:2503.04999
- **Used:**
  - Two noise models ("Penny", with a 1 mmag floor for saturated stars, and "Wilson"); saturation near 15.
  - Their Eq. 5 for a Kepler-to-Roman amplitude factor as a function of Teff (0.54–0.60 used for oscillations).
- **Used for:** P49 noise survey (`reports/2026-11-19_roman-noise-survey/figlib.py`); D-discussions on the Roman band amplitude factor.
- **Read:** Eq. 5 and the noise-model passages (P49, "our reading"); abstract (2026-12-14 backfill).

**Wilson, R. F., Barclay, T., Powell, B. P., Schlieder, J., et al. 2023, ApJS, 269, 5.** "Transiting Exoplanet Yields for the Roman Galactic Bulge Time Domain Survey Predicted from Pixel-level Simulations." [doi:10.3847/1538-4365/acf3df](https://doi.org/10.3847/1538-4365/acf3df), arXiv:2305.16204
- **Used:**
  - The ~1.3 ppt per-exposure systematic floor for bright stars (noise model section).
  - Table 1 star counts, used only as a cross-check.
  - Their catalogue overpredicts stars by 77% at I = 14–24 (Sec. 2.2.4), the reason we used Penny's counts instead.
  - Crowding at fixed magnitude varies by a factor of 2–4 (Sec. 3.6).
- **Used for:**
  - P34 `romrot_v0`: white-noise floor σ² = σ_WG6² + (0.9 mmag)² (Rae, 2026-11-19).
  - The choice of blending counts.
- **Used for:** P34 `romrot_v1` (2026-12-14): the same 1.3 ppt noise floor as `romrot_v0`.
- **Used for (P158, 2026-12-22):** their target of under 0.5 ppt of correlated noise on up to about 12 h (through the P49 survey) sets the middle level of our correlated noise at F146 = 17.
- **Read:** the passages above and Table 1, in the ar5iv HTML, as full text. The rest only through a machine summary (in P34) and the P49 survey.

### Roman commissioning datasets (STScI, web documentation, 2026)
- **Citation:** STScI, Roman User Documentation, "Roman Commissioning Datasets" (published 2026-12-08, updated 2026-12-14) and "High-Cadence Time Series Datasets" (2026-12-08): [overview](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets), [time series](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets).
- **Used:** dates, spans, filters, exposure counts and caveats of datasets J (bulge), L (M13) and M (LMC).
- **Used for:** P146 (on hold): what these data can't show (rotation), and the decision not to train on them.
- **Read:** both pages in full, 2026-12-22; not the data-considerations or known-issues pages.

## WG6 variable-star truth catalogues

**ASAS-SN Sky Patrol V3** (web service), https://asassn-v3.ifa.hawaii.edu, data release 85548276addd484b, queried 2026-12-21. V2 was retired on 2026-12-01; the V3 description (Shappee et al.) is in preparation.
- **Used:** g-band light curves (unflagged detections) of candidate long-period variables, 2017-2026.
- **Used for:** P112: the ground truth for slow variability in the pilot (`tools/lc_pilot/select_stars.py`).
- **Read:** the service's API and citation pages.

**Günther, M. N., Zhan, Z., Seager, S., Rimmer, P. B., et al. 2020, AJ, 159, 60.** "Stellar Flares from the First TESS Data Release: Exploring a New Sample of M Dwarfs." [doi:10.3847/1538-3881/ab5d3a](https://doi.org/10.3847/1538-3881/ab5d3a), arXiv:1901.00443
- **Used:** the per-flare table with rotation period `Per` (886 of 1,228 stars).
- **Used for:** P35: truth periods for 297 WG6 flare-star templates (`tools/audit/wg6_truth.py`); P34: the flare-template periods for the foreground M-dwarf component of `romrot_v0`.
- **Read:** the machine-readable table only.

**Iwanek, P., Soszyński, I., Kozłowski, S., Poleski, R., et al. 2022, ApJS, 260, 46.** "The OGLE Collection of Variable Stars: Nearly 66,000 Mira Stars in the Milky Way." [doi:10.3847/1538-4365/ac6676](https://doi.org/10.3847/1538-4365/ac6676), arXiv:2203.16552
- **Used for:** P35: truth pulsation periods for WG6 Mira templates (OCVS `lpv/Miras.dat`).
- **Read:** the catalogue file only.

**Jayasinghe, T., Kochanek, C. S., Stanek, K. Z., Shappee, B. J., et al. 2018, MNRAS, 477, 3145.** "The ASAS-SN catalogue of variable stars I: The Serendipitous Survey." [doi:10.1093/mnras/sty838](https://doi.org/10.1093/mnras/sty838), arXiv:1803.01001
- **Used:** the ASAS-SN Catalog of Variable Stars (VizieR II/366), which this series built.
- **Used for:** P112: the pool of long-period variables (type SR or M, catalogue period 60-300 d) and their published periods.
- **Used for (P142, 2026-12-22):** periods and types of the 340,834 II/366 rows brighter than V = 15 with a period, as an independent check on the training list of eclipsing binaries and pulsators (nearest entry within 10″).
- **Read:** abstract only.

**Jayasinghe, T., Kochanek, C. S., Stanek, K. Z., Shappee, B. J., et al. 2021, MNRAS, 503, 200.** "The ASAS-SN catalogue of variable stars IX: The spectroscopic properties of Galactic variable stars." [doi:10.1093/mnras/stab114](https://doi.org/10.1093/mnras/stab114), arXiv:2006.10057
- **Used:** a later paper of the ASAS-SN catalogue series; we use the catalogue table (VizieR II/366), nothing from this paper's own analysis.
- **Used for:** P112: the pool of long-period variables (type SR or M, catalogue period 60-300 d) and their published periods.
- **Read:** abstract only.

**Jayasinghe, T., Stanek, K. Z., Kochanek, C. S., Shappee, B. J., et al. 2019, MNRAS, 486, 1907.** "The ASAS-SN catalogue of variable stars - II. Uniform classification of 412 000 known variables." [doi:10.1093/mnras/stz844](https://doi.org/10.1093/mnras/stz844), arXiv:1809.07329
- **Used:** uniform variable-star classes and periods in the ASAS-SN catalogue (VizieR II/366).
- **Used for:** P112: the pool of long-period variables (type SR or M, catalogue period 60-300 d) and their published periods.
- **Used for (P142, 2026-12-22):** the types EW, EC and ELL, to pick contact and ellipsoidal binaries among the Gaia solutions.
- **Read:** abstract only.

**Kochanek, C. S., Shappee, B. J., Stanek, K. Z., Holoien, T. W.-S., et al. 2017, PASP, 129, 104502.** "The All-Sky Automated Survey for Supernovae (ASAS-SN) Light Curve Server v1.0." [doi:10.1088/1538-3873/aa80d9](https://doi.org/10.1088/1538-3873/aa80d9), arXiv:1706.07060
- **Used:** ASAS-SN light curves on demand (Sky Patrol); the citation the service asks for.
- **Used for:** P112: g-band light curves that show how the long-period variables behaved during their TESS windows.
- **Read:** abstract only.

**Medina, A. A., Winters, J. G., Irwin, J. M., & Charbonneau, D. 2020, ApJ, 905, 107.** "Flare Rates, Rotation Periods, and Spectroscopic Activity Indicators of a Volume-complete Sample of Mid-to-late M Dwarfs within 15 pc." [doi:10.3847/1538-4357/abc686](https://doi.org/10.3847/1538-4357/abc686), arXiv:2010.15635
- **Used:** `Prot` (72 of 125 stars).
- **Used for:** P35: truth periods for 93 WG6 flare-star templates; P34: the bimodal field M-dwarf rotation in `romrot_v0` (with Newton et al. 2016).
- **Read:** the machine-readable table only.

**Mróz, P., Udalski, A., Poleski, R., Pietrukowicz, P., et al. 2015, AcA, 65, 313.** "One Thousand New Dwarf Novae from the OGLE Survey." arXiv:1601.02617
- **Used for:** P35: the source of the 198 WG6 dwarf-nova templates (outbursts, no period).
- **Read:** not read. Citation verified only.

**Nikzat, F., Ferreira Lopes, C. E., Catelan, M., Contreras Ramos, R., et al. 2022, A&A, 660, A35.** "The VVV survey: Long-period variable stars. I. Photometric catalog of ten VVV/OGLE tiles." [doi:10.1051/0004-6361/202141805](https://doi.org/10.1051/0004-6361/202141805), arXiv:2203.06162
- **Used:** periods from Tables B1 and B2.
- **Used for:** P35: the 401 WG6 VVV long-period-variable templates (not yet joined to truth).
- **Read:** the catalogue tables only.

**Pietrukowicz, P., Soszyński, I., Netzel, H., Wrona, M., et al. 2020, AcA, 70, 241.** "Over 10000 δ Scuti Stars toward the Galactic Bulge from OGLE-IV." [doi:10.32023/0001-5237/70.4.1](https://doi.org/10.32023/0001-5237/70.4.1), arXiv:2103.10436
- **Used for:** P35: truth primary pulsation periods for WG6 δ Scuti templates (OCVS `dsct`).
- **Used for (P103):** listed as the bulge δ Sct truth catalogue (most periods < 0.1 d, out of range).
- **Read:** the catalogue file only.

**Shappee, B. J., Prieto, J. L., Grupe, D., Kochanek, C. S., et al. 2014, ApJ, 788, 48.** "The Man behind the Curtain: X-Rays Drive the UV through NIR Variability in the 2013 Active Galactic Nucleus Outburst in NGC 2617." [doi:10.1088/0004-637X/788/1/48](https://doi.org/10.1088/0004-637X/788/1/48), arXiv:1310.2241
- **Used:** the ASAS-SN survey reference; the citation the service asks for.
- **Used for:** P112: as for Kochanek et al. (2017).
- **Read:** abstract only.

**Soszyński, I., Pawlak, M., Pietrukowicz, P., Udalski, A., et al. 2016, AcA, 66, 405.** "The OGLE Collection of Variable Stars. Over 450 000 Eclipsing and Ellipsoidal Binary Systems Toward the Galactic Bulge." arXiv:1701.03105
- **Used:** orbital periods for eclipsing (`ecl`) and ellipsoidal (`ell`) binaries; ellipsoidal light curves show P/2.
- **Used for:** P35: WG6 EB and ELL truth (`tools/audit/wg6_truth.py`).
- **Used for (P103):** subtype (C / NC / ELL; `ident.dat`) and primary/secondary eclipse depths (`ecl.dat` bytes 61–71, README format table) for the share of the 444k OGLE bulge EBs at 0.1–100 d that fall under each side of the EB label rule.
- **Read:** the catalogue file only.

**Wrona, M., Kołaczek-Szymański, P. A., Ratajczak, M., & Kozłowski, S. 2022, ApJ, 928, 135.** "Photometric Analysis of the OGLE Heartbeat Stars." [doi:10.3847/1538-4357/ac56e6](https://doi.org/10.3847/1538-4357/ac56e6), arXiv:2109.14614
- **Used for:** P35: orbital periods of the 94 WG6 heartbeat-star templates (OCVS `hb`).
- **Read:** the catalogue file only.

## Stellar populations and rotation evolution

**Bensby, T., Feltzing, S., Gould, A., Yee, J. C., et al. 2017, A&A, 605, A89.** "Chemical evolution of the Galactic bulge as traced by microlensed dwarf and subgiant stars. VI. Age and abundance structure of the stellar populations in the central sub-kpc of the Milky Way." [doi:10.1051/0004-6361/201730560](https://doi.org/10.1051/0004-6361/201730560), arXiv:1702.02971
- **Used:** a minority of younger, metal-rich bulge dwarfs.
- **Used for:** P34 `romrot_v0` bulge population.
- **Read:** not recorded (P34).

**Newton, E. R., Irwin, J., Charbonneau, D., Berta-Thompson, Z. K., et al. 2016, ApJ, 821, 93.** "The Rotation and Galactic Kinematics of Mid M Dwarfs in the Solar Neighborhood." [doi:10.3847/0004-637X/821/2/93](https://doi.org/10.3847/0004-637X/821/2/93), arXiv:1511.00957
- **Used:** field M dwarfs rotate bimodally, at 0.1–10 d and 30–150 d (MEarth periods of 0.1–140 d for 387 stars, abstract).
- **Used for:** P34 `romrot_v0`: the fast and slow branches of foreground disk M dwarfs (`tools/make_roman_rotators.py`).
- **Read:** abstract (2026-12-14 backfill).

**Reinhold, T., Shapiro, A. I., Solanki, S. K., Montet, B. T., et al. 2020, Science, 368, 518.** "The Sun is less active than other solar-like stars." [doi:10.1126/science.aay3821](https://doi.org/10.1126/science.aay3821), arXiv:2005.01401
- **Used:** most solar-like stars with known periods vary more than the Sun.
- **Used for:** P34: amplitudes of slow Sun-like rotators in `romrot_v0`.
- **Read:** abstract (2026-12-14 backfill).

**van Saders, J. L., Ceillier, T., Metcalfe, T. S., Silva Aguirre, V., et al. 2016, Nature, 529, 181.** "Weakened magnetic braking as the origin of anomalously rapid rotation in old field stars." [doi:10.1038/nature16168](https://doi.org/10.1038/nature16168), arXiv:1601.02631
- **Used:** old Sun-like stars stop spinning down near Ro ~ 2.
- **Used for:** P34 `romrot_v0`: P_eq of ~5–15 d for F, ~20–35 d for G and ~30–50 d for K bulge dwarfs (our derivation).
- **Read:** not read (ADS has no abstract). Read it before the paper uses the Ro ~ 2 argument.

**Zoccali, M., Renzini, A., Ortolani, S., Greggio, L., et al. 2003, A&A, 399, 931.** "Age and metallicity distribution of the Galactic bulge from extensive optical and near-IR stellar photometry." [doi:10.1051/0004-6361:20021604](https://doi.org/10.1051/0004-6361:20021604), arXiv:astro-ph/0210660
- **Used:** the bulge is old, ~8–10 Gyr.
- **Used for:** P34 `romrot_v0` bulge ages.
- **Read:** not recorded (P34).

## Spot growth and lifetime: the Sun

**Norton, A. A., Jones, E. H., Linton, M. G., & Leake, J. E. 2017, ApJ, 842, 3.** "Magnetic Flux Emergence and Decay Rates for Preceder and Follower Sunspots Observed with HMI." [doi:10.3847/1538-4357/aa7052](https://doi.org/10.3847/1538-4357/aa7052), arXiv:1705.02053
- **Used:**
  - The mean signed flux emergence rate is 7.1×10¹⁹ Mx h⁻¹, for a mean peak flux of 5.9×10²¹ Mx (abstract). Our arithmetic gives about 3.5 days to reach peak.
  - The emergence rate scales with peak flux to the 0.36 power (abstract; Sec. 1 lists earlier rates).
- **Used for:** P77: keep the 2-day minimum growth time (Rae, 2026-12-14).
- **Used for:** P34 `romrot_v1` (2026-12-14): growth time of at least 2 d.
- **Read:** abstract and introduction.

**Weber, M. A., Schunker, H., Jouve, L., & Işık, E. 2023, Space Sci. Rev., 219, 63.** "Understanding Active Region Origins and Emergence on the Sun and Other Cool Stars." [doi:10.1007/s11214-023-01006-5](https://doi.org/10.1007/s11214-023-01006-5), arXiv:2306.06536
- **Used:**
  - Active regions keep gaining flux for 1.7 ± 0.1 days on average, longer for stronger regions (Sec. 2, Fig. 2; method in Appendix A).
  - Citing Harvey (1993, Ch. 3, Table III): rise times of 1–2 days for small active regions and 3–4 days for large ones.
- **Used for:** P77: keep the 2-day minimum growth time (Rae, 2026-12-14).
- **Used for:** P34 `romrot_v1` (2026-12-14): growth time max(2 d, decay / 5) for every star.
- **Read:** Sec. 1–2 as full text; other sections searched.

## Spot growth and lifetime: other stars

**Barnes, J. R., Jeffers, S. V., Haswell, C. A., Jones, H. R. A., et al. 2017, MNRAS, 471, 811.** "Surprisingly different star-spot distributions on the near equal-mass equal-rotation-rate stars in the M dwarf binary GJ 65 AB." [doi:10.1093/mnras/stx1482](https://doi.org/10.1093/mnras/stx1482)
- **Used:** Doppler images of M dwarfs rotating in 0.23–0.31 d show spot patterns that persist over about 3 days (abstract).
- **Used for:** P77: lifetimes in days at 0.3 and 1 d.
- **Used for:** P34 `romrot_v1` (2026-12-14): the lower end (3 d) of the per-star floor on spot decay time.
- **Read:** abstract only.

**Basri, G., Streichenberger, T., McWard, C., Edmond IV, L., et al. 2022, ApJ, 924, 31.** "A New Method for Estimating Starspot Lifetimes Based on Autocorrelation Functions." [doi:10.3847/1538-4357/ac3420](https://doi.org/10.3847/1538-4357/ac3420)
- **Used:**
  - Faster rotators have spots that last more rotations, but not more days.
  - Cooler stars have longer physical spot lifetimes (abstract).
  - The first-ACF-peak height maps to lifetime in rotations: below 0.4 means 1–4 rotations; above 0.7 means 15 or more.
- **Used for:** P77: lifetimes set in days at short periods. Also relevant to ACF-based features and the lifetime-scatter result (P77 analysis).
- **Used for:** P34 `romrot_v1` (2026-12-14): lifetimes have a floor in days, since faster rotators' spots last more rotations but not more days.
- **Used for:** P85 `romrot_v1b` (2026-12-15): context for the calibration, not its target. Their lifetime L_rot is the full duration of a model spot that grows linearly for half its life and then decays linearly (Sec. 2.4, models of BS20 with 6 spots, i = 60°), inferred from ACF peak heights (Sec. 2.5), so it is a third quantity, neither Giles' τ_AR nor our Gaussian decay time. Fig. 15: at a given temperature L_rot falls with P (about 15–30 rotations at 5–10 d to 3–8 at 30–40 d); Sec. 3.2: L_day is roughly constant (50–250 d, log-normal), and its lower boundary follows L_day ≈ P (Fig. 12). Sec. 3.3: differential rotation and short baselines push inferred lifetimes down, as shear does to our τ_ACF.
- **Used for:** P96 `romrot_v1c` (2026-12-15): Sec. 3.2's L_day roughly constant in days (50–250 d, log-normal) supports the `days` lifetime mode for slow rotators; their L_day is a different lifetime definition from our decay time, so it motivates the mode rather than setting its values. No new reading beyond P85's.
- **Read:** Sec. 1, 2.4, 3.1–3.3 (partly) and Figs. 12, 15 from the arXiv HTML (arXiv:2110.13284), P85 2026-12-15. Earlier: abstract only.

**Giles, H. A. C., Collier Cameron, A., & Haywood, R. D. 2017, MNRAS, 472, 1618.** "A Kepler study of starspot lifetimes with respect to light-curve amplitude and spectral type." [doi:10.1093/mnras/stx1931](https://doi.org/10.1093/mnras/stx1931), arXiv:1707.08583
- **Used:** spot decay times from ACFs fitted with apodised periodic functions; decay time grows with spot size and depends strongly on Teff (abstract).
- **Used for:** P34 `romrot_v0`: τ_spot per spectral type, from 1–4 P for F stars up to 5–20 P for M dwarfs, through the GP quality factor Q1 = π τ_spot / P.
- **Used for:** P34 `romrot_v1` (2026-12-14): the same per-type lifetimes in rotations, now as the decay time of butterpy spots (`tools/make_romrot_v1.py`). What we could read supports only the ordering: their decay time τ_AR is the e-folding time of the ACF envelope, in days (Sec. 3.1, Eq. 1), measured on two samples at P = 9.5–10.5 d and 19.5–20.5 d (Sec. 2); stars hotter than ~6200 K have τ_AR under 100 d, up to a third of cooler stars' (Sec. 4.2). An ACF e-folding time is not the same as our spot-area decay time.
- **Used for:** P85 `romrot_v1b` (2026-12-15): the definition we calibrate to. τ_AR is the e-folding time of Eq. 2, exp(−t/τ)(A cos 2πt/P + B cos 4πt/P + y0), fitted to the ACF only up to a lag of 2.5 P (Sec. 3.1–3.2; τ starts from Eq. 6; hard lower limit 1 d). We fit the same model by least squares (`spot_sim.acf_efold_time`) and convert each per-type τ_ACF target to a spot decay time. Per-type values were read from Fig. 5 (lower panels), digitised by marker colour (`reports/2026-12-15_p85-romrot-lifetimes/digitise_giles.py`, ~60% of markers recovered): 16–84% of τ_AR/P at P ≈ 10 d is F 1.4–5.8, G 2.7–10.7, K 4.1–14.3 (M: 4 stars); at P ≈ 20 d, F 1.5–3.3, G 1.0–3.6, K 1.6–6.9, M 1.7–9.2. τ_AR in days changes little between the two samples (K median 73 vs 69 d). Fig. 8 shows τ_AR rising with RMS within each type (10–400 d).
- **Used for:** P96 `romrot_v1c` (2026-12-15): the evidence for the `days` lifetime mode. Fig. 5 (digitised in P85) gives the same τ_AR in days at P ≈ 10 and 20 d (K median 73 vs 69 d), so lifetimes in rotations halve between the two; the `days` mode therefore holds the target τ_ACF constant in days above P = 10 d (`tools/make_romrot_v1c.py`, `P_SLOW_DAYS`). No new reading beyond P85's.
- **Read:** full text from the arXiv HTML rendering (ar5iv), including Figs. 4, 5 and 8, Eq. 8 (P85, 2026-12-15). Earlier: abstract (2026-12-14 backfill); Sec. 2–3.1 and part of 4.2 (P34 v1).

**Ioannidis, P., & Schmitt, J. H. M. M. 2020, A&A, 644, A26.** "Keeping up with the cool stars: one TESS year in the life of AB Doradus." [doi:10.1051/0004-6361/202038175](https://doi.org/10.1051/0004-6361/202038175), arXiv:2010.16273
- **Used:** typical spot lifetimes on AB Dor (P ≈ 0.51 d) are 10–20 days, or about 20–40 rotations (abstract; Sec. 4.3, which models lifetimes of 6, 12 and 24 days).
- **Used for:** P77: a standard decay time of 5 days, with 2–50 days tested, at 0.3 and 1 d (Rae, 2026-12-14).
- **Used for:** P34 `romrot_v1` (2026-12-14): the upper end (20 d) of the per-star floor on spot decay time, log-uniform in 3–20 d.
- **Read:** abstract and Sec. 4.3.

**Kumbhakar, R., Mondal, S., Ghosh, S., Ram, D., et al. 2025, ApJ, 994, 150.** "Probing Starspot Dynamics on the Active M Dwarf TIC 272272592: A Multiyear TESS Study." [doi:10.3847/1538-4357/ae072c](https://doi.org/10.3847/1538-4357/ae072c)
- **Used:** on an M dwarf rotating in 1.22 d, spot groups persist for years, with a mean total spot size of 4.4–5.7% per sector (abstract; unit as reported, check before quoting).
- **Used for:** P77: long spot lifetimes in days on fast-rotating M dwarfs. It is also a real-star covering fraction for comparison with our simulated stars (0.13% standard, 1.2% at 200 spots).
- **Read:** abstract only.

**Namekata, K., Maehara, H., Notsu, Y., Toriumi, S., et al. 2019, ApJ, 871, 187.** "Lifetimes and Emergence/Decay Rates of Star Spots on Solar-type Stars Estimated by Kepler Data in Comparison with Those of Sunspots." [doi:10.3847/1538-4357/aaf471](https://doi.org/10.3847/1538-4357/aaf471), arXiv:1811.10782
- **Used:**
  - 56 starspots on Kepler solar-type stars (P = 2–16 d) have lifetimes of 10–350 days, with maximum areas of 0.1–2.3% of the solar hemisphere (Table 1; Sec. 3).
  - Emergence rates follow the solar scaling and are similar to decay rates, unlike on the Sun (Sec. 3.2–3.4, Fig. 8).
  - From Table 1 (peak flux ÷ emergence rate), we derived growth times of about 20–70 days, with one near 220, for the 9 rows shown in the arXiv HTML. This is our arithmetic, not the paper's.
- **Used for:** P77: kept growth at a fifth of the decay time, which matches these large spots.
- **Read:** full text, but only 10 rows of Table 1, 9 of them with growth rates. The full table is in the journal version.

**Wolter, U., Schmitt, J. H. M. M., & van Wyk, F. 2005, A&A, 435, 261.** "Doppler imaging of Speedy Mic using the VLT: fast spot evolution on a young K-dwarf star." [doi:10.1051/0004-6361:20042239](https://doi.org/10.1051/0004-6361:20042239), arXiv:astro-ph/0504104
- **Used:**
  - On Speedy Mic (P = 0.38 d), several spot groups are preserved after 13 rotations (about 5 days), while others weaken or reshape (Discussion).
  - Spots about 10° across on AB Dor emerge and decay over a few days (secondary, citing Donati & Collier Cameron 1997 and Donati et al. 1999).
- **Used for:** P77: lifetimes in days at 0.3 and 1 d.
- **Used for:** P34 `romrot_v1` (2026-12-14): the per-star floor on spot decay time (3–20 d).
- **Read:** Introduction and Discussion, as full text.

## Starspots on M dwarfs: covering fraction, spot size, distribution
Gathered 2026-12-14 for whether P77 needs M-dwarf-like stars. Our standard star is 0.13% covered, with spots under about 2° in radius.

**Araújo, A., Lima, C., Menezes, F., & Valio, A. 2025, ApJL, 985, L28.** "Starspot Area Coverage: Correlation with Age and Spectral Type in FGK and M Stars." [doi:10.3847/2041-8213/add338](https://doi.org/10.3847/2041-8213/add338)
- **Used:** transit mapping of 11 FGK and M stars gives average spot coverage of 4–29%, falling with age (abstract).
- **Used for:** P77: the range of real covering fractions.
- **Read:** abstract only.

**Barnes, J. R., Jeffers, S. V., Jones, H. R. A., Pavlenko, Ya. V., et al. 2015, ApJ, 812, 42.** "Starspot Distributions on Fully Convective M Dwarfs: Implications for Radial Velocity Planet Searches." [doi:10.1088/0004-637X/812/1/42](https://doi.org/10.1088/0004-637X/812/1/42), arXiv:1509.05284
- **Used:**
  - Doppler images of GJ 791.2A (M4.5) and LP 944-20 (M9) show low-contrast spots (spot–photosphere temperature difference 300 and 200 K), mostly at high latitudes, with mean filling 3% and 1.5% (abstract).
  - Such spots likely explain the low photometric amplitudes of late M dwarfs (abstract).
  - Early M dwarfs are more uniformly spotted than F–K stars (Sec. 1, citing earlier Doppler images).
- **Used for:** P77: whether to add M-dwarf-like spot patterns.
- **Read:** abstract and Sec. 1–3.

**Cao, L., & Pinsonneault, M. H. 2022, MNRAS, 517, 2165.** "Star-spots and magnetism: testing the activity paradigm in the Pleiades and M67." [doi:10.1093/mnras/stac2706](https://doi.org/10.1093/mnras/stac2706), arXiv:2209.10549
- **Used:**
  - APOGEE two-temperature fits give a mean spot filling fraction of 0.248 ± 0.005 for active Pleiades stars, saturating at low Rossby number and declining for slower rotators (abstract; fitting functions in Rossby number).
  - Main-sequence GK stars in M67 give 0.030 ± 0.008.
  - The sample stops near M3 (G_BP − G_RP < 2.5).
- **Used for:** P77: real covering fractions; a possible link from rotation to covering fraction.
- **Read:** abstract and Sec. 2, partly.

**Fang, X.-S., Zhao, G., Zhao, J.-K., Chen, Y.-Q., et al. 2016, MNRAS, 463, 2494.** "Stellar activity with LAMOST – I. Spot configuration in Pleiades." [doi:10.1093/mnras/stw1923](https://doi.org/10.1093/mnras/stw1923), arXiv:1608.05452
- **Used:**
  - TiO band depths imply spot coverage of about 50% on many K and M Pleiades members, saturating at 40–50% in fast rotators (abstract).
  - Some M stars with high coverage show little or no light variation, consistent with many small spots (abstract).
- **Used for:** P77: real covering fractions; high coverage does not imply a large amplitude.
- **Read:** abstract and introduction.

**Jackson, R. J., & Jeffries, R. D. 2013, MNRAS, 431, 1883.** "On the relationship between the size and surface coverage of starspots on magnetically active low-mass stars." [doi:10.1093/mnras/stt304](https://doi.org/10.1093/mnras/stt304), arXiv:1302.4202
- **Used:**
  - Active M0–M4 dwarfs in NGC 2516 have I-band amplitudes of only 0.01–0.02 mag, and about half show no modulation at all (Sec. 1, citing Jackson & Jeffries 2012 and Irwin et al. 2007).
  - A model of randomly placed spots that matches these amplitudes, with a filling factor near 0.5, needs a spot scale of 3.5 (+2, −1)° (about 25,000 km), similar to large sunspot groups (abstract; Sec. 2).
- **Used for:** P77: "many small spots, high coverage, low amplitude" as an M-dwarf configuration to simulate.
- **Read:** abstract and Sec. 1–2.

**Morin, J., Donati, J.-F., Forveille, T., Delfosse, X., et al. 2008, MNRAS, 384, 77.** "The stable magnetic field of the fully convective star V374 Peg." [doi:10.1111/j.1365-2966.2007.12709.x](https://doi.org/10.1111/j.1365-2966.2007.12709.x), arXiv:0711.1418
- **Used:** this fully convective M4 star (P ≈ 0.44 d) has spots of much lower contrast and coverage than earlier-type stars rotating as fast. Its field is stable for a year, and its differential rotation is about a tenth of the Sun's (abstract).
- **Used for:** P77: M-dwarf-like stars should have near-solid-body rotation and long-lived patterns.
- **Read:** abstract and introduction.

**Murray, C. A., Garcia, L., Rackham, B. V., Berta-Thompson, Z., et al. 2026, ApJL, 1003, L45.** "A Panchromatic JWST Spectrum of a Giant Starspot on the Fully Convective M Dwarf TOI-3884." [doi:10.3847/2041-8213/ae6fb6](https://doi.org/10.3847/2041-8213/ae6fb6), arXiv:2603.15414
- **Used:** a persistent giant spot of radius 0.576 R★ sits at latitude −84.7°, on a star with P = 11.10 d seen nearly pole-on (abstract).
- **Used for:** P77: the extreme "one giant polar spot" case. Our small-spot formula is off by about 5% in amplitude at this size, from an exact surface integration (2026-12-14).
- **Read:** abstract only.

**Rackham, B. V., Apai, D., & Giampapa, M. S. 2018, ApJ, 853, 122.** "The Transit Light Source Effect: False Spectral Features and Incorrect Densities for M-dwarf Transiting Planets." [doi:10.3847/1538-4357/aaa08c](https://doi.org/10.3847/1538-4357/aaa08c), arXiv:1711.05691
- **Used:**
  - For a given variability amplitude, the spot covering fraction depends strongly on spot size: many small spots hide a large coverage (Sec. 2–3; Table 3 gives covering fractions consistent with 1% I-band variability for "giant" and "solar-like" spots).
  - A linear mapping from amplitude to covering fraction underestimates coverage (abstract).
  - 1–3% of M dwarfs may have covering fractions of 10% or more (Sec. 1, secondary).
- **Used for:** P77: amplitude and covering fraction are separate knobs; spot size matters.
- **Read:** abstract, Sec. 1, and Table 3, partly.

**Waalkes, W. C., Berta-Thompson, Z. K., Newton, E. R., Mann, A. W., et al. 2024, ApJ, 962, 97.** "Quantifying the Transit Light Source Effect: Measurements of Spot Temperature and Coverage on the Photosphere of AU Microscopii with High-resolution Spectroscopy and Multicolor Photometry." [doi:10.3847/1538-4357/ad0bed](https://doi.org/10.3847/1538-4357/ad0bed), arXiv:2310.17043
- **Used:**
  - AU Mic (M1, P ≈ 4.8 d) is 39 ± 4% covered by spots at about 3000 K, against a 4000 K photosphere. The coverage changes by only ±5.1% over a rotation (abstract).
  - Photometric amplitude only gives a lower limit on coverage, and it shrinks toward longer wavelengths (Sec. 1).
- **Used for:** P77: a mostly axisymmetric spot coverage; the chromatic Roman idea (P82).
- **Read:** abstract and Sec. 1.

**Wanderley, F., Cunha, K., Souto, D., Smith, V. V., et al. 2023, ApJ, 951, 90.** "Stellar Characterization and Radius Inflation of Hyades M-dwarf Stars from the APOGEE Survey." [doi:10.3847/1538-4357/acd4bd](https://doi.org/10.3847/1538-4357/acd4bd)
- **Used:** inflated radii of Hyades M dwarfs fit SPOTS models with up to 20% coverage for 76% of stars, and 20–40% for the most inflated (abstract).
- **Used for:** P77: real covering fractions.
- **Read:** abstract only.

## Quiet-star noise pool (P102)

**Brasseur, C. E., Phillip, C., Fleming, S. W., Mullally, S. E., et al. 2019,** "Astrocut: Tools for creating cutouts of TESS images", Astrophysics Source Code Library, ascl:1905.007 (TESScut service; checked on ADS, 2019ascl.soft05007B).
- **Used:** the TESScut sector API (FFI sectors on silicon at a position, through the latest sector MAST serves).
- **Used for:** P102: the geometric coverage signature of the all-sky catalogue parent, at each sampling-cone centre (`tools/quiet_stars/products.py`). Replaced tess-point here, whose installed copy (0.8.0) stops at S83.
- **Read:** API documentation.

**Christiansen, J. L., McElroy, D. L., Harbut, M., Ciardi, D. R., et al. 2025, PSJ, 6, 186.** "The NASA Exoplanet Archive and Exoplanet Follow-up Observing Program: Data, Tools, and Usage." [doi:10.3847/PSJ/ade3c2](https://doi.org/10.3847/PSJ/ade3c2), arXiv:2506.03299
- **Used:** the archive's TAP tables `toi` (TIC of every TOI, all dispositions) and `pscomppars` (confirmed-planet hosts).
- **Used for:** P102: removing TOIs and known planet hosts from the quiet-star parent sample (8,183 TOIs on 2026-12-16).
- **Used for (P138, 2026-12-22):** the TESS planet-candidate list (TAP table `toi`): none of the 91 flagged quiet stars has an entry within 63 arcsec.
- **Read:** not read. Citation verified only.

**Guerrero, N. M., Seager, S., Huang, C. X., Vanderburg, A., et al. 2021, ApJS, 254, 39.** "The TESS Objects of Interest Catalog from the TESS Prime Mission." [doi:10.3847/1538-4365/abefe1](https://doi.org/10.3847/1538-4365/abefe1), arXiv:2103.12538
- **Used:** the TOI catalogue (queried through the NASA Exoplanet Archive, which serves the live version).
- **Used for:** P102: TOIs removed from the quiet-star parent sample, false positives included, to be safe.
- **Read:** not read. Citation verified only.

**Kovács, G., Zucker, S., & Mazeh, T. 2002, A&A, 391, 369.** "A box-fitting algorithm in the search for periodic transits." [doi:10.1051/0004-6361:20020802](https://doi.org/10.1051/0004-6361:20020802), arXiv:astro-ph/0206099
- **Used:** the BLS method, through astropy's `BoxLeastSquares` (objective "snr").
- **Used for:** P102: the box-dip search (`noise_pool.box_dip_search`) that sends eclipsing or transiting pilot stars to `variable` (future labelled periodic variables with their true, orbital period; Rae, 2026-12-16).
- **Used for (P138, 2026-12-22):** the folded part of the eclipse check on the quiet-star pool (`claude_files/eclipse_screen.py`), again through astropy's `BoxLeastSquares`.
- **Read:** not read. Citation verified only.

**Lindegren, L., Klioner, S. A., Hernández, J., Bombrun, A., et al. 2021, A&A, 649, A2.** "Gaia Early Data Release 3. The astrometric solution." [doi:10.1051/0004-6361/202039709](https://doi.org/10.1051/0004-6361/202039709), arXiv:2012.03380
- **Used:** RUWE as the goodness-of-fit indicator, with the conventional RUWE > 1.4 limit for a possibly non-single source.
- **Used for:** P102: the `high_ruwe` flag (recorded, not class-changing).
- **Read:** not read. Citation verified only; the 1.4 value is the community convention from the Gaia DPAC technical note (Lindegren 2018, GAIA-C3-TN-LU-LL-124), not yet checked by us.

**Ochsenbein, F., Bauer, P., & Marcout, J. 2000, A&AS, 143, 23.** "The VizieR database of astronomical catalogues." [doi:10.1051/aas:2000169](https://doi.org/10.1051/aas:2000169), arXiv:astro-ph/0002122
- **Used:** VizieR (CfA mirror, ASU-TSV cone queries) for TIC v8.2, Gaia DR3, VSX and the Prša et al. 2022 table.
- **Used for:** P102 catalogue queries (the CDS TAP service hung on 2026-12-16).
- **Read:** not read. Citation verified only.

**Prša, A., Kochoska, A., Conroy, K. E., Eisner, N., et al. 2022, ApJS, 258, 16.** "TESS Eclipsing Binary Stars. I. Short-cadence Observations of 4584 Eclipsing Binaries in Sectors 1-26." [doi:10.3847/1538-4365/ac324a](https://doi.org/10.3847/1538-4365/ac324a), arXiv:2110.13382. VizieR J/ApJS/258/16.
- **Used:** the TIC IDs of the 4,584 TESS EBs (VizieR table `tess-ebs`).
- **Used for:** P102: the `eb_catalog` flag (puts a candidate in `variable`). Also P27 (validation-set EBs; entry added in this backfill).
- **Read:** not read. Citation verified only.

**Watson, C. L., Henden, A. A., & Price, A. 2006, SASS, 25, 47.** "The International Variable Star Index (VSX)." ADS 2006SASS...25...47W (no DOI). VizieR B/vsx.
- **Used:** VSX entries within 3″ (the star itself: `vsx_variable`) and within 42″ (a variable neighbour: `variable_neighbour`, unless more than ~5 mag fainter by VSX's max magnitude).
- **Used for:** P102 catalogue flags.
- **Used for (P142, 2026-12-22):** the second independent period check of the training list (rows brighter than 15 mag with a period), and catalogued variables within 126″ of each star.

- **Used for (P138, 2026-12-22):** looked up around the 91 flagged quiet stars (63 arcsec): five variable neighbours, none closer than 41 arcsec.
- **Used for (P164, 2026-12-23):** variables within 10 arcmin of the same stars, from the AAVSO interface (names, types, periods, epochs).
- **Read:** not read. Citation verified only.
- **Used for (P135, 2026-12-22):** the independent period check of the larger periodic-variable sample (nearest entry with a period within 10″).
- **Used for (P102, 2026-12-16):** type and period of VSX entries 3–42″ from each drawn star, for the variable-neighbour leak test (`nb_variables.py`); VSX ΔG uses the catalogue maximum (mixed bands).

## Other periodic variables (P103)

**Barac, N., Bedding, T. R., Murphy, S. J., & Hey, D. R. 2022, MNRAS, 516, 2080.** "Revisiting bright δ Scuti stars and their period-luminosity relation with TESS and Gaia DR3." [doi:10.1093/mnras/stac2132](https://doi.org/10.1093/mnras/stac2132), arXiv:2207.00343
- **Used for:** P103: candidate truth catalogue of TESS dominant periods for bright δ Sct stars (P99 pulsators). Not yet used for data.
- **Read:** title and ADS record only.

**Clementini, G., Ripepi, V., Garofalo, A., Molinaro, R., et al. 2023, A&A, 674, A18.** "Gaia Data Release 3. Specific processing and validation of all-sky RR Lyrae and Cepheid stars: The RR Lyrae sample." [doi:10.1051/0004-6361/202243964](https://doi.org/10.1051/0004-6361/202243964), arXiv:2206.06278
- **Used:** fundamental-mode period `PF` from `vari_rrlyrae` (VizieR `I/358/vrrlyr`) as truth for the TESS RRab probe star.
- **Used for:** P103 probe; recommended RR Lyrae truth catalogue for P99. P174 stage 2 (2026-12-22): periods of RR Lyrae stars near rotators, matched with second periods.
- **Used for (P135, 2026-12-22):** truth periods (`PF`, `P1O`) of the RRab and RRc stars in the larger sample, kept only where a non-Gaia VSX period agrees within 1%.
- **Used for (P142, 2026-12-22):** the same periods for the RR Lyrae stars of the training list, checked against ASAS-SN or a non-Gaia VSX period (1%).
- **Used for (P164, 2026-12-23):** periods of RR Lyrae stars near the same stars (table `vari_rrlyrae`).
- **Read:** title and ADS record only; the table itself.

**Gaia Collaboration, De Ridder, J., Ripepi, V., Aerts, C., et al. 2023, A&A, 674, A36.** "Gaia Data Release 3. Pulsations in main sequence OBAF-type stars." [doi:10.1051/0004-6361/202243767](https://doi.org/10.1051/0004-6361/202243767), arXiv:2206.06075
- **Used:** dominant frequency `Freq1` of `vari_ms_oscillator` (VizieR `I/358/vmsosc`) as truth for the γ Dor and δ Sct probe stars. The abstract stresses that these stars are multiperiodic, low-amplitude and sparsely sampled by Gaia, so periods need a TESS check.
- **Used for:** P103 probe; candidate γ Dor / δ Sct truth for P99 (with a TESS periodogram check).
- **Used for (P135, 2026-12-22):** `Freq1` as the independent check on the TESS frequencies of Hey & Aerts 2024.
- **Used for (P142, 2026-12-22):** `Freq1` as the label period of the γ Dor, SPB and δ Sct training stars; the TESS period of Hey & Aerts 2024 is the second value.
- **Read:** abstract.

**Gootkin, K., Hon, M., Huber, D., Hey, D. R., et al. 2024, ApJ, 972, 137.** "A New Catalog of 100,000 Variable TESS A-F Stars Reveals a Correlation between δ Scuti Pulsator Fraction and Stellar Rotation." [doi:10.3847/1538-4357/ad5282](https://doi.org/10.3847/1538-4357/ad5282), arXiv:2405.19388
- **Used:** 103,810 TESS stars variable at 5–24 c/d from 30-min light curves of sectors 1–26, T ≤ 11.25 (abstract).
- **Used for:** P103: recommended δ Sct truth catalogue for P99. The table hasn't been opened yet.
- **Read:** abstract.

**Hey, D., & Aerts, C. 2024, A&A, 688, A93.** "Confronting sparse Gaia DR3 photometry with TESS for a sample of around 60 000 OBAF-type pulsators." [doi:10.1051/0004-6361/202450489](https://doi.org/10.1051/0004-6361/202450489), arXiv:2405.01539. VizieR J/A+A/688/A93.
- **Used:** dominant TESS frequency `f1TESS`, predicted class and amplitudes from `table3` (58,970 stars, first two years of TESS).
- **Used for:** P135 (P114, 2026-12-22): truth for the γ Dor and δ Sct stars of the larger periodic-variable sample, kept only where Gaia DR3's `Freq1` agrees within 0.02 c/d.
- **Used for (P142, 2026-12-22):** `f1TESS`, `A1TESS` and class of the γ Dor, SPB and δ Sct training stars, kept only where Gaia agrees within 0.02 c/d and 3%.
- **Read:** abstract and the VizieR column descriptions.

**Lebzelter, T., Mowlavi, N., Lecoeur-Taibi, I., Trabucchi, M., et al. 2023, A&A, 674, A15.** "Gaia Data Release 3. The second Gaia catalogue of long-period variable candidates." [doi:10.1051/0004-6361/202244241](https://doi.org/10.1051/0004-6361/202244241), arXiv:2206.05745
- **Used:** `Freq` of `vari_long_period_variable` (VizieR `I/358/vlpv`) as truth for the two red-giant semi-regular probe stars (36 d, 56 d; TESS northern CVZ).
- **Used for:** P103: candidate truth for red-giant semi-regulars < 100 d in TESS (P99).
- **Used for (P135, 2026-12-22):** truth periods of the red-giant semi-regulars near the ecliptic poles, kept only where a non-Gaia VSX period agrees within 15%.
- **Used for (P142, 2026-12-22):** red giants of the training list, kept only where every other catalogue period agrees within 15%.
- **Read:** title and ADS record only.

**Matijevič, G., Prša, A., Orosz, J. A., Welsh, W. F., et al. 2012, AJ, 143, 123.** "Kepler Eclipsing Binary Stars. III. Classification of Kepler Eclipsing Binary Light Curves with Locally Linear Embedding." [doi:10.1088/0004-6256/143/5/123](https://doi.org/10.1088/0004-6256/143/5/123), arXiv:1204.2113
- **Used:** the morphology parameter, one number measuring the "detachedness" of an EB light curve (abstract); Prša+2022's `Morph` column. The cut points we use (< 0.5 detached, 0.5–0.7 semi-detached, > 0.7 overcontact/ellipsoidal) are our convention, not checked in the text.
- **Used for:** P103: splitting TESS EBs into the label rule's classes.
- **Read:** abstract.

**Maxted, P. F. L. 2016, A&A, 591, A111.** "ellc: A fast, flexible light curve model for detached eclipsing binary stars and transiting exoplanets." [doi:10.1051/0004-6361/201628579](https://doi.org/10.1051/0004-6361/201628579), arXiv:1603.08484
- **Used for:** P103: considered as the simulator for P99's synthetic EBs and judged unnecessary (it needs a Fortran build; a two-Gaussian eclipse model suffices for an ACF method).
- **Read:** title and ADS record only.

**Mowlavi, N., Holl, B., Lecoeur-Taïbi, I., Barblan, F., et al. 2023, A&A, 674, A16.** "Gaia Data Release 3. The first Gaia catalogue of eclipsing-binary candidates." [doi:10.1051/0004-6361/202245330](https://doi.org/10.1051/0004-6361/202245330), arXiv:2211.00929
- **Used for:** P103: recommended top-up source of long-period (> 10 d) training EBs for P99, and the two-Gaussian eclipse model family proposed for synthetic EBs. Not yet used for data. P174 stage 2 (2026-12-22): periods of eclipsing binaries near rotators, matched with second periods.
- **Used for (P135, 2026-12-22):** period, eclipse depths and widths (VizieR `I/358/veb`) of 45 fainter and longer-period detached EBs, kept only where a non-Gaia VSX period agrees within 1%; also a factor-of-two check on the Prša+2022 periods.
- **Used for (P142, 2026-12-22):** detached and contact systems of the training list (`I/358/veb`): period, depths, and the phases of the two eclipses, which show whether the light curve really repeats at half the orbit.

- **Used for (P138, 2026-12-22):** looked up around the 91 flagged quiet stars (63 arcsec, VizieR `I/358/veb`): one entry, 59 arcsec from a star flagged for another reason.
- **Used for (P164, 2026-12-23):** periods, reference times and eclipse phases of eclipsing binaries near stars with a reported period below 1 d (table `vari_eclipsing_binary`), to show that the signal is theirs.
- **Read:** title and ADS record only.

**Prša, A., Conroy, K. E., Horvat, M., Pablo, H., et al. 2016, ApJS, 227, 29.** "Physics Of Eclipsing Binaries. II. Toward the Increased Model Fidelity." [doi:10.3847/1538-4365/227/2/29](https://doi.org/10.3847/1538-4365/227/2/29), arXiv:1609.08135
- **Used for:** P103: PHOEBE 2 considered as the EB simulator for P99 and judged too heavy for the need.
- **Read:** abstract.

**Ripepi, V., Clementini, G., Molinaro, R., Leccia, S., et al. 2023, A&A, 674, A17.** "Gaia Data Release 3. Specific processing and validation of all sky RR Lyrae and Cepheid stars: The Cepheid sample." [doi:10.1051/0004-6361/202243990](https://doi.org/10.1051/0004-6361/202243990), arXiv:2206.06212
- **Used:** `PF` and `Class` (DCEP / T2CEP) of `vari_cepheid` (VizieR `I/358/vcep`) for choosing Cepheid probe stars.
- **Used for:** P103; recommended Cepheid truth catalogue for P99.
- **Used for (P135, 2026-12-22):** truth periods of the classical and type II Cepheids, same VSX check.
- **Used for (P142, 2026-12-22):** Cepheids of the training list, checked against ASAS-SN or a non-Gaia VSX period (1%).
- **Read:** title and ADS record only; the table itself.

**Soszyński, I., Udalski, A., Szymański, M. K., Kubiak, M., et al. 2013, AcA, 63, 21.** "The Optical Gravitational Lensing Experiment. The OGLE-III Catalog of Variable Stars. XV. Long-Period Variables in the Galactic Bulge." arXiv:1304.2787
- **Used:** the README of `ogle3/OIII-CVS/blg/lpv/`: file list (`OSARGs.dat`, `SRVs.dat`, `Miras.dat`, `ident.dat`), formats (primary, secondary and tertiary periods) and sizes (HTTP headers).
- **Used for:** P103: what fetching OSARG/SRV truth would take (the OGLE-IV `blg/lpv` that `tools/fetch_ogle_truth.py` reads holds only Miras).
- **Read:** the catalogue README only.

## Stars with more than one period (P174)

Entries checked against ADS on 2026-12-22. See also Aigrain 2015, Boyle 2026, Douglas 2017, Fetherolf 2023, Reinhold 2013, Santos 2019 and 2021 above.

**Colman, I. L., Huber, D., Bedding, T. R., Kuszlewicz, J. S., et al. 2017, MNRAS, 469, 3802.** "Evidence for compact binary systems around Kepler red giants." [doi:10.1093/mnras/stx1056](https://doi.org/10.1093/mnras/stx1056), arXiv:1705.00621
- **Used:** 168 Kepler red giants with an extra strong peak: 87 (52%) are chance alignments by a pixel test, the rest could not be separated within 4″.
- **Used for:** P174 stage 1 (2026-12-22): the neighbour share in the causes table.
- **Read:** abstract, method and results sections; not the appendix tables.

**Jenkins, J. M., Caldwell, D. A., Chandrasekaran, H., Twicken, J. D., et al. 2010, ApJL, 713, L87.** "Overview of the Kepler Science Processing Pipeline." [doi:10.1088/2041-8205/713/2/L87](https://doi.org/10.1088/2041-8205/713/2/L87), arXiv:1001.0258
- **Used:** the pipeline behind the Kepler long-cadence light curves (SAP and PDCSAP, from MAST).
- **Used for:** P174 Kepler check (2026-12-22): 573 light curves of 33 stars, to test whether the second signals seen with TESS belong to the stars.
- **Read:** abstract (ADS).

**Coughlin, J. L., Thompson, S. E., Bryson, S. T., Burke, C. J., et al. 2014, AJ, 147, 119.** "Contamination in the Kepler Field. Identification of 685 KOIs as False Positives via Ephemeris Matching Based on Q1-Q12 Data." [doi:10.1088/0004-6256/147/5/119](https://doi.org/10.1088/0004-6256/147/5/119), arXiv:1401.1240
- **Used:** 12% of Kepler planet candidates share a period with another source (~35% after correcting for incompleteness); contamination reaches far beyond the aperture for bright stars.
- **Used for:** P174 stage 1 (2026-12-22): background for matching periods with neighbours (stage 2 plan); not quoted in the report. P174 stage 2 (2026-12-22): the idea of matching periods between neighbouring sources.
- **Used for (P164, 2026-12-23):** the idea of matching period and eclipse time between a star and its neighbours to find contamination.
- **Read:** abstract and selected passages.

**Martinez-Palomera, J., Hedges, C., & Dotson, J. 2023, AJ, 166, 265.** "Kepler Bonus: Light Curves of Kepler Background Sources." [doi:10.3847/1538-3881/ad0727](https://doi.org/10.3847/1538-3881/ad0727), arXiv:2310.17733
- **Used:** PSF light curves of single Gaia sources in Kepler pixels (606,900 sources, 406,548 of them background stars).
- **Used for:** P174 neighbour test (2026-12-22): 10 light curves of neighbours that share the second period of a rotator.
- **Read:** abstract (ADS) and the file headers.

**Hartman, Z. D., Lépine, S., & Medan, I. 2022, ApJ, 934, 72.** "Vetting the "Lobster" Diagram: Searching for Unseen Companions in Wide Binaries Using NASA Space Exoplanet Missions." [doi:10.3847/1538-4357/ac72a0](https://doi.org/10.3847/1538-4357/ac72a0), arXiv:2205.13715
- **Used:** 2,928 primaries and 2,494 secondaries of K+K wide binaries with Kepler, K2 or TESS light curves; the two components often share one TESS light curve. 73.5% of pairs with a fast rotator (P < 5 d) hold an overluminous star.
- **Used for:** P174 stage 1 (2026-12-22): background on wide pairs in one TESS light curve; not quoted in the report.
- **Read:** abstract, Secs. on light curves and results (search for the terms we needed).

**Higgins, M. E., & Bell, K. J. 2023, AJ, 165, 141.** "Localizing Sources of Variability in Crowded TESS Photometry." [doi:10.3847/1538-3881/acb20c](https://doi.org/10.3847/1538-3881/acb20c), arXiv:2204.06020
- **Used:** TESS-Localize: finds the source of a signal to better than 1/5 pixel when its amplitude is at least 5 times its error; stars more than 3 pixels outside the aperture can contaminate.
- **Used for:** P174 stage 1 (2026-12-22): what transfers to TESS, and the pixel check in the stage 2 plan.
- **Used for (P180, 2026-12-23):** background for the design: a signal's place found by fitting the light spread at the stars' positions. We do it with the light-curve files' centre of light and background instead of pixels; their code was not used.
- **Read:** abstract, method and test sections.

**Kostov, V. B., Powell, B. P., Rappaport, S. A., Borkovits, T., et al. 2022, ApJS, 259, 66.** "Ninety-seven Eclipsing Quadruple Star Candidates Discovered in TESS Full-frame Images." [doi:10.3847/1538-4365/ac5458](https://doi.org/10.3847/1538-4365/ac5458), arXiv:2202.05790
- **Used:** 97 candidates with two sets of eclipses in TESS full-frame images; only 5-10% of candidates found by eye pass the photocentre test (Sec. on vetting).
- **Used for:** P174 stage 1 (2026-12-22): the neighbour share in the causes table.
- **Read:** abstract and the vetting sections.

**Lambier, S., Metchev, S., Miles-Páez, P., Moranta, L., et al. 2025, AJ, 170, 168.** "Rotation Periods of Candidate Single Late-M Dwarfs in TESS." [doi:10.3847/1538-3881/adf195](https://doi.org/10.3847/1538-3881/adf195), arXiv:2507.10847
- **Used:** late-M dwarfs in TESS: of 172 candidate periods, 121 confirmed on the target, 3 from neighbours, 37 systematics, 12 unclear; only 12% of targets were uncrowded.
- **Used for:** P174 stage 1 (2026-12-22): background on neighbours in TESS (a sample already cleaned of crowding); not quoted in the report.
- **Read:** abstract, sample selection and vetting sections.

**Lares-Martiz, M., Oswalt, T. D., Buzasi, D. L., Boyer, K. R., et al. 2025, ApJ, 992, 172.** "Evaluating the Limits of Rotation Period Recovery Through Gyrochronology Criteria." [doi:10.3847/1538-4357/ae03a7](https://doi.org/10.3847/1538-4357/ae03a7), arXiv:2507.08266
- **Used:** Kepler light curves of 89 wide pairs blended to mimic TESS; the right periods are recovered in 88% of cases below 12 d (abstract).
- **Used for:** P174 stage 1 (2026-12-22): background on blends; not quoted in the report.
- **Read:** abstract and the blend section.

**Li, G., Van Reeth, T., Bedding, T. R., Murphy, S. J., et al. 2020, MNRAS, 491, 3586.** "Gravity-mode period spacings and near-core rotation rates of 611 γ Doradus stars with Kepler." [doi:10.1093/mnras/stz2906](https://doi.org/10.1093/mnras/stz2906), arXiv:1910.06634
- **Used:** 611 γ Dor stars, 58 of them (9.5%) with a surface rotation signal too.
- **Used for:** P174 stage 1 (2026-12-22): the pulsation row of the causes table.
- **Read:** abstract and the counts in the text.

**Lurie, J. C., Vyhmeister, K., Hawley, S. L., Adilia, J., et al. 2017, AJ, 154, 250.** "Tidal Synchronization and Differential Rotation of Kepler Eclipsing Binaries." [doi:10.3847/1538-3881/aa974d](https://doi.org/10.3847/1538-3881/aa974d), arXiv:1710.07339
- **Used:** 2,278 Kepler eclipsing binaries: 816 with rotation periods; 79% of those with orbits under 10 d are synchronised (abstract).
- **Used for:** P174 stage 1 (2026-12-22): the eclipse row of the causes table.
- **Read:** abstract and selected passages.

**Pass, E. K., Charbonneau, D., Irwin, J. M., & Winters, J. G. 2022, ApJ, 936, 109.** "Constraints on the Spindown of Fully Convective M Dwarfs Using Wide Field Binaries." [doi:10.3847/1538-4357/ac7da8](https://doi.org/10.3847/1538-4357/ac7da8), arXiv:2206.15318
- **Used:** two M dwarfs 7″ apart in one TESS pixel give periods of 0.854 and 0.748 d, told apart with ground-based data.
- **Used for:** P174 stage 1 (2026-12-22): an example of a close pair of periods from two stars; not quoted in the report.
- **Read:** abstract and the passage on that pair.

**Pedersen, M. G., & Bell, K. J. 2023, AJ, 165, 239.** "Contamination in TESS Light Curves: The Case of the Fast Yellow Pulsating Supergiants." [doi:10.3847/1538-3881/accc31](https://doi.org/10.3847/1538-3881/accc31), arXiv:2304.05706
- **Used:** 17 supergiants in the Magellanic Clouds: of 4 signals that could be located, 3 come from neighbours; contaminants more than 5 mag fainter matter, and CROWDSAP is not enough.
- **Used for:** P174 stage 1 (2026-12-22): what transfers to TESS.
- **Read:** abstract, method and results sections.

**Rappaport, S., Swift, J., Levine, A., Joss, M., et al. 2014, ApJ, 788, 114.** "M-dwarf Rapid Rotators and the Detection of Relatively Young Multiple M-Star Systems." [doi:10.1088/0004-637X/788/2/114](https://doi.org/10.1088/0004-637X/788/2/114), arXiv:1405.1493
- **Used:** 178 Kepler M dwarfs with P < 2 d; about 30 show two or more unrelated short periods, against fewer than 5 expected by chance. Kepler and Keck images support bound young multiples.
- **Used for:** P174 stage 1 (2026-12-22): published rates (30 of 178) and causes.
- **Read:** most of the text and the period table.

**Rebull, L. M., Stauffer, J. R., Bouvier, J., Cody, A. M., et al. 2016, AJ, 152, 114.** "Rotation in the Pleiades with K2. II. Multiperiod Stars." [doi:10.3847/0004-6256/152/5/114](https://doi.org/10.3847/0004-6256/152/5/114), arXiv:1606.00055
- **Used:** second periods in K2 Pleiades stars (Table 2): 200 of 759 periodic stars have several; close and well separated peaks split at ΔP/P = 0.45; amplitudes; the warning that changing spots make split peaks.
- **Used for:** P174 stage 1 (2026-12-22): rates, period ratios, colour trends, the definition. P174 K2 recovery test (2026-12-22): stars with two published periods, from the period tables.
- **Used for (P164, 2026-12-23):** TIC 440694910 is listed with two separate periods (catalogue table through VizieR).
- **Read:** most of the text; Table 2 from VizieR.

**Rebull, L. M., Stauffer, J. R., Hillenbrand, L. A., Cody, A. M., et al. 2017, ApJ, 839, 92.** "Rotation of Late-type Stars in Praesepe with K2." [doi:10.3847/1538-4357/aa6aa4](https://doi.org/10.3847/1538-4357/aa6aa4), arXiv:1703.07031
- **Used:** second periods in K2 Praesepe stars (Table 1).
- **Used for:** P174 stage 1 (2026-12-22): rates, period ratios, colour trends. P174 K2 recovery test (2026-12-22): stars with two published periods, from the period tables.
- **Read:** sections on several periods; Table 1 from VizieR.

**Rebull, L. M., Stauffer, J. R., Cody, A. M., Hillenbrand, L. A., et al. 2018, AJ, 155, 196.** "Rotation of Low-mass Stars in Upper Scorpius and ρ Ophiuchus with K2." [doi:10.3847/1538-3881/aab605](https://doi.org/10.3847/1538-3881/aab605), arXiv:1803.04440
- **Used:** second periods in Upper Sco and ρ Oph (Table 1).
- **Used for:** P174 stage 1 (2026-12-22): rates, period ratios, colour trends.
- **Read:** sections on several periods; Table 1 from VizieR.

**Rebull, L. M., Stauffer, J. R., Cody, A. M., Hillenbrand, L. A., et al. 2020, AJ, 159, 273.** "Rotation of Low-mass Stars in Taurus with K2." [doi:10.3847/1538-3881/ab893c](https://doi.org/10.3847/1538-3881/ab893c), arXiv:2004.04236
- **Used:** second periods in Taurus and foreground stars (Table 2).
- **Used for:** P174 stage 1 (2026-12-22): rates, period ratios, colour trends. P174 K2 recovery test (2026-12-22): stars with two published periods, from the period tables.
- **Read:** sections on several periods; Table 2 from VizieR.

**Rebull, L. M., Stauffer, J. R., Hillenbrand, L. A., Cody, A. M., et al. 2022, AJ, 164, 80.** "Rotation of Low-mass Stars in Upper Centaurus-Lupus and Lower Centaurus-Crux with TESS." [doi:10.3847/1538-3881/ac75f1](https://doi.org/10.3847/1538-3881/ac75f1), arXiv:2205.13083
- **Used:** the same kind of analysis with TESS in UCL/LCC (Table 2): 466 of 3,278 periodic members have several periods; possible reasons for the lower rate than in K2.
- **Used for:** P174 stage 1 (2026-12-22): rates, period ratios, and the comparison of K2 with TESS.
- **Read:** sections on the sample, contamination and several periods; Table 2 from VizieR.

**Rebull, L. M., Cody, A. M., Venuti, L., Thanvantri, S., et al. 2026, ApJ, 1013, 113.** "Rotation in the Lagoon Nebula with K2." [doi:10.3847/1538-4357/aebb2b](https://doi.org/10.3847/1538-4357/aebb2b), arXiv:2610.29006
- **Used:** K2 in the Lagoon Nebula: 325 of 414 stars periodic, about 25% of them with two or more periods, about 3% of the sample with four or more.
- **Used for:** P174 stage 1 (2026-12-22): published rates.
- **Read:** abstract and the passages on several periods.

**Simonian, G. V. A., Pinsonneault, M. H., & Terndrup, D. M. 2019, ApJ, 871, 174.** "Rapid Rotation in the Kepler Field: Not a Single Star Phenomenon." [doi:10.3847/1538-4357/aaf97c](https://doi.org/10.3847/1538-4357/aaf97c), arXiv:1809.02141
- **Used:** 59% of Kepler stars with periods of 1.5-7 d lie at least 0.3 mag above the main sequence, against 28% of the whole sample; most are taken to be synchronised binaries.
- **Used for:** P174 stage 1 (2026-12-22): common features of multi-period stars.
- **Read:** abstract and results section.

**Skarka, M., Žák, J., Fedurco, M., Paunzen, E., et al. 2022, A&A, 666, A142.** "Periodic variable A-F spectral type stars in the northern TESS continuous viewing zone. I. Identification and classification." [doi:10.1051/0004-6361/202244037](https://doi.org/10.1051/0004-6361/202244037), arXiv:2207.12922
- **Used:** A-F stars in the northern TESS CVZ: 3,025 of 5,923 variable, 1,813 classified, about 64% of those pulsating; 29 blended pairs.
- **Used for:** P174 stage 1 (2026-12-22): the pulsation row of the causes table.
- **Read:** abstract, classification and results sections.

**Skarka, M., & Henzl, Z. 2024, A&A, 688, A25.** "Periodic variable A-F spectral type stars in the southern TESS continuous viewing zone. I. Identification and classification." [doi:10.1051/0004-6361/202450711](https://doi.org/10.1051/0004-6361/202450711), arXiv:2406.12578
- **Used:** southern CVZ: blended pairs, including a wrong classification at a contamination ratio of only 0.34%.
- **Used for:** P174 stage 1 (2026-12-22): what transfers to TESS (the crowding value is not enough).
- **Read:** abstract and the section on contamination.

**Stafford, M. S., Curtis, J. L., & Agüeros, M. A. 2026, AJ, 171, 163.** "Measuring Rotation Periods in Crowded Star Clusters with TESS: A Proof of Concept with NGC 3532." [doi:10.3847/1538-3881/ae3c0c](https://doi.org/10.3847/1538-3881/ae3c0c), arXiv:2601.17116
- **Used:** rotation in the crowded cluster NGC 3532 with TESS; periods removed when a neighbour within 2′ has the same period within 1%; a Cepheid put its 2.1 d period on five members.
- **Used for:** P174 stage 1 (2026-12-22): what transfers to TESS, and matching periods with neighbours.
- **Read:** sections on contamination and cleaning.

**Stauffer, J., Rebull, L. M., Cody, A. M., Hillenbrand, L. A., et al. 2018, AJ, 156, 275.** "The Rotational Evolution of Young, Binary M Dwarfs." [doi:10.3847/1538-3881/aae9ec](https://doi.org/10.3847/1538-3881/aae9ec), arXiv:1810.08548
- **Used:** M dwarfs with two K2 periods sit where unresolved binaries do in the colour-magnitude diagram; 0.5-1 solar mass stars are usually spotted single stars; hotter stars usually pulsate.
- **Used for:** P174 stage 1 (2026-12-22): causes by star type.
- **Read:** abstract, sections on the binaries and the discussion.

**Tokovinin, A., & Briceño, C. 2018, AJ, 156, 138.** "Yes, Multi-periodic Dwarfs in Upper Scorpius Are Binaries." [doi:10.3847/1538-3881/aad906](https://doi.org/10.3847/1538-3881/aad906), arXiv:1808.02544
- **Used:** 129 multi-period Upper Sco stars imaged, 70 resolved; median projected separation 11.6 au; inferred multiplicity of 1 below 1 solar mass.
- **Used for:** P174 stage 1 (2026-12-22): the companion row of the causes table.
- **Read:** abstract, results and statistics sections.

## Contamination and short periods (P164)

See also Coughlin et al. 2014, Higgins & Bell 2023, Colman et al. 2017 and Stafford et al. 2026 in the section above.

**Chen, X., Wang, S., Deng, L., de Grijs, R., et al. 2020, ApJS, 249, 18.** "The Zwicky Transient Facility Catalog of Periodic Variable Stars." [doi:10.3847/1538-4365/ab9cae](https://doi.org/10.3847/1538-4365/ab9cae), arXiv:2005.08662
- **Used for (P164, 2026-12-23):** periods and epochs (`Per`, `T0`) of variables near stars with a reported period below 1 d (Table 2 through VizieR, J/ApJS/249/18).
- **Read:** abstract and the table's columns.

**Kirk, B., Conroy, K., Prša, A., Abdul-Masih, M., et al. 2016, AJ, 151, 68.** "Kepler Eclipsing Binary Stars. VII. The Catalog of Eclipsing Binaries Found in the Entire Kepler Data Set." [doi:10.3847/0004-6256/151/3/68](https://doi.org/10.3847/0004-6256/151/3/68), arXiv:1512.08830
- **Used for (P164, 2026-12-23):** periods and eclipse times (`Per`, `BJD0`) of binaries near stars with a reported period below 1 d (VizieR J/AJ/151/68).
- **Read:** abstract and the table's columns.

**Kjeldsen, H., & Bedding, T. R. 1995, A&A, 293, 87.** "Amplitudes of stellar oscillations: the implications for asteroseismology." ADS 1995A&A...293...87K, arXiv:astro-ph/9403015
- **Used for (P164, 2026-12-23):** the scaling of the strongest oscillation with mass, radius and temperature, to estimate periods of red giants in the quiet pool (with the Sun at 3,090 microHz and an assumed mass of 1.2). Good to a factor of about 2 here.
- **Read:** abstract; the relation itself is quoted from general knowledge and must be checked in the paper before it is cited.

## Not yet obtained or verified (don't cite until checked)
- **Harvey, K. L. 1993**, PhD thesis (cited by Weber et al. 2023 for active-region rise times, Ch. 3, Table III). Full reference not checked; not read.
- **van Driel-Gesztelyi, L., & Green, L. M. 2015, Living Rev. Solar Phys., 12, 1**, "Evolution of Active Regions" ([doi:10.1007/lrsp-2015-1](https://doi.org/10.1007/lrsp-2015-1)). This is the standard review of active-region growth and decay. The publisher page needs a login, so it wasn't read. Get an open copy and check its emergence-duration numbers.
- **Jackson, R. J., & Jeffries, R. D. 2012** (MNRAS), on about half of active NGC 2516 M dwarfs showing no modulation. Secondary, via Jackson & Jeffries 2013; not read.
- **Schrijver, C. J., & Harvey, K. L. 1994**, the solar emergence-rate and size distribution behind butterpy (via Claytor et al. 2022 and the butterpy code). Not read.
- **Hartman et al. 2011** (HATNet periods, code "H" in Douglas et al. 2019, Table 3; used for some P27 Hyades stars). ADS has no 2011 Hartman rotation paper; HATNet Pleiades is Hartman et al. 2010 (MNRAS 408, 475), so the year or paper in our code comment may be wrong. Check Douglas et al. 2019's reference list.
- **Prosser et al. 1995** (ground periods, code "P" in Douglas et al. 2019, Table 3). Candidate: Prosser, Shetrone, Dasgupta & Backman 1995, PASP, 107, 211, "Rotation Periods of Open-Cluster Stars. III" (doi:10.1086/133541). Not confirmed as the paper Douglas et al. cite.
- **Donati & Collier Cameron 1997; Donati et al. 1999** (AB Dor spot evolution, secondary via Wolter et al. 2005). Not checked; not read.
- **Astropy Collaboration 2013 and 2018** (the earlier astropy papers astropy asks users to cite). Not checked.
- **Software surveyed in P49 without a paper checked:** romanisim, GalSim (`galsim.roman`), gadfly, RImTimSim, pandeia. Cite their papers or repositories only if the paper uses them.
- **Montet et al. 2017** (Roman/WFIRST rotation or variability forecast). P49 tried two arXiv IDs and both pointed to other papers. Not found; low priority.
- **Lightkurve Collaboration 2018, ascl:1812.013** (used by Claytor et al. to build the SMARTS noise light curves; we don't run it). Secondary; cite only if the paper describes the noise pipeline.
- **The Kepler Data Validation odd/even depth test**, the idea behind `fold_half_corr`. Standard practice; no specific reference picked.

### Errors found in the repo during the 2026-12-14 backfill (the three `FEATURE_DOCUMENTATION.txt` ones fixed 2026-12-15, Rae's OK)
- `claude_files/FEATURE_DOCUMENTATION.txt`, FliPer entry: DOI 10.3847/1538-4365/ac033f is Santos et al. 2021, not Bugnet et al. 2018 (10.1051/0004-6361/201833106).
- `claude_files/FEATURE_DOCUMENTATION.txt`, R_var entry: arXiv:1410.8048 is Silva et al. 2014; Reinhold & Gizon 2015 is arXiv:1507.07757.
- The "Double-dipping" paper (arXiv:2306.02315), cited without authors in the T9 report and the feature docs, is Tan & Basri 2020, AN, 341, 513.
- The P27 scoping citation list gives Steen et al. 2024 and Oliveira da Rosa et al. 2024 as "ApJ" without volume (ApJ 967, 166 and 974, 314), Claytor & Tayar 2025 as "accepted" (ApJ 987, 8), and arXiv:2401.15158 without authors (Hernandez et al. 2024). P79 and the old TARS entry had TARS as accepted; it is ApJS 284, 75.
