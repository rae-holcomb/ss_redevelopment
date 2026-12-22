# Done tasks

Sections moved verbatim from `docs/TASKS.md` on 2026-11-11 (P30), once their status was `done`. Grouped by the
board phase they were filed under, in board order. Statuses for T1, T16e, T21, T26 and P26 were corrected to
"merged" at the move (they still said in review / awaiting). New entries go at the end of their phase.

---

## Phase 0: infrastructure

### T0. Test suite, synthetic generator, scorecard, report contract
- **Status:** done (2026-10-13, built in-session with Rae; see changelog in PROJECT_CONTEXT.md)

---

## Phase 1: data

### T1. Audit the SMARTS training set
- **Agent:** `data-auditor`
- **Status:** done: phase 1 merged 2026-10-15 (`reports/2026-10-15_t1-smarts-catalog-audit/`): catalog + 50-file sample + 1,050-file noise/leakage check. Phase 2 = full-corpus scan (bundle index, corrupt-noise list, per-file galaxy IDs), if Rae wants it; see P15.
- **Goal:** know what's in the ~1M-file corpus and what's wrong with it before
  training on it.
- **Done when:** report covers inventory, label sanity, recoverability
  (amplitude vs background noise), gap/baseline coverage, distributions and
  biases, duplicates/blends. checks for patterns in sectors with spuriously 
  large noise. Includes a CSV of files recommended for exclusion
  (corrupt) or flagging (hard-but-valid), each with a reason.

### T2. Build frozen dev sets and holdout
- **Agent:** `dev-set-builder`
- **Status:** done, merged 2026-10-21 (report `reports/2026-10-15_t2-dev-sets/`).
- **Rae's decisions on T2's open questions (2026-10-21, all as recommended):**
  1. Keep `native_whole_sectors` (both orbits usable) for coverage assignment, so the assigned pattern is exactly what loads.
  2. Loader crash on an all-flagged requested pattern: raise a clear, named error that callers record as a decline (task T21).
  3. Real-data goals: draft G9–G12 on dev_medium full-year added to `goals.json`; synthetic G1–G8 stay as regression checks.
  4. **Default judging set for method changes: dev_medium full-year**
     (`--manifest datasets/dev_medium.csv --data-root data/smarts_dev --ignore-manifest-sectors`), with Rae's
     standing OK to run it. Use assigned coverage (drop `--ignore-manifest-sectors`) for coverage-robustness work (T16b–e).
  5. dev_small's thin >60 d bins are fine for a smoke test.
  6. No holdout_v2 from the <800k pool (it would break galaxy separation).
  7. Keep the 774 MB build cache on the drive (`extracted/t2_build/`).
  `datasets/dev_small.csv` (50), `dev_medium.csv` (1,000), `holdout.csv` (3,000) from
  `tools/build_dev_sets.py` (seed 20261015); baselines `benchmarks/baselines/dev_{small,medium}_{assigned,fullyear}`.
  Dev sets score with `--data-root data/smarts_dev`; `--ignore-manifest-sectors` gives full-year.
  Deviation: coverage patterns come from `native_whole_sectors` (both orbits unflagged), since an
  explicit `sectors=` request drops half-flagged sectors. Headline: dev_medium full-year success
  0.248 (wrong 0.088, declined 0.650) vs synth200 0.730.
- **Note:** SMARTS periods are uniform in 0.1–180 d, so only ~17% of the corpus
  has P < 30 d (the 1-yr-baseline limit) and ~5.5% has P < 10 d. Random sampling
  would make dev sets mostly unrecoverable long periods. Stratify, and use the
  MAST input-parameter catalog rather than opening FITS headers.
- **Note (2026-10-15, T1 phase 1):** file number = catalog **row index**, not "Simulation
  Number". SIM_ID >= 800,000 uses a disjoint galaxy-noise pool: draw holdout (and dev) from it,
  train on SIM_ID < 800k. ~12% of galaxies have corrupt orbits. Plan, strata and sizes in
  `reports/2026-10-15_t1-smarts-catalog-audit/` ("Recommendations for T2").
- **Rae's decisions (2026-10-15, on the T1 phase 1 open questions):**
  - Dev and holdout may share galaxies (both from SIM_ID >= 800k); no galaxy IDs needed for T2.
  - **Keep "band disjoint" stars** (whole active band outside P_eq +/-10%, ~15%) in every set,
    including ranker training, and **track them**: every manifest gets `band_disjoint`,
    `band_extends`, `P_lo`, `P_hi` columns (from `evaluation.active_band_period_range`), so they
    can be analysed as their own case (see P17). Don't stratify them away.
  - **Exclude files with corrupt galaxy noise** (raw max |flux - 1| > 0.1) from the dev sets and
    holdout. Costs ~12% of the pool (>= 800k pool ~176k left; smallest stratum 73 -> ~64), so
    diversity is fine. Practical route without a full scan: check each drawn file at extraction
    (`tools/audit/flux_outliers.scan`) and redraw replacements from the same stratum; log the
    excluded rows.
  - **Native usable sectors (decided 2026-10-15):** while extracting, run `load_smarts_fits`
    once per file and store its kept sectors (`native_sectors`, e.g. "1 2 3 5 ... 13") in the
    manifest. T16f coverage patterns are then chosen only from each file's native sectors, so the
    assigned pattern is exactly what the pipeline sees.
- **Note (2026-10-14):** dev sets must also stratify on **sector-coverage pattern**,
  not just full-year light curves. See T16f.
- **Rae's design decisions (2026-10-15, overnight run):**
  1. Sizes: dev_small **50**, dev_medium **1,000** (both local under `data/`), holdout **3,000** (drive only).
  2. Period mix: **equal per bin** for <1, 1–3, 3–10, 10–30, 30–60 d; fewer for 60–120 and 120–180 d
     (~1/7 of each set, as "should decline" tests). Record per-row **sampling weights** for reweighting
     to the corpus.
  3. Other strata: amplitude-proxy tercile × shear class (solar / zero / anti-solar).
  4. **T16f's real-data part is folded in:** each row gets a coverage pattern from the pooled
     all-cycles library (`datasets/coverage/all_cycles_patterns.csv`), drawn only from its
     `native_sectors`, stored in a per-row `sectors` column (the scorecard already reads it), plus
     `coverage_class`.
  5. Coverage mix: **balanced across coverage classes** (diagnostic power), with sampling weights
     so results can be reweighted to the real-world mix.
  6. Add a scorecard switch to **ignore the manifest's `sectors`** (full-year scoring of the same
     stars), for paired coverage comparisons, and make manifest `path`s resolve relative to
     `SMARTS_DATA_ROOT` (or `--data-root`). These are dataset options; metric definitions stay untouched.
  7. Baselines: score **dev_small and dev_medium** (both with assigned coverage *and* full-year) and
     commit them to `benchmarks/baselines/`. Rae's standing OK for the dev_medium runs. **Never run
     the holdout.**
- **Goal:** `datasets/dev_small.csv` (50), `dev_medium.csv` (1,000),
  `holdout.csv` (3,000), stratified as above, reproducible
  from `tools/build_dev_sets.py`.
- **Done when:** Rae approves the strata and counts; disjointness test passes;
  baseline scorecard run on dev_small committed to `benchmarks/baselines/`.

---

## Phase 2: candidate generation and fitting

### T4. Fix `guess_pairwise_histogram` crash (open issue 8)
- **Status:** done, merged 2026-10-13 (report `reports/2026-10-13_t4-pairwise-histogram-no-raise/`).
  Its open questions 1–3 became T13–T15.
- **Goal:** return `[]` instead of raising when <2 ACF peaks are found.
- **Done when:** the two strict-xfail entries in `tests/test_guesses.py::KNOWN_FAILURES`
  are removed and the suite passes. A good first task for trying out the agent workflow.

### T14. Make scorecard runs bit-reproducible
- **Agent:** `performance-optimizer` or `method-improver` (small task)
- **Status:** done, merged 2026-10-14 (report `reports/2026-10-14_t14-bit-reproducible-scorecards/`). Cause: Apple Accelerate's alignment-dependent ddot. Fix: `ss_openblas` env + BLAS pinned to 1 thread per process. See `reports/2026-10-14_t14-bit-reproducible-scorecards/`.
- **Problem:** with identical inputs, 17/200 final periods differed between runs by up to
  2.3e-4 relative. That's harmless at REL_TOL=0.10, but it makes before/after
  diffs noisy and blocks an exact output-equivalence test (needed by T12).
- **Goal:** find the cause (suspects: multithreaded BLAS/FFT inside workers,
  worker scheduling, optimizer tolerances, unseeded randomness in fitting/RANSAC) and
  fix it, e.g. single-threaded BLAS (`OMP_NUM_THREADS=1` etc.) in scorecard
  workers. Measure the runtime effect, since single-threading may also *help* with 10 workers.
- **Done when:** two consecutive scorecard runs give identical `per_star.csv`
  final periods, plus a test that checks determinism on a few stars.

### T15. No guess_* method raises on degenerate input
- **Agent:** `method-improver`
- **Status:** done, merged 2026-10-14 (report `reports/2026-10-14_t15-no-raise-all-guess-methods/`).
- **Rae's decisions (2026-10-14) on its open questions:** keep silent `[]` for wavelet
  on NaN flux; a missing astropy may still raise `ImportError` (an environment error);
  keep `[]` for the non-raising degenerate cases; adopted goal **G8** (every method's
  error_rate = 0, wildcard). The wavelet threshold idea is P6.
- **Problem:** `guess_lombscargle`, `guess_acf_fft` and `guess_wavelet` still
  `raise RuntimeError` on degenerate input (guesses.py around lines 380, 510 and
  1000–1030). That breaks the "return [], never raise" contract T4 established.
- **Goal:** same treatment as T4: write tests that reach each early exit (degenerate
  inputs: all-NaN, constant flux, too-short baseline, empty period window), then
  make them return `[]`.
- **Done when:** the new tests pass and every guess method's error rate is 0 on the
  synthetic scorecard. Consider promoting a goal "all methods' error_rate = 0"
  (Rae edits goals.json).

### T18. Arbitration and reliability gates (promoted from P1, 2026-10-14)
- **Agent:** `method-improver`
- **Status:** done, merged 2026-10-15 (report `reports/2026-10-14_t18-arbitration-gates/`).
- **Decision (Rae, 2026-10-15):** keep the **strict** gate (default). Low-to-medium confidence,
  since it was chosen on synthetic data only. **Re-evaluate strict vs option D**
  (`half_lag_fallback_min=0.0`) on SMARTS dev_small (P8). Its other open questions
  (restating G7, factor-2 ratio 0.7 vs 0.8, training data with `half_lag_gate=False`) are
  still pending Rae.
- **Caveat found 2026-10-15 (T16a demo rerun):** the strict gates were tuned on *full-year* data, and on
  single-sector coverage they decline many measurable short-period stars (see the T16b priority finding).
  Re-evaluate strict vs option D **per coverage class**, not just on dev_small overall.
- **Why:** Stage 1 lists a success period for 88–100% of stars per bin, but the final
  answer succeeds for only 65–86% (open issue 12). 30/36 of the lost stars fail the
  *gates* (T9). Meanwhile red noise gets a confident period 22/60 times in
  `benchmarks/pb_scan.py`, and low-SNR stars get ~0.2–0.5 d noise answers (open issues
  10, 14b, 15).
- **Scope** (everything collected in P1, P7 and P10):
  - candidate selection and gating in `fit_rotation_period` (`comb_fit.py`);
  - T9's `acf_half_lag_contrast` gate/selection;
  - a few-peak noise guard (ACF peak height, PDM theta, contrast);
  - the factor-of-2 guard's 0.7 threshold vs T9's `fold_half_corr`;
  - cross-method support (`n_contributing_methods`).
- **Measure on:** synth200 seed 0 **and seed 1**, plus `pb_scan.py` (signal + 120
  noise LCs). Tune on seed 0 and pb_scan's dev seeds; validate on seed 1 and pb_scan's
  eval seeds.
- **Done when:** a before/after on all of those, success up (G1, G4), wrong down (G6),
  declines down (G7), red-noise FP well below 22/60, no regression guard tripped, and the
  seed-1 validation holds up. Any success-vs-wrong trade-off goes to Rae.

### T16a. Coverage-degradation infrastructure
- **Agent:** `method-improver` (infrastructure only)
- **Status:** done, merged 2026-10-15 (report `reports/2026-10-14_t16a-coverage-infrastructure/`). Libraries for TESS Years 1–7 plus the pooled default.
- **Rae's decisions (2026-10-15):**
  - `per_star.csv` columns approved;
  - 3-5 / 6-12 split into consecutive/gapped;
  - libraries extended to TESS Years 1–7, with `all_cycles_patterns.csv` as the default;
  - within-class sampling first uniform, then **frequency-weighted** (now the default) once Years 1–7 were pooled.
- **Settled (Rae, 2026-10-15):** keep truncating the 635 over-long Year-4–6 star-seasons (Years 4–6 are 376–434 d
  long with normal ~27-d sectors), and keep pooling years in proportion to their star counts. No open questions remain.
- **Deferred (Rae, 2026-10-15):** Year 8+ (S97+, irregular ~13–58 d pointings). It needs a tess-point rerun and
  a days-based, not sector-index, mapping.
- **Headline for T16b:** before T18, 36% of single-sector synthetic stars got confident ~0.2 d wrong answers.
  The post-T18 rerun (2026-10-15) has 0 wrong on one sector, but 70% declined, including 17/34 stars under 1 d
  and 27/36 at SNR > 5. See the T16a report.
- **Do:**
  - Add a `sectors` / coverage-pattern option to `synthetic.make_lightcurve`,
    mirroring `load_smarts_fits(sectors=...)`.
  - Rebuild the real-star coverage library *with frequencies*: count how many real
    stars share each pattern, don't just dedupe. Commit it as data with a builder
    script.
  - Add scorecard options to run on a named coverage class or to sample patterns by
    real-star frequency, e.g. `--coverage real-weighted | single | consecutive-2 |
    gapped`.
  - Record per-star coverage descriptors in `per_star.csv`: n_sectors, total
    baseline, longest contiguous span, duty cycle, largest gap.
  - Tests.
- **Note:** scorecard *metric definitions* stay unchanged. This adds dataset
  options and descriptor columns, so bump `SCORECARD_VERSION` and get Rae's OK on the
  new columns.

### T16b. How do candidate methods degrade with coverage?
- **Priority finding (T16a, 2026-10-15): T18's gates are too strict on short coverage.**
  - On one sector, T18 turned wrong answers into declines: wrong went 0.36 → 0.00, but 70% are now declined.
  - Of 73 full-year successes among 100 stars, single-sector coverage declines 43, including
    5 at <1 d, 6 at 1–3 d and 8 at 3–10 d. Those short-period losses shouldn't be coverage-limited.
  - The 10–30 d and >30 d losses are expected.
  - The pipeline message doesn't say which gate fired. **First step:** instrument and identify the
    responsible gate(s) per declined star (half-lag consistency, few-peak height, n_peaks, vertex-in-window,
    height SNR), then propose coverage-aware thresholds (e.g. scaled by teeth available or cycles
    observed) for T16d, without bringing back the ~0.2 d noise answers T18 removed.
  - Also check: the comb_fit `decline reason` should name the failing gates (useful for D1 and debugging).
- **Update 2026-10-15:** use the pooled all-cycles library (single-season patterns from every TESS year),
  report by coverage class *and* by year/hemisphere, and include T18's gates (check the ~0.2 d single-sector
  wrong answers T16a found).
- **Also (Rae, 2026-10-14):** re-evaluate the comb fit's sqrt(pair-count) residual
  weighting (measured neutral on full-year data in the ACF long-period report). It
  should matter most for gappy coverage. Keep or remove it on that evidence.
- **Agent:** `method-improver` (diagnostic report; no method changes)
- **Status:** done, merged 2026-10-21 (report `reports/2026-10-21_t16b-gate-diagnosis/`): gate instrumentation + diagnosis.
  The per-method half is folded into T16c (below).
- **Rae's decisions on T16b's open questions (2026-10-21, all as recommended):**
  1. **No gate relaxation before T20 reports.** Afterwards, rerun T16b's offline trade-off replay (section 5;
     `make_data.py` + notebook) excluding the periodic noise galaxies T20 flags, then decide in T16d.
     **Unblocked (2026-10-22):** T20 phase 2 is done. Exclude stars whose noise source has
     `exclude_from_training` (or, stricter, `periodic`) in `<root>/extracted/galaxy_ids/noise_source_flags.csv.gz`
     (join on catalog row), and feed the result to T16d.
  2. Wide diffrot bands inflate success. **Report `correct` alongside `success` by band-width class** as an
     *added* metric (success definition unchanged); see T22. Capping the band waits for T20/D4.
  3. Height-SNR denominator from well-sampled lags only → **T16d**. Keep `mean_height_snr` unchanged and add the
     new version as a parallel ML feature.
  4. Per-method degradation mechanisms (ACF truncation, pairwise_histogram peaks, LS window aliasing, wavelet
     across gaps) → **folded into T16c**.
  5. Year/hemisphere breakdown: **deferred**; add the year tag to scorecard draws only if T16c finds year sensitivity.
  6. **Bump `SCORECARD_VERSION` to 4** for T16b's new columns / `per_candidate.csv` (T22). Rule from now on: bump
     whenever output columns or files change.
  7. sqrt(pair-count) weighting re-evaluation on gappy data → **T16d**.
- **Do:**
  - Start from the T16a demo, **rerun post-T18 (2026-10-15)**. On the same 100 stars, patchy coverage now
    declines rather than answers wrong: none is 0.70 single / 0.56 consecutive-2 / 0.68 gapped-2 /
    0.58 gapped-3-5 (full 0.27), with wrong ≤ 0.03. Single-sector declines include half the <1 d stars,
    where the data hold dozens of cycles. Find which gate fires on short data, and whether it can be
    recalibrated without bringing back the pre-T18 ~0.2 d false positives (36% wrong on one sector
    before T18).
  - Run the scorecard across coverage classes: 1 sector; 2 consecutive;
    2 non-consecutive; 3–5 gapped; ≥ 6.
  - Map per-method recall/success and final success against P relative to the
    longest contiguous span and to the total baseline.
  - Identify failure mechanisms per method. Expected suspects:
    - ACF truncation by `min_valid_frac` across big gaps;
    - `pairwise_histogram` running out of peaks;
    - Lomb-Scargle aliasing from the sector-gap window (relates to T8);
    - wavelet interpolating across months-long gaps (likely invalid).
- **Done when:** a report with a method × coverage-class × period-bin success table
  and failure-mode examples.

### T16c. Search upper limits for patchy data
- **D4 decided (2026-10-22); this replaces the open-ended "define max_period(coverage)" below.** Do:
  - **`searchable_range(time, flux)`** in `coverage.py`, from the time sampling only:
    - returns P_min (cadence-based), the ACF reach R and P_max = R/2;
    - works per contiguous batch, so T16h can call it per batch;
    - one implementation, reused by the pipeline output (D1) and as the reference for T23's frozen evaluation version.
  - **Stage 1 stays uncapped.**
    - Tag candidates with P > R/2 as `beyond_reach`. The comb fit skips them at entry; they stay in the candidate record.
    - Measure runtime before/after; expect a gain on 1–2 sectors.
    - Results must be bit-identical except where the fit used to try a beyond-reach candidate.
  - **Record the range in `EnsembleResult`**, plus a P/R ML feature (with docs).
  - **Validate R/2 per coverage class** (option E): success and wrong vs P/R, including on dev_medium.
  - **Test `min_valid_frac` 0.25** (below).
  - **Per-method mechanisms** (below).
- **Now also includes (from T16b, Rae 2026-10-21):** the per-method degradation mechanisms by coverage (ACF
  truncation by `min_valid_frac`, pairwise_histogram running out of peaks, LS window aliasing, wavelet across gaps).
  **Waits for the D4 decision.**
- **Update 2026-10-15:** define limits **per season** (from season length and coverage). Separately, ask
  whether combining seasons (D2) can ever justify periods longer than one season. Probably weakly at best.
- **Also (Rae, 2026-10-14):** test lowering `compute_acf`'s `min_valid_frac` from 0.3
  to ~0.25. At P = B/3 on 2 sectors only 6/12 are correct, because P sits on the
  ACF pair-coverage edge (ACF long-period report, open issue 14a).
- **Agent:** `method-improver`
- **Status:** done, accepted 2026-11-09 (`reports/2026-10-22_t16c-searchable-range/`). Rae kept every recommendation: a single R/2 for all classes, `min_valid_frac` 0.3, P_min = 4 cadences, and the draft goals (to add once v4 is on main). T16h unblocked (`searchable_range`).
- **Do:** define the maximum searchable / reportable period as a function of
  coverage (longest contiguous span, total baseline, ACF valid-pair coverage).
  Measure reliability (success vs wrong) as P approaches each candidate limit, and
  pick limits that keep "wrong" low.
- **Done when:** a `max_period(coverage)` rule implemented in one place, with
  justification plots, and goals proposed for Rae.

### T16e. Coverage-aware ML features
- **Decision (Rae, 2026-10-15):** **defer the multi-season features** (n_seasons, per-season agreement/scatter) until T16g/D2. Single-season coverage features only for now.
- **Update 2026-10-15:** add n_seasons, per-season period agreement and per-season scatter alongside the
  single-season coverage descriptors. **Unblocked by T16a (merged 2026-10-15).**
- **Agent:** `feature-researcher`
- **Status:** done, merged 2026-10-21 (`reports/2026-10-15_t16e-coverage-features/`): 7 single-season coverage features (FEATURE_DOCUMENTATION Section H); mostly null on synthetic data, but several existing features change meaning with coverage (see report).
- **Do:** add coverage descriptors (n_sectors, longest span, duty cycle, P/longest
  span, n_cycles observed) to `ml_features.py`, so the ranker can learn how much to
  trust a candidate under a given coverage. Relates to open issue 6 (multi-sector
  support).

### T20. Are the SMARTS noise galaxies really quiet? (training-set flaws)
- **2026-11-10:** coherent-quiet sources reclassified `periodic_low_amplitude` (excluded); quiet P_ref investigation in `reports/2026-11-10_quiet-noise-periods/` (no further exclusions recommended; awaiting Rae).
- **Agent:** `data-auditor`
- **Status:** done, merged 2026-10-22 (`reports/2026-10-21_t20-noise-sources-phase2/`; phase 1:
  `reports/2026-10-21_t20-galaxy-pass-phase1/`; branch `claude/t20-galaxy-quietness-c3bb9b`). 206/1,719 noise sources
  (12% of files) are periodic, mostly neighbour-star contamination; 51/88 dev_medium wrong answers equal their noise
  source's own pipeline period. Follow-up (f): independent QLP/TASOC/ELEANOR-LITE light curves confirm 9/12
  testable periodic sources (P < 5 d), 0/4 quiet controls. Full-set FFI check (2026-10-22): known-variable
  contamination 38/60 confirmed, crowded 13/34, unexplained 4/25 = chance rate (quiet null 4/26); exclusions unchanged
  (report open questions 6-8). Flags file on the drive regenerated with `exclude_from_training` + signal metrics.
- **Rae's decisions on phase 2 (2026-10-22; "go with your recommendations"):**
  - **Flag everywhere:** per-file flags (`<root>/extracted/galaxy_ids/noise_source_flags.csv.gz`: classification,
    `periodic`, `exclude_from_training`, `P_ref`, signal-strength metrics) go into every training and evaluation table.
  - **Exclude from ranker training:** `contamination_known_variable`, `contamination_candidate_crowded` and (for now)
    `source_specific_unexplained`: 197 sources, 114,829 files (11.5%). **Keep** `systematic_common_mode` (8).
    The single `misclassified_star` source (299 files) isn't in the list: flagged, kept.
  - **`noise_period` scoring outcome: yes**, as task T24.
  - **Keep the current "periodic" flags**, with signal-strength metrics stored for later tightening (LS power and
    amplitude, A/B agreement, pipeline period, common-mode retention).
  - **Open:** Rae asks Zach about the 242 near-LMC sources.
- **Rae's decisions (2026-10-21):**
  - **Scope: all 1,000,000 SMARTS light curves** (both galaxy pools), so we know what we're working with.
  - **Measure the runtime before the full pass.** Phase 1 builds the script, times it on 2–3 bundles and
    reports a full-corpus estimate, then stops for Rae's go-ahead.
  - **Run locally, not in the cloud:** a cloud session can't see the external drive, and uploading
    89 GB isn't practical. The full pass is resumable per bundle, for overnight / interruptible runs.
  - **Be careful with injected amplitudes in the stacking** (ACTIVITY 0.1–10× solar sets spot amplitude;
    inclination and spot latitudes change the visible fraction). Build the galaxy estimate from
    low-expected-amplitude members, hold out members whose injected signal should dominate the noise,
    verify empirically via residuals (member − galaxy estimate), and require any recovered galaxy
    period to persist across disjoint member subsets.
  - Rae is asking Zach Claytor (SMARTS PI) for the noise-galaxy TIC list; if it arrives, use it in step E.
- **Why (Rae):** real-SMARTS recovery is low, which is expected (red noise), but some SMARTS features
  are suspect. If a "quiet" galaxy light curve actually contains a periodic signal, every SMARTS star
  injected into it (~1,000 each) carries that signal, and the pipeline may "wrongly" report it. We want
  to develop the pipeline knowing the training set's weaknesses, **without over-designing to fit
  its flaws**.
- **Rae's core test:** group SMARTS light curves by noise galaxy and look for the **same wrong period
  recurring across many stars from one galaxy**. That would mean the signal existed before injection.
- **Plan:**
  - **A. Galaxy groups.** No header identifies the galaxy (checked 2026-10-21: `HLSPTARG` is just the
    simulation name; there are no TIC/RA/Dec keys). Use T1's noise-fingerprint method (files sharing a
    galaxy have identical noise) over the corpus, or at least the SIM_ID ≥ 800k pool that the dev
    sets come from, to assign a `galaxy_id` to every file. This is P15, revived; the same pass can
    record the corrupt-noise flags. It's a drive-bound streaming pass; estimate the time first.
  - **B. Recover each galaxy's own light curve** by stacking its member files. The injected spot signals
    have unrelated periods and phases, so they average away over hundreds of members while the shared
    galaxy noise remains. First establish from member pairs whether injection was additive or
    multiplicative (the paper says only "convolved").
  - **C. Search each recovered galaxy light curve for periodicity,** with the pipeline and with
    Lomb-Scargle. List the periodic galaxies: period, amplitude relative to typical injected
    amplitudes, and how many SMARTS files they affect.
  - **D. Rae's test, made direct:** for dev_medium wrong (and diffrot/alias) answers, do they match their
    galaxy's own period? How much of the 8.8% wrong rate is "the pipeline correctly found a real
    pre-existing signal"?
  - **E. Classify each periodic signal by origin:**
    - **Spacecraft systematics:** shared across many galaxies at the same times (the galaxies sit in
      the southern CVZ and were observed simultaneously, so common-mode or PCA analysis across galaxies
      isolates them); TESS timescales (13.7 d orbit, momentum-dump cadence, ~1 d scattered light);
      sector-dependent.
    - **Source-specific:** unique to one galaxy, coherent through the year. That points to a
      contaminated aperture (a nearby variable star) or a misclassified source (e.g. actually a
      star).
- **Decision afterwards (Rae):**
  - systematics → **keep** (real TESS data has them too), possibly with a label category;
  - contamination / misclassification → **exclude** from training, or **include with a flag**.
  The choice depends on what the signals look like. Labels matter too: a pipeline that correctly
  detects a contaminant's period is currently scored "wrong".
- **Relates to:** T3 (realism), P15 (galaxy IDs / corrupt noise), P16 (short-period signal strength),
  T10/T11 (training labels), D3 (other training data).

### T21. `load_smarts_fits` should fail clearly when no requested sector survives
- **Agent:** `method-improver` (small)
- **Status:** done, merged 2026-10-21 (report `reports/2026-10-21_t21-loader-no-usable-sectors/`). `NoUsableSectorsError(ValueError)` raised before regridding; callers already record it as a decline; dev_small assigned + full-year bit-identical.
- **Problem:** `load_smarts_fits(sectors=[...])` raises deep inside `to_even_cadence` when every requested
  sector is flagged. **Do:** raise a named exception (e.g. `NoUsableSectorsError`) early, with a clear message,
  record it as a decline (`none`, with the reason) in the scorecard and batch runners, and add a test.
  Results on the existing dev sets must be unchanged.

### T22. Scorecard v4: band-width breakdown + version bump
- **Agent:** `method-improver` (small; scorecard reporting only)
- **Status:** done, merged 2026-11-09 (was branch `claude/t22-t23-scorecard-v4-f5b694`; report `reports/2026-10-22_scorecard-v4-bandwidth-searchable/`; single bump to SCORECARD_VERSION 4; v4 baselines in benchmarks/baselines/*_v4.json).
- **Do:**
  - Bump `SCORECARD_VERSION` to 4, covering T16b's descriptor columns and `per_candidate.csv`.
  - Add **metrics** `final.by_band_width.<class>.{...outcome fractions...}`, using classes of
    (P_hi − P_lo)/P_eq (e.g. 0 / < 0.2 / 0.2–0.5 / ≥ 0.5; justify the cuts), so `correct` vs `success` can be seen
    per class. The success definition is unchanged.
  - Update `check_goals` docs and the baselines README (old baselines lack the new keys: they're reported, not
    guarded).
  - Tests. Existing metrics must be bit-identical.

### T23. Scorecard/evaluation: `searchable` flag and searchable-subset metrics (from D4, 2026-10-22)
- **Agent:** `method-improver` (evaluation + scorecard reporting; definitions approved by Rae in D4)
- **Status:** done, merged 2026-11-09 (was branch `claude/t22-t23-scorecard-v4-f5b694`; report `reports/2026-10-22_scorecard-v4-bandwidth-searchable/`; single bump to SCORECARD_VERSION 4; v4 baselines in benchmarks/baselines/*_v4.json).
- **Do:**
  - **`evaluation.py`:**
    - a frozen `acf_reach(time, flux)` (valid-pair fraction 0.3, independent of the pipeline's `compute_acf` default);
    - `is_searchable(period_lo, reach)` = P_lo ≤ R/2, where P_lo is the low end of the success range (P_eq for
      non-diffrot stars). For multi-batch stars (T16h), use the max over batches of R_b.
  - **Scorecard:**
    - per-star `acf_reach`, `P_over_reach`, `searchable`;
    - metrics `final.searchable.*` (and by period bin / coverage class) next to the existing all-star metrics, plus
      `final.unsearchable.{none,wrong,success}` (correct-decline rate, wrong on unsearchable stars, bonus successes).
      The existing metrics stay bit-identical.
  - **Completeness-map figure:** success vs P/R × amplitude (or SNR) × coverage class.
  - **Goals:** propose searchable-subset goals alongside the existing ones (Rae edits `goals.json`); e.g. G7 restated as
    declines among searchable stars.
  - Tests; update the baselines README (old baselines lack the keys).

### T24. Scorecard/evaluation: `noise_period` outcome (from T20, 2026-10-22)
- **Agent:** `method-improver` (evaluation + scorecard reporting; approved by Rae via T20's recommendations)
- **Status:** done, merged 2026-11-10 (`reports/2026-11-10_scorecard-v5-noise-period/`), implemented as a breakdown of `wrong`. Rae: merge as is, so `noise_period` matches the noise source's `P_ref` for every class, quiet included; halves and doubles stay a diagnostic (`noise_alias`). Revisit if the quiet-noise probe's shuffled null shows the 12 quiet-class matches are chance.
- **Why:** 51 of dev_medium's 88 `wrong` answers equal the period the pipeline finds on the star's noise source alone
  (T20 phase 2). The pipeline is right about the data, but the label doesn't contain that signal.
- **Do:**
  - Join each manifest star to its noise source (catalog row → SIM_ID → TIC; flags in
    `<root>/extracted/galaxy_ids/noise_source_flags.csv.gz`). Store the noise source's reference period(s) with the
    truth, e.g. a small committed per-TIC table, so scoring doesn't need the drive.
  - **`evaluation.py`:** a `noise_period` outcome: a finite answer that isn't correct/diffrot/half/double but matches
    (within `REL_TOL`) the noise source's own period (`P_ref`: the pipeline's period on the source stack, else its LS
    peak). Decide with Rae whether halves/doubles of the noise period count. `success` is unchanged.
  - **Scorecard:** report `noise_period` separately from `wrong`; existing metrics bit-identical where possible.
  - Tests; baselines README.

### T25. dev_medium metrics on the quiet-noise subset (from T20, 2026-10-22)
- **Agent:** `method-improver` (scorecard reporting only)
- **Status:** done, merged with T24 2026-11-10; goals for Rae to set. **Follow-up:** once the quiet-noise reclassification (`periodic_low_amplitude`, branch prefix `quiet-noise-reclass`) regenerates the flags file, rebuild `benchmarks/noise_sources_dev.csv` from it (`tools/build_noise_table.py`) instead of the review's `noise_quiet_coherent.csv` list, and re-baseline if any v5 key moves.
- **Why:** 128 of dev_medium's 1,000 stars sit on periodic noise sources, with a 43% wrong rate vs 3.8% on quiet
  sources. Method changes should be judged on both.
- **Do:** a per-star descriptor column (`noise_class`, `noise_periodic`, `noise_exclude`) and metrics on the quiet
  subset (`final.quiet_noise.*`) next to the full-set metrics, plus a `--noise-subset` option or equivalent. Existing
  metrics stay bit-identical. Propose quiet-subset goals; Rae edits `goals.json`.

### T26. Detectability ceiling for SMARTS stars (roadmap step 1, 2026-11-09)
- **Agent:** `data-auditor` (+ scorecard reporting; can share T24/T25's scorecard bump)
- **Status:** done, merged 2026-11-11 (`reports/2026-11-10_t26-detectability/`).
  Per-star detectability D_band·√N_cyc (injected signal = SMARTS flux / T20 stack, band-limited S/N on the pipeline's cadences)
  for dev_medium in both coverage modes. Proposed `detectable` = ≥ 5 (keeps 97% of successes). Detectable full-year success
  0.43 / wrong 0.10 / declined 0.47 (n=560); 385 of 650 declines are undetectable stars, 265 are detectable. Scorecard flag
  proposed as P26, then **implemented as scorecard v6 at Rae's request (2026-11-10)**: `benchmarks/detectability_dev.csv`
  (dev_small + dev_medium, both coverage modes) joined into per-star `detectability`/`detectable` and `final.detectable*` /
  `final.undetectable` metrics; existing metrics bit-identical (dev_small check). **Rae (2026-11-10): undetectable stars
  are not ranker negatives;** use the noise-only stack light curves (T27) for that. Threshold default 5 (T26 proposal).
- **Why:** dev_medium declines 65% of stars, and T16b found most declined stars' correct candidates look like noise.
  Without a per-star "is the signal detectable at all" measure, we can't tell whether success 0.27 is poor or near the ceiling.
- **Do:** per-star injected-signal strength. Multiplicative injection (T20) means signal ≈ SMARTS flux / recovered
  noise light curve, or use the catalog's activity/amplitude. Compute e.g. signal amplitude / noise RMS on the same
  coverage. Plot success / declined / wrong against it, and propose a `detectable` descriptor + metrics on the
  detectable subset (as with `searchable`). Existing metrics stay bit-identical.
- **Done when:** a report with outcome-vs-detectability plots and a proposed threshold (Rae decides).

### T27. Non-rotator negatives from SMARTS noise light curves (roadmap step 2, 2026-11-09)
- **Agent:** `data-auditor` or `ranking-model-builder`
- **Status:** done, **merged 2026-11-10** (branch `claude/t27-nonrotator-negatives-008ccf`; `reports/2026-11-10_t27-nonrotator-negatives/`). Synthetic red noise not run. **Rae accepted the coordinator's recommendations on open questions 4–7 (2026-11-11):** (4) drop from the negatives any source whose stack has a persistent weak LS peak (A/B halves agree, like T20's `persist`) and list them alongside `periodic_low_amplitude`; do this inside the ranker-v1 task; (5) no separate task: fold the 6 `systematic_common_mode` full-year FPs into T29; (6) keep the 125 spike stacks out, consistent with the rotator sets; revisit if the pipeline gains spike masking; (7) skip synthetic red noise for now; reconsider for Roman (T28).
- **Why:** every SMARTS star is a rotator, so the ranker's decline threshold and false-positive rate would be calibrated
  only against weak rotators. T20 already isolated the noise sources: ~1,500 quiet ones (real-noise **non-rotators**) and
  206 periodic ones (mostly **real neighbouring variable stars**: contaminating-variable examples).
- **Do:** a scorecard/feature-table mode for noise-only light curves (truth = "no rotation"). Run on the quiet set
  plus synthetic red noise. Report the false-positive rate and which gates and features fire, and produce negative
  rows for T10. Use the coverage libraries so the negatives see the same sampling patterns.
- **Done when:** a negatives table T10 can join, plus false-positive metrics by coverage class.

---

### T5. Short-period recovery (<3 d) (open issue 1)
- **Status:** done, merged to main 2026-11-11 (Rae OK). Optional methods: none pooled (Rae accepted). Report
  `reports/2026-11-11_t5-short-period-recovery/`). Full-year <1 d deficit = top-10 crowding by red-noise peaks in
  `lombscargle`/`acf_fft`; fixed with hybrid raw-power / local-SNR peak ranking (new default, no extra compute).
  dev_medium full-year <1 d Stage-1 union 0.44 -> 0.70, fitted ceiling 0.33 -> 0.65; final success barely moves
  (`half_lag_consistency` rejects the rescued candidates). No optional method recommended for the pool. G2/G3 still fail.
- **Goal:** improve Stage 1 recall and final correctness in the `<1d` and `1-3d`
  bins. Separate the Nyquist/points-per-cycle wall (unfixable) from search
  failures (fixable).
- **Update (coordinator, 2026-11-11; `reports/2026-11-11_candidate-recall-by-method/`):** Rae's priority is <1 d recall,
  with minimal extra compute and no new false positives that survive the ranker. On dev_medium, all 7 methods together
  put the true period in the raw guesses for only 44% of <1 d stars full-year (63% assigned); the 3 pooled methods 34% / 60%.
  Best single addition is `acf_fft_highpass` (+0.099 full-year, +0.029 assigned). Every method is worse at <1 d full-year
  than on the same stars' assigned coverage (`acf_fft` 0.60 → 0.34): diagnose that shared deficit first, then choose which
  optional method(s) to pool by marginal recall, per-star compute, and FP rate on the T27 non-rotators.
- **Done when:** goals G2/G3 in `benchmarks/goals.json` pass with no regression guard
  tripped.

## Phase 3: features

### T9. Feature literature and empirical search
- **Agent:** `feature-researcher`
- **Status:** done, merged 2026-10-14 (`reports/2026-10-14_t9-feature-search/`). Rae answered its open questions 2026-10-14 (see P1, T10, T11, T17, P8).
- **Goal:** find features that separate correct candidates from P/2 and 2P
  aliases.
- **Done when:** report with a literature table, per-feature separation (AUC)
  by period bin, and any new features implemented, documented and tested.

---

## Proposed (agents add here; Rae promotes)

### P26. Scorecard `detectable` descriptor from a per-star detectability side table (from T26, 2026-11-10)
- **Status:** done, merged with T26 2026-11-11 (Rae said yes 2026-11-10): scorecard v6.
- **Proposed by:** T26 (`reports/2026-11-10_t26-detectability/`).
- **Idea:** a scorecard v6 `detectable` flag + detectable-subset metrics (like `searchable`; existing metrics bit-identical).
  The scorecard can't compute it itself (needs the T20 noise stack from the drive), so commit a per-star side table
  (`star_id, coverage pattern, snr_rot`) built by `tools/audit/detectability.py` for dev_small/dev_medium, and add a
  `--detectability <csv>` option that joins it. Keyed by coverage pattern, since detectability depends on it.
- **Not done yet:** a table for the holdout or other coverage draws (build with `tools/build_detectability_table.py`).

### P28. Headline card with fixed definitions (from the midway review, 2026-11-11)
- **Status:** done, merged 2026-11-12 (`facc568`). **Period population decided (Rae, 2026-11-12): `dev_medium`'s own
  period-bin mix is the default for R2–R4, not McQuillan+2014** (Kepler's selection has almost no P < 1 d stars, and we
  must stay sensitive to fast rotators). **Rae (2026-11-13) took the report's/coordinator's recommendations:** quote
  prevalence f = 0.1 as the canonical R4 number (0.3 / 0.5 stay in the JSON); activate H1, H3, H4, with H2 and H5 as
  regression guards; R5 reports hand both ways (declines as misses, and among answered stars only); P29's 70 d run is
  deferred. Follow-up: H1–H5 live only in the report. Encoding them needs `check_goals.py` to read the headline-card
  JSON (a protected-file change, now approved in principle). **Done 2026-11-13 (coordinator):** H1, H2, H3a/b, H4, H5
  are in `goals.json` and graded by `check_goals.py` on `headline.json` (`system` / `target_system` / `relative` keys).
- **Proposed by:** midway review (rec. 5).
  `tools/headline_card.py` built and tested; goals H1–H5 proposed in the report (`goals.json` untouched).
  Awaiting Rae: period population, prevalences, which goals to activate.
- **Idea:** one small, fixed table that every method/ranker report quotes, computed from the existing scorecard per-star
  CSVs. It needs no new scorecard subsets. Rows:
  - assigned coverage at the real coverage mix (`coverage_weight`);
  - success re-weighted to a named period population;
  - correct-only beside success;
  - precision at a stated non-rotator prevalence;
  - a Claytor+2022-comparable "fraction within 10% / 20% at the most-credible half".
- Activate 3–5 goals in `goals.json` on these numbers (Rae's call).

### P30. Repo and docs diet (from the midway review, 2026-11-11)
- **Agent:** `repo-curator`.
- **Status:** done, merged to main 2026-11-11 (Rae OK) (`reports/2026-11-11_p30-repo-docs-diet/`); results bit-identical on dev_small.
- **Idea:** one session, results bit-identical:
  - **Code:**
    - delete `claude_files/old/`;
    - settle open issue 9 (`batch_test_acf_fft_highpass.py`);
    - retire `batch_test_guesses.py` and `run_debug_baseline*.py` (the scorecard and `build_feature_tables.py` cover them);
    - prune superseded `benchmarks/baselines/`.
  - **Docs:**
    - refresh `PROJECT_CONTEXT.md` §4 (issues 2–5 and 12 are stale) and `METHODOLOGY_NOTES.md` §7 (both still say there is no ranker);
    - fix the code map (lists a missing `example_usage.py`);
    - fix the stale TASKS statuses (T1, T16e, T21, T26);
    - move done tasks to `TASKS_DONE.md` and old changelog entries to an archive file;
    - cap report TL;DRs at ~150 words in the write-report skill.

### P27. Real-TESS validation set: known rotators and known non-rotators (from the midway review, 2026-11-11)
- **Proposed by:** midway review (`reports/2026-11-11_midway-review/`, rec. 1).
- **Why:** nothing has been scored on real TESS light curves yet. SMARTS noise comes from faint "galaxies" reduced closer to
  SAP, while real rotation work uses PDCSAP/QLP/TESS-SPOC (long-period attenuation, real stellar noise). The non-rotator
  false-positive rate on real stars (pulsators, EBs, blends) is the number a Roman/TESS catalogue depends on.
- **Idea:** a small (≤ 500 stars), frozen manifest of FFI light curves: known rotators (Kepler-field overlap with
  McQuillan+2014, cluster members with K2 periods, an independent TESS CVZ catalogue), plus known non-rotators/variables
  (Prša+2022 EBs, Gaia DR3 classes). Add a scorecard dataset string, with correct-within-10%/20%, alias and FP rates
  per period bin. Rae picks the sources (review open question 1). The downloads are Rae's local job.
- **Rae's initial direction (2026-11-11; fuller answer to come):**
  - **Known rotators:** start with members of young open clusters. Their light curves are well studied, and each period can
    be sanity-checked against the gyrochronology expected for the cluster's age (isochrone).
  - **Known non-rotators** are harder. Options: white dwarfs, or follow Claytor+2025 and use red clump stars (slow rotators).
    Zach Claytor shared the TIC IDs of the 2025 paper's training stars; retrieve them and check that they are quiet.

- **Rae's additions (2026-11-12):**
  - Check the white-dwarf / red-clump instinct against the literature, and note the problems other papers report with
    each as a "non-rotator" sample.
  - Keep a running list of useful papers and report it as a citation list.
  - For every literature period, record the method (photometric spot modulation, v sin i / rotational broadening,
    spectroscopic activity, …) and the data set (ground-based survey, K2, Kepler, TESS, …).
  - Zach's TIC list is committed at `datasets/external/claytor2025_nonrotator_ticids.txt` (23,332 IDs; provenance and
    caveat in `datasets/external/README.md`).
  - Consider other light-curve sources too, e.g. TGLC and CDIPS, alongside QLP / TESS-SPOC / eleanor.
- **Status: done 2026-11-19** (freeze merged: `tessval_v0`, Rae's answers applied; report in `reports/`). Earlier status: scoping merged 2026-11-19 (`reports/2026-11-12_validation-set-scoping/`; draft manifest
  `datasets/proposed/p27_validation_draft.csv`, 480 stars). **Rae (2026-11-19): skip the 70–180 d block for now.**
  **Frozen 2026-11-19, v1** (`reports/2026-11-19_p27-freeze/`, branch `claude/p27-freeze-27f7e1`): `datasets/tess_validation_v1.csv`
  with a locked 30% holdout (`split`), unscorable/crowded stars replaced, Gaia-class pulsators; loader `claude_files/tess_lc.py`,
  `tools/download_tess_validation.py`, additive outcomes (`metrics['tessval']`) and strings `tessval_v1_{sap,pdcsap}[_eb|_neg|_eu]`.
  Next: Rae runs the download (2.06 GB), then first scores on the validation split only; Zach's vetted subset is open.
- **Rae's decisions (2026-11-13), on the report's Q3–5:**
  - Q3 mix (268 rotators / 122 negatives / 40 expected-undetectable / 50 EBs): about right.
  - Q5 long periods: **not OK to have nothing at 70–180 d.** Add a small long-period block; options in the coordinator's
    note below. Rae picks.
  - Q4: a 0.2–0.5 d detection on a red-clump giant is its own outcome, named **`pulsation`** rather than `seismic`
    (coordinator agreed). `pulsation` also covers δ Sct / γ Dor hits on hot stars, and the star's class
    tells the mechanisms apart.
  - Q7 (freeze): after the long-period block is settled.
- **Long-period block options (coordinator, 2026-11-13; to quantify before Rae picks):**
  - (a) Ground-based M-dwarf periods independent of TESS: MEarth (Newton+2016, 2018; periods to ≳ 100 d) and ASAS
    (Kiraga & Stępień 2007; Suárez Mascareño+2016). Pick the stars TESS covered with ≥ 10 sectors in a year (CVZs).
  - (b) Kepler-field stars at 50–100 d (Santos+2019/2021 extend past McQuillan+2014's ~70 d ceiling). Few reach > 70 d
    with TESS coverage.
  - (c) Gaia DR3 `vari_rotation_modulation`, but its periods are mostly short; check how many exceed 70 d.
  - Whatever the source, a 70–180 d star needs ~2 cycles, i.e. 140–360 d of near-contiguous coverage (CVZ). In most
    cases the honest outcome on TESS is a decline. So this block mainly measures decline honesty and SAP-vs-PDCSAP
    attenuation, plus recovery for the few CVZ stars. Target ~20–40 stars.

### P49. Survey existing Roman noise and systematics models (Rae, 2026-11-19)
- **Proposed by:** Rae. WG6's improved noise is white Gaussian only (P34: optimistic). Before building our own, find what
  other groups use for GBTDS noise and systematics (red noise, detector effects, crowding, inter-season offsets): Roman
  project / science-team simulations, microlensing pipelines, published GBTDS simulations. Literature/web search;
  deliverable is a short report on what can be reused.
- **Status: done 2026-11-19** (report merged). Surveyed — [`reports/2026-11-19_roman-noise-survey/`](../reports/2026-11-19_roman-noise-survey/README.md)
  (branch `claude/p49-roman-noise-survey-2e5f2d`). Nobody has a time-correlated GBTDS noise model: Penny+2019,
  Tamburo+2023, Wilson+2023 (RImTimSim, MIT), Weiss+2025 all use white noise + a ~1 mmag (1.3 ppt) floor. WG6 improved
  σ is the same kind of budget; the literature budget is 1.06–1.24× it at F146 16–20. Nothing covers 1–50 d systematics
  (drifts, roll, snapshot gaps, season offsets): build a parametric stress layer ourselves (P55). D5: ×0.7 is consistent
  with blackbody spot contrasts (0.65–0.80); Weiss+2025 use 0.54–0.60 for oscillations. No pipeline code changed.
- **Rae (2026-11-19), merged:** (1) raise the white floor in `romrot_v0`: σ² = σ_WG6² + (0.9 mmag)², i.e. Wilson+2023's
  1.3 ppt (coordinator's pick within option b; 0.3 mmag = Penny's 1 mmag is the lighter alternative); (2) 1–50 d
  systematics: **wait for season-1 data** (P55 parked; no guessing ahead of the data); (3) **yes to a per-star blend
  fraction** (P56); (4) **keep ×0.7** (D5 closed); (5)-(6) not answered (RGES-PIT/Wilson ask; low-cadence seasons).

### P58. Refresh the noise table to the 2026-11-10 flags (`_v2` clean dev manifests) (dev-set-builder, P57 follow-up)
- **Why:** the drive's T20 flags were updated 2026-11-10: the 24 `noise_quiet_coherent` dev stars are now class
  `periodic_low_amplitude` and `exclude_from_training`, and 229 dev_medium stars' class is `systematic_common_mode`
  (the committed `benchmarks/noise_sources_dev.csv` still says `quiet`). dev_medium_clean keeps 22 of those 24;
  dev_medium_b_clean (current flags) has none, and the scorecard's `quiet_noise` breakdowns use stale classes.
- **Do (if Rae wants it):** rebuild the table without `--keep-existing`, write `dev_{small,medium}_clean_v2.csv`
  (never edit the frozen files), rerun the `_v8` baselines on them. Needs Rae's OK: it changes the judging set.
- **Rae (2026-11-20): deferred** to the next baseline-changing batch (not before P44).
- **2026-12-14, cost and effect checked** (decision open; Rae asked for the trade-offs of now vs later). No pipeline rerun needed: `tools/rescore_subset.py`
  derives the new baselines from the `_v9` tables. Dropping the 22 stars moves hand to 0.272 / 0.018 full-year and 0.157 / 0.022 assigned, and the
  ranker (P62, per-bin 0.85) to 0.338 / 0.012 and 0.214 / 0.016. The two-set pick stays 0.85 (0.84 fails assigned, 0.0235 > 0.0223).
  Independent of P61, which needs a threshold re-tune; they can share a `_v10` or not. Needs the drive for the noise table.
- **Status: done 2026-12-14** (merged, Rae). `reports/2026-12-14_p58-noise-refresh/`; `goals.json` dataset strings now name `dev_medium_clean_v2`, targets unchanged.

### P64. Ranker v1 on the TESS validation 70% (from ranker v1, 2026-11-21)
- **Proposed by:** ranker v1 report. This was optional in the brief and was not cheap: it needs feature tables for the validation stars, not just scorecard runs.
- **Idea:** build T10-style tables for the unlocked 70% (`TESS_VALIDATION_ROOT`, local, ~8 min of pipeline plus features). Score v1 at the 0.86 per-bin pick, and compare with `runs/tessval_v1_l0x_*`. This is the first real-data check of the decline model's transfer.
- **Status: done 2026-12-14, merged (Rae)** (`reports/2026-12-14_p64-ranker-tess/`). SAP: ranker 48 right / 28 wrong vs hand 47 / 18 (n=190); PDCSAP 64 / 8 vs 58 / 11 (n=130). Most bad SAP answers are ~13.7 d orbit systematics on QLP-only stars.

### P102. Quiet TESS stars as real noise for our own ranker training set (from P99/P90, 2026-12-16)
- **Status: done, merged 2026-12-21 (Rae)** (`reports/2026-12-16_p102-quiet-stars/`). Current pool: v3.1, 4,256 stars (`p102_noise_pool_v3_1.csv.gz`). History: Full run done: 9,445 of 14,147 drawn stars pass; common mode capped at 1/3 per coverage stratum (1/2 in CVZ and single-year 200 s): pool 4,257 (`in_pool` in `datasets/proposed/p102_noise_pool_v3.csv.gz`). Rae leans away from QLP for the final catalogue (2026-12-17). Candidate table,
  pilot classes, draw, sizing and TARS Table 2 done. **Bulk download for the 10k target started 2026-12-16** (Rae's OK; 14,147 stars, 88,495 files, all sectors uncapped, ~39 GB, `/Volumes/Data_Vault/p102_quiet_noise`, `pilot.py bulk --target 10000`); batch 1 (1,002 stars) checked under one pipeline per star: 65.6% kept; contaminated-neighbour cut, an excess-noise rule and the remaining 13,145 stars wait for Rae.
- **What:** the first step of P99: choose real quiet TESS stars (Tmag 8–15, TESS-SPOC and QLP FFI light curves) to use as injection
  noise. **Label, don't just cut:** a candidate table with a class and reasons, not a short list of the flattest stars (that would make
  the noise unrealistically clean and keep the ~13.7 d orbit problem, P90). Classes `quiet` and `systematic_common_mode` (noise pool),
  `contaminated_neighbour` (labelled subset), `periodic_low_amplitude` and `variable` (out; EBs and pulsators are future labelled periodic
  variables with their true period, not negatives: Rae, 2026-12-16; see P103).
- **Rae (2026-12-15):** Tmag 8–15; giants included as a flagged subset; SPOC SAP + PDCSAP and the matching QLP fluxes; stars only; a quiet
  star's own weak periodicity is accepted and recorded (`P_ref`-like).
- **Do:** catalogue parent sample (minus `tess_validation_v1`, TOIs, hosts) with flags (TARS, Gaia DR3 variability, VSX, TESS EBs,
  contamination, neighbours, RUWE, LMC); coverage-aware stratified draw with restoring weights; light-curve checks on a ~200-star pilot
  (persistent periodicity that catches the T20 misses, excess RMS, common-mode, box dips, flares); figures; sizing. The bulk download
  of the 10k target was approved by Rae on 2026-12-16. Code: `claude_files/noise_pool.py` (survey-agnostic) + `tools/quiet_stars/`.
- **Agent:** `data-auditor`.

### P103. Scoping: can the pipeline find all periodic variables, not only rotators? (Rae, 2026-12-16)
- **Status: done, merged 2026-12-21 (Rae)** (`reports/2026-12-16_p103-periodic-vars-scope/`). Rae (2026-12-21): the shortest period searched depends on
  cadence (P106). Still open: gates vs ranker for detached EBs (P105) and the near-equal EB label (report, question 2).
- **Decision behind it (Rae, 2026-12-16):** the ranker answers "is there a trustworthy period, and which candidate is it" for any periodic signal;
  it declines only quiet stars, noise and systematics. A separate type flag (T29) runs after it. Eclipsing binaries' true period is the **orbital**
  period (their light curves repeat at P_orb/2). This fixes a contradiction in `docs/ROADMAP_LONG_TERM.md`, which had EBs and pulsators as decline
  negatives. Before the training-set design (P99) is fixed, size what this changes.
- **Scope and labels (Rae, 2026-12-16):**
  - **EB labels:** catalog truth is P_orb. In training, detached EBs with unequal eclipses are labelled P_orb; ambiguous near-sinusoidal EBs
    (contact, ellipsoidal) are labelled with the period the light curve repeats at (P_orb/2), and the type flag (T29) applies the factor 2.
    This keeps the ranker from learning to double rotators' periods.
  - **Pulsators in scope** (periodic or quasi-periodic, ~0.1–100 d, common in the survey). Tier 1: gamma Dor; RR Lyrae (RRab, RRc); red-giant
    semi-regulars and OSARGs with P < 100 d; delta Sct with dominant P >= 0.1 d and delta Sct / gamma Dor hybrids; classical and type II Cepheids.
    Tier 2 (low weight): SPB, Be stars, beta Cep. Labelled with the dominant-mode period; multiperiodic and quasi-periodic stars flagged.
  - **Out of range** (delta Sct below 0.1 d, Miras and other P > 100 d): labelled "decline, out of range" in training, not left out.
    Out of scope: roAp, sdB, white dwarfs, BLAPs, heartbeat stars.
  - **Solar-like oscillations in red giants:** "no trustworthy period", flagged `pulsation` (no single true period).
- **Do (read-mostly, small runs):**
  1. **Audit rotation assumptions.** List every place in `claude_files/` and `benchmarks/` that assumes the signal is rotation: outlier clipping,
     binning or smoothing, the shortest searched period and other period-range limits, comb checks and gates, features whose meaning
     depends on spots, scorecard truth and outcomes. For each: file:line, what it assumes, whether it breaks EBs or pulsators, and the likely fix.
  2. **Probe run (~5–30 stars; ask Rae before going past 5):** known EBs (detached and contact), and pulsators of a few types with periods the
     cadence can reach. Take them from the Roman-cadence WG6 non-rotating variables with OGLE OCVS truth (`tools/fetch_ogle_truth.py`; the
     drive is needed, so check the mount), plus TESS EBs and in-scope TESS pulsators from published catalogs (required, since
     P99 is a TESS set; none from `tess_validation_v1`'s locked 30%). For each star: does preprocessing keep the eclipses or pulsations, is the true period (EBs: P_orb) proposed by any method, does it
     pass the comb checks, and what does the current pipeline report (P_orb, P_orb/2, other, declined)?
- **Figures (required):** per-star stage-by-stage outcome (survives preprocessing / proposed / passes checks / final answer) for each class;
  before/after-clipping light curves for a few EBs; reported vs true period (P_orb/2 and 2P lines marked).
- **Also report:** the fraction of EBs that are detached-with-unequal-eclipses vs ambiguous near-sinusoidal (sets the label rule's reach); a
  recommended source of training EBs (real catalog stars vs simulated with an eclipse model, with the dependency cost); truth catalogs for each
  in-scope pulsator class (OGLE OCVS incl. its OSARG/SRV lists, Gaia DR3 classes, published TESS catalogs, checked against ADS).
- **Output:** a ranked change list (must change / check / leave alone) with rough sizes, and what it means for P99's design and the scorecard
  (class-aware truth, an EB outcome; protected files, so propose, don't edit). No method changes in this task.
- **Rules:** don't edit protected files (goals, scorecard metrics, `evaluation.py`, manifests, test assertions); bibliography entries for any
  catalog or paper used (checked against ADS). **Agent:** `data-auditor` (read-only on pipeline code), or a general session on Sonnet.

### P92. Mission config: replace the hard-coded TESS constants (Rae, 2026-12-15; from D6; for the coordinator)
- **Status (2026-12-22):** done, in the `_v10` baselines (`claude_files/mission.py`; all values identical): `reports/2026-12-22_v10-refresh/`.
- **Plan (agreed with Rae, 2026-12-21):** keep only the mission name, known systematic periods and sector length in the config. Measure cadence from each
  light curve (it varies within TESS), so the shortest-period rule (P106) works for any mission. Leave noise and populations out. Goes in before `_v10`.
- **Rae (2026-12-15): wants the coordinator's opinion on how to implement this, and whether it goes before the P90 retrain, before any code changes.**
- **Why:** mission knowledge is baked into the general feature layer. `ml_features.py` defines `TESS_ORBIT_DAYS = 13.7` and `TESS_SECTOR_DAYS = 27.4`;
  they feed `tess_timescale_rel_dist` (the orbit ladder 3.43-54.8 d) and `n_sectors_observed`. On Roman or Kepler data these features are silently
  meaningless. Some coverage features are in days (`baseline_days`, `largest_gap_days`, `longest_contiguous_days`), which ties the ranker to TESS-like
  sampling; others are already unitless (`P_over_longest_segment`, `P_over_reach`, `n_cycles_observed_total`).
- **Idea:** a small mission-config object (cadence, known systematic periods, recommended flux column, maybe segment length) that each loader produces
  alongside the shared `PreprocessedLightCurve` (`load_smarts_fits`, `tess_lc.load_tess_star`, `wg6.load_wg6_roman`), and that features consume. A generic
  "relative distance to the nearest known systematic period" feature replaces `tess_timescale_rel_dist`; arrays with no mission get an empty list.
- **Coordinator's opinion (2026-12-15):** a small mission record per loaded light curve (cadence, known systematic periods, segment length, flux
  column), produced by each loader; rename `tess_timescale_rel_dist` to a generic "distance to known systematic period" with identical TESS values; leave
  the day-valued features alone for now; can land with the P90 retrain without overlapping other work.
- **Rae (2026-12-15): try the small version, but don't over-commit to this design.** Rae isn't convinced it's right: first think through what could
  meaningfully vary from mission to mission (cadence, gaps, systematics, noise, flux products, blending, period range...) and how to capture it. Keep the
  change minimal and easy to replace; the design question stays open (D6).
- **Questions for the coordinator:** where the config lives and how it travels (loader output, argument to `fit_rotation_period` and
  `extract_candidate_features`, or both); how to keep old feature tables comparable; whether the day-valued coverage features become ratios or stay; whether
  this changes ranker inputs enough that it must land before the P90 retrain or can wait for the next one; how it interacts with P90's orbit-locked
  feature option (b).
- **Agent:** to be decided with the coordinator.

### P98. Count answers at a systematic's period as their own outcome, not plain "wrong" (Rae, 2026-12-15; from P83)
- **Status (2026-12-22):** done, in the `_v10` baselines. Goals and the two-set rule judge the TOTAL wrong rate (Rae), not the split proposed below: `reports/2026-12-22_v10-refresh/`.
- **Rae (2026-12-15):** answers that match the noise source's own period (or another known systematic, e.g. TESS's ~13.7 d orbit) should be a category
  separate from "wrong". Why: they tell us how often systematics, not the method, cause errors, which decides whether the catalog runs need
  pre-conditioning (remove systematics before the search) or post-selection (drop detections that match a known systematic period).
- **Already there:** the scorecard writes a per-star `noise_period_match` flag (a `wrong` answer within REL_TOL of the noise source's P_ref). This task
  makes it a top-level outcome (e.g. `wrong_systematic` beside `wrong`) in the scorecard summary, `check_goals.py` and the figures.
- **Needs Rae's OK in the brief, because it touches protected files:** `benchmarks/scorecard.py` metric definitions, `claude_files/evaluation.py` if
  the outcome lives there, and how the two-set rule and `goals.json` treat the new category (proposal: the rule's wrong rate excludes
  `wrong_systematic`, which is tracked and reported on its own). Keep the old `wrong` total recoverable so `_v9` comparisons still work.
- **When:** batch with the next baseline refresh (queue in `TASKS.md`), so the `_v10` baselines carry the new outcome. It also settles P83's open
  question 2 (the one-star breach was a noise-source-period answer) and is the outcome P90 needs for the 13.7 d orbit.
- **Later, for the catalogs:** a post-selection flag for detections at known systematic periods (mission config, P92, holds the periods).

### P112. Our own light curves: 40-star pilot with `unpopular` and TGLC (Rae, 2026-12-21; after P109's timings)
- **Status (2026-12-22): run, report in draft** (`reports/2026-12-21_p112-lc-pilot-results/`). `unpopular` without its polynomial term works to ~15 d, with it from 30 d up; TGLC did not
  clearly win. **Rae, 2026-12-22:** TGLC paused until Robby's pipeline can be compared on the same stars; keep the cutouts; keep the three contaminated rotators as
  hard cases; making both versions for every star waits; tune 7-30 d (P122, done).
- **Preparation (2026-12-21):** `reports/2026-12-21_p112-lc-pilot-prep/`; stars `datasets/proposed/p112_pilot_stars.csv`; code
  `tools/lc_pilot/`; loader option `load_tess_star(keep_levels=True)`. Rae approved the download, star list and pass limits.
  **Rae, 2026-12-21:** `unpopular` on all 40 stars; TGLC only on the three most crowded rotators, dropped if it does not clearly win there. 42.6 GB in all.
- **Goal:** how good our own light curves look, above all across sectors, and what they cost. Large runs go to the RRN (P111).
- **Loader option first:** `tess_lc.load_tess_star` divides each sector by its own median, which erases real level changes between sectors. Add an option
  that keeps the levels; the default stays as it is.
- **Stars (about 40, 4-6 consecutive sectors each, outside `tess_validation_v1`):** 15 long-period variables (Rae's idea: smooth over more than a sector, so
  their sector joins should line up), 15 quiet stars, 10 known rotators. Match brightness across the groups and avoid saturated stars. Take the rotators from
  cluster stars with CDIPS light curves in consecutive sectors.
- **Compare on the same stars, where available:** `unpopular`, TGLC, SPOC, QLP (comparison only), and the published CDIPS light curves from MAST, raw and
  corrected. We don't run the CDIPS pipeline: it reduces whole CCDs per sector, is tested only on Linux, and needs `fitsh`, a Gaia DR2 copy, astrometry.net
  and PostgreSQL. Robby's pipeline joins when his documentation arrives.
- **Measure:** jumps at sector and orbit breaks, point-to-point noise, recovery of known periods, and cost per star-sector.
- **Guard against a false pass:** a correction can make joins line up by removing the slow signal. Compare the variables with ground-based light curves,
  and inject known slow signals into the pixels before the correction.
- **Size:** very roughly 70 GB of 50x50 cutouts streamed over 1-2 h for `unpopular` (from P107's per-sector figures). TGLC needs larger cutouts; see P109.
  Tell Rae the download size and get an OK before starting it.

### P122. An `unpopular` setting that keeps 7-30 d signals (from P112, 2026-12-22; Rae approved)
- **Status (2026-12-22): done, report in draft** (`reports/2026-12-22_p122-unpopular-tuning/`). One setting is not enough. Pair A + B, taking the stronger answer: 218 of 252 held-out
  injections correct, against 194 for the current version. Shortlist for P124; nothing adopted. **Waiting for Rae:** which options go on.
- Neither pilot setting is reliable there: without the polynomial term a 15-d signal keeps ~40% of its amplitude and 30 d is found in 13 of 30 tries; with it, 15 d is found in 1 of 30.
- Vary the regularisation, number of predictor pixels, block size (k) and polynomial order on P112's cutouts (local, no download); inject 7-30 d at several amplitudes. Tune on
  half the quiet stars, judge on the other half. If no setting covers the range, design how the pipeline combines the two versions.
