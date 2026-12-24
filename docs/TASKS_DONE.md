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

## Archived from the proposed board at the 2026-12-22 handoff (merged work; text unchanged)

### P44. Lag-0 tooth in the comb fit's mean-height SNR gate and outlier rejection (from P43 clean rerun, 2026-11-16)
- **Proposed by:** P43 clean-rerun report (`reports/2026-11-16_p43-clean-rerun/`).
- **Idea:** under the `local` solvers the lag-0 tooth has no free vertex, so it is pinned at the vertex line's intercept,
  fits 2-5x worse than under `lsq`, and MAD outlier rejection drops it (13 of 26 lost star-modes vs `_v7`). Its height is
  ~ACF(0) and says nothing about P, yet under `lsq` it props up `mean_height_snr`. Try excluding the lag-0 tooth from
  rejection and from the SNR mean (as the vertex statistics already do), for every variant; needs Rae's OK since it
  changes the gate's meaning. Rescore dev_medium_clean both modes.
- **Done, merged and adopted as default (Rae, 2026-11-20):** `local_tol_trim_l0x`, cutoff 1.02 (full-year rule kept;
  Rae fine with full-year). `_v9` baselines. Report `reports/2026-11-20_p44-lag0-out/`. Follow-up P59 approved.
- **Rae (2026-11-19): yes, leave the lag-0 tooth out** of both the window rejection and the `mean_height_snr` mean.
  The gate's 1.0 cutoff was calibrated with the tooth inside, so set the new cutoff on a **fresh dev set drawn from the
  drive** (noise-clean stars, disjoint from dev_small/dev_medium/holdout/train_v0), not on dev_medium; then judge on
  dev_medium_clean vs `_v8`. Queued for the next drive session.
- **Status (2026-11-20): done, report draft** (`reports/2026-11-20_p44-lag0-out/`, branch `claude/p44-lag0-out-f25a41`):
  variant `local_tol_trim_l0x` (spec key `lag0_tooth="exclude"`, cutoff 1.02 set on dev_medium_b_clean full-year).
  dev_medium_clean full-year 0.265/0.024 -> 0.270/0.019, assigned 0.153/0.030 -> 0.154/0.030; B flat; all check_goals PASS.
  Only 1 more of P43's 13 lag-0 star-modes returns (their real teeth are < 1 sigma). Rae to decide default + `_v9`.
- **First P43 attempt's version (2026-11-15, `reports/2026-11-15_p43-decayed-tail/`):** under the local solver the MAD residual-RMS rejection drops the tallest teeth of a decaying ACF (RMS scales
  with peak height), and separately keeps the SNR gate honest by dropping noise combs' lag-0 tooth (ACF(0) = 1 props
  up mean SNR). Replace both with explicit rules: a height-relative (scale-free) rejection or a decayed-tail cut on the
  vertex/height evidence, and a `mean_height_snr` over teeth n >= 1. The SNR threshold was calibrated with the lag-0
  tooth inside, so this needs a fresh dev set from the drive (not dev_medium) to set it honestly.

### P50. Evaluate Toeplitz-LS fast periodogram (Rae, 2026-11-19)
- **Proposed by:** Rae. Could Toeplitz-LS (Rutkowski & Poleski, arXiv 2611.20300; github.com/kkrutkowski/Toeplitz-LS)
  replace or speed up `guess_lombscargle`'s astropy periodogram?
- **Rae (2026-11-19): not adopted; parked.** Keep it in mind if the pipeline is ever adapted to **sparser surveys**
  (heavily gapped / irregular sampling, where a denser frequency grid with Nf ≫ N or multiharmonic periodograms
  would make `tls` pay off). Report merged to main.
- **Status: evaluated** — [`reports/2026-11-19_toeplitz-ls-eval/`](../reports/2026-11-19_toeplitz-ls-eval/README.md).
  Verdict: don't adopt for speed. LS is 1.0–1.6% of production per-star time; float64 `tls` is 0.84–0.92× astropy
  on the main grid (production −0.1 to −0.3%). It is exact (≤4e-14 vs astropy's direct sum), whereas today's astropy
  `fast` path errs up to 1e-4 (1/20 top-10 lists differ, 10th slot). Revisit if a grid with Nf ≫ N is ever needed (3.7–7×
  at Nf = 100k–200k), or for cheap multiharmonic (nterms = 2–3) periodograms as a possible P vs P/2 ranker feature (idea only).
  No pipeline code changed; nothing installed in `ss_openblas`.

### P57. Second ~1,000-star noise-clean dev set, `dev_medium_b` (coordinator, 2026-11-19)
- **Why:** dev_medium_clean has judged every method change since mid-October (comb default ×3, gate cutoffs, rejection
  window, `_v8` baselines), so the pipeline has adapted to those 874 stars by an unknown amount, and the holdout must
  stay locked. A second, independent set measures and limits that.
- **Build (dev-set-builder, drive plugged in):** ~1,000 stars, noise-clean (no `noise_exclude`), same stratification as
  dev_medium, disjoint from dev_small, dev_medium and holdout; frozen manifest `datasets/dev_medium_b_clean.csv`, files
  to `data/smarts_dev/` (~170 MB). Fresh `_v8` baselines on it, full-year and assigned, with the default `local_tol_trim`.
- **Use:** tune thresholds on one set, judge on the other; adopt a method change only if it does not regress on either;
  alternate the tuning set between tasks. First use: P44's lag-0-free cutoff is set on `dev_medium_b`, judged on
  dev_medium_clean vs `_v8` (this replaces P44's "fresh drive dev set"). Report `_v8` on B vs dev_medium (0.265 / 0.024
  full-year) as the overfit check.
- **Rae (2026-11-19): yes, queue it** for the drive session, before P44.
- **Status (2026-11-20): built, report draft** (`reports/2026-11-20_p57-dev-medium-b/`, branch `claude/p57-dev-medium-b-16ebac`):
  `datasets/dev_medium_b_clean.csv` (1,000 stars), baselines `dev_medium_b_clean_{fullyear,assigned}_v8` (0.274 / 0.034
  full-year, 0.167 / 0.020 assigned; consistent with dev_medium_clean, no overtuning sign). Noise TICs are shared with the
  other sets (pool has too few) and the < 1 d bin is all solar shear (anti/none cells exhausted); see the report's open questions.
- **Merged 2026-11-20 (Rae).** Decisions on the report's questions: (1) leave the 24 coherent-quiet stars in the `_clean`
  sets for now; fold the cleanup into the next baseline change (P58); (2) shared noise TICs accepted; (3) all-solar < 1 d
  bin accepted; (4) no detectability split for B (P44 doesn't need it). Done; move to `TASKS_DONE.md` at the next tidy.

### P59. Lag-0 tooth out of `n_peaks` and `frac_positive_heights` too (from P44, 2026-11-20)
- **Proposed by:** P44 report. With `lag0_tooth="exclude"` the rejection now keeps the lag-0 tooth, so it is an
  always-positive tooth in `frac_positive_heights` (blocks 10-33 fewer stars) and counts toward `n_peaks`. Leaving it
  out of every gate statistic would make the comb gates consistent; it needs a joint re-set of `frac_positive_heights`
  0.8 / `min_peaks_required` 4 on dev_medium_b_clean (sweep harness `reports/2026-11-20_p44-lag0-out/p44lib.py`),
  judged on dev_medium_clean. Needs Rae's OK (changes gate meanings).
- **Rae (2026-11-20): approved.** Leave the lag-0 tooth out of `n_peaks`, `frac_positive_heights` (and
  `frac_vertex_in_window` where a variant uses it). Re-set the affected thresholds on dev_medium_b_clean (full-year rule,
  as in P44), judge on dev_medium_clean vs `_v9`.
- **Status (2026-11-20): done, report draft** (`reports/2026-11-20_p59-lag0-gates/`, branch `claude/p59-lag0-gates`):
  spec key `lag0_gates`, variants `local_tol_trim_l0x2` (B full-year rule: min_peaks 2, frac_pos 0.6, SNR 1.06) and
  `l0x2b` (3, 0.6, 1.06). The definition alone is neutral; the rule's pick gains success but raises dev_medium wrong
  0.019 -> 0.027 fy / 0.030 -> 0.049 as (and min_peaks 2 disables the few-peaks guard). Recommendation: keep `_v9`.
- **Merged 2026-11-21 (Rae)** as opt-in variants; default stays `local_tol_trim_l0x`, `_v9` stands (no `_v10`). P60
  queued; few-peaks trigger noted in `comb_fit.py`; tuning rule now requires both modes (CLAUDE.md). Done.

### P63. Make `half_snr_min` a built-in feature-table column (from ranker v1, 2026-11-21)
- **Proposed by:** ranker v1 report.
- **Why:** it is a side table today (`tools/build_half_coherence_table.py`) because the P31 tables predate it.
- **Idea:** at the next table rebuild, compute `half_coherence_features` inside `tools/build_feature_tables.py`. It costs ~0.13 s per star on full-year light curves with astropy `fast`. Then drop the side-table step.
- **Status: dropped (Rae, 2026-11-21).** The ablation found no gain. A split in time conflates baseline with spot lifetime, so the feature means different things in full-year and assigned coverage. Don't add time-split candidate features without normalizing for the baseline.

### P65. Noise-source periods behind wrong answers: second signals and the P58 refresh (from ranker v1 loss audit, 2026-11-21)
- **Proposed by:** ranker v1 loss audit (`reports/2026-11-21_ranker-v1/loss_categories.py` → `data/loss_categories.csv`). Rae asked for it, 2026-11-21.
- **Why:** at the v1 pick, 31% of the 64 answered-wrong star-tables report the noise source's own period (`P_ref`, or ½× or 2× it), against 3% by chance. 14 of the 64 come from the 22 `periodic_low_amplitude` stars that `dev_medium_clean` still keeps under its old flags; the P58 refresh would remove them.
  - Several "quiet" sources give the same wrong period on several stars while their `P_ref` (the stack's top LS peak) is something else: TIC 10001742265 gives ~0.97 d on 3 stars (`P_ref` 25.9 d); TIC 10001638867 gives 1.40 d on 3 stars (`P_ref` 9.39 d); TIC 10001514155 gives ~0.96 d.
- **Do:** (a) look for secondary periodic signals in the noise stacks: the top N LS peaks, or the time-split S/N at each peak. Report how many "quiet" sources carry one and whether they explain the repeat offenders. Plot the offenders' stacks and periodograms. (b) Report hand's and v1's wrong rates on dev_medium_clean with and without the 22 stars. That gives Rae what she needs to decide on P58, which changes the judging set and so needs her OK.
- **Agent:** `data-auditor`.
- **Status (2026-11-22): done, report draft** (`reports/2026-11-22_p65-noise-periods/`, branch `claude/p65-noise-periods-c39360`). 34 of 64 v1 wrong answers sit on a coherent noise-stack signal (S/N >= 5; null 1.8): 13 at `P_ref`, 21 at a *secondary* signal (all three repeat offenders). 69 kept-class sources carry one at S/N >= 20. Without the 22 stars, dev_medium_clean wrong: v1 0.016 -> 0.011 fy / 0.025 -> 0.015 as; hand 0.019 -> 0.018 / 0.030 -> 0.022. Recommends P58 at the next baseline change; proposes P71-P73.
- **Merged; Rae's answers (2026-12-14):** keep the second-signal sources in training and give the ranker a feature for them (P72); run the 1.4 d neighbour
  check (P73, done); keep watching these real-signal wrong answers (P76).

### P68. Recoverable periods that no method proposes (from ranker v1 loss audit, 2026-11-21)
- **Proposed by:** ranker v1 loss audit. Rae asked for it, 2026-11-21.
- **Why:** 430 star-tables are `searchable` but have no correct or alias candidate at all. No ranker can fix them. They concentrate at < 1 d (149) and > 30 d full-year (58), with ~40 per bin between.
- **Do:** first check how many < 1 d cases remain after P31 and P32 (the rescued sub-day candidates are already in these tables). Then sample per bin and plot the light curves and method spectra with the true period marked. Classify why each method missed it (amplitude, harmonic structure, filtering, search range) and hand the top cause to a method task.
- **Agent:** `method-improver`.
- **Status (2026-11-22): diagnosed, report draft** (`reports/2026-11-22_p68-missing-candidates/`, branch `claude/p68-missing-candidates-1dd386`). 343 of 430 (80%) have no detectable signal at P, P/2, 2P or near P against a per-star null; a comb fit seeded at the true P passes for 0 of 430 (controls 55%); the pool is the low-amplitude tail. The remaining classes are at chance rates except 10 beyond reach. 149 < 1 d remain. No method task for the top cause: P74 (label) and P75 (small method task) below.
- **Merged; Rae's answers (2026-12-14):** keep a `detectable` flag but leave the stars in the scoring denominators (P74); near-miss fix (P75) waits for P66 and P67.

### P73. FFI check of the P65 offender sources (from P65, 2026-11-22)
- **Proposed by:** P65 report. TIC 10001742265 (0.975 d line), 10001638867 (1.37-1.41 d hump, evolving), 10002408980 (1.409 d), 10001514155 (0.95 d hump): run T20's `ffi_lc_compare.py` to see whether a neighbour star produces each signal. Cheap (4 sources, small drive read; not during another drive job).
- **Agent:** `data-auditor`.
- **Status: done (2026-12-14)** → `reports/2026-12-14_p73-pixel-check/` (TESS pixel cutouts instead of FFI light curves). The 1.4 d hump of 10001638867 is **not** a
  blended neighbour: the pixels recover none of it and nothing in 16' carries enough signal, so it most likely entered in the SMARTS processing (not shown how).
  10001742265 (0.975 d) and 10002408980 (1.409 d) are real sources within ~10" of the target. 10001514155 (0.95 d) not recovered.

### P77. Noise-free simulation experiment: what can the method recover when there is no noise? (Rae, 2026-12-14)
- **Owner: the side session that wrote the plan (Rae, 2026-12-14), not the coordinator.** Follow-up task numbers P80-P89 are reserved for it.
- **Status: full run done (2026-12-14), results waiting for Rae's review** (`reports/2026-12-14_noise-free-results/`; build in `reports/2026-12-14_noise-free-build/`, branch `claude/p77-noise-free-build`). 3,525 stars, 7,780 runs, 0 errors. Without noise the pipeline is rarely wrong (1.7% outside stage B) but declines 32%; 99% of declines had the true period proposed and failed the comb checks. Spot lifetime in rotations sets success; the error's spread falls with lifetime and with the number of rotations observed. Follow-ups: P80 (detrending, confirmed), P83, P84.
- **Why:** separate failures caused by the star (spot pattern, evolution, differential rotation), by the coverage, and by our method.
- **Rae's decisions (2026-12-14):** use fleck; adopt the design changes (small noise ladder, two truths per star, paired one-knob tests, stage-by-stage scoring); butterpy install approved
  (1.1.0 is in `ss_openblas`, see `environment.yml`); fleck 1.1.3 installed; periods 0.3, 1, 5, 15, 40 d. starry is not used.
- **Pilot (corrected):** ACF peaks drift in single stars with no noise and no shear, but there is no overall bias. The first pilot's 4% short bias (8 stars) vanished with 40 stars, under both spot growth rules.
  Scatter is ~3% at a decay time of 5 rotations and ~1.5% at 10, the same as no-shear SMARTS stars.
- **Diagnosis only:** no threshold tuning or training on these stars.
- **Agent:** build + rehearsal, then Rae's local run, then analysis. Can run beside the Roman track.

### P81. SMARTS spot counts grow with the rotation period: does the ranker rely on it? (from P77, 2026-12-14; for the coordinator)
- **Status (2026-12-15): done, merged; Rae: keep the features** (`reports/2026-12-15_p81-spot-count-features/`). The ranker barely uses the
  amplitude features for the alias choice (~1% of the SHAP push); dropping (3 or 7) or decorrelating them fails the two-set rule (−0.03 success, decline
  model). Unlocked TESS rotators: log r_var vs log P slope +0.04 (SAP) / −0.12 (PDCSAP) vs SMARTS +0.078. Recommendation: keep.
- **Finding:** SMARTS emerges spots at a fixed daily rate but sets lifetimes in rotations, so spots pile up on slow rotators. Estimated median spots at once on `dev_medium_clean_v2`: 3 below 1 d, 64 at 10-30 d, 346 at 90-180 d.
  About 15% of stars beyond 30 d come out over 100% covered (contrast 0.5, overlaps counted twice, cycle ignored). The light curves agree: at activity > 2 the median amplitude triples from < 1 d to 30-90 d.
  Evidence: `reports/2026-12-14_noise-free-build/` (`spot_population_check.py`).
- **Risk (untested):** the ranker may learn "large amplitude or smooth many-spot shape = long period", which real stars need not follow.
- **Do:** (a) check which ranker features correlate with period at fixed activity in SMARTS and how much the ranker uses them; (b) compare amplitude against period with real TESS rotators; (c) if it matters, reweight or drop those
  features, and keep spot counts independent of period in our own butterpy training stars (D3).
- **Agent:** `data-auditor`.

### P83. Comb checks that tolerate evolving spots (from P77, 2026-12-14)
- **Status (2026-12-22):** default since the `_v10` baselines. +54 successes over the four dev runs, but +3 / +1 wrong stars on set B (full-year / assigned). **Rae (2026-12-22): adopt it**: `reports/2026-12-22_v10-refresh/`.
- **Status (2026-12-15): merged** (`reports/2026-12-15_p83-evolving-spots/`, variant `local_evo_l0x`). **Rae (2026-12-15): adopt it as the default, but
  at the next baseline refresh, batched with other changes** (queue in `TASKS.md`, under the roadmap). Not the default until then.
  Judging set +1.6 points success in both modes with wrong unchanged; tuning set full-year +1 wrong star (noise-source period). Noise-free gain is small (P97).
- **Rae (2026-12-14): approved, worth doing.** Order to be set with the coordinator.
- **Why:** in the noise-free run, 99% of the 787 declined stars (stages A, D, G) had the true period proposed. All failed `half_lag_consistency` and 93% also failed `frac_vertex_tol`, because ACF peaks drift when spots live a few rotations (`reports/2026-12-14_noise-free-results/`, fig_declines, fig_drift).
- **Idea:** allow more peak-position tolerance for later peaks, scaled by how fast the ACF peaks decay. Or judge half-lag consistency on the first few peaks only.
- **Rule:** tune on one dev set and judge on the other, in both coverage modes. The wrong rate must not rise. Noise-free stars are for diagnosis only.
- **Agent:** `method-improver`.

### P91. Keep the SMARTS period distribution out of the ranker (Rae, 2026-12-15; from the multi-mission design discussion, D6)
- **Status (2026-12-15): done, merged** (`reports/2026-12-15_p91-period-prior/`). Period group = ~3.5% main effect
  + ~3.5% interactions of the push. Dropping columns does not remove the prior (period rebuilt from other features, R² 0.998; the training-side tilt
  test moves per-bin success equally with and without them). None of A/B/C passes the two-set rule; log-flat (B) costs 0.008–0.020 at the operating
  point. P/cadence = log P on 30-min data (add with P92). **Rae (2026-12-15): adopt log-flat weights (B) at the P90 retrain.**
- **Rae (2026-12-15): approved; lands before the real-TESS-noise retrain (P90)**, so the ranker is retrained once with it.
- **Why:** the ranker sees absolute period (`period` and `log_period`, `PROVENANCE` in `ranking_model.py`), and its training stars have a
  non-flat period distribution. The training sample is stratified by period bin (<1, 1-3, 3-10, 10-30, 30-60, 60-120, 120-180 d) with all query weights
  1 (`labels_and_weights`, variant `base`). Those bins are 1 dex wide at the short end and 0.18 dex at the long end, so if quotas per bin are similar, long
  periods get several times more stars per dex. (The SMARTS corpus itself is uniform in linear P: 1.6% of stars below 3 d.) The ranker can then learn
  "longer candidates are more often right", which biases exactly the P vs P/2 vs 2P choice. This is a population prior, and it differs between surveys
  (TESS, Roman bulge, Kepler), so the general ranker should not carry it.
- **Rae's concern, to respect:** fast and slow rotators may really show different feature patterns, so period may be needed as *context*. Period does two
  jobs: context (interactions with other features, wanted) and prior (its main effect, unwanted). Removing the feature removes both. Reweighting the
  training stars to log-flat in true period removes the prior and keeps the context. Log-flat is the right coordinate because harmonics are fixed offsets
  in log P: with log-uniform true periods, a candidate pair (x, 2x) is equally likely to be (true, double) or (half, true).
- **Do:**
  1. Count the actual training stars per period bin and plot them per dex.
  2. Split `log_period`'s SHAP contribution into main effect and interactions (XGBoost `pred_interactions=True`). Mostly main effect means it acts as a
     prior; mostly interactions means it is context.
  3. Train three variants on the existing feature tables (training only, no pipeline runs): period with current weights; period with log-flat query
     weights; no period. Drop the redundant raw `period` in all three (trees are invariant to monotonic transforms, so `log_period` carries the same
     information).
  4. Log-flat weights should cover a range wider than the recoverable one, so the broken harmonic symmetry at the edges (near 0.1 d, near P_max) falls
     where we don't score. Say how the edges are handled.
  5. Try adding a P / cadence feature (with the existing unitless `P_over_longest_segment`, `n_cycles_observed_total`, `P_over_reach`).
  6. Prior-shift test: reweight the test set to a very different period distribution. A ranker without a prior keeps the same per-bin success and alias
     rates; only the overall average moves.
- **Judge:** per-bin success, wrong and declined, and the P/2-vs-2P error asymmetry, under the threshold tuning rule (tune on one dev_medium set, judge
  on the other, both coverage modes, no regression on either). `check_goals.py --baseline` before/after on the same dataset strings. Noise-clean
  manifests only (`*_clean_v2`).
- **Expected outcome (not assumed):** keep `log_period`, train log-flat, add P / cadence. If the SHAP split shows period does little beyond the prior,
  dropping it is the right call instead.
- **Figures:** training distribution per dex (before/after weighting); SHAP main vs interaction for `log_period`; P/2-vs-2P asymmetry by period bin for
  the three variants; prior-shift test per bin.
- **Related:** P81 (SMARTS spot counts grow with period). SMARTS sets spot lifetime in units of P, so period interactions learned from it are SMARTS
  physics, not necessarily real stars'. Bibliography: TreeSHAP and a source for the log-uniform convention, checked against ADS.
- **Agent:** `ranking-model-builder`.

### P85. Calibrate spot decay time against ACF lifetime for `romrot_v1` (from P34 v1, 2026-12-14)
- **Why:** Giles+2017's lifetimes (behind v0's and v1's per-type priors) are ACF e-folding times; v1 uses the same numbers as each spot's area decay
  time. At the same nominal lifetime, v1's stars lose ACF coherence faster than v0's: 16 rehearsal successes were lost (mostly giants and M dwarfs).
- **Idea:** on the spot simulator, measure the ACF envelope e-folding time (Giles Eq. 1 fit) of noise-free stars against their spot decay time and
  period; invert it so the priors mean what Giles measured; rebuild `romrot_v1` (18 min). Read Giles Figs. 5, 8 and Basri+2022 for per-type values.
- **Size:** small (a few hundred noise-free stars, no pipeline runs). Rae's call (report's open question 1).
- **Status (2026-12-15): done, merged** ( `reports/2026-12-15_p85-romrot-lifetimes/`). Mapping on 837
  noise-free stars: τ_ACF depends on decay/P, growth/P and shear only, crossing τ_ACF = decay near 3 rotations; a semi-analytic prediction
  (`spot_sim.predicted_tau_acf`) matches to 0.03 dex and is inverted per star. v1's realised τ_ACF was 0.15 dex *longer* than nominal (only F and giants short).
  Built `datasets/romrot_v1b.csv` (`tools/make_romrot_v1b.py`, strings `romrot[_quick|_beyond]_v1b_m<k>`); realised/target +0.02–0.05 dex. Rehearsal 15/13/5 of 50.
- **Rae's decision (2026-12-15, relayed by the coordinator):** spots present at once vary per star, log-uniform 3–100, independent of period; built into v1b.
  The report recommends against it (few-spot stars succeed 2/17 when bright; giants' coverage reaches 70% at p90, max 333%). Open: priors in days vs rotations.
- **Rae (2026-12-15, after the report): keep 3–100.** Slow rotators get two lifetime modes (P96).

### P94. Average ranker two-set judgements over 2–3 seeds (from P81/P91, 2026-12-15)
- **Addendum (2026-12-16):** null test centred, noise tolerance in the tool, null table committed, on `claude/p94-null-tolerance`, awaiting review.
- **Status (2026-12-15):** done on `claude/p94-ranker-seed-avg-003108`, awaiting review. `compare_ranker_variants.py --train`, rule on the seed mean. Through the full rule 3 seeds resolve
  0.013–0.022 in success; "no regression" rejects an unchanged model ~98% of the time (open question for Rae). Report: `reports/2026-12-15_p94-ranker-seed-averaging/`.
- **Why:** a seed-1 retrain of the unchanged default model already fails "no regression" in one direction; B vs its seed-1 rerun differs by 0.014
  success at the operating point (the 0.01 precision-target grid adds noise). Single-seed comparisons can't resolve changes below ~0.01.
- **Idea:** `tools/compare_ranker_variants.py` takes several runs per variant and reports the mean and spread; the two-set rule uses the mean. Training
  runs take ~1.5 min each, so 3 seeds per variant is cheap. Evidence: `reports/2026-12-15_p91-period-prior/` (operating-points figure).

### P96. `romrot_v1c`: giant coverage cap and two lifetime modes for slow rotators (Rae, 2026-12-15; from P85)
- **Rae (2026-12-15):** keep the 3–100 spot range. Include two modes for slow rotators: lifetimes in days (Giles/Basri suggest roughly constant lifetimes in
  days, which would make v1b's slow-rotator spots ~2× too long-lived) and the current lifetimes in rotations. If we detect periods only with long-lived spots,
  that measures a detection limit.
- **Do:** (1) cap giants' coverage (e.g. at least ~20 spots for giants, or lower their amplitude; P85 found 18% of giants above 50% coverage, max 333%);
  (2) a per-star lifetime-mode column (`rotations` / `days`) for slow rotators, both modes on the same seeds so results pair up; (3) rebuild as a new
  versioned table (v1b stays); (4) rehearsal per mode; success vs period by mode is the headline figure.
- **Size:** small build (~20 min) plus a ~150-star rehearsal; the full scorecard is Rae's run. Bibliography: Giles+2017 and Basri+2022 lifetime-vs-period evidence.
- **Status (2026-12-15):** built on branch `claude/p96-romrot-v1c-031278`, report `reports/2026-12-15_p96-romrot-v1c/` (draft, awaiting review). Open: cap level, slow threshold, resumable builder.

### P104. Type-free Roman rotator set, `romrot_v2` (Rae, 2026-12-15; from P96)

Drop the six stellar types (partly invented priors and correlations). Draw period, amplitude, lifetime, shear, latitudes and spot count
independently from broad ranges that cover and exceed the literature; apply populations afterwards by reweighting. Draft ranges and the
McQuillan+2014 comparison: `reports/2026-12-15_p96-romrot-v1c/README.md` Results 8-9. Before building: check shear and latitude ranges
against measurements, and get Rae's OK on the ranges. Enforce the 50% coverage limit in the amplitude draw (truncate, never clip), and
cap spot decay time (P96 Results 7). Make the builder resumable (v1c's took ~2 h).

**Status (2026-12-16): merged; `romrot_v2a` is the working Roman set (Rae), v1c is kept as history.** Rae accepted the two build choices (lifetimes
in days, 3–300 d, below P = 10 d and 0.3–30 rotations above; spot decay time drawn directly instead of solved from a target ACF lifetime) and the
shear and latitude ranges as stated assumptions (unchecked against measurements; say so in the paper's methods; calibration is a follow-up).
Headline metric: `correct` (the diffrot band is wide here). Full scorecard is Rae's run. Report: `reports/2026-12-15_p104-romrot-v2a/`.

### P113. SPOC quiet-star list (Rae, 2026-12-21; for the SPOC training set and SPOC ranker)
**Status (2026-12-22): done and merged (Rae)** (`reports/2026-12-21_p113-spoc-quiet-stars/`). 2,807 of 3,785 stars pass on their SPOC sectors, 372 of them with
13+ sectors: `datasets/proposed/p113_spoc_quiet_stars.csv.gz`. Includes the 30% rule (P116), the QLP-period drops and the top-up (P117). **Rae (2026-12-22): drop the 17 stars QLP called variable whose QLP period shows in SPOC (done), and keep the 384 top-up stars that have no QLP data to test.** Open: SAP or PDCSAP for the ranker.
- **Rae (2026-12-22): SPOC means the full-frame light curves for now;** the 2-minute ones are a separate later job (P143).
- **Why:** Rae wants a full SPOC catalog in the TESS paper, so the SPOC noise pool and ranker can go ahead before the fainter-star pipeline is chosen.
- **Start from what is on the drive:** 3,263 of the 14,147 downloaded P102 stars have TESS-SPOC light curves, but 2,510 of them were assigned to QLP because
  SPOC lacked a sector. A SPOC-only pool doesn't need that rule. Recheck them on SPOC sectors only; at P102's 85% pass rate that is roughly 2,700 stars (now 622).
- **Gap:** half have two or fewer SPOC sectors; 801 have 4 or more, 129 have 13 or more. Top up with multi-sector stars (a new download: ask Rae).
- **Assumed:** TESS-SPOC full-frame light curves, not the 2-minute SPOC targets. Rae to confirm.

### P114. Larger sample of known non-rotating periodic variables (Rae, 2026-12-21; extends P103)
- About 300 stars outside `tess_validation_v1`: ~200 EBs (detached, near-equal, contact; across period) and ~100 pulsators, split into tuning and judging
  halves. Truth catalogs: P103's table.
- **Why:** 8 of 33 EBs passing the gates leaves the true rate anywhere from about 10% to 40%; 200 EBs narrow it to about +/-6 points.
- **Proposed label:** near-equal eclipses get P_orb/2, which is what the light curve shows, with P_orb stored beside it.

### P115. EB second look on declined stars (Rae, 2026-12-21; from P105; needs P114, judged against `_v10`)
- Leave the existing gates alone. Only for stars the pipeline declines, look again for clear, narrow, repeating eclipses. No existing answer can change, so
  the only risk is new wrong answers.
- **Priority (Rae):** rotators first. Take the easy EBs; don't chase the hard ones or any that cost rotator recovery.
- **Judge on** both dev sets in both coverage modes, and on the quiet stars. **Stop rule:** if wrong answers rise, drop it and leave EBs to the ranker.
- Its eclipse measurements can seed the "EB-like" flag of the variable classifier (T29), a separate step after the ranker that never changes the period.

### P116. Periodicity test for quiet stars: ask for the period in 30% of sectors (from P113; Rae approved 2026-12-21)
- **Done for the SPOC list (2026-12-22):** `persistent_periodicity(min_frac=0.3)`. The any-two-sectors rule rejected unrelated sectors by chance 1% of the time at 5 sectors, 26% at 16, 68% at 32; now 0% at 9+.
  81 stars returned. The saved results were not enough (they keep only the best two-sector period), so the light curves were reread.
- **Not done: the P102 pool**, whose default is unchanged. 172 of its 712 periodic QLP rejections with 7+ segments are below 30%. Rae to decide if the pool is still needed on QLP.
- Known cost: a rotator whose spots show in under 30% of its sectors would be let in.

### P117. Download and check the multi-sector SPOC top-up (from P113; Rae approved 2026-12-21)
- **Done (2026-12-22):** 11,037 files, 6.46 GB, in `/Volumes/Data_Vault/p113_spoc_topup` (`docs/DATA_LOG.md`). 391 of 522 stars pass. All eligible SPOC stars with 4+ sectors in our sky cones are now in the list,
  so they have sky weights. 384 of the 391 could not have the QLP-period test (no QLP files on disk); kept (Rae, 2026-12-22).

### P126. Reusable signal injection into TESS pixels (Rae, 2026-12-21; from P112)
- **Status (2026-12-22): built, report in draft** (`reports/2026-12-22_p126-pixel-injection/`). `claude_files/pixel_injection.py`, adapter and usage in `tools/injection/`. Reproduces the pilot's
  `unpopular` light curves bit for bit.
- **Real TESS PRF added (Rae, 2026-12-22):** `TessPRF`, files from MAST in `data/tess_prf/`. Best match to real stars: 0.68% misfit per pixel against 1.65% for the Gaussian.
- **Rae (2026-12-22): the TESS PRF is the default** in `with_injection`; `GaussianPSF()` with `zero_point=15000` only for comparisons with the pilot. The assumed brightness was then raised (P131).
- **Later:** move `tools/lc_pilot/` onto it once P122's tuning is done, and recompute the pilot's between-sector fractions with `between_paired`. An adapter for Robby's pipeline when its
  documentation arrives (questions for Robby are in `tools/injection/README.md`).

### P124. Test the `unpopular` shortlist on evolving spots and more quiet stars (from P122, 2026-12-22)
- **Status (2026-12-22): evolving-spot part done, report in draft** (`reports/2026-12-22_p124-evolving-spots/`). The rule fixed beforehand keeps the current version: A + B and A + D lose 1-3 d rotators, the triple finds
  the most periods but gives clearly more bad ones. **Rae (2026-12-22):** the current version and the triple go on to the false-period check; A + B and A + D are dropped.
  Start with 100 quiet stars (30-min and 10-min eras, ~47 GB), keep the cutouts for testing Robby's pipeline, and add stars only if the answer is unclear.
- **False-period check done, merged 2026-12-22 (Rae)** (`reports/2026-12-22_p124-false-periods/`): current version 0 of 100 quiet stars, triple 15 of 100, mostly near half, one and two TESS orbits. By the rule fixed beforehand the
  triple is not worth it; no more stars needed. **Rae (2026-12-22): stay with the current version (no polynomial), drop the triple as it is.** Slow rotators continue in P128.
- P122 used steady sinusoids on 15 quiet stars. Inject evolving-spot light curves into the pixels for its three options, and measure false periods on many more quiet stars, above all at 13-14 d (the TESS orbit).
- Needs new cutouts for the extra quiet stars: give Rae the download size first. Use the pixel-injection module once it exists. `tools/lc_pilot/fast_unpopular.py` makes extra signals nearly free.
- Side question: take amplitudes from setting D (keeps a median of 89-100% at 1-30 d) once another version has found the period?

### P131. Check the brightness assumed for injected signals (from P126, 2026-12-22)
- **Done (2026-12-22, Rae's OK), draft:** `reports/2026-12-22_p131-injected-brightness/`. 176 stars are 9% brighter than 15,000 e-/s at Tmag 10 (not 14%: that had a background error), so signals
  injected with the real PRF were ~8% weak. Amplitudes in the P112, P122 and P124 reports are right in 3x3, because their Gaussian cancels the error. Fractions kept are not affected. **Rae (2026-12-22): default raised to 16,300 e-/s.** To match the pilot, pass both `GaussianPSF()` and `zero_point=15000`.

### P135. Build the larger sample of non-rotating periodic variables (from P114, 2026-12-22)
- **Status (2026-12-22): done, report in draft** (`reports/2026-12-22_p135-eb-sample/`). 295 stars in `datasets/proposed/p135_periodic_vars.csv`; both halves have now been used once.

### P136. Eclipse second look on declined stars: design, prototype and test (from P115, 2026-12-22)
- **Status (2026-12-22): done, NOT adopted, report in draft** (`reports/2026-12-22_p135-eb-sample/`). It recovers EBs (judging half: 10 right, 4 double, 0 wrong added) but fails both limits fixed in advance:
  wrong answers rise in all four dev runs, and 0.63% of quiet stars gain a period (limit 0.1%). `claude_files/eclipse_look.py` stays off, called by nothing.

### P139. Pilot of the SPOC training set (from P99's SPOC design; done 2026-12-22, waiting for Rae's decision)
- **Decided (Rae, 2026-12-22), after the results below: the training set is not closed.** Our own training light curves replace SMARTS as the starting point; the SMARTS-trained ranker is only a comparison. Continues as P141.
- 300 quiet stars (100 with many sectors), SAP and PDCSAP, 2 signals each. Score the hand rules and the current ranker on them, then train a first small ranker. Under 1 h in a session, no download.
- **Result** (`reports/2026-12-22_p139-spoc-pilot/`): stop rule 3 fired in PDCSAP (24 wrong against 15 on 130 real rotators, 68 right against 64). Cause: declines too rarely; its first choices are as good as the
  current ranker's. Rules 1 and 2 did not fire. All 300 stars pass in the final quiet-star list. Rae decides whether to go on; recommended next: about 1,500 stars, decline limit set from quiet stars.
- **Step 2 done 2026-12-22** (approved by Rae; `reports/2026-12-22_p139-spoc-step2/`, 1,493 stars): **no full build by the committed rules.** Same quiet-star limit, 130 real rotators, right / wrong: PDCSAP 63 / 21 against the current ranker's
  67 / 16; SAP 58 / 18 against 47 / 14 (stop rule 1 fires for both). Waiting for Rae: flux (recommended: PDCSAP with the current ranker), no full build now, and one more small test with weakened PDCSAP signals.
- **Two last tests done 2026-12-22** (approved by Rae; `reports/2026-12-22_p139-last-tests/`). (1) Current ranker on 195 Kepler rotators: no clear preference between SAP and PDCSAP; PDCSAP is better below 10 d but reports many slow rotators at half
  their period, below 10 d. (2) Training with weakened signals fails its fixed rule (passes on the Kepler stars, not on the 130), so **this line of work stops**. Waiting for Rae: flux (recommended: PDCSAP checked against SAP, to be tested on fresh stars), closing the training set.
- Protocol and stop rules: `tools/spoc_training/PROTOCOL.md`, committed before scoring.

### P140. Measure how much slow rotation PDCSAP removes (from P99's SPOC design, 2026-12-22; part b approved, part a needs a price and Rae's OK)
- Upper bound so far (sinusoids, medians, 15 CCD-sectors): 9% lost at 5 d, 28% at 10 d, 59% at 13.7 d.
- (a) SPOC's published trend vectors, to apply a loss to injected signals: price the download first. (b) About 200 Kepler stars with known periods of 1-40 d, outside `tess_validation_v1`: compare SAP and
  PDCSAP amplitude at the known period. **Done 2026-12-22** (`reports/2026-12-22_p140-pdc-loss/`, 195 stars): PDCSAP keeps 0.78 at 8-12 d, 0.27 at 12-16 d, 0.22 at 16-24 d, less than the supposed worst case. **Decided (Rae,
  2026-12-22): if PDCSAP is chosen, training signals are weakened by this measured loss**, so (a) is not needed. Plan: `tools/spoc_training/KEPLER_PLAN.md`, committed before any light curve was read.

### P145. First full Roman scorecard, then a ranker on Roman data (on the critical path; from the 2026-12-22 stock-take)
- **First part done (2026-12-22, draft):** `reports/2026-12-22_p145-roman-scorecard/`. Right period for 47% / 41% / 28% of 2,177 stars up to 24.8 d at F146 17 / 19 / 21, 98-99% of reported periods right.
  A perfect ranker on the same candidates would reach about 68-70% / 61-63% / 47-48% (luck removed). The ranker on Roman data is open.
- Longest searchable period is 24.8 d for a 71-d season, so report the stars at 24.8-35.5 d (6%) separately: they can only be declined.
- **Merged, and its six runs installed as the Roman baseline (Rae, 2026-12-22):** `benchmarks/baselines/romrot_{v2a,beyond_v2a}_m{17,19,21}_v10.json`. Next: settle lucky matches in the labels (P156), then the ranker.
- **Rae (2026-12-22): the Roman ranker is preliminary.** Once real Roman light curves are in hand, the training set and ranker are rebuilt with real Roman noise. So keep the noise source replaceable and the build scripted end to end; don't over-tune to the simulated noise. Commissioning data: P146.
- **Ranker done (2026-12-22, draft):** `reports/2026-12-22_p145-roman-ranker/`, code in `tools/roman_ranker/`. Right period for 59% / 53% / 37% of stars up to 24.8 d (hand-set checks 47% / 41% / 28%) with 85 bad answers instead of 100 in 9,000
  light curves. More training stars are not recommended now; the noise source is one function (`noise.py`) and `run_all.sh` rebuilds everything. Rae decides on adoption and the decline limit.
- Then: no record of any ranker being scored on Roman data. Training for Roman follows the same rule: our own light curves, not SMARTS. `romrot_v2a` is self-made, but it is the test set; draw training stars separately.
- **Merged and adopted (Rae, 2026-12-22):** the working preliminary Roman ranker, with the strict (main) decline limit. Models in `runs/roman_ranker_v0/` (not in git; `run_all.sh` rebuilds them in about 20 min), choice and limits in `tools/roman_ranker/frozen.json`. Pipeline defaults unchanged. Follow-ups: P157, P158.

### P156. Lucky matches in ranker training labels (from P145, 2026-12-22; settle before training on Roman data)
- In Roman stars with amplitude / noise below 0.1, 29-30% have a fitted candidate within the success window, the same as by chance (27-28%). Labelled "right", these teach a ranker to trust noise.
- Compare: labels as now; stars below an amplitude / noise limit labelled as having no right candidate; and leaving those stars out. The same question may apply to the TESS sets.
- **Result (2026-12-22, draft, Roman ranker report section 7):** labels as now and "no right candidate" tie at the strict limit (1,101 and 1,100 right on validation); the second is slightly better at a loose limit. Leaving the stars out is worse. Kept labels as now.
- **Done (2026-12-22):** labels as now, tied with "nothing right" for no-signal stars; leaving those stars out was worse. `reports/2026-12-22_p145-roman-ranker/`, section 7.

### P154. Fresh real rotators: a development set and a judging set (from P147 step 1, 2026-12-22; downloaded 2026-12-22, Rae approved)
- Two sets of 285, split at random within period bins before any light curve is read; clusters (K2 and ground periods) below 5 d, Kepler (McQuillan and Santos agree) above. Counts, sources and overlap checks in the report. Exact list and size first, then Rae's OK, then the download to `data/p147/`.
- **Downloaded 2026-12-22:** both sets complete (285 each; 2,967 files, 1.54 GB in `data/p147/`), files checked, no light curve measured yet. Split: `tools/own_ranker/fresh_stars.csv`. **Never tune on `judge`.** 204 of 333 Kepler stars are weak (below 0.3%).
- **Merged (Rae, 2026-12-22).** Used first by P151.

### P158. Try the Roman ranker on less ideal noise before trusting its decline step (from P145, 2026-12-22)
- **Rae (2026-12-22): agreed, this is the next Roman step.** M dwarf-like spot patterns are left out for now: not a priority to retest (P77 stage G: 100% right at 1 d and below, 84-100% at 5 d, no wrong answers; weaker at 15-40 d, noise-free).
- It has only seen white noise. Add a noise source to `tools/roman_ranker/noise.py` with slow trends and jumps at a few plausible levels, score the frozen ranker on the validation stars with it, then retrain and compare.
- Look at false short periods (P155), false periods beyond 24.8 d and stars with no signal. Add some stars below 0.1 d, pulsators and eclipsing binaries, which it has never seen. No real Roman data is needed.
- **Result (2026-12-22, draft, `reports/2026-12-22_p158-roman-ranker-noise/`):** only noise correlated over 0.1-3 d fools the ranker (227 of 848 no-signal light curves get a period at the middle level, 2 on white noise). Retraining on mixed noise cuts bad answers on the test stars from 207 to 75 (strict limit) at the
  same share of right periods, but 31 of 848 remain with correlated noise alone. Recommended: adopt the retrained ranker with the strict limit (Rae decides). False short periods (P155) stay at 0 on the test stars.
- **Merged and adopted (Rae, 2026-12-22):** the ranker retrained on mixed noise, with its strict limit, is the working Roman ranker: models in the main checkout's `runs/roman_ranker_noise_v0/` (not in git; rebuild with `tools/roman_ranker/stress.py`), limits in `tools/roman_ranker/frozen_roman_ranker_noise_v0.json`. `roman_ranker_v0` is kept for comparison. Pipeline defaults unchanged. Next: P160, then P161, P157, P162.

### P163. Two test files that fail together (from P158, 2026-12-22)
- `tests/test_own_ranker.py::test_limits_let_no_more_quiet_stars_through` fails in a full pytest run: `tools/own_ranker/train.py` and `tools/roman_ranker/train.py` share the module name `train`, and `test_roman_ranker.py` loads its own first. Each file passes alone. On `main` since both branches were merged.
- Fix: load the module by file path in one of the tests, or rename one script.
- **Fixed at merge (2026-12-22):** `tests/test_own_ranker.py` forgets the shared module names after loading; no assertion changed.

### P144. Report a TESS period only when SAP and PDCSAP agree (from P139's last tests, 2026-12-22; idea, needs Rae's OK)
- **Measured on fresh stars 2026-12-22 (with P151, draft).** Right, of 570 stars: both agree 172 of 196, SAP only 43 of 69, PDCSAP only 19 of 26, disagree 13 of 19. Half periods are rare with our own ranker (4 of 241), so instead: "may be off by a factor of 2" for PDCSAP periods of 7 d or longer that SAP does not confirm (9 of 15 right, 5 double). Flags are for Rae to choose.
- Seen after the fact, so it needs fresh stars. SMARTS-trained ranker at its own limit, PDCSAP alone against both within 10%, right / wrong: 195 Kepler rotators 80 / 19 to 65 / 6; 130 real rotators 64 / 15 to 43 / 6.
  At the quiet-star limit, 21 of 1,493 quiet stars get a period in PDCSAP and none in both. Costs a fifth to a third of the right periods. It targets slow rotators that PDCSAP reports at half their period.
- Repeat with our own rankers (P141), one per flux, on rotators not used before.
- **Rae (2026-12-22): flag rather than withhold.** Flag PDCSAP periods near or above 10 d as possible half periods, and report periods found in only one of SAP and PDCSAP, with a flag. This replaces "report only when both agree"; the test on fresh rotators now measures how reliable each flag group is.
- **First look (coordinator, 2026-12-22; 195 Kepler rotators, SMARTS-trained ranker at its own limit, right / wrong, from `reports/2026-12-22_p139-last-tests/data/test1/per_star.csv.gz`; these stars suggested the idea, so not a test):**
  by reported PDCSAP period: below 8 d 59 / 8, **8-10 d 14 / 11 (6 of them half periods)**, above 10 d 7 / 0. By agreement: both agree 65 / 6, PDCSAP only 14 / 11, SAP only 16 / 3. So the half-period flag should start at about 8 d, not 10 d (threshold not decided), and SAP-only periods look worth reporting.
- **Done and adopted (Rae, 2026-12-22)** with P151: flags `agreement` (both agree, SAP only, PDCSAP only, disagree, weak), `maybe_factor_2` and `below_1d`, in `tools/own_ranker/two_flux.py::report`.

### P151. One ranking from SAP and PDCSAP together (from P147 step 1, 2026-12-22; recommended first trial, needs Rae's OK)
- **Done 2026-12-22 (draft, `reports/2026-12-22_p151-two-flux-ranker/`).** 285 judging stars, right / wrong: SAP 103 / 26, PDCSAP 101 / 23, simple rule 115 / 25, new ranker 118 / 24. The ranker beats both fluxes but not clearly the simple rule, which is recommended. **Open for Rae:** adopt it, and which flags.
- Pool the candidates of both fluxes, measure each in both, add the strengths, their ratio and whether both propose it; train on the existing fake stars (P139 tables). No download. Ceiling on the 325: +31 right over PDCSAP alone, +20 over SAP.
- Own rankers, same period in both: 125 of 143 right, and 1 of 1,493 quiet stars. SAP only 26 of 36, PDCSAP only 10 of 23. Extends P144. Judge on P154's stars.
- **Merged and adopted (Rae, 2026-12-22):** the simple rule is the working TESS method, with the four flags. Code: `two_flux.report`, limits in `tools/own_ranker/two_flux_frozen.json` (`rule_limits`, main). Of its 269 periods on the 570 fresh stars, 229 are right: both agree 172 of 196, SAP only 29 of 35, PDCSAP only 14 of 16, disagree 11 of 15, weak 3 of 7; below 1 d 28 of 52, from 1 d up 201 of 217. The two-flux ranker is not adopted.

### P165. False periods of the simple rule and the two-flux ranker on quiet stars never used in training (from P151, 2026-12-22)
- The tune and judge sides of the P139 sky split are on Data_Vault. Build their SAP and PDCSAP tables and score once with the frozen limits (`tools/own_ranker/two_flux_frozen.json`). Expected: about 1.5% get a period.
- **Done 2026-12-22 (in the P151 report, draft).** 770 stars, 11 expected: simple rule 9, two-flux ranker 15, SAP 6, PDCSAP 10; all within the 95% ranges. "Both agree" flag: 0 of 770. These stars have now been seen once for this.
- **Merged (Rae, 2026-12-22).** Redoing it now gives fewer stars, because the doubtful stars of P138 have left the pool since.

### P161. Remove outliers before the period search on Roman light curves (from P158, 2026-12-22)
- With 0.5% / 2% of points as outliers the right period is among the candidates for 84% / 76% of visible stars, against 89%. Nothing clips them today. Test a running-median clip on validation stars; it must not cut eclipses or flares that matter. A change to a default needs the TESS sets too.
- **Result (2026-12-22, draft, `reports/2026-12-22_p161-p157-roman-outliers-long-periods/`):** a neighbour rule (`clip_outliers(method="neighbours")`, `near5`; off by default) gives 35.6% to 38.5% right on new test stars with all five noise types, and spares fast signals, which running medians damage. Bad answers go from 69 to 82,
  one more than the plan allowed. **Waits for Rae:** use it in the Roman scripts? Suggested yes.
- **Merged and switched on for Roman (Rae, 2026-12-22),** accepting 13 more bad answers where the plan allowed 12: `WORKING_FIXES = "near5"` in `tools/roman_ranker/build.py`, all settings in `tools/roman_ranker/working.json`. Scripts that rebuild the older tables ask for `"none"`. TESS and the pipeline defaults are unchanged (P168).
- **Re-evaluate on real Roman data (Rae, 2026-12-22):** the outlier share and size are guesses, and the gain depends on them. Listed with the other checks for real data in P160.

### P157. Refine long periods from the Lomb-Scargle search on one Roman season (from P145, 2026-12-22)
- The search steps by one cycle per season (`samples_per_peak=1`), so its longest interior peak is always 71 d / 3 = 23.665 d. The Roman ranker reports that exact value 46 times, 11 of them bad; 35 were never refined because the comb fit failed.
- Test: a finer step at periods above about a tenth of the season, or a refit of the peak, on validation stars first. A change to a default needs the TESS sets too (two-set rule).
- **Result (2026-12-22, draft, `reports/2026-12-22_p161-p157-roman-outliers-long-periods/`):** the first ACF peak lies beyond 26.0 d, so the second tooth falls past the ACF's end and the fit fails. A finer search with refined peaks (`long_mode="fine+refine"`, off by default) removes 23.665 d. On new test stars it gives
  152 to 167 right at 10-24.8 d, but hardly any more within 10% of the equatorial period, and one value near 30 d still repeats for 5 stars. Suggested: leave off, see P167.
- **Merged, left off (Rae, 2026-12-22).** Follow-up: P167.

### P171. Check the P142 labels in the light curves themselves (from P142, 2026-12-22; after the download)
- **Done 2026-12-22, draft** (in the P142 report): 565 of 606 labels confirmed, 19 swaps proposed, 21 red giants on hold. Waiting for Rae on swaps and red giants.
- The list is checked against catalogues only. Once the files are in: fold SAP and PDCSAP on the label, half and double; confirm the signal is visible, that near-equal and contact systems repeat at P_orb/2, and that the first
  pulsation period is still the strongest. Replace failures with spares in `spare_order`. This also shows which weak signals are in the data at all.
- **Accepted (Rae, 2026-12-22):** 19 swaps made and the 21 red giants left out. Working list: `datasets/proposed/p142_training_vars_final.csv` (300 binaries, 184 pulsators, 81 spares; `skip_sectors` names the one bad file). `final_list.py` builds it.

### P174. Real TESS stars with two periodic signals: what causes them? (Rae, 2026-12-22; before adding second signals to the training stars)
- **Rae:** likes the idea of second signals in the training stars in theory, but first wants real cases examined: how many are inherent to one star and how many are contamination from a neighbour, and what these stars have in common. Builds on D8 and D9.
- **Order (Rae, 2026-12-22, from a side chat): literature search first, and Rae sees its results before any injections,** so that we don't study an experiment that is nothing like the real world.
- **Stage 1, literature only, then stop and report:** how common multi-period stars are in Kepler, K2 and TESS studies (sample, star types, amplitude limit, definition of a second signal); causes and their shares, and how they were told apart; published period and strength ratios; what transfers to TESS-SPOC light curves; a proposed definition, sample sizes and a plan for stage 2.
- **Gate: no injections or fake light curves of any kind until Rae has seen stage 1 and says to go on.** This includes fakes used only to test the detection.
- **Stage 1 done (2026-12-22, draft, `reports/2026-12-22_p174-two-signal-literature/`), waiting for Rae.** Rates run from 2% to 77% of periodic stars, mostly set by the definition (2-17% if well separated); no published share of causes for ordinary TESS rotators and no unbiased strength ratios. Proposed definition and stage 2 plan are in the report; the gate still holds.
- **Stage 2 started on Rae's word (2026-12-22, real light curves only); first part done, draft, `reports/2026-12-22_p174-two-signal-real-stars/`.** Known rotators: 6.3% have a clear second signal, 19 of 30 with a neighbour of the same period. **Kepler check done (Rae's OK, 239 MB):** of the 25 clear cases in the Kepler field, 24 are gone in Kepler, 1 is unclear, none stays. **Neighbour and K2 tests done (Rae's OK, 187 MB):** the period is in the neighbours themselves (20 of 20); the search finds 9 of 12 known second periods in stars like ours, 30 of 67 in all. Waiting for Rae: whether to leave second signals out of the training stars (suggested), ordinary stars (1.4 GB), pixel check. Fakes stay forbidden.
- **Stage 2, after Rae's go-ahead** (coordinator's suggestion: real light curves before any fakes; fakes based on the literature and those real cases; explain large differences from published rates): measure how common second signals are in known rotators and in ordinary stars, and sort the causes: pulsation or eclipses, unresolved companion, neighbour, unknown. Pixel check on 30-50 random cases.
- Then propose realistic rates, period ratios and strength ratios for the training set, if worth adding. Nothing is added before Rae decides.
- **Accepted and merged (Rae, 2026-12-23):** second signals stay out of the training stars for now; the checks are written up for the paper in `docs/METHODOLOGY_NOTES.md` 6.6. The 500 ordinary stars and the five unidentified Kepler cases are not scheduled.

### P164. Periods below 1 d on slow rotators: what are they? (from P151, 2026-12-22)
- **Done 2026-12-23, draft, waits for Rae** (`reports/2026-12-23_p164-short-periods/`): 19 of the 21 wrong periods on Kepler stars are a neighbour's light, the 3 on cluster stars are published rotation periods, 2 are unknown. Proposed: split the short-period flag. A second look recovers only 2 stars.
- 22 of the 30 periods that are wrong in both SAP and PDCSAP are below 1 d, with waves of 0.01-0.07% that repeat in both light curves. On Kepler stars, 0 of 16 agreed periods below 1 d are right; on cluster stars 28 of 31.
- Sort them into pulsation, close companion and neighbour's light: temperature and brightness, number of frequencies, pixel position of the signal, neighbours within the aperture. Then a flag, and a second look for the longer period (P153).
- **Merged (Rae, 2026-12-23), the flag split is not adopted:** the neighbour check must rest on our own analysis (P180, D9). Still open: how to count the three cluster stars with more than one published period, and red giants in the quiet pool (P178).

### P180. Neighbour check built on our own analysis (Rae, 2026-12-23; replaces the catalogue flags of P164; design notes in D9)
- **Rae's requirements:** no reliance on published variables; separable, so single-star runs are never held up; search distance set per mission, not a fixed radius.
- **Three parts:** (1) cheap flags from the light-curve file alone (P179); (2) helper functions for one star, using a catalogue, the user's light curves or pixels, optional;
  (3) a layer after a full run that measures the signal at P, P/2 and 2P in the neighbours and names the likely source. "Not checked" and "no source found" are never reported as "clean".
- **Settings (Rae agreed, 2026-12-23):** a separate section that only this check reads, `mission.py` stays small. Per mission: pixel size, spread of a star's light. Per light-curve source
  (SPOC, QLP, our own, Roman products): how the light was collected, where the background was measured, which position and background columns exist. Fixed contamination distances and
  star-specific facts stay out. A missing setting gives "not checked", never the TESS value. Settle the entries while testing on TESS; Roman entries are provisional until real data.
- **Test:** on the known cases of P164 and P174 with data already on disk; catalogues and Kepler are the answer key only. Needs fast rotators in crowded fields that are not in clusters. Any download is priced and asked for first.
- **First round done (2026-12-23), waits for Rae:** `reports/2026-12-23_p180-neighbour-check/`, code `claude_files/neighbour_check.py` and `neighbour_settings.py`, not connected to anything. Judging half: geometry test 15 of 19
  neighbour cases, cheap flags 12, no right signal of 125 flagged. Part 3 (comparison of stars) could not be tested: no true source has a TESS light curve on disk. Next: P181-P183.
- **Merged (Rae, 2026-12-23) as an optional check, not connected to the working method.** Open parts: P182, P183 and P191 (faint stars and other light curves, before release).

### P181. Test the neighbour check on real fast rotators in a crowded field (from P180, 2026-12-23)
- The missing control: weak signals that really belong to the star, in the crowded Kepler field, outside clusters. Kepler measured 144 stars brighter than Kp = 14 at 0.1-1 d (Santos et al. 2019, 2021), 71 of them with the same period in McQuillan et al. 2014.
- About 50 stars, TESS-SPOC, roughly 0.13 GB (**ask Rae first**). Count right signals flagged with the frozen limits, and test the possible new outcome "the star itself fits best" (score below -9), which was noticed after the count. Leave out stars used in P154 and P140.
- **Done 2026-12-23. Rae: keep the check as an optional, unconnected remark for stars brighter than Tmag 13.5** (`faintest_tested`; fainter reads "not checked"). Result: 2 of 40 weak real signals wrongly flagged (1-17%), "unclear" by the rule set beforehand; 0 of 24 down to Tmag 13.5, 2 of 16 fainter. A partial count (2 of 30) was seen first. "The star itself fits best" would cover 22 of 38 undecided signals.
- **Merged (Rae, 2026-12-23).** The limit at Tmag 13.5 is a stopgap, not the final answer: see P191.
