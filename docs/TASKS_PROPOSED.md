# Proposed tasks

Split out of `docs/TASKS.md` on 2026-11-13 to keep the board short (agents read only the section they need). Agents add new follow-up ideas at the end of this file; Rae promotes them to `docs/TASKS.md`. When one is merged, move its section to `docs/TASKS_DONE.md`.

---

*Done here (moved to `docs/TASKS_DONE.md`): P26, P28, P30.*

### P1. Quick arbitration improvement before the ML ranker
- **Promoted to T18** (2026-10-14).
- **Proposed by:** Phase 0 report (2026-10-13)
- **Idea:** in 10–30 d, Stage-1 recall is 0.95 but final correctness is 0.65.
  Try simple, explainable changes to candidate selection in `fit_rotation_period`
  (e.g. weighting cross-method support `n_contributing_methods`, penalizing
  candidates whose multiples also fit well) and measure them against G4.
- **Also try (Rae, 2026-10-14):** T9's alias-feature gate (P7): select by or gate on
  `acf_half_lag_contrast`. In-sample it gave 71.5% success vs 67% at the same answer
  rate, and may rescue >30 d stars. Its threshold was tuned on seed 0, so **validate
  on a different synthetic seed** (e.g. `--seed 1`) before adopting it, and later on
  dev_small.
- **Also in scope (Rae, 2026-10-14, from the ACF long-period report):**
  - **Few-peak noise guard (was P10).** Red noise gives a high false-positive rate:
    22/60 red-noise light curves got a period in `benchmarks/pb_scan.py`. Test the
    raw ACF peak height, PDM theta and T9's `acf_half_lag_contrast` as gates, and
    judge them on red-noise FP *and* success.
  - **Factor-of-2 guard threshold (0.7, hand-set).** A clean two-spot star with
    ratio 0.81 still goes to P/2. Test alternatives with T9's `fold_half_corr`, the
    best P-vs-2P separator.
  - Measure on synth200 (two seeds) **and** `pb_scan.py`.

### P2. Other guess_* methods should return [] instead of raising
- **Promoted to T15** (2026-10-13).
- **Proposed by:** T4 report (2026-10-13)
- **Idea:** `guess_lombscargle`, `guess_acf_fft` and `guess_wavelet` still raise
  `RuntimeError` on degenerate input (too few points, empty period range, no
  peak above SNR). The contract in `tests/test_guesses.py` says returning `[]`
  is fine but raising is not. Apply the T4 pattern, with a test for each exit.

### P3. Recalibrate guess_pairwise_histogram's adaptive ACF-peak prominence
- **Promoted to T13** (2026-10-13).
- **Proposed by:** T4 report (2026-10-13)
- **Idea:** the threshold, 5 x std(second difference of the ACF), misses visible
  rotation bumps when spot lifetimes are short. In other stars it lets through
  hundreds of noise peaks (median 15, max 585, on synthetic n=200). Try
  smoothing the ACF before taking the second difference, an envelope-relative
  prominence, or a retry at lower prominence when fewer than 2 peaks are found.
  Measure the change with pairwise_histogram recall by bin. See
  `reports/2026-10-13_t4-pairwise-histogram-no-raise/` (Figure 2).

### P4. Explain the last guess_wavelet run-to-run residue
- **Proposed by:** T14 report (2026-10-14)
- **Idea:** under `ss_openblas`, final periods and every other method's candidates are
  bit-identical across runs and worker counts, but `guess_wavelet`'s top-1 differed by
  ~2e-11 (relative) on one star: synthetic n=200 seed 0, star 00058, two distinct values
  across 7 runs (2 of the 3 four-worker runs vs everything else); also star 00038 once
  on n=40. It doesn't reproduce
  in-process, under heap perturbation, or after replaying full scorecard history.
  wavelet isn't pooled into the fit, so final answers are unaffected, but T12's exact
  per-method equivalence check would trip on it. Suspects: per-process state in
  `scipy.fft` (pocketfft plan cache) or the bounded `curve_fit` in
  `_fit_and_subtract_gaussian`. Low priority; until it's explained, T12 can compare
  wavelet candidates with rtol=1e-9.
  **T16a (2026-10-14) adds:** the residue also changes wavelet's candidate *count*: star 00058
  gave 6, 7 or 8 in different invocations of the same code, and top-1 on 00038 shifted by
  1.5e-10. So rtol alone won't make T12's per-method check pass; compare top-1 only, or skip wavelet.
  **T12 (2026-11-12) located it:** `_morlet2_kernel`'s `np.exp(-0.5 * x**2)` (numpy 1.26.4, AVX-512 on the i5)
  returns two different byte patterns for byte-identical input within one process, depending on allocation
  state (input alignment alone doesn't trigger it), so the CWT coefficients, the GWPS and the wavelet
  candidates/features vary in the last bits. Unchanged code gives 2-4 distinct GWPS per star over 8 in-process
  calls (dev_small 031596, 419951, 107369). Any change that alters allocation patterns can flip it, and it
  reaches the ranker tables (`wavelet_nearest_peak_*`). Final answers are unaffected (wavelet isn't pooled).
  Fix options (each changes wavelet bits once, so Rae's call): build the kernel's Gaussian envelope from a
  deterministic path (e.g. `np.exp` on a fixed scratch buffer, or `math.exp` per element for the short
  kernels), or round the GWPS to ~1e-12 before peak fitting. See `reports/2026-11-12_t12-speed-up/`.
  **Resolved by T31 (2026-11-13):** two SIMD loops, the float64 `np.exp` and the complex `np.abs`; the second one flipped
  in 4 of 12 fresh processes. The kernel is now one complex exp, the power is re*re+im*im, and the Gaussian fits use a libm
  exp. A dev_medium rerun is bit-identical. See `reports/2026-11-13_t31-comb-fit-speed/`.

### P5. Re-verify determinism and the default worker count on Apple Silicon
- **Proposed by:** T14 report (2026-10-14)
- **Idea:** T14's fix was verified only on the Intel i5. numpy/scipy's macOS arm64 PyPI
  wheels use Accelerate, so on an Apple Silicon machine build `ss_openblas` from
  conda-forge with `libblas=*=*openblas` (mamba/micromamba; see `environment.yml`).
  Then run `pytest tests/test_determinism.py` (must PASS, not XFAIL), two 200-star
  scorecards + `tools/compare_runs.py`, and the worker-count timing sweep from the T14 report.
  Overlaps with F2 if Rae has filed it there.

### P6. Recalibrate guess_wavelet's GWPS peak-SNR threshold
- **Proposed by:** T15 report (2026-10-14)
- **Idea:** `guess_wavelet` keeps a Gaussian peak only if it exceeds
  median + `min_peak_snr`·1.4826·MAD of the GWPS. The GWPS of a typical star
  rises toward long periods (red noise), which inflates the median/MAD, so clean,
  isolated true-period peaks fall below the threshold (synthetic stars 00055 and
  00131; T15 report Figure 3). Try a noise estimate relative to a smoothed or
  power-law continuum, or SNR in log power. The wavelet counterpart of T13.
  Measure with wavelet recall by bin.

### P7. Alias-feature gate for arbitration (interim fix for open issues 10/12)
- **Folded into P1** (Rae, 2026-10-14).
- **Proposed by:** T9 report (2026-10-14)
- **Idea:** 30 of 36 stars lost in arbitration (synthetic n=200) lose because the
  success candidate fails the gates. Most wrong answers are ~0.2 d noise combs on
  the lag-0 decay with `acf_half_lag_contrast` ~ 0. Try selecting by, or gating on,
  `acf_half_lag_contrast` (in-sample: "max contrast, answer if >= 0.03" gives 71.5%
  success vs 67% at the same answer rate). Also check why >30 d stars are 0/8.
  Measure against G4/G7 with a before/after scorecard; validate on dev_small.

### P8. Re-test star-level SNR and relative peak widths on SMARTS
- **Rae, 2026-10-15:** also re-evaluate T18's strict half-lag gate vs option D on dev_small
  (success vs wrong/alias/declines and the noise false-positive rate), since the strict choice was made on synthetic data.
- **Rae, 2026-10-14:** also re-validate T9's synthetic findings (AUC table, the P1
  gate) on dev_small once T2 lands.
- **Proposed by:** T9 report (2026-10-14)
- **Idea:** `rvar_p2p_snr` (r_var / point-to-point noise; code in the T9 report's
  `new_features.py`) can't be evaluated on synthetic data (constant white noise).
  Also test `*_nearest_peak_width / fitted_P` (current widths are in days) and
  `s_ph` with 5·P bins. Needs dev_small (T2).

### P9. Make the P/B scan a standard benchmark with its own goal
- **Proposed by:** ACF long-period report (2026-10-13)
- **Idea:** `benchmarks/pb_scan.py` (P set as a fraction of the baseline, 1/2/13 sectors, plus 120
  noise LCs) probes the short-baseline regime that synth200 (13 sectors) barely touches. Candidate
  goal: correct >= 0.8 at P/B 0.10-0.30 on 1-2 sectors, with white/red noise FP not above baseline.

### P10. Noise guard for few-peak answers
- **Folded into P1** (Rae, 2026-10-14).
- **Proposed by:** ACF long-period report (2026-10-13)
- **Idea:** red noise occasionally yields long `few_peaks` false positives (1/60 eval, 3/30 dev seeds). Raw
  ACF peak height and PDM theta separated them cleanly from true few-peak detections on the
  handful of cases seen. Test a gate on a larger noise set, or leave it to the ranker.

### P11. Recover the runtime the long-period change cost
- **Folded into T12** (2026-10-14): T12 should profile the post-merge pipeline and treat this as its first target.
- **Proposed by:** ACF long-period report (2026-10-13)
- **Idea:** median per-star time rose 1.6x on 1-2 sectors and 1.3x on synth200 (more teeth and candidates per
  fit; profile in the report). Try capping teeth per candidate on the long ACF, skipping the long-view
  Stage-1 pass when a near-identical candidate already exists, or a cheaper first-pass fit. Verify no
  outcome change on pb_scan + synth200. Good fit for the `performance-optimizer` agent.

### P12. Mis-phased comb fits of slightly-off candidates
- **Proposed by:** T18 report (2026-10-14)
- **Idea:** synth-s0-00144 (P = 0.531 d, SNR 14) has clean ACF peaks, but its only near-true candidate
  (P0 = 0.502, 5% off) is fitted with teeth walking off the peaks and fails the vertex gate (T18 report,
  example 5). Try refining P0 (e.g. from the ACF peak spacing or a local comb_score scan) before the
  t0 grid search, and measure how many vertex-gate declines it rescues without admitting noise combs.

### P13. TESS orbit-period (13.7 d) false answers
- **Proposed by:** T18 report (2026-10-14)
- **Idea:** after T18, 2 of the 3 remaining wrong answers on synth200 seed 1 are ~13.6-13.7 d for
  P < 1 d stars: an orbit-gap / ramp periodicity that passes every gate. Relates to T8 / open issue 7.
  Consider flagging or penalizing candidates within a few % of the orbital period (or its multiples)
  when the light curve has orbit ramps.

### P14. Stage 1 recall for short-period stars with no success candidate
- **Proposed by:** T18 report (2026-10-14)
- **Idea:** 28 of the 55 lost seed-0 stars have no fitted success candidate at all (24 at P < 1.6 d,
  SNR 1-18), so no arbitration change can recover them. Feed into T5 (short-period recovery).

### P15. T1 phase 2: full-corpus scan for corrupt noise and galaxy IDs
- **Proposed by:** T1 phase 1 report (2026-10-15)
- **Idea:** one resumable streaming pass over all 180 bundles (per-bundle outputs,
  `ProcessPoolExecutor` over bundles, run locally by Rae) recording per file: max |flux − 1|
  and the bad orbits (`tools/audit/flux_outliers.py` logic), fill/gap template, and a noise
  fingerprint; then cluster fingerprints into galaxy IDs (≈ 2,000 galaxies). Gives a complete
  exclusion list (~12% of files) and lets T2 make dev and holdout galaxy-disjoint, not just
  train vs holdout. Vectorize `lc_spotcheck.interp_runs` first (~0.25 s/file in Python now).
  Start with `tools/audit/bundle_index.py --all` (~18 min).

### P16. Short-period signal strength in SMARTS vs synthetic
- **Proposed by:** T1 phase 1 report (2026-10-15)
- **Idea:** in the 50-file sample, a raw LS periodogram found 0/10 periods below 2 d (power
  ≤ 0.06 even when restricted near P) because galaxy red noise dominates. Quantify per-file
  injected amplitude vs galaxy noise at P < 3 d on dev_small once T2 lands, and feed it into T3's
  realism check (synthetic SNR may be optimistic at short P).

### P17. Case study: stars whose spot periods never include P_eq
- **Proposed by:** T1 phase 1 report (2026-10-15), Rae's request
- **Idea:** ~15% of SMARTS stars have their whole active-band period range outside P_eq +/-10%
  (strong shear, high-latitude spots). They stay in training as a physically real case. Once dev
  sets and pipeline runs exist: measure how far the reported period sits from P_eq and from the
  band (P_lo..P_hi) as a function of shear and latitudes, how often it lands in the band vs wrong,
  and whether any star-level or candidate-level features (e.g. ACF peak drift, wavelet spread,
  per-sector period scatter) distinguish this case. Needs the `band_disjoint`/`P_lo`/`P_hi`
  manifest columns from T2.

### P19. Confident wrong answers on undetectable SMARTS stars
- **Proposed by:** T2 report (2026-10-15)
- **Idea:** on dev_medium (full year), 8.4% of low-amplitude-tercile stars, which have almost no
  recoverable signal (success 0.033), still get a wrong period that passes every gate. Wrong
  answers span 0.8–34 d, so this isn't only the ~0.2 d failure T16a found. Characterize what lets
  them through (which method, ACF peak heights, comb-fit statistics) and test a noise guard on
  dev_medium, alongside T18's P8 strict-vs-option-D re-check. Synthetic data has 0 wrong answers,
  so this can only be tuned on SMARTS.

### P20. load_smarts_fits on a fully-flagged requested pattern
- **Promoted to T21; done 2026-10-21** (`NoUsableSectorsError`).
- **Proposed by:** T2 report (2026-10-15)
- **Idea:** `load_smarts_fits(path, sectors=[s])` raises `ValueError: attempt to get argmax of an
  empty sequence` inside `to_even_cadence` when every requested sector has a flagged orbit
  (e.g. row 005139, sector 11). Return an empty light curve or raise a clear error, with a test.
  The T2 manifests avoid it via `native_whole_sectors`, but `--coverage` runs on SMARTS can hit it.

### P21. Height-SNR gate denominator from well-sampled lags (from T16b)
- **Proposed by:** T16b report (2026-10-21)
- **Idea:** `mean_height_snr` divides by std(ACF) over all lags to ~0.7 B. On 1-2 sectors the long-lag ACF (few pairs)
  wanders to +/-0.2 and inflates the std, so clean combs fail the gate (T16b example synth 00007, dev_medium 011716).
  Estimate the noise from lags with pair fraction >= ~0.5 (or from pair counts). Needs re-runs, not a replay; changes the
  `mean_height_snr` ML feature's meaning, so add it as a parallel statistic first. Check dev_medium wrong answers (T20).

### P18. Coverage library from a better-defined target sample
- **Partly done (2026-10-15):** T16a now has per-cycle libraries for TESS years 1–7, which cover
  the northern sky, plus a pooled default. Rae documented the target table's provenance: the
  brightest TESS stars, with coverage from tess-point. The remaining idea is a fainter or field
  sample, and Year 8+ (S97 on, longer pointings; deferred by Rae, 2026-10-15).
- **Proposed by:** T16a report (2026-10-14)
- **Idea:** `datasets/coverage/cycle1_patterns.csv` comes from `target_df_shortform.csv`, whose
  selection is unknown. It is Cycle 1 only, so southern only, and drops the 4,718 of 8,156 stars
  observed only later. Rebuild it from a defined sample (e.g. all 2-min targets, or a magnitude-limited
  FFI sample from TESS-point) for Cycle 1 and Cycle 2 separately. Compare class fractions, and pass the
  file with `--coverage-library`. `tools/build_coverage_library.py` only needs a table with a `sec`
  column; for Cycle 2, map sectors 14-26 to 1-13.

### P21. `wavelet` candidate counts aren't reproducible from run to run
- **Proposed by:** T21 report (2026-10-21)
- **Idea:** on dev_small, `guess_wavelet`'s candidate count for a few stars changes between runs of the same
  code (e.g. smarts-tess-v1.0-005139 full-year: 10 or 13). This happens at unmodified HEAD too. Final answers are
  unaffected (`wavelet` isn't pooled), but `tools/compare_runs.py` then reports `DIFFERENT` for identical results.
  Find the source (a threshold at a float tie? worker-dependent state?) and fix it, or have `compare_runs` report
  non-pooled methods separately. See `reports/2026-10-21_t21-loader-no-usable-sectors/`.

### P22. Searchable-range follow-ups from T16c
- **Proposed by:** T16c (2026-10-22), `reports/2026-10-22_t16c-searchable-range/`.
- **Ideas:** (a) **done 2026-11-09:** `test_reach_matches_frozen_evaluation_reference` checks that `evaluation.acf_reach`
  equals `coverage.searchable_range(t, f)["reach"]`. It found the missing 0.7-baseline cap in `searchable_range`, now fixed;
  (b) record `EnsembleResult.beyond_reach_candidates` in the scorecard's `per_candidate.csv` (`beyond_reach`
  column), e.g. in T23's scorecard bump; (c) for T16d: skip `pairwise_histogram` when R < ~30 d (it returns no
  candidates for ~2/3 of 1–2-sector stars); investigate single-sector LS top-1 errors (sector/ramp systematics,
  not window aliasing); (d) a synthetic suite with log-uniform P/R in 0.2–0.8 per coverage class to tighten the R/2
  validation near the edge; (e) a short-period synthetic suite to measure a "reliable from" P floor (T16d or D1; Rae's call).

### P23. Don't discard beyond-reach candidates that some method can still recover (Rae, 2026-11-10)
- **Proposed by:** Rae, from scorecard v5's P22(b) rows (`reports/2026-11-10_scorecard-v5-noise-period/`).
- **Observation:** on dev_medium full-year, 108 of the 1,261 `beyond_reach` candidates (P0 > R/2, skipped by the comb
  fit since T16c) score as success by their raw P0: 57 `correct`, 51 `diffrot`. So Stage 1 sometimes proposes the right
  period above the ACF's reach. Not yet known: how many of those stars are searchable (truth can sit just under R/2
  while P0 sits just over it, or the diffrot range can straddle R/2) and how many currently have no success.
- **Principle:** R/2 is a limit of the *ACF* comb fit, not of every method. Wavelet or LS may still identify a period the
  ACF can't confirm. A hard cap shouldn't stop such a candidate from reaching final selection.
- **Ideas:**
  - (a) Quantify first: count the 108 by star searchability and current outcome.
  - (b) In the ranker (T10/T11), keep `beyond_reach` candidates as rows, with `P_over_reach` and per-method support as
    features, and let the model learn when they're trustworthy.
  - (c) Consider a non-ACF scoring path for P > R/2, e.g. wavelet/LS-based evidence, instead of skipping outright.
  - (d) Re-check the other hard limits the same way (P_min, gate cutoffs) once the ranker exists.
- **Note:** T10's feature tables already include `beyond_reach` candidates as rows (brief, 2026-11-10).

### P24. Ranker decline stage: period-aware accept model (from T11 v0, 2026-11-10)
- **Proposed by:** T11 v0 report. The ranker's top-1 ordering is far ahead of hand arbitration (no-decline success
  0.44 vs 0.25 full-year), but one global top-score threshold over-declines long periods: 34 of the 39 full-year stars
  hand arbitration gets and the ranker misses had a *correct* top-1 below threshold (10–30 d, > 30 d), and OOF→dev
  precision drops 0.89 → 0.67–0.75.
- **Idea:** star-level accept classifier on OOF top-1 rows (top score, margin, top period, `P_over_reach`, coverage
  descriptors), or per-candidate-period-bin thresholds set on OOF; add a full-year (or mixed-coverage) training
  table so long-period full-year stars are represented; refit once T27 negatives exist.
- **Update (T27, 2026-11-10):** negatives exist. A star-level `binary:logistic` head on the top-1 row (+ score, margin),
  trained on OOF scores with T27 negatives, is prototyped in `tools/train_ranker_negatives.py` (`v0+neg_all+head`): at
  prec 0.89 (negatives 1:1) it beats v0 at the same rule, and matches hand success with 40–60% fewer wrong answers; > 30 d
  is still under-answered. Needs a ratio/precision decision from Rae, a learning curve and per-bin thresholds.
- **Decision (Rae, 2026-11-11):** adopt the star-level decline model for ranker v1. Use all three coverage draws per
  negative source (~2.2 negatives per rotator); the ratio only needs to be good enough for now, since Roman and
  variable-star negatives will be added later. **No full-year training table yet:** build v1 with the decline model and
  per-bin thresholds first; if 10–30 d / > 30 d full-year still lag hand arbitration, build a full-year table for the
  1k subset as a direct test.

### P25. Use the light curves' noise level: empirical noise features, then per-sector weighting (Rae said yes, 2026-11-11)
- **Proposed by:** coordinator (2026-11-10), after Rae asked whether the pipeline should use photometric uncertainty.
- **Idea:** the pipeline ignores how noisy each light curve is. Two steps:
  1. **Empirical noise features** in `ml_features.py`: per-sector and pooled point-to-point scatter, and white vs
     red noise on rotation timescales, so the ranker and the decline model know how noisy a star is. Measured from
     the flux, not from SMARTS' error column. Judge by ranker/decline OOF and dev_medium, with feature importances.
  2. **Per-sector inverse-variance weighting** when sectors are pooled (ACF/periodograms), so one noisy sector doesn't
     dominate. That's a method change, so it goes through the dev_medium scorecard with `check_goals.py --baseline`.
- Step 1 can ride along with ranker v1; step 2 is its own task.

### P29. Roman-season proxy on SMARTS (from the midway review, 2026-11-11)
- **Proposed by:** midway review (rec. 2).
- **Status:** first cut done (2026-11-12, `reports/2026-11-12_headline-card/`): `consecutive-3-5`, P ≤ 30 d =
  0.205 hand (T5) / 0.284 ranker v0 on dev_medium assigned. The true 70 d window (per-star-sectors manifest +
  `--max-span-days 70` dataset option, ~14 min) is specified but not run. **Rae (2026-11-13): not now.** Keep
  `consecutive-3-5` until the WG6 Roman sets (T28) give real Season-1-like light curves.
- **Idea:** until the WG6 sets exist (T28), report SMARTS performance on one contiguous ~70 d window: 5 consecutive
  sectors trimmed to 70 d, or the `consecutive-3-5` class as a first cut. Today `consecutive-3-5` at P ≤ 30 d
  gives 0.20 hand / 0.28 ranker v0 on dev_medium assigned. Cheap, and it says what Season 1 should expect from the TESS-trained model.

### P31. Rebuild ranker feature tables after the T5 Stage-1 ranking change
- **Proposed by:** T5 report (2026-11-11)
- **Idea:** T5 changed which peaks `lombscargle`/`acf_fft` return (hybrid ranking) and the meaning of guess `rank`/`strength`.
  The <1 d fitted-candidate ceiling doubled (0.33 -> 0.65 full-year) but hand arbitration declines most of the new
  candidates, so the gain reaches answers only through the ranker. Rebuild the dev_medium T10 tables and train_3k on the
  T5 code, re-run ranker v0/v1 CV, and report <1 d success at matched precision plus FP rate on the T27 negatives.

### P32. `half_lag_consistency` vs sub-day (and 1-30 d) success candidates
- **Proposed by:** T5 report (2026-11-11)
- **Idea:** after T5, every <1 d star with a fitted success candidate but no success answer has all its success
  candidates failing `half_lag_consistency` (79/79 full-year); the gate also rejects 55-68% of 1-30 d success candidates.
  Measure the gate's recall-vs-FP curve on rotators and the T27 negatives (and whether 30-min cadence makes the P/2
  lag test unreliable below ~1 d) before any threshold change.

### P33. `pairwise_histogram` on long baselines (degenerate pair support)
- **Proposed by:** T5 report (2026-11-11)
- **Idea:** full-year it finds no <1 d candidate even at snr_rot ~140: with ~190-240 clean ACF peaks every multiple kP
  has ~m-k supporting pairs, so the winner is set by bin merging, not the fundamental (re-binning to relative widths
  doesn't fix it). Try nearest-neighbour spacings (j-i <= K) or a comb fold of the peak list. Low priority: the fixed
  `acf_fft`/`lombscargle` now cover these stars.

### P34. Roman-cadence ROT (spotted rotators) (from T28 scoping, revised 2026-11-12)
- **Proposed by:** T28 scoping (`reports/2026-11-12_wg6-dataset-scoping/`, Part 2).
- **Idea:** WG6 shipped GP-resampled Roman light curves (6 × 71 d, F146 at 12.1 min) for every class except the 3,172
  OGLE spotted rotators. The only Roman-cadence rotators are 54 TESS M-dwarf templates (FL), with no spot evolution.
  Either:
  - (i) ask WG6 to resample ROT (their `add_rotators` branch already holds the archival ROT); or
  - (ii) do it ourselves on WG6's grid (`roman_times_shortcadence.npy`) with WG6's improved σ(mag): a quasi-periodic GP
    per OGLE season (`celerite2`/`tinygp`: Rae's OK), or inject ROT periods and amplitudes into `synthetic.spot_signal`.

  Add spot evolution either way.
- **Rae (2026-11-13):** (ii), we resample ourselves. GP package: the lighter option, **`celerite2`** (NumPy + a small
  C++ extension; its `RotationTerm` is a quasi-periodic spot kernel). `tinygp` needs JAX/jaxlib, a much heavier
  install. Install into `ss_openblas` only when this task starts; check that it keeps numpy 1.26.4 and pin it in
  `environment.yml`. FL's 54 templates aren't enough. The rotator set needs a real spread of spectral types and periods
  (T28 decisions), so start with a short scoping pass on where those come from.
- **Status:** scoping + prototype merged 2026-11-19 (`reports/2026-11-13_p34-roman-rotators/`). Recommends a celerite2 GP
  generator (`tools/make_roman_rotators.py`) as `romrot_v0` (build ~1.6–2.8 CPU-h, Rae's local job).
  **2026-12-14: generator, star table and scorecard strings built** (`reports/2026-12-14_romrot-v0-build/`, branch `claude/p34-romrot-v0`, in review).
  **On hold (Rae, 2026-12-14):** rebuild once the noise-free experiment's spot fixes (P81) are settled; likely from scratch. Known
  issue: spot lifetimes are in rotations (`TYPE_PRIORS` `tau_P`), so 0.1-1 d stars get lifetimes of hours, below the new 2-day
  growth minimum. Brightness variation is drawn by type, not period, so the SMARTS spot-count trend does not apply as such.
  Left after the rebuild: Rae's full scorecard run (~20 min); `pop_weight` once Zach's population arrives.
  **2026-12-14: rebuilt as `romrot_v1`** on physical spots (`tools/make_romrot_v1.py`, `datasets/romrot_v1.csv`, strings
  `romrot[_quick|_beyond]_v1_m<17|19|21>`; `reports/2026-12-14_romrot-v1-build/`, merged). Open for Rae: lifetime
  priors (v0's tau in rotations reused as spot decay; P85 proposes a calibration), season-level amplitude scaling, giants' 22% spot coverage. Then the full run.
  **2026-12-15: rebuilt as `romrot_v1b`** (P85): lifetimes calibrated to Giles' ACF e-folding time, spot count per star 3–100 (Rae). `datasets/romrot_v1b.csv`,
  strings `romrot[_quick|_beyond]_v1b_m<17|19|21>`, `reports/2026-12-15_p85-romrot-lifetimes/`, merged. Rae chose 3–100 spots and two slow-rotator lifetime modes (P96);
  giants' coverage cap also in P96. Then the full run (~25 min, commands in the report).
- **Rae's answers (2026-11-19) to the report's open questions:**
  - Q4 giants: **keep the stratum.** The OGLE giants will be saturated, but the GBTDS will have many unsaturated giants.
  - Q2 long periods: **both, single season first** (P46).
  - Q3: Rae is asking Zach for his GBTDS synthetic population.
  - Q5 Kepler realism check: **yes** (P47).
  - Q6 τ_spot / "best-achievable" period: **truth stays P_eq; add the best-achievable period as a diagnostic column**
    (e.g. `p_best_achievable`: the period an ideal method recovers from a long noise-free draw of the same GP, so it
    differs from P_eq only through spot evolution). Diagnostic only, not scored; it separates pipeline failures from
    intrinsically unrecoverable stars. Add it to `romrot_v0.csv` when the set is built (Rae, 2026-11-19).
  - The F146 amplitude factor (×0.7 from the Kepler band) is an open discussion (D5).
  - Noise/systematics: look for existing work first (P49).
- **Training-set philosophy for Roman (Rae, 2026-11-19):** `romrot_v0` only needs to be good enough for development. Once
  GBTDS season-1 data are out, make SMARTS-like rotation-injected light curves from quiet GBTDS stars, and use them to
  retrain the ranker and adjust, so the training method stays the same across surveys. If the TESS training approach
  changes before then, the Roman one follows it.

- **`romrot_v0` build decisions (Rae, 2026-11-19, from P49):** white floor raised to σ² = σ_WG6² + (0.9 mmag)²
  (Wilson's 1.3 ppt); a per-star blend fraction scaling Rvar down, recorded as a column (P56); F146 factor stays ×0.7
  (D5 closed); no 1–50 d systematics layer until season-1 data (P55 parked); plus the `p_best_achievable` diagnostic column.

### P35. `claude_files/wg6.py` loader + `datasets/wg6_roman_v0.csv` manifest (from T28 scoping, revised 2026-11-12)
- **Status:** merged 2026-11-19 (`reports/2026-11-13_p35-wg6-loader/`; Rae's scoring answers applied). The manifest stays
  v0, not frozen. **CEP added 2026-11-19** (branch `claude/wg6-cep-rebuild-b097cd`, not merged): Rae's improved-noise Cepheid zip
  holds only 24 stars (not ~300), all taken; 19 dev / 5 holdout, 72 rows; every non-CEP row is byte-identical to the
  previous manifest (14,325 rows now). Ready to freeze once Rae agrees.
- **Proposed by:** T28 scoping. Design in the report's Part 2 "Revised game plan".
- **Idea:**
  - Loader: `load_wg6_roman(zip_or_path, member=None, band="F146", season=None)` reads in place from the zips (no
    42 GB extraction needed). It takes the JD column, or the `.npy` grid for simple, converts mag to relative flux with
    a NaN-safe median (FL has NaN cadences), cuts one 71-d season, and returns σ. It returns the `load_smarts_fits`
    container. Keep `load_wg6_raw` (OGLE I, HJD fix) for ROT work.
  - Manifest: `zip`/`member` relative to `WG6_RESAMPLED_ROOT`, with `variant`, `cls`, `P_true`, `p_convention`,
    `P_phot_expected`, `fl_template`, `wfmag`, `season`, `is_rotator`, `is_eb` and `eval_set`. **Split by FL template
    and by OGLE star.**
  - Dataset strings: `wg6r_fl_v0_improved_s<k>` and `wg6r_contam_v0_improved_s<k>`.
  - Test with a tiny synthetic FITS-in-zip fixture (no drive).

### P36. WG6 contaminants as the first astrophysical ranker negatives (from T28 scoping, revised 2026-11-12)
- **Proposed by:** T28 scoping.
- **Idea:**
  - With P35: ~300 improved-noise stars per class (ECL, ELL, T2CEP, RRLYR, CEP + FL "flat"; HB, DSCT, LPV and CV as
    stress tests), one season each, as star-level declines next to T27's noise stacks. Every candidate is at relevance 0.
  - Tag ECL/ELL candidates near P_orb or P_orb/2 as `eb_period` for T29.
  - Report the per-class FP rate at matched rotator precision on the FL rotators. Today 14/16 contaminants get confident
    periods (4/4 T2CEP and RRLYR).
  - Compute: 1.1 s per star-season, so ~1.4 CPU-h for 300 × 5 classes + 1,600 FL × 2 magnitudes.
- **Needs Rae:** EBs/ELLs as plain negatives vs a flagged class.

### P37. TESS flare stars as a real-star validation set (from T28 scoping, 2026-11-12)
- **Proposed by:** T28 scoping.
- **Idea:**
  - The 390 *raw* WG6 flare files are real TESS 20-s PDCSAP M dwarfs; 273 have literature rotation periods
    (Günther+2020, Medina+2020).
  - Bin to 30 min and score the current pipeline and ranker per sector: the first real-star (non-SMARTS) TESS check,
    i.e. the over-tuning test from roadmap step 3.
  - Complements the Roman-cadence FL set, which is built from 65 of these templates.
  - Caveats: literature periods come from different methods, and Medina's MEarth periods run to 180 d.

### P38. Further bit-identical speed-ups not done in T12 (from T12, 2026-11-12)
- **Proposed by:** T12 report (`reports/2026-11-12_t12-speed-up/`).
- **Idea (ranked by measured share of the optimized per-star time):**
  1. The comb fit's `scipy.optimize.least_squares` internals (~57% of the scorecard path; SVD per trust-region
     step, Python overhead in `trf_bounds`). Bit-identical options are exhausted; anything faster (looser tolerances,
     `tr_solver="lsmr"`, fewer points per window, a C-level solver) changes results and needs a before/after scorecard.
  2. `guess_wavelet` (~20%): 200 kernel FFTs + inverse FFTs at the padded length per star. Same-bits options are
     exhausted. A result-changing option is to compute the GWPS from `|FFT(data) x FFT(kernel)|^2` at a reduced
     scale set, or drop `info["wavelet_power"]` (a 200 x N float array kept per guess; memory only, ~27 MB per
     full-year star).
  3. Scorecard scheduling: submit tasks longest-expected-first (e.g. by number of sectors) to trim the 4-worker tail.
     Wall time only, no result change.
  **T31 (2026-11-13) measured items 1-2** as switchable variants (`COMB_VARIANTS`, `CWT_VARIANTS`); see its report.

### P39. Same SIMD-flip pattern in `guess_acf_fft` (from T31, 2026-11-13)
- **Proposed by:** T31 report (`reports/2026-11-13_t31-comb-fit-speed/`).
- **Idea:** `guesses.py` `guess_acf_fft` computes `np.abs(fft_vals) ** 2`. In T31 the complex `np.abs` SIMD loop (numpy
  1.26.4, i5 AVX-512) returned different last bits in 4 of 12 fresh processes. acf_fft is pooled into the final answer,
  and T14's 40-star cross-process test never caught a flip there. Switch it to `guesses._abs2` (one-time bit change of acf_fft
  candidates; needs a before/after scorecard and new baselines), and grep for other `np.abs(complex)` / float64 `np.exp`
  on per-star arrays that feed scored values.

### P40. A vertex gate for the `local` comb solver (from T31, 2026-11-13)
- **Proposed by:** T31 report.
- **Idea:** the closed-form `local` comb variant is 6x faster on the production path and gains 33 stars on dev_medium
  (29 of them declined by main's `frac_vertex_in_window`). But its own vertex gate is nearly vacuous (it fails on 9%
  of candidates vs 60% under lsq), and assigned wrong rises 0.055 -> 0.066. Give it a meaningful equivalent, e.g. the
  fraction of windows whose free local vertex was accepted, or the scatter of vertices about the fitted line, and a
  robust (soft-L1 / Huber) per-window height fit. Then rescore. This could make `local` the fast default without the extra wrongs.

### P41. Skeptical reviewer of the methodology (Rae, 2026-11-13; logged, not scheduled)
- **Proposed by:** Rae.
- **Idea:** a standing skeptical reviewer of the *methodology*, not of one branch (the existing `reviewer` agent checks a
  finished branch's numbers). Questions it would press: is SMARTS representative of real TESS stars (spot model, noise,
  diffrot), does scoring against `REL_TOL` / alias / diffrot outcomes flatter us, are dev_medium and the `_v7` baselines
  being overfit by repeated method tuning, are ranker negatives realistic, and does anything leak between training, dev
  and holdout. Possibly a new `.claude/agents/methodology-reviewer.md` role, run at milestones (e.g. before ranker v1 and
  before the paper). Related: the midway review (`reports/2026-11-11_midway-review/`) covered part of this once.

### P42. Fewer candidates per method: top-N cut and better candidate ordering (Rae, 2026-11-13; logged, not scheduled)
- **Proposed by:** Rae.
- **Idea:** every `guess_*` method currently passes `n_guesses=10` candidates (5 for `acf_fft_highpass`) to the comb fit,
  which dominates per-star cost. If the correct period usually ranks near the top, a smaller N saves time.
  1. **Right N per method:** recall@N (true period or diffrot within `REL_TOL`) vs N = 1–10, per method, per period bin,
     full-year and assigned, plus the fit-time saved. This can come from existing data (per-method ranks in the
     scorecard's `per_candidate.csv` / the T10 feature tables) without rerunning the pipeline.
  2. **Push the right candidate higher:** cheap changes to how each method ranks its peaks (e.g. long-timescale power
     crowding short periods out of the top 10 on full-year light curves; see
     `reports/2026-11-11_candidate-recall-by-method/`, where every method's <1 d recall drops full-year vs assigned).
- **Caution (Rae):** don't tune N or the rankings tightly yet. Other telescopes (Roman, other training sets) differ in
  baseline, cadence and noise, which changes candidate ordering. For now, only a quick check for easy, robust gains
  (e.g. a method whose recall saturates by N=3 everywhere).

### P43. Recover `local_tol`'s decayed-tail losses (from T32, 2026-11-13; numbered P41 on the T32 branch)
- **Proposed by:** T32 report. **Rae (2026-11-15): yes, try it.**
- **Status (2026-11-16, blind clean rerun, `reports/2026-11-16_p43-clean-rerun/`, branch `claude/p43-clean-rerun-1340c3`):**
  `local_tol_trim` (decayed-tail trim also drops trailing vertex-less teeth) lifts success to 0.265 / 0.153 (full-year /
  assigned; `_v7` 0.254 / 0.146, `local_tol` 0.252 / 0.143), wrong 0.024 / 0.030; recommended as default, Rae to decide.
  Positive-height-only counting does ~nothing; the main loss mechanism is outlier rejection dropping the lag-0 tooth.
- **Idea:** most of `local_tol`'s 30 lost stars are clean rotators with decaying ACFs whose late teeth have no free vertex,
  so `frac_vertex_tol` drops below 0.6 (and the local per-window height fit lets those teeth go negative, failing
  `frac_positive_heights` / `half_lag_consistency`). Count `frac_vertex_tol` only over teeth with positive fitted height
  (or after the decayed-tail trim), and try T31's robust per-window height fit. Rescore dev_medium both modes vs the
  `local_tol` baseline. No threshold tuning on dev_medium (Rae, 2026-11-15).
- **Status (2026-11-15):** done, awaiting review: `reports/2026-11-15_p43-decayed-tail/` (branch
  `claude/p43-decayed-tail-22a749`). (a)/(c) ~no effect; (b) `local_tol_tail` +0.009 / +0.008 success with +1 wrong
  per gain; the real cause is the rejection cascade (see P44). Default unchanged; Rae to decide.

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

### P45. synth200 >30 d regression of the local_tol family (from P43 clean rerun, 2026-11-16)
- **Proposed by:** P43 clean-rerun report.
- **Idea:** synth-s0-00099 (P = 32.4 d) is correct under `_v7` and wrong under `local_tol` and every P43 variant, which
  makes `check_goals` FAIL on synth (`final.by_bin.>30d.success` 1.000 -> 0.875, one star of 8). Diagnose it (one star)
  and decide whether to accept it or refresh the synth baseline with the new default.
- **Rae (2026-11-19): deferred.** Wait until there are more long-period failures, then study them as a group. The synth
  baseline is now `synth200_s0_v8` (new default), and `check_goals` no longer fails a bin on a one-star drop.

### P46. Multi-season (3 early seasons) rotation for long periods (from P34, 2026-11-13; was P43 on the P34 branch)
- **Proposed by:** P34 report. Forecast Roman rotators (old bulge G/K dwarfs) have P_eq ~20–50 d, at or beyond one season's
  R/3–R/2, and Rvar ≲ σ per point. Prototype a joint analysis of the 3 early seasons (per-season ACF/periodogram averaged,
  or a joint GP likelihood with celerite2) on `romrot_beyond_v0`, and measure the gain vs single-season decline.
- **Rae (2026-11-19): do both, single season first.** The first Roman paper will use season-1 data only, so single-season
  performance (long periods scored as `beyond_reach`) is the immediate need. Do occasional 3-season checks so that
  performance stays decent, and be ready to quote a 3-season yield estimate in the first paper. This task is the 3-season
  side, lower priority than the single-season work.

### P47. Kepler realism check for the Roman GP rotators (from P34, 2026-11-13; was P44 on the P34 branch)
- **Proposed by:** P34 report. ~200 Kepler long-cadence stars with McQuillan/Santos periods, cut to 71 d, resampled to
  12.1 min, scaled ×0.7 to F146 and given WG6 improved noise; compare pipeline outcomes vs `romrot_v0` GP stars at matched
  (P, Rvar, σ).
- **Rae (2026-11-19): yes** (OK to download the ~200 Kepler light curves + McQuillan/Santos tables from MAST). Ties into
  P48. Rae is asking Zach Claytor for his GBTDS synthetic population (for `pop_weight`).

### P48. Run the pipeline on Kepler data (Rae, 2026-11-19; logged, not scheduled)
- **Proposed by:** Rae. Apply the rotation pipeline to Kepler light curves, beyond P47's 200-star realism check.
  Scope (quarters vs full baseline, which catalogue to compare against, training data) to be worked out when scheduled.

### P51. Long-period rotators lost to decayed late teeth (from the first P43 attempt, 2026-11-15; was P45 on its branch)
- **Proposed by:** first P43 report. Not scheduled.
- **Idea:** with every tooth kept and lag-0 excluded, 10-30 d rotators fail `mean_height_snr` at 0.85-0.98 because the
  teeth past the spot coherence time dilute the mean. Weight teeth by expected coherence (e.g. an exponential envelope
  fit to the tooth heights) or average only the teeth before the envelope reaches the noise floor. Depends on P44.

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

### P52. Download the TESS validation light curves and score the unlocked 70% (Rae, 2026-11-19)
- **Proposed by:** coordinator after the P27 freeze merge. Needs the Data_Vault drive (download goes to the drive, resumable;
  ~1.69 GB, ~35-55 min; Rae's go-ahead given for the overnight batch). Then score the unlocked 70% of
  `datasets/tess_validation_v0.csv` with the default comb fit (and the ranker once it exists), using the new outcome
  definitions. Never score the locked 30% without Rae.
- **2026-11-20, first scoring done** (default `local_tol_trim`, no ranker; `runs/tessval_v1_*`, gitignored). Files: 4,078
  (480 stars, 2.06 GB) on the drive at `tess_validation/`, copied to `data/tess_validation/` (gitignored; Rae OK) because the
  drive drops under parallel reads. Validation split only:
  - Rotators SAP (n=190): success 25.3%, half 1.6%, wrong 8.9%, decline 64.2%. PDCSAP (n=130): success 44.6%, double 5.4%,
    wrong 8.5%, decline 40.8%. On the same 130 paired stars SAP gets 45 correct / 2 wrong, PDCSAP 58 correct / 11 wrong
    + 6 double. 15 of SAP's 17 wrongs are on the 60 QLP-only stars. Nothing above 20 d is recovered in either flux.
  - EBs (n=33): lock 33% (correct 12%, half 21%), all at P_orb < 10 d.
  - Non-rotators: dwarfs answer 29% (10/35), red-clump giants 6% (2/34), white dwarfs 0/15. Expected-undetectable: 18% (5/28).
- **2026-11-21, rescored on the `local_tol_trim_l0x` default** (`runs/tessval_v1_l0x_*`): neutral. SAP rotators: one
  star moves correct -> wrong (24.7% / 9.5%); expected-undetectable answers 4/28 instead of 5/28; PDCSAP, EBs and
  non-rotators identical.
  - Open: score with the ranker once v1 exists; look at the QLP wrongs and the dwarf non-rotator answers.

### P53. Robust heights for the tracked `local` solver (from the T32 clean rerun, 2026-11-19; was P44 on its branch)
- **Proposed by:** `reports/2026-11-19_t32-clean-rerun/`. Not scheduled; code on branch `claude/t32-clean-rerun-2c0779`.
- **Idea:** `local_seq_trim` loses `_v7` successes on marginal long-period combs whose mean height SNR falls under 1.0
  (fixed-centre plain-LS heights and kept decayed teeth sit below `lsq`'s soft-L1 fit). Try a soft-L1 per-window height
  fit or heights at the free vertex. Overlaps P44; relevant only if the tracked solver is revived.

### P54. Near-lag-0 decay-envelope guard (from the T32 clean rerun, 2026-11-19; was P45 on its branch)
- **Proposed by:** `reports/2026-11-19_t32-clean-rerun/`. Not scheduled.
- **Idea:** most of `local_seq_trim`'s new wrongs are ~0.37 d combs fit on the ACF's lag-0 decay envelope of long-period
  stars. A decay-envelope check may also matter for the default `local_tol_trim` (and the low-SNR 0.2-0.5 d wrongs of T6);
  check whether any of the default's wrongs are of this kind before building it.

### P55. Roman systematics stress layer for `romrot_v0` (from P49, 2026-11-19)
- **Proposed by:** P49 report (`reports/2026-11-19_roman-noise-survey/`). No published model covers 1–50 d GBTDS
  systematics. Add an optional, parametric layer to `tools/make_roman_rotators.py`: per-season zero-point offset and
  slow trend (polynomial or long-τ GP), an hours-scale dither/pointing term, snapshot-pass gaps (start/mid/end), and
  optionally a raised white floor (σ² + (0.3–0.9 mmag)², Penny/Wilson). Score as a separate stress set, not the default
  training noise; amplitudes bounded by STScI/Wilson numbers (0.1% burn-in, ≲0.5% CRNL, <0.5 ppt on ≲12 h target).
  **Rae (2026-11-19): parked until GBTDS season-1 data exist** ("no point trying to guess what they are ahead of
  time"). The raised white floor is not part of this any more: it goes into the `romrot_v0` build (P34).

### P56. Blend dilution of rotator amplitudes in `romrot_v0` (from P49, 2026-11-19)
- **Proposed by:** P49 report. WG6 "improved" applies crowding to σ only, never to the signal amplitude; Penny+2019 find
  most bulge sources heavily blended (f_s < 0.5). Draw a per-star blend fraction (from a GBTDS crowding model, e.g.
  Wilson+2023 / Penny+2019 source densities) that scales Rvar(F146) down, and record it as a column. Could move the
  detectable fraction as much as the D5 ×0.7 factor.
- **Rae (2026-11-19): yes.** Do it as part of the `romrot_v0` build (P34).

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

### P60. Drop or lower `frac_positive_heights` (from P59, 2026-11-20)
- **Proposed by:** P59 report. On dev_medium_b_clean the gate moves wrong by <= 1 star (full-year; <= 3 assigned) at any
  threshold 0-1.0 but costs up to 13 correct answers. Try `min_frac_positive_heights` <= 0.6 (or off) at the current
  min_peaks 4 / SNR 1.02, one threshold only: check on B both modes, judge on dev_medium_clean vs `_v9`.
- **Rae (2026-11-21): queued** (after the ranker v1 table rebuild; use the both-modes tuning rule).
- Also: if min_peaks is ever lowered below 4, give the few-peaks height guard its own trigger (`few` is
  `n_required < min_peaks_required`, so min_peaks 2 disables it).

### P61. Lag-0 tooth out of every comb gate, at the next baseline change (Rae, 2026-11-21)
- **Why:** consistency. Rae wants the lag-0 tooth left out of all analysis, not just the rejection and the SNR mean (P44).
  P59 showed that also leaving it out of `n_peaks`, `frac_positive_heights` and `frac_vertex_in_window` (spec key
  `lag0_gates=True`, already merged as opt-in variants) is near-neutral, so it is not worth a baseline change on its own.
- **When:** fold it into the next change that makes new baselines anyway (e.g. P58's noise-table refresh, P60, or the next
  method adoption), so it costs no extra `_v##`.
- **How:** make the default `local_tol_trim_l0x` + `lag0_gates=True`. The thresholds can't stay as they are: at
  (min_peaks 4, frac_pos 0.8, SNR 1.02) the new definition is a slight tightening (B full-year 0.260 / 0.029 vs 0.272 /
  0.032). Re-set them with P59's harness on one dev set under the both-modes tuning rule, judge on the other, and expect a
  neutral result. P59's pick (2, 0.6, 1.06) overfit and disables the few-peaks guard. Its declared alternative (3, 0.6,
  1.06) raised dev_medium assigned wrong to 0.038, so it is a starting point, not an answer. Coordinate with P60, which
  touches `frac_positive_heights`.

### P62. Full-year training rows for the ranker v1 decline model (from ranker v1, 2026-11-21)
- **Proposed by:** ranker v1 report.
- **Status: approved by Rae (2026-11-21)** (report open questions 3 and 4). The table build reads the drive at 1 worker; Rae runs anything over a few hundred files locally.
- **Why:** 52 of 58 stars where v1 loses to hand have a *correct* top-1 that the decline model declined. 28 of those 52 are > 30 d, almost all full-year.
  - Training is assigned-coverage only, so the decline model has never seen a full-year rotator. For the same reason it was never trained on full-year negatives.
  - It also answers on 6/434 full-year dev non-rotators, against hand's 1.
- **Idea:** this is Rae's P24 fallback. Build a full-year table for the `nested_1k` subset (drive, 1 worker). Retrain with the full-year rotators *and* the full-year train negatives, which already exist in `neg_train`. Judge > 30 d full-year and the full-year FP rate under the two-set rule.
- **Status: done; adopted by Rae (2026-12-14)** → `reports/2026-11-22_p62-fullyear-train/`. Passes the two-set rule at per-bin 0.85: success +0.009 to +0.022 over v1 on all four tables; > 30 d full-year now above hand; dev full-year FPs 6 → 4/434; declined-right barely moves. Proposed P69, P70.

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

### P66. Ranking misses: the correct candidate exists but is not the top-1 (from ranker v1 loss audit, 2026-11-21)
- **Proposed by:** ranker v1 loss audit. Rae asked for it, 2026-11-21.
- **Why:** the largest recoverable pool. Across the four dev tables, 818 star-tables have a relevance-2 (correct) candidate that v1 does not rank first, against 995 successes. The winning top-1 is usually *not* an alias: 709 of the 818 are `wrong`. The pool is spread over all bins, with 163 at > 30 d full-year (P62 may fix part of those). 17% of the winning periods match the noise source's period, against ~5% by chance (see P65).
- **Do:** for a stratified sample per bin and mode, plot the light curve, the method spectra, and the correct and winning candidates' feature values side by side. Use SHAP or pairwise feature differences to find which features favour the wrong one. Look for a missing feature or a label problem rather than tuning the model. Do the assigned-coverage misses first: they are in-distribution for training.
- **Agent:** `ranking-model-builder` or `feature-researcher`. Ideally after P62, so the full-year > 30 d misses are measured on the retrained model.

### P67. Correct top-1 declined, outside > 30 d full-year (from ranker v1 loss audit, 2026-11-21)
- **Proposed by:** ranker v1 loss audit. Rae asked for it, 2026-11-21.
- **Why:** 580 star-tables have the right top-1 but are declined at the pick (cf. 995 answered right). P62 targets the 135 at > 30 d full-year. The other ~445 are spread across all bins, 251 of them on assigned coverage, where the decline model's training data is representative.
- **Do, after P62's retrain:** recompute the category with `loss_categories.py`. Characterize the declined-right stars against the answered-right ones: amplitude, number of sectors and coverage class, runner-up margin, an alias candidate nearby, decline-model score against the bin threshold. Plot those distributions. Propose features or decline-model changes; any threshold change follows the two-set rule.
- **Agent:** `ranking-model-builder`.

### P68. Recoverable periods that no method proposes (from ranker v1 loss audit, 2026-11-21)
- **Proposed by:** ranker v1 loss audit. Rae asked for it, 2026-11-21.
- **Why:** 430 star-tables are `searchable` but have no correct or alias candidate at all. No ranker can fix them. They concentrate at < 1 d (149) and > 30 d full-year (58), with ~40 per bin between.
- **Do:** first check how many < 1 d cases remain after P31 and P32 (the rescued sub-day candidates are already in these tables). Then sample per bin and plot the light curves and method spectra with the true period marked. Classify why each method missed it (amplitude, harmonic structure, filtering, search range) and hand the top cause to a method task.
- **Agent:** `method-improver`.
- **Status (2026-11-22): diagnosed, report draft** (`reports/2026-11-22_p68-missing-candidates/`, branch `claude/p68-missing-candidates-1dd386`). 343 of 430 (80%) have no detectable signal at P, P/2, 2P or near P against a per-star null; a comb fit seeded at the true P passes for 0 of 430 (controls 55%); the pool is the low-amplitude tail. The remaining classes are at chance rates except 10 beyond reach. 149 < 1 d remain. No method task for the top cause: P74 (label) and P75 (small method task) below.
- **Merged; Rae's answers (2026-12-14):** keep a `detectable` flag but leave the stars in the scoring denominators (P74); near-miss fix (P75) waits for P66 and P67.

### P69. Per-coverage-mode decline thresholds (from P62, 2026-11-22)
- **Status: not now (Rae, 2026-12-14).** Keep as proposed.
- **Proposed by:** P62 report (open question 3).
- **Why:** P62 calibrates one set of per-bin thresholds on a pooled training OOF of assigned and full-year rows. Its full-year training-OOF precision at the pick is 0.849 against v1's 0.880, and the training-pool FP rates rose (full-year 1.6% → 2.3%, assigned 1.4% → 1.8%). A shared threshold lets one mode's easy rotators buy the other mode's FPs.
- **Idea:** thresholds per (reported-period bin × mode), where mode is full-year vs assigned, or the coverage class grouped coarsely. Each cell then meets the target on its own rotators and negatives. Judge with the two-set rule. Watch the cell sizes: > 30 d full-year has ~60 answered training stars.
- **Agent:** `ranking-model-builder`.

### P70. Learning curve in full-year training rows (from P62, 2026-11-22)
- **Status: not now (Rae, 2026-12-14).** Keep as proposed.
- **Proposed by:** P62 report (open question 4).
- **Why:** P62 used 1,000 of the 3,000 `train_3k` stars full-year. Before building the other 2,000 (about 35 min on the drive at 1 worker), check whether more rows would help.
- **Idea:** retrain with 250 / 500 / 1,000 full-year rotators (stratified prefixes of `train_order`, negatives scaled at 0.7 per rotator). Plot dev success and wrong at the two-set pick against n. Build the rest only if the curve is still rising at 1,000.
- **Agent:** `ranking-model-builder`.

### P71. Flag noise sources with a coherent secondary signal (from P65, 2026-11-22)
- **Proposed by:** P65 report. The 2026-11-10 `periodic_low_amplitude` rule tests only the stack's top peak (`P_ref`). Applied to any peak at P < 5 d (min-half S/N > 20, `tools/audit/noise_secondary_peaks.py`), it catches 69 more `quiet` / `systematic_common_mode` sources (42k files; 172 `train_v0` rotators, 232 `negatives_v0`). On the dev sets, v1 answers wrong on 18% of answered stars on those sources vs 3% elsewhere.
- **Do (needs Rae's choice):** add a `secondary_periodic` flag column (with `P_secondary`, `snr_secondary`) to `noise_source_flags` via `galaxy_phase2_analysis.py`; whether it also excludes from training is Rae's call (P65 open question 2). Excluding changes the clean dev sets, so bundle it with P58 if chosen.
- **Agent:** `data-auditor`.
- **Rae (2026-12-14): don't exclude these sources; give the ranker a feature instead (P72).** A flag column for bookkeeping is optional and goes with P58's table rebuild.

### P72. Coherent-blend feature for the ranker (from P65, 2026-11-22)
- **Proposed by:** P65 report. Half of v1's wrong answers are coherent signals of the noise light curve, i.e. a blended neighbour, which real TESS stars also have. The injected spot signal evolves and drifts in period; a contaminating pulsator/EB line does not. Candidate features: line width of the candidate's periodogram peak relative to the resolution, phase stability of a fixed-period sinusoid across sectors/halves, amplitude constancy. Test whether they separate the 34 noise-lure answers from successes.
- **Agent:** `feature-researcher`. After P62.
- **Status: approved by Rae (2026-12-14), not started.** P73 found the sources are mixed: some signals are on the sky at the target, at least one is only in the
  SMARTS light curve. The feature sees the light curve only, so it should target coherence, not cause.

### P73. FFI check of the P65 offender sources (from P65, 2026-11-22)
- **Proposed by:** P65 report. TIC 10001742265 (0.975 d line), 10001638867 (1.37-1.41 d hump, evolving), 10002408980 (1.409 d), 10001514155 (0.95 d hump): run T20's `ffi_lc_compare.py` to see whether a neighbour star produces each signal. Cheap (4 sources, small drive read; not during another drive job).
- **Agent:** `data-auditor`.
- **Status: done (2026-12-14)** → `reports/2026-12-14_p73-pixel-check/` (TESS pixel cutouts instead of FFI light curves). The 1.4 d hump of 10001638867 is **not** a
  blended neighbour: the pixels recover none of it and nothing in 16' carries enough signal, so it most likely entered in the SMARTS processing (not shown how).
  10001742265 (0.975 d) and 10002408980 (1.409 d) are real sources within ~10" of the target. 10001514155 (0.95 d) not recovered.

### P74. A `detectable` flag next to `searchable` (from P68, 2026-11-22; Rae's decision)
- **Proposed by:** P68 report.
- **Why:** 343 of the 3,025 searchable dev star-tables (11%) carry no signal any method can see. Their contrast at P is indistinguishable from the star's own off-target null, and the comb fails even when seeded at the true P. They count as losses in every completeness number, so they deflate all methods by the same constant and hide real differences.
- **Do:** define a truth-side `detectable` flag, e.g. P68's null test (contrast at P above the 95th percentile of 20 off-target nulls in any Stage-1 spectrum), or a calibrated cut on amplitude proxy / noise rms. Freeze it per star the way `searchable` is frozen. Report all-star, searchable and searchable+detectable metrics side by side. It changes `evaluation.py` and the scorecard denominators, so it needs Rae's OK before anyone builds it.
- **Agent:** `data-auditor` (definition and calibration), then a scorecard change Rae approves.
- **Rae (2026-12-14): flag the stars, but keep them in the scoring denominators.** Methodology may improve, so they must not be excluded early.
- **Already built.** The scorecard has had this since v6 (T26/P26, 2026-11-10), which P68 missed: per-star `detectability` / `detectable` (band S/N x sqrt(cycles) >= 5,
  from the injected signal), with `final.detectable.*` / `final.undetectable.*` beside the unchanged all-star numbers. It agrees with P68's test:
  148 of 167 `below_noise` star-tables on dev_medium are flagged undetectable. No `evaluation.py` change needed.
- **Left to do (needs the drive, ~6 min at 2 workers):** `dev_medium_b` has no values yet. `tools/build_detectability_table.py` now lists `dev_medium_b_clean`;
  run it and commit `benchmarks/detectability_dev.csv`. Existing rows must not change.

### P75. Near-miss periods: long-period grid resolution and the > 30 d short bias (from P68, 2026-11-22; low priority)
- **Proposed by:** P68 report.
- **Why:** 7 of the 58 > 30 d full-year missing star-tables have a significant peak at 0.78–0.87 P, just outside the window. Contributing factors: on a 356 d baseline, `guess_lombscargle` with `samples_per_peak=1` has grid points near 119 d and 89 d but none near 112 d; and fitted candidates at > 30 d leave the window to the short side twice as often as the long side (6.2% vs 3.0%). Expected yield is ≤ ~10 star-tables, and some of these peaks may be red noise.
- **Do:** oversample the LS grid above ~30 d only (samples_per_peak 5 for P > B/10), and check whether the comb fit's short bias at > 30 d is a decay-envelope effect (cf. P53/P54). Judge by the two-set rule. Schedule after P66/P67.
- **Agent:** `method-improver`.
- **Rae (2026-12-14): deferred** until after P66 and P67. Overlaps P78 (Rae's "circle back" idea); do them together.

### P76. Source check for reported rotators: is the period real, and from this star? (Rae, 2026-12-14; idea, not scheduled)
- **Why:** over half of ranker v1's wrong answers were real signals in the noise light curve (P65). Real TESS targets have blended neighbours too. Rae wants the
  main pipeline to keep depending only on the input light curve file, and a light curve alone can't say which star a signal comes from.
- **Idea:** a stand-alone tool run only on reported rotators, after the pipeline. It would use pixel data (TPFs / FFI cutouts) and neighbour catalogues to
  estimate the probability that the period is real and from the intended star.
- **Trigger:** build it if this proves a persistent problem on more real TESS light curves. Track the share of wrong answers of this kind at each TESS scoring (P64).
- **Seed:** `reports/2026-12-14_p73-pixel-check/pixel_check.py` maps which pixels follow a light curve's periodic part. It separated two on-sky signals from one absent from the sky.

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

### P78. "Circle back": rerun Lomb-Scargle on a finer grid when a star looks long-period (Rae, 2026-12-14; idea)
- **Rae (2026-12-14): deprioritized.** Revisit if we keep missing slow rotators that look as if we should get them.
- **P77 result (2026-12-14):** without noise a 5x finer grid gives no gain: the true period is in the top 10 for 96.4% against 97.1%, and is the highest peak for 47.8% against 44.7% (stages A + D).
- **Idea (Rae):** if something suggests a long period, let the pipeline rerun LS on a finer grid at long periods. Only stars that need it pay the cost.
- **Why it could help:** `guess_lombscargle` uses `samples_per_peak=1`. At long periods the grid points are far apart (on 356 d: 119 d, then 89 d; P75), and a peak between
  points loses height (pure sines over 27 d: median 0.79, worst 0.41 of the true power).
- **Possible triggers:** LS power still rising at the long-period edge; first ACF peak beyond ~B/10; the top candidate near the searchable limit R/2; a decline with most of the power at low frequency.
- **Cost note:** a finer grid only at P > B/10 adds tens of frequencies, so it may be cheap enough to run on every star. Compare "always" with "triggered". A trigger matters more if the second
  pass also repeats the comb fit or another expensive step.
- **Expected gain is modest so far:** P75 estimated <= ~10 dev star-tables, and P68 found 80% of missing-candidate cases below the noise. P77 tests the grid on noise-free stars first.
- **Do with P75.** Judge by the two-set rule, both coverage modes.
- **Agent:** `method-improver`.

### P79. Use TARS, the TESS All-Sky Rotation Survey (Rae, 2026-12-14)
- **What:** Boyle, Bouma & Mann 2026 (ApJS 284, 75; arXiv 2603.05586): 1,046,317 TESS periods within 500 pc, T < 16, up to ~25 d. Tables: Zenodo doi:10.5281/zenodo.19917941 (use v2). The authors
  estimate 93% are rotation periods, and provide stricter quality layers and a half-period correction.
- **Uses:** (a) star-by-star agreement with our pipeline, including P/2 and 2P; (b) choosing real fast rotators; (c) removing known rotators from the quiet-star list (D3); (d) a benchmark for our own catalogue.
- **Caution:** it is another pipeline's answer from the same TESS data, so agreement is not proof. Keep it apart from the independent truth in `tess_validation_v1`. Never use it to look at stars in the locked 30%.
- **First step:** read the paper's validation section and the column definitions, then propose a sample. The download needs Rae's OK (check the file size first).
- **Agent:** `data-auditor`.

### P80. Do slow brightness trends cause long-period declines? (from P77, 2026-12-14; lead, not established)
- **Rae (2026-12-14): on hold, not to implement for now.** In real data, especially TESS, long-term trends are likely set more by sector-to-sector offsets than by slow stellar trends like these.
- **Why:** 4 of 8 noise-free 40 d stars were declined (`half_lag_consistency`, `frac_vertex_tol`); removing a cubic recovered all 8. Repeated with spot counts fixed at 20 (the first version had ~160 at 40 d): 4 of 8 as is (3 declined, 1 P/2), 7 of 8 with a cubic removed. Spots growing and fading tilt the ACF; the two gates may also be too strict at long periods.
- **Caution:** 8 stars. Detrending can remove real long-period signal or make noise look periodic.
- **Do:** (a) test it in P77's full run (stage F, agreed by Rae); (b) if it holds, test on the SMARTS dev sets with the two-set rule, both coverage modes, plus the non-rotator negatives. A gentler option is to detrend the ACF, not the light curve.
- **Full run (2026-12-14):** confirmed at scale. Removing a cubic at 40 d lifted success from 49.7% to 73.4% (380 runs), but wrong answers rose from 12 to 19; at 15 d it went from 77.9% to 74.2%. So test it only for long candidates.
- **Agent:** `method-improver`.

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

### P90. Orbit-locked systematics: stop the ranker reporting TESS's ~13.7 d orbit (from P64, 2026-12-14)
- **Why:** on QLP-only validation stars, 28 of the ranker's 39 answers that aren't right are at 12.5-16.5 d. SMARTS noise doesn't contain this (2 of 45 answers wrong in that range on the dev sets).
- **Options:** (a) recommended: real quiet TESS stars, SPOC and QLP, as training negatives and as injection noise (with D3); (b) an orbit-locked feature (ramp resets at orbit boundaries,
  narrow ACF spike at ~13 d); (c) QLP `SYS_RM_FLUX` instead of `SAP_FLUX`. Not a blanket period cut. Trends differ from star to star, so one common-trend correction is unlikely to work.
- **Rule:** develop on stars outside `tess_validation_v1`; judge on the validation split, and on the locked 30% only with Rae's word.
- **Rae (2026-12-14): approved, option (a); third in the order, after `romrot_v0`.**
- **Rae (2026-12-15, later): no pre-computed SMARTS light curves in the final training set.** The injected signals come from our own butterpy /
  `spot_sim.py` light curves (P99), not the downloaded SMARTS files. Generating them SMARTS-style is fine.
- **Build for reuse (2026-12-15, D6):** the injection step (real quiet light curves as noise, injected spot signals) is the first real piece of the future
  injection / calibration kit. Write it as a function that takes any set of noise light curves, not TESS-specific glue, and keep the contamination screen
  (real periodic signal in the noise source, as with `noise_exclude`) as part of it. Retrain only after P91 lands.

### P82. Multi-band Roman light curves: effect on rotation detection, and what band-to-band differences tell us (Rae, 2026-12-14; idea, logged only)
- **Idea (Rae):** Roman observes in a wide filter at high cadence and in redder and bluer filters at slower cadence. Simulate how this affects rotation detection, and what multi-band rotation signals can tell us (spot temperatures; coverage, since amplitude falls toward the red; possibly a check on spot versus other variability).
- **What our tools can do now (checked 2026-12-14):**
  - butterpy's `Surface.filter_flux` mixes photosphere and spot blackbodies through Roman effective-area curves. It has no limb darkening, blackbodies are poor for M dwarfs, and the Roman data file is missing from our install.
  - fleck and our `spot_sim.spot_flux` take one contrast and one set of limb-darkening coefficients per band, so bands mean one call per band. `spot_sim` stores area × contrast, so it would need to separate the two.
  - Missing: per-band spot contrasts from model spectra (e.g. PHOENIX) for a spot and photosphere temperature, per-band limb darkening, and Roman's cadence per filter.
  - All three place spots by their centres, so they are fine up to about 20° radius (2% error) and off by 10–20% at 45–60° (exact integration, 2026-12-14). None models faculae or overlapping spots.
- **Not started.** Sources in `docs/BIBLIOGRAPHY.md` (Waalkes et al. 2024; Rackham et al. 2018).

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

### P84. A period uncertainty from spot lifetime (from P77, 2026-12-14; idea)
- **Rae (2026-12-14): approved, worth a task.** Order to be set with the coordinator.
- **Why:** in the noise-free run, the spread of the period error (sigma_MAD) falls as spots live longer (about 5% to 2% at 15-40 d as decay goes from 2 to 10 rotations) and as more rotations are observed (at 10 rotations: 0.27% at 0.3 d, 2.1% at 40 d). See fig_precision.
- **Idea:** estimate the lifetime from how fast the ACF peaks decay (or drift), and report an uncertainty from it. Check the calibration on SMARTS, where lifetimes are known.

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

### P93. Single-target front door, and "batch is built on single" (Rae, 2026-12-15; from D6; not on the Roman Season 1 critical path)
- **Rae (2026-12-15):** one person with one light curve must be able to get a period easily, without running a target list. Full user-facing plan:
  `docs/PUBLIC_PACKAGE_PLAN.md`.
- **Already true (checked 2026-12-15):** the ranker scores one star per query; every feature comes from the star's own light curve (no batch
  normalization in `ml_features.py`); the decline threshold is a fixed trained number; `fit_rotation_period` is single-star (~1.5 s per star per worker).
- **Do:**
  1. A test that a star gets identical output alone and inside a batch, so a batch-dependent feature can't sneak in. Cheap; can land any time.
  2. A one-line call, `find_period(path)` / `find_period(time, flux)`, that picks the mission config from the file header (e.g. `TELESCOP`) and falls back
     to the general config for plain arrays. Depends on P92 and on wiring the ranker into `fit_rotation_period`.
  3. One summary diagnostic figure by default (ACF, comb fit, candidates), from `plotting.py`.
  4. The trained ranker shipped and versioned with the package.
  5. Later: injection-recovery on the user's own light curve (around 100 injections in a few minutes).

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

### P95. A period-prior-free check set (from P91, 2026-12-15)
- **Why:** every dev set shares the SMARTS training prior, so it favours a model that learned it; a log-flat (prior-free) ranker can only look worse
  there. P91's log-flat variant costs 0.01–0.02 on them, an upper bound.
- **Idea:** judge prior changes on a set whose period mix differs from training: a log-flat-reweighted dev_medium (per-bin rates are unchanged, so
  this alone isn't enough), real TESS rotators with known periods (unlocked 70% only), or a Roman-cadence set at P90. Needs Rae's choice.

### P96. `romrot_v1c`: giant coverage cap and two lifetime modes for slow rotators (Rae, 2026-12-15; from P85)
- **Rae (2026-12-15):** keep the 3–100 spot range. Include two modes for slow rotators: lifetimes in days (Giles/Basri suggest roughly constant lifetimes in
  days, which would make v1b's slow-rotator spots ~2× too long-lived) and the current lifetimes in rotations. If we detect periods only with long-lived spots,
  that measures a detection limit.
- **Do:** (1) cap giants' coverage (e.g. at least ~20 spots for giants, or lower their amplitude; P85 found 18% of giants above 50% coverage, max 333%);
  (2) a per-star lifetime-mode column (`rotations` / `days`) for slow rotators, both modes on the same seeds so results pair up; (3) rebuild as a new
  versioned table (v1b stays); (4) rehearsal per mode; success vs period by mode is the headline figure.
- **Size:** small build (~20 min) plus a ~150-star rehearsal; the full scorecard is Rae's run. Bibliography: Giles+2017 and Basri+2022 lifetime-vs-period evidence.
- **Status (2026-12-15):** built on branch `claude/p96-romrot-v1c-031278`, report `reports/2026-12-15_p96-romrot-v1c/` (draft, awaiting review). Open: cap level, slow threshold, resumable builder.

### P97. Early-teeth versions of mean_height_snr and frac_positive_heights (from P83, 2026-12-15; idea)
- **Why:** after P83's early-peaks route, most dev_medium declines and 16 of 17 probed noise-free declines (spots living 1-3 rotations) still fail
  `mean_height_snr` and/or `frac_positive_heights` at the true period. Both average over every tooth, including late teeth that evolving spots have erased
  (`reports/2026-12-15_p83-evolving-spots/`, fig_nf_probe).
- **Idea:** judge them over the first few teeth inside the early-peaks route, or weight teeth by an ACF-decay envelope. Same rule: tune on one dev set and
  judge on the other, in both modes. Also decide first whether a noise-source-period answer counts as wrong (P83 open question 2).
- **Agent:** `method-improver`.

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

### P99. Our own ranker training set on real TESS noise, without the pre-computed SMARTS light curves (Rae, 2026-12-15)
- **Rae (2026-12-15):** the downloaded SMARTS light curves don't go into the final ranker's training set; too many issues found (contaminated
  noise sources, period prior, spot-count trend). What is excluded is only the **pre-computed SMARTS light curves** downloaded to the Data_Vault drive. Allowed: generating our own light
  curves with butterpy in a SMARTS-like way (Claytor's recipe, multiplicative combination, SMARTS's parameter tables as a reference), injecting them
  into fresh quiet-star light curves, and using the SMARTS dev sets for development, diagnostics and comparison. Cite SMARTS as a core influence.
- **Build:** our spot simulations (`spot_sim.py`, butterpy; the corrected spot-count distribution; no butterfly pattern) injected into real quiet TESS
  light curves (SPOC and QLP, outside `tess_validation_v1`), with the contamination screen. Period distribution realistic for TESS, trained with
  log-flat weights (P91). Labels (Rae, 2026-12-16): quiet stars, noise and systematics are the decline
  negatives; eclipsing binaries and pulsators are **not** negatives, they enter labelled with their true period (EB and pulsator scope and label rules in P103). Their
  type is flagged after the ranker (T29). Size what this needs with P103 before fixing the design.
- **Relation to P90:** replaces P90's SMARTS injections; P90's reusable injection function is the core of this build. Reuse the `romrot_v2a`
  priors approach (no spectral-type box) where it applies.
- **Learning curve (Rae, 2026-12-16):** the old "no gain from 1k to 3k SMARTS stars" result is likely stale (the ranker, gate features, training
  weights and parameter distributions have changed, and P94 shows differences of ~0.013–0.022 success were unresolvable then). Retest on this set:
  train at several sizes (e.g. 0.5k, 1k, 2k, 4k, 8k stars), varying the number of distinct noise stars and the injections per noise star separately,
  seed-averaged (P94); report per coverage cell and period bin, and on the prior-free check set (P95). Size the final set from the curve, and size
  the quiet-star download (P102) with headroom so the curve isn't capped by the noise pool.
- **Size:** a design conversation with Rae first (population, noise sources, size), then a build that is probably Rae's local job at full size.
  `docs/ROADMAP_LONG_TERM.md` Phase 1.

### P100. Pipeline efficiency review before the code freeze (Rae, 2026-12-15)
- **Do:** profile the full pipeline (candidate generation, comb fit, features, ranker) on a representative set and take the easy gains, with
  results unchanged (CLAUDE.md "Performance changes"; before/after benchmarks; document reverted attempts). Output: a per-stage cost table and a
  compute estimate for the TESS catalog run. **When:** after the final retrain, before the freeze (`docs/ROADMAP_LONG_TERM.md` Phase 3).
  **Agent:** `performance-optimizer`.

### P101. Prune ranker features before the freeze (Rae, 2026-12-15)
- **Do:** on the final training set (P99), drop features that are obviously useless (near-zero importance across seeds and folds, duplicates of
  others, or unavailable for some missions without benefit). Be generous about keeping the rest. Retrain, judge with seed averaging (P94) and
  the two-set rule; also trims feature-extraction cost (P100). **When:** after P99/P90, before the freeze. **Agent:** `ranking-model-builder`.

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

### P107. How much does the light-curve pipeline matter? (Rae, 2026-12-16)

**Priority (Rae, 2026-12-16): moved up, before P99 and the P90 retrain** (roadmap step 6). **Phase 1 is the next step.**

**Status (2026-12-17): phase 1 done, merged 2026-12-21; phase 2 waits for Rae's choice of candidates** (`reports/2026-12-17_p107-pipeline-phase1/`).
TARS covers 95% of its 7.48M targets (49% with >= 4 sectors); QLP 50%, TESS-SPOC 23%; only 21% of the P102 pool is inside TARS's selection.
TARS: bad cadences pre-removed, sector jumps ~4x smaller than SPOC SAP, white noise ~2x higher (`APERTURE = 1`), long-period power 9-16x
below SAP/QLP. Own reductions: compute cheap, TESScut access dominates (~24 TB for the P102 pool). Phase-2 candidate choice is Rae's.

The quiet-star noise pool (P102) uses SPOC, with QLP only where SPOC is missing. Rae is concerned that mixing pipelines lets the ranker learn
pipeline signatures rather than astrophysics. The catalog run will mostly use FFI light curves, so the training noise should match the
pipeline the catalog actually uses.

**Update (Rae, 2026-12-17):**
- **QLP is out for the final training set and catalog.** Keep only enough QLP analysis for a useful comparison with the other pipelines (how much the
  pipeline changes rotation detection); spend no more on it than that.
- **Robby's pipeline (TGLC-like) is in.** He is giving us access; another collaborator used it for ~3M light curves. He can still tweak it, so record
  anything that would improve rotation recovery as feedback for him (a running list in the reports). First use: P110.
- **Cutout-based reductions (`unpopular`, ...) run on the Roman Research Nexus / TIKE** (P111), not the laptop.

**Direction from the scoping discussion (Rae, 2026-12-16):**
- **TARS light curves are the leading candidate** (Boyle, Bouma & Mann 2026; MAST HLSP `tars`, doi:10.17909/2sff-fn29, CC BY 4.0). These are
  `unpopular` causal-pixel-model FFI light curves for 7.48M TIC targets at T < 16 within 500 pc, Sectors 1-96, one FITS file per star-sector
  (39.06M files). HDU 1 holds **only `TIME` (BTJD) and `FLUX` (normalised, median ~1)**: no raw flux, no flux error, no quality column. The header
  holds their own 0.1-20 d periodogram results. `unpopular` settings (README): 50x50 TESScut cutout, background from the 300 faintest pixels, 100
  regressor pixels of similar brightness outside 5 px, regularisation 0.1, 100 time segments. Access: MAST portal or astroquery
  (`provenance_name="tars"`); no bulk script or cloud copy found. Catalog tables and catalog-rebuild scripts are on Zenodo
  (doi:10.5281/zenodo.19917941); the light-curve extraction code may be in github.com/awboyle/TARS (not yet checked).
- **Our own extraction** stays an option, explored cautiously because of the compute load.
- **An all-SPOC catalog** (TESS-SPOC FFI, probably plus SPOC 2-min) for completeness and comparison. Scope it later as its own task.
- A collaborator of Rae's has an in-house "TGLC-like" pipeline; Rae is asking about access (2026-12-17). Add it to the comparison if available.
- The strengths to test, not assume: the multi-sector search (sector-to-sector offsets in stitching are a known risk and depend on the
  pipeline), variable-star classification, and per-star completeness with non-detections. Long-period gains and better alias handling are
  not claimed until measured (P/2 dominates the aliases).
- Rae has contacted Andrew Boyle (TARS) to talk; questions for him can go in the report.

**Phase 1 (do first; small runs only, no pipeline scorecards):**
1. **Coverage census of available products.** For TESS-SPOC FFI, SPOC 2-min, QLP, TGLC (MAST HLSP), GSFC-eleanor-lite, TASOC, CDIPS, T16 and TARS:
   the number of stars and star-sectors by Tmag bin (and distance, using the TARS target list as the reference population), sectors covered,
   cadence, flux columns (raw vs detrended), crowding cuts, total volume and access route. Use MAST metadata and the HLSP target lists, not
   bulk downloads. Report the fraction of TARS's 1,046,317 catalog stars, and of its 7.48M targets, that each product covers in >= 1, >= 4 and
   >= 13 sectors.
2. **What the TARS light curves are like.** On ~5 stars (run freely) that also have TESS-SPOC and QLP files (pick from `tess_validation_v1`,
   unlocked 70% only): the same star in each reduction; per-sector normalisation and the sector-to-sector offsets our stitching sees; whether
   bad cadences (scattered light, momentum dumps) are already masked, given that there is no quality column; stacked periodograms of a few quiet
   stars by pipeline. Needs a small reader for the two-column TARS files (add to `tess_lc.py` with a test). Then propose (not run) the TARS download
   for all 480 validation stars, with its file count, volume and time, as Rae's job.
3. **Compute cost of doing our own reductions.** Time per star-sector, memory and disk for: `unpopular` with the TARS settings, `tglc` run
   locally (raw flux), simple aperture photometry plus PCA regression (the Claytor et al. 2024 / SMARTS-noise recipe), and the collaborator's
   pipeline if available. Benchmark on a few TESScut cutouts (under `nice -n 15`, 3 workers; see the machine-safety rules), including the cutout
   download time and TESScut rate limits. Extrapolate to (a) the quiet-star noise pool, (b) the validation set, (c) a full TARS-sized run, and say
   what hardware (laptop, cluster, cloud via astrocut on AWS) each would need.

**Phase 2 (after phase 1 and Rae's choice of candidates):** run quick tests on a few hundred stars with several reductions. For each pipeline, measure:
- The noise and systematics periodograms of quiet stars, stacked by pipeline.
- Recovery on the long-period validation stars (15-70 d) per pipeline. Does `unpopular` (or another detrender) weaken long signals?
- Recovery of the same injected signals in each pipeline: success, wrong and decline rates by period bin. For detrended products, injection after
  detrending misses any signal loss in the detrender. If the long-period test shows loss, inject into a few pixel cutouts before extraction.
- Whether the ranker trained on one pipeline transfers to the others, and whether a pipeline flag or per-pipeline features would be needed.

**Output:** a recommendation for (a) the training pool's pipeline mix and (b) the catalog run's input pipeline, plus each reduction's coverage and
availability at the ~1M-star scale. **Figures (required):** phase 1: coverage (stars and star-sectors) vs Tmag per product, the same star in
each pipeline, sector offsets in TARS vs SPOC raw flux, and compute cost per reduction; phase 2: stacked periodograms by pipeline and recovery by
period bin per pipeline. Bibliography entries for every pipeline paper and for TARS (light curves and catalog), checked against ADS. Phase 2 depends
on P102 (pipeline recorded per star and per sector).

### P110. ~1k quiet-star TIC list for Robby's pipeline (Rae, 2026-12-17; due end of 2026-12-17; criteria under discussion)
**Sent to Robby (Rae, 2026-12-21).** Next: his documentation, so we can run his pipeline ourselves.
Robby runs his TGLC-like pipeline on a ~1k TIC list of quiet stars for our training and dev light curves; scale up later. Draw from P102's checked
stars (`datasets/proposed/p102_noise_pool_v3.csv.gz`). Never include `tess_validation_v1` stars. 
**Criteria (Rae, 2026-12-17):** (1) the full magnitude range, Tmag 8 to 16, as evenly as practical; T 15–16 is new (catalogue vetting only, plus
light-curve checks where SPOC or QLP light curves exist; `lc_checked` column). (2) Good sky coverage across all P102 sky cells. Draw 8–15 from all
stars that passed P102's checks, without the common-mode cap. Coverage group and distance (within 500 pc, TARS overlap) recorded, not targeted.
No known-signal stars. Built by the P102 session. T 8–9 has only 112 stars (66 checked + 46 unchecked; Rae fine with it).
**Overweight coverage (Rae, 2026-12-17):** many sectors can be degraded to fewer in training, not the reverse. Within each Tmag bin take every
star with >= 13 sectors first, then fill in proportion to the sector count, keeping the sky spread; selection weights restore the all-sky mix.
**Balance in Teff (Rae, 2026-12-21):** a mix of Teff at every Tmag; no TIC giant label. Redrawn: 999 stars (Tmag 8–10 still short of cool and
solar-type stars; more cones or an all-sky bright-star query would fix it).
Output: the TIC list (CSV with the selection columns), a short README of how it was drawn, and a figure of its Tmag / coverage / sky mix vs the pool.

### P111. Working on the Roman Research Nexus / TIKE (Rae, 2026-12-17; to discuss)
STScI's cloud platform next to the MAST buckets, for reductions that need TESScut cutouts (P107 phase 1: the P102 pool needs ~24 TB of cutouts,
~77 h through TESScut from the laptop). Rae's plan: build training light curves on the RRN and download them for local dev work; run the full
catalog on the RRN. To work out together: how the Claude workflow fits (where code runs, how agents hand jobs to the RRN, how results and
reports come back to the repo), environment and pins (`ss_openblas`), storage and quotas, and costs. Start with a discussion, then a small pilot.

### P105. Detached-EB recovery: comb gates vs ranker (from P103, 2026-12-16; needs Rae's choice)
- **Rae's choice (2026-12-21):** try relaxing the gates for EBs without hurting rotators, as a second look on declined stars only (P115).
- P103: on the 33 unlocked TESS EBs the comb gates reject the label-rule period for 20 of the 28 stars where it is proposed. Narrow eclipse ACF spikes
  fail the parabola-tooth gates (`mean_height_snr`, `frac_positive_heights`, `half_lag`). Options: (a) an EB-aware gate variant (narrow tooth
  window, height vs local ACF baseline), judged on dev_medium so rotators don't regress; (b) the ranker scores gate-failing candidates and the gates
  become features only (fits P99). See `reports/2026-12-16_p103-periodic-vars-scope/` (open question 1).

### P106. Short-period pass for delta Sct 0.1–0.125 d (from P103, 2026-12-16)
- **Status (2026-12-22):** shortest period = max(6 x cadence, 1 hour), done, in the `_v10` baselines. The 10-min pass is still undecided: `reports/2026-12-22_v10-refresh/`.
- **Rae (2026-12-21): the shortest period searched depends on cadence** (recommended `p_min = 6 x cadence`). To do: implement it and use it for P99's
  "decline, out of range" labels. The 10-min pass below is not decided.
- On the 30-min grid a ±0.25 P comb window holds < 4 ACF points below P ≈ 0.125 d (`comb_fit._build_windows`), so these delta Sct can't be fit
  (the floor is ~6 x cadence: the same fit is correct at 0.115 d on Roman's 12.1-min grid). P103's recommendation: a cadence-dependent `p_min`
  now (P99 labels below it "decline, out of range"); this task, a 10-min pass for stars with 10-min/200-s sectors (S27+), only if 0.1–0.125 d matters.

### P108. Add TARS to the validation downloader and fetch it (from P107 phase 1, 2026-12-17)
Add `tars` as a product to `tools/download_tess_validation.py` (MAST `provenance_name='TARS'`, `target_name` = TIC, `_lc.fits` only), then Rae
runs it: 274 of 480 stars, 2,307 files, ~198 MB, ~40 min (P107 phase-1 report). Rae to say whether the 79 holdout stars are included.

### P109. Real `unpopular` / `tglc` timings (from P107 phase 1, 2026-12-17; install approved by Rae, 2026-12-21)
**Timed 2026-12-21** (`reports/2026-12-21_p109-lc-timings/`, draft): `unpopular` 0.03-9 s per star-sector, TGLC 97 s to ~30 min per 50x50 field, shared by its
stars. One-pixel `unpopular` with TARS settings reproduces TARS on the one star tested. Left: TGLC at 90x90, and Robby's pipeline.
**Installed 2026-12-21** in env `ss_lcpipe` (`~/micromamba/envs/ss_lcpipe`; python 3.12, conda-forge numpy 1.26.4 on OpenBLAS, astropy 6.1.7): `tglc` 0.8.1 from PyPI
and `unpopular` from github.com/soichiro-hattori/unpopular @ `5653498` (not on PyPI). Kept apart because `tglc` needs astropy < 6.2.
`astrocut` is not installed (Rae's OK covered `unpopular` and `tglc`).
P107 timed our own numpy CPM proxy and took TGLC's cost from its paper. With `tess-cpm`/`unpopular`, `tglc` and `astrocut` installed (separate env if
the OpenBLAS pins must stay), rerun `reports/2026-12-17_p107-pipeline-phase1/scripts/reduce_bench.py` on the same three cutouts, and time the
collaborator's pipeline there too if available.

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

### P113. SPOC quiet-star list (Rae, 2026-12-21; for the SPOC training set and SPOC ranker)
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

### P120. Look for silently empty catalogue queries in the quiet-star vetting (from P112, 2026-12-21)
- The CfA VizieR mirror sometimes answers with a valid header and no rows and no error line; the same query repeated returns the stars. `check_asu` (P110)
  catches only answers with an error line, so such an answer would be cached as "no neighbours".
- `data/p102_cache` holds 24 empty tables. Some may be truly empty or already re-vetted. Repeat those queries; if any return rows, re-vet the stars they touch.
  Then make `asu_cone` refuse an empty answer wherever the star itself must be in the cone. Small.

### P121. Do kept sector levels help periods longer than a sector? (from P112, 2026-12-21; after the pilot)
- `keep_levels=True` stops the loader from dividing each sector by its own median, which removes part of any signal longer than ~27 d. Test on SPOC stars
  with known long periods whether recovery improves, and whether the 1-2% calibration steps left between sectors create false periods on quiet stars.

### P122. An `unpopular` setting that keeps 7-30 d signals (from P112, 2026-12-22; Rae approved)
- **Status (2026-12-22): done, report in draft** (`reports/2026-12-22_p122-unpopular-tuning/`). One setting is not enough. Pair A + B, taking the stronger answer: 218 of 252 held-out
  injections correct, against 194 for the current version. Shortlist for P124; nothing adopted. **Waiting for Rae:** which options go on.
- Neither pilot setting is reliable there: without the polynomial term a 15-d signal keeps ~40% of its amplitude and 30 d is found in 13 of 30 tries; with it, 15 d is found in 1 of 30.
- Vary the regularisation, number of predictor pixels, block size (k) and polynomial order on P112's cutouts (local, no download); inject 7-30 d at several amplitudes. Tune on
  half the quiet stars, judge on the other half. If no setting covers the range, design how the pipeline combines the two versions.

### P123. Catch bright stars beyond 42 arcsec in the neighbour-light check (from P112, 2026-12-22)
- Three of P112's ten rotators have 5-12x their own light in a 3x3 aperture although the 42-arcsec check gave 11-48%. Weight each neighbour by the light it spills into the aperture, out to
  a radius that grows with its brightness. The quiet-star vetting uses the same kind of check: count how many of its stars this touches.

### P126. Reusable signal injection into TESS pixels (Rae, 2026-12-21; from P112)
- **Status (2026-12-22): built, report in draft** (`reports/2026-12-22_p126-pixel-injection/`). `claude_files/pixel_injection.py`, adapter and usage in `tools/injection/`. Reproduces the pilot's
  `unpopular` light curves bit for bit.
- **Waiting for Rae:** the default star image (0.8-pixel Gaussian kept; too blurred for 1-pixel amplitudes), and whether to download the official TESS response functions.
- **Later:** move `tools/lc_pilot/` onto it once P122's tuning is done, and recompute the pilot's between-sector fractions with `between_paired`. An adapter for Robby's pipeline when its
  documentation arrives (questions for Robby are in `tools/injection/README.md`).
### P124. Test the `unpopular` shortlist on evolving spots and more quiet stars (from P122, 2026-12-22)
- P122 used steady sinusoids on 15 quiet stars. Inject evolving-spot light curves into the pixels for its three options, and measure false periods on many more quiet stars, above all at 13-14 d (the TESS orbit).
- Needs new cutouts for the extra quiet stars: give Rae the download size first. Use the pixel-injection module once it exists. `tools/lc_pilot/fast_unpopular.py` makes extra signals nearly free.
- Side question: take amplitudes from setting D (keeps a median of 89-100% at 1-30 d) once another version has found the period?
