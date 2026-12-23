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

### P84. A period uncertainty from spot lifetime (from P77, 2026-12-14; idea)
- **Rae (2026-12-14): approved, worth a task.** Order to be set with the coordinator.
- **Why:** in the noise-free run, the spread of the period error (sigma_MAD) falls as spots live longer (about 5% to 2% at 15-40 d as decay goes from 2 to 10 rotations) and as more rotations are observed (at 10 rotations: 0.27% at 0.3 d, 2.1% at 40 d). See fig_precision.
- **Idea:** estimate the lifetime from how fast the ACF peaks decay (or drift), and report an uncertainty from it. Check the calibration on SMARTS, where lifetimes are known.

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

### P95. A period-prior-free check set (from P91, 2026-12-15)
- **Why:** every dev set shares the SMARTS training prior, so it favours a model that learned it; a log-flat (prior-free) ranker can only look worse
  there. P91's log-flat variant costs 0.01–0.02 on them, an upper bound.
- **Idea:** judge prior changes on a set whose period mix differs from training: a log-flat-reweighted dev_medium (per-bin rates are unchanged, so
  this alone isn't enough), real TESS rotators with known periods (unlocked 70% only), or a Roman-cadence set at P90. Needs Rae's choice.

### P97. Early-teeth versions of mean_height_snr and frac_positive_heights (from P83, 2026-12-15; idea)
- **Why:** after P83's early-peaks route, most dev_medium declines and 16 of 17 probed noise-free declines (spots living 1-3 rotations) still fail
  `mean_height_snr` and/or `frac_positive_heights` at the true period. Both average over every tooth, including late teeth that evolving spots have erased
  (`reports/2026-12-15_p83-evolving-spots/`, fig_nf_probe).
- **Idea:** judge them over the first few teeth inside the early-peaks route, or weight teeth by an ACF-decay envelope. Same rule: tune on one dev set and
  judge on the other, in both modes. Also decide first whether a noise-source-period answer counts as wrong (P83 open question 2).
- **Agent:** `method-improver`.

### P99. Our own ranker training set on real TESS noise, without the pre-computed SMARTS light curves (Rae, 2026-12-15)
- **Decided (Rae, 2026-12-22): we leave the pre-computed SMARTS light curves behind.** They have too many known problems, even though the ranker trained on them scores slightly better today. Our own training light curves (our spot signals in real quiet TESS stars) are the starting point, with their flaws, and we improve from there. The SMARTS-trained ranker is a comparison, **not a bar our own ranker has to clear**. Next: P141.
- **SPOC version (Rae, 2026-12-22): all eight design decisions made, full-frame light curves only; pilot, step 2 and last tests done (P139), full set not built** (`reports/2026-12-22_p99-spoc-training-design/`).
  Decided: random PDC loss per star if PDCSAP; true period kept beyond a star's range (15% of injections); label = visible spots' period, half and double never partly right; 6 signals on many-sector
  stars, 2 on the rest; limit C counts only stars searchable to 13.7 d. **Open: SAP or PDCSAP.** Follow-ups P139-P142.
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

### P120. Look for silently empty catalogue queries in the quiet-star vetting (from P112, 2026-12-21)
- The CfA VizieR mirror sometimes answers with a valid header and no rows and no error line; the same query repeated returns the stars. `check_asu` (P110)
  catches only answers with an error line, so such an answer would be cached as "no neighbours".
- `data/p102_cache` holds 24 empty tables. Some may be truly empty or already re-vetted. Repeat those queries; if any return rows, re-vet the stars they touch.
  Then make `asu_cone` refuse an empty answer wherever the star itself must be in the cone. Small.

### P121. Do kept sector levels help periods longer than a sector? (from P112, 2026-12-21; after the pilot)
- `keep_levels=True` stops the loader from dividing each sector by its own median, which removes part of any signal longer than ~27 d. Test on SPOC stars
  with known long periods whether recovery improves, and whether the 1-2% calibration steps left between sectors create false periods on quiet stars.

### P123. Catch bright stars beyond 42 arcsec in the neighbour-light check (from P112, 2026-12-22)
- Three of P112's ten rotators have 5-12x their own light in a 3x3 aperture although the 42-arcsec check gave 11-48%. Weight each neighbour by the light it spills into the aperture, out to
  a radius that grows with its brightness. The quiet-star vetting uses the same kind of check: count how many of its stars this touches.
- **2026-12-22:** `tools/lc_pilot/neighbour_light.py` weights every TIC star within 150 arcsec by the real PRF. On P124's 100 quiet stars it follows the measured excess light; 7 hold more foreign than own light, one of them
  missed by the old check. Not yet run on the whole pool.

### P127. Fewer half periods from `unpopular` light curves (from P124, 2026-12-22)
- At 15-30 d with spots lasting 4+ rotations, 23% of the current version's answers are at half (rarely double) the period, 17% of the triple's, 3% without TESS pixels. Likely the correction suppresses the rotation
  period more than its harmonic. Idea: use the known loss with period (measured by injection) when choosing between P and P/2. Test on the P124 signals; judge on stars not used there.

### P143. SPOC 2-minute light curves: quiet stars, training set and catalog (Rae, 2026-12-22; later, separate job)
- **Rae (2026-12-22):** wants both the full-frame (FFI) and the 2-minute SPOC light curves eventually; the FFI ones come first (P99, P113).
- Different from the FFI job: its own star list and download, brighter and hand-picked targets, different trend vectors in SPOC's correction, 2-minute cadence (the 1-hour shortest period applies).
- Reuse from the FFI job: signal draws, labels, splits, judging table. To decide then: whether one ranker can serve both, or each needs its own. Start after the FFI ranker is judged.

### P128. Slow rotators from `unpopular` without periods tied to the TESS orbit (from P124, 2026-12-22)
- The current version finds 44% of 7-30 d spot signals and gave no false period on 100 quiet stars. The stronger-regularised (C) and polynomial versions find more, but their false periods sit near 0.5, 1 and 2 TESS orbits
  (13.7 d) at 0.03-1.5 ppt. Requiring two versions to agree removes them and the gain. Ideas: remove a shared orbit-locked signal (from neighbours on the same detector) before the period search; or an amplitude floor.
- Develop on `data/p124/cutouts`; judge on fresh quiet stars and spots (a new download: ask Rae). Test signals below 0.5% too.

### P137. Eclipse measurements as ranker features (from P136, 2026-12-22)
- **Rae (2026-12-22): leave EBs to the ranker**; no stricter second look. Give the ranker depth, S/N, odd-even ratio and dip-against-bump from `eclipse_look.measure`, and train on EBs (P99).
- Near-equal eclipses are labelled P_orb/2, the period the light curve repeats at, with P_orb stored beside it (Rae asked for whatever matches past work; P103 counted them that way).

### P138. Eclipsing stars left in the quiet and noise lists (from P136, 2026-12-22)
- **In progress (2026-12-22):** quiet-star recheck with a better eclipse search, run overnight; suspects go to Rae, nothing is removed automatically.
- **Rae (2026-12-22): TIC 233738966 leaves the quiet pool, done:** `DROP_BY_HAND` in `tools/quiet_stars/spoc_list.py`, list rebuilt (2,807 pass; pool weights updated). The SPOC training trial drops it too.
- **Rae (2026-12-22): TIC 10002408980 flagged, done** through `benchmarks/noise_exclude_extra.csv`; new clean lists and rescored `_v10` baselines.
- **Quiet-star part done 2026-12-22 (draft, `reports/2026-12-22_p138-quiet-star-eclipses/`); Rae decides on removals.** The box search finds the eclipses, but the star keeps only one sector, often one with a single eclipse. A separate check (`claude_files/eclipse_screen.py`) flags 90 of 2,807 pool stars: 4 clear (TIC 85790810, 185014825, 33831432, 349373467), 2 doubtful (292516922, 266658981), 84 artefacts. Verdicts: `tools/quiet_stars/eclipse_verdicts.csv`. Removal is one line per star in `DROP_BY_HAND`, then `spoc_list.py list`.
- Left: search the other SMARTS noise sources for eclipses. Put the new flag in the drive's
  `noise_source_flags.csv.gz`, which `build_train_sample.py`, `build_dev_medium_b.py` and `build_feature_tables.py` read directly.

### P141. Our own TESS ranker: adopt it as the starting point, then improve it (from P99's SPOC design; direction set by Rae, 2026-12-22)
- **First part done 2026-12-22 (draft, `reports/2026-12-22_p147-real-star-losses/`):** one own ranker per flux saved in `runs/own_ranker_v0/{sap,pdcsap}` (main checkout; rebuild with `tools/own_ranker/train.py`, ~80 s). Right / wrong on the 130: SAP 61 / 18, PDCSAP 63 / 20; on the 195: 95 / 21, 82 / 17.
- **Decided (Rae, 2026-12-22): we leave the pre-computed SMARTS light curves behind.** They have too many known problems, even though the ranker trained on them scores slightly better today. Our own training light curves (our spot signals in real quiet TESS stars) are the starting point, with their flaws, and we improve from there. The SMARTS-trained ranker is a comparison, **not a bar our own ranker has to clear**.
- **Where we start** (same decline-limit rule, 1,493 quiet stars, right / wrong, half and double count as wrong). Own ranker, PDCSAP with weakened signals: 64 / 19 on the 130 real rotators, 82 / 18 on the 195 Kepler rotators.
  Own ranker, SAP: 58 / 18 on the 130. For comparison, the SMARTS-trained ranker at its own limit: PDCSAP 64 / 15 and 80 / 19, SAP 44 / 9 and 82 / 11.
- **Suggested order (coordinator's suggestion, not decided):**
  1. Train and save one own ranker from the existing tables (`runs/p139b_*`, `runs/p139c_pdcsap`; about 20 min per flux to rebuild) as the working model and reference. Fix its decline limit by a rule written down first.
  2. Find out where it loses, and why: the fake signals are easier or different from real ones (on fake signals it beats the SMARTS-trained ranker, on real stars it does not). Compare spot model, amplitudes, periods and evolution with the real rotators.
  3. Then change one thing at a time: signal realism, EBs and pulsators (P142), eclipse features (P137), the half-period trap in PDCSAP, number of stars. SAP improved with more stars (300 to 1,493); PDCSAP did not, so a bigger set comes after realism.
  4. **Get fresh real rotators for judging.** The 130 have been used for four comparisons and the 195 Kepler stars for two; the weakening was measured on the latter. The locked 30% stays locked.
- **Judge** each version against our previous own version, with the SMARTS-trained ranker shown for reference only.
- **Open for Rae:** SAP or PDCSAP as the main light curve (one-flux and possible-half periods get flags, P144); when to build the full set (about 2,800 stars).
- **From the design, still valid:** About 2,860 quiet stars and 8,900 signals; 250 to 2,000 training stars, and 1, 2 or 4 signals per star, 3 seeds each. About 20 min of computing per flux after 1-1.5 h of reading. Rae's local run.

### P142. Real EBs and pulsators for the SPOC training set (from P99's SPOC design, 2026-12-22; after P141, needs Rae's OK for about 2 GB)
- **Rae (2026-12-22): draft the list now;** in progress in a session. The download waits for Rae to approve the exact list.
- About 300 EBs and 200 pulsators with periods checked against a second source, labelled by P103's rules. Exclude all of `p135_periodic_vars.csv`, P103's test stars and the validation set.
- **List drafted and all 606 stars downloaded (Rae's OK, 2026-12-22), files checked, `data/p142/lc`; next P171:** `datasets/proposed/p142_training_vars.csv`, `reports/2026-12-22_p142-variables-list/`.

### P144. Report a TESS period only when SAP and PDCSAP agree (from P139's last tests, 2026-12-22; idea, needs Rae's OK)
- **Measured on fresh stars 2026-12-22 (with P151, draft).** Right, of 570 stars: both agree 172 of 196, SAP only 43 of 69, PDCSAP only 19 of 26, disagree 13 of 19. Half periods are rare with our own ranker (4 of 241), so instead: "may be off by a factor of 2" for PDCSAP periods of 7 d or longer that SAP does not confirm (9 of 15 right, 5 double). Flags are for Rae to choose.
- Seen after the fact, so it needs fresh stars. SMARTS-trained ranker at its own limit, PDCSAP alone against both within 10%, right / wrong: 195 Kepler rotators 80 / 19 to 65 / 6; 130 real rotators 64 / 15 to 43 / 6.
  At the quiet-star limit, 21 of 1,493 quiet stars get a period in PDCSAP and none in both. Costs a fifth to a third of the right periods. It targets slow rotators that PDCSAP reports at half their period.
- Repeat with our own rankers (P141), one per flux, on rotators not used before.
- **Rae (2026-12-22): flag rather than withhold.** Flag PDCSAP periods near or above 10 d as possible half periods, and report periods found in only one of SAP and PDCSAP, with a flag. This replaces "report only when both agree"; the test on fresh rotators now measures how reliable each flag group is.
- **First look (coordinator, 2026-12-22; 195 Kepler rotators, SMARTS-trained ranker at its own limit, right / wrong, from `reports/2026-12-22_p139-last-tests/data/test1/per_star.csv.gz`; these stars suggested the idea, so not a test):**
  by reported PDCSAP period: below 8 d 59 / 8, **8-10 d 14 / 11 (6 of them half periods)**, above 10 d 7 / 0. By agreement: both agree 65 / 6, PDCSAP only 14 / 11, SAP only 16 / 3. So the half-period flag should start at about 8 d, not 10 d (threshold not decided), and SAP-only periods look worth reporting.

### P146. Scope light curves from the Roman commissioning data (Rae, 2026-12-22; ON HOLD)
- **On hold (Rae, 2026-12-22):** the M13 and LMC data will probably not resemble Season 1 closely. They may help us get used to the file formats, but **no ranker or training set is built on them.** If picked up again, the scope is file formats only. The notes below are kept for that.
- **Why:** first real Roman noise, crowding and file formats, ahead of rebuilding the Roman training set on real data (P145). Source: [commissioning datasets](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets) and its high-cadence time-series page, read 2026-12-22. Level 1 and 2 images are in MAST; the pages list source catalogs per visit but **no light curves**, so we would extract them.
- **Candidates:**
  - **LMC, dataset M (look here first):** F146, 66 s exposures about every 2 min; 6.9 h on Nov 17 and **21.2 h on Nov 29-30** (579 exposures, after the detector dryout); guided and in final focus; small dithers.
  - **M13, dataset L:** 19 h on Oct 2 (before final focus, 0.1 Hz pointing oscillation up to 15 mas) and 19.4 h on Nov 4-5 (degraded focus while the telescope structure was heated). Several filters.
  - **Bulge survey fields, dataset J:** the right fields, but only 2.3 h (unguided) and 8.4 h, before any focus adjustment.
- **Limit:** the longest run is under a day. Good for short-term noise, crowded-field photometry and variables of a few hours; it **cannot** show rotation at days to weeks, or noise on those timescales, which is what limits our ranker.
- **Do (scoping only):** data volume from the visit lists and MAST, per detector; where to work (Roman Research Nexus, P111, or one detector locally); photometry tools that exist for WFI; official caveats and known issues; how measured scatter could be compared with our simulated noise against magnitude; known variables in the fields as a check. Recommend one small pilot with size and time.
- **Rules:** no downloads and no account or Nexus set-up without Rae. Output: a report, and new facts in `docs/ROMAN_REFERENCE.md`.

### P147. Better results on real TESS stars: find where they are lost, then try a wide range of fixes (Rae, 2026-12-22; first step of P141's improvement work)
- **Step 1 done 2026-12-22 (draft, `reports/2026-12-22_p147-real-star-losses/`).** Of 325 known rotators, 176 are right in at least one flux; of the other 149, 83 are too slow for the search range, 40 ranked too low or declined, 19 not visible, 7 never proposed or lost in the comb fit. Trials proposed as P151-P153, fresh test stars as P154; Rae picks the order.
- **Rae (2026-12-22):** the ranker probably does better on fake signals because they are artificially easier; that is no reason for discouragement. Keep looking for ways to do better on **real stars**. Wide-ranging ideas are welcome: "we're not locked into the way the pipeline is currently built".
- **Rae's directions:** (a) pre-treat the light curves differently; (b) new ranker features that separate the difficult cases; (c) change how candidates are selected; (d) "circle back" steps after the first ranking (for example re-test P, P/2 and 2P of the top answer in SAP, or on a different detrending).
- **Step 1, diagnosis (no new method):** for each real rotator we miss, find the stage: period absent from the light curve, never proposed, rejected by the comb checks, ranked too low, or declined. Compare with the fake signals. The size of each group says which of (a)-(d) can gain most. Related: P66, P67, P137, P128, P144.
- **Step 2:** small trials of the best two or three ideas, one at a time.
- **Test stars first:** the 130 real rotators and 195 Kepler rotators are nearly used up. Use them for diagnosis, and propose a fresh development set of real rotators and a separate judging set before any method is tuned. The locked 30% stays locked.

### P151. One ranking from SAP and PDCSAP together (from P147 step 1, 2026-12-22; recommended first trial, needs Rae's OK)
- **Done 2026-12-22 (draft, `reports/2026-12-22_p151-two-flux-ranker/`).** 285 judging stars, right / wrong: SAP 103 / 26, PDCSAP 101 / 23, simple rule 115 / 25, new ranker 118 / 24. The ranker beats both fluxes but not clearly the simple rule, which is recommended. **Open for Rae:** adopt it, and which flags.
- Pool the candidates of both fluxes, measure each in both, add the strengths, their ratio and whether both propose it; train on the existing fake stars (P139 tables). No download. Ceiling on the 325: +31 right over PDCSAP alone, +20 over SAP.
- Own rankers, same period in both: 125 of 143 right, and 1 of 1,493 quiet stars. SAP only 26 of 36, PDCSAP only 10 of 23. Extends P144. Judge on P154's stars.

### P152. Features for signals that change (from P147 step 1, 2026-12-22; with or after P151)
- Strength of the period against quiet stars of the same brightness (`tools/own_ranker/visible.py`), share of sectors that show it, agreement between single sectors. Aims at the 24 declined and 31 badly ranked PDCSAP stars; most of the declined ones are clear, evolving waves at 5-16 d.
- Same task or separate: add second signals to the fake stars (only after the study of real two-signal stars, P174; Rae, 2026-12-22), and SAP hosts with typical noise (matched fakes have ~2.4 times the other variation of real rotators in SAP).

### P153. A separate, flagged search for slow rotators, and for a second signal (from P147 step 1, 2026-12-22; after P151)
- Beyond half the ACF reach: fit all sectors at once with a free level per sector, ask for 3 or more observed rotations, compare with quiet stars at the same period. 83 of 325 rotators are beyond the present limit; 22 are clearly visible, 15 of those with 3 or more rotations. Risks: drifts at 13.7 and 27 d, halved periods.
- After a confident period below about 1 d, remove it and look again; report both (11 slow rotators have such an answer).

### P155. False short periods on slow Roman rotators (from P145, 2026-12-22)
- **Not needed for now (2026-12-22):** the Roman ranker gives none (81 before). Still 0 on the test stars with less ideal noise (P158).
- 84 of 100 false periods in the full Roman scorecard are below 0.35 d, 81 of them on stars slower than 1 d. The comb locks onto point-to-point noise that a slow signal lifts to high ACF values.
- Suggested order: first see whether a Roman ranker removes them, with slow and beyond-reach stars in its training set. If not, test a check of the short-lag ACF after removing the slow trend. `romrot_v2a` has no star below 0.1 d, so a cut
  there needs fast rotators and pulsators added.

- **Result (2026-12-22, draft):** the Roman ranker reports none (81 before, 0 now, of 6,273 light curves) and keeps the true fast rotators, so a separate check is not needed for white noise. Look again with less ideal noise (P158). The hand-set checks still have the problem.

### P157. Refine long periods from the Lomb-Scargle search on one Roman season (from P145, 2026-12-22)
- The search steps by one cycle per season (`samples_per_peak=1`), so its longest interior peak is always 71 d / 3 = 23.665 d. The Roman ranker reports that exact value 46 times, 11 of them bad; 35 were never refined because the comb fit failed.
- Test: a finer step at periods above about a tenth of the season, or a refit of the peak, on validation stars first. A change to a default needs the TESS sets too (two-set rule).
- **Result (2026-12-22, draft, `reports/2026-12-22_p161-p157-roman-outliers-long-periods/`):** the first ACF peak lies beyond 26.0 d, so the second tooth falls past the ACF's end and the fit fails. A finer search with refined peaks (`long_mode="fine+refine"`, off by default) removes 23.665 d. On new test stars it gives
  152 to 167 right at 10-24.8 d, but hardly any more within 10% of the equatorial period, and one value near 30 d still repeats for 5 stars. Suggested: leave off, see P167.

### P160. Tell correlated noise from rotation in Roman light curves (from P158, 2026-12-22; ON HOLD until real Roman data)
- **On hold (Rae, 2026-12-22):** real correlated noise will probably not look like our simulated version, so this would have to be redone. Until then, treat Roman periods of about 1.5-10 d as less certain, especially for weak signals.
- **When real light curves arrive:** (1) measure how strong the correlated noise is in quiet stars, and on what timescales; (2) check how much of it neighbouring stars share; (3) rebuild the ranker on that noise, and only then decide whether it needs a special test.
- The one noise type that breaks the Roman ranker, even after retraining. False periods sit at 1.5-10 d, about 11 times the noise's memory, some with confidence above 0.95.
- Ideas, on training and validation stars only: compare each candidate's ACF peaks or power with what a damped random walk fitted to the same light curve would give by chance; repeatability between the two halves of a season, or between seasons.
- With real data: measure the correlated noise from quiet stars, and use neighbours to remove what they share.

### P161. Remove outliers before the period search on Roman light curves (from P158, 2026-12-22)
- With 0.5% / 2% of points as outliers the right period is among the candidates for 84% / 76% of visible stars, against 89%. Nothing clips them today. Test a running-median clip on validation stars; it must not cut eclipses or flares that matter. A change to a default needs the TESS sets too.
- **Result (2026-12-22, draft, `reports/2026-12-22_p161-p157-roman-outliers-long-periods/`):** a neighbour rule (`clip_outliers(method="neighbours")`, `near5`; off by default) gives 35.6% to 38.5% right on new test stars with all five noise types, and spares fast signals, which running medians damage. Bad answers go from 69 to 82,
  one more than the plan allowed. **Waits for Rae:** use it in the Roman scripts? Suggested yes.

### P162. A false period shared by many Roman stars (from P158, 2026-12-22)
- Not covered by P158: a pattern repeating with the dither or calibration schedule would give many stars the same period. Add it as a noise source, and check whether a count of equal periods across a field catches it.

### P174. Real TESS stars with two periodic signals: what causes them? (Rae, 2026-12-22; before adding second signals to the training stars)
- **Rae:** likes the idea of second signals in the training stars in theory, but first wants real cases examined: how many are inherent to one star and how many are contamination from a neighbour, and what these stars have in common. Builds on D8 and D9.
- **Order (Rae, 2026-12-22, from a side chat): literature search first, and Rae sees its results before any injections,** so that we don't study an experiment that is nothing like the real world.
- **Stage 1, literature only, then stop and report:** how common multi-period stars are in Kepler, K2 and TESS studies (sample, star types, amplitude limit, definition of a second signal); causes and their shares, and how they were told apart; published period and strength ratios; what transfers to TESS-SPOC light curves; a proposed definition, sample sizes and a plan for stage 2.
- **Gate: no injections or fake light curves of any kind until Rae has seen stage 1 and says to go on.** This includes fakes used only to test the detection.
- **Stage 2, after Rae's go-ahead** (coordinator's suggestion: real light curves before any fakes; fakes based on the literature and those real cases; explain large differences from published rates): measure how common second signals are in known rotators and in ordinary stars, and sort the causes: pulsation or eclipses, unresolved companion, neighbour, unknown. Pixel check on 30-50 random cases.
- Then propose realistic rates, period ratios and strength ratios for the training set, if worth adding. Nothing is added before Rae decides.

### P164. Periods below 1 d on slow rotators: what are they? (from P151, 2026-12-22)
- 22 of the 30 periods that are wrong in both SAP and PDCSAP are below 1 d, with waves of 0.01-0.07% that repeat in both light curves. On Kepler stars, 0 of 16 agreed periods below 1 d are right; on cluster stars 28 of 31.
- Sort them into pulsation, close companion and neighbour's light: temperature and brightness, number of frequencies, pixel position of the signal, neighbours within the aperture. Then a flag, and a second look for the longer period (P153).

### P165. False periods of the simple rule and the two-flux ranker on quiet stars never used in training (from P151, 2026-12-22)
- The tune and judge sides of the P139 sky split are on Data_Vault. Build their SAP and PDCSAP tables and score once with the frozen limits (`tools/own_ranker/two_flux_frozen.json`). Expected: about 1.5% get a period.
- **Done 2026-12-22 (in the P151 report, draft).** 770 stars, 11 expected: simple rule 9, two-flux ranker 15, SAP 6, PDCSAP 10; all within the 95% ranges. "Both agree" flag: 0 of 770. These stars have now been seen once for this.

### P166. Let the two-flux ranker see how signals change (from P151, 2026-12-22; joins P152)
- The two-flux ranker declines clear, evolving SAP waves at 8-14 d that the simple rule reports. Add the P152 measures (share of sectors that show the period, strength against quiet stars of the same brightness) in both fluxes. Its lead over the simple rule (+4, range -8 to 15) needs more test stars or a larger gain to be proven.

### P170. Near-equal eclipses that are not half an orbit apart (from P142, 2026-12-22)
- In the P135 test sample, 13 of 45 "near-equal" systems have catalogue eclipses more than 0.02 of an orbit away from the half-way point (11 of them more than 0.05), so the light curve does not repeat at P_orb/2, yet that is
  their label. Decide the label (suggested: P_orb), add an eclipse-phase column, and recount P135's near-equal results. P135 is a test set, so a change needs Rae's OK.

### P171. Check the P142 labels in the light curves themselves (from P142, 2026-12-22; after the download)
- **Done 2026-12-22, draft** (in the P142 report): 565 of 606 labels confirmed, 19 swaps proposed, 21 red giants on hold. Waiting for Rae on swaps and red giants.
- The list is checked against catalogues only. Once the files are in: fold SAP and PDCSAP on the label, half and double; confirm the signal is visible, that near-equal and contact systems repeat at P_orb/2, and that the first
  pulsation period is still the strongest. Replace failures with spares in `spare_order`. This also shows which weak signals are in the data at all.

### P172. Make the eclipse check cleaner and use it when quiet stars are added (from P138, 2026-12-22)
- 59 of its 84 false flags are folds of ramps at the ends of data stretches. Leave folded dips within about 0.5 d of a stretch end out of the count, and mark dips where the background jumps (asteroids). Set and test it on new quiet stars, since these have been looked at.
- Then run it on every star added to the pool, next to the old screen.

### P173. Shallow repeating dips in many-sector quiet stars (from P138, 2026-12-22; low priority)
- The check folds at most three sectors at a time, so dips of 0.1-0.3% are found only about half the time. Folding all sectors of a star together would go deeper, but costs more. Worth it only if such dips are shown to matter for the ranker.

### P167. Smooth the last step of the long-period search (from P157, 2026-12-22)
- With `long_mode="fine+refine"` periods still sit on a grid 0.25 d wide at 30 d, so 5 of 3,000 stars share a value. Fit a parabola through the peak instead. Check on validation stars; judging needs new test stars. Decide first whether periods that match only a star's own spread are worth the effort.

### P168. Outlier removal on TESS light curves (from P161, 2026-12-22)
- Before any default change: repeat the simple-signal test at the TESS cadence (eclipses and flares up to about 2 h are at risk at 30 min), then four scorecards on the two dev_medium sets, and a check of the TESS ranker, whose features would shift.

### P169. A stricter limit for a retrained Roman ranker (from P161 and P157, 2026-12-22)
- Retrained with both fixes, the ranker orders its answers better (2,551 against 2,503 right at 69 bad answers) but its limit is too loose, above all under correlated noise (105 bad against 70 on validation stars). Set the limit on several noise types at once, then judge on new stars. Wait for P160's real noise if possible.
