# Project Context: SpinSpotter Redevelopment

**Purpose of this document**: bring a new chat in this project up to speed
quickly. It covers (1) what the code does and how it's organized, (2) the
reasoning behind key design decisions, and (3) open problems and next
steps. It is a **living document** — see "How to maintain this document"
at the end. If you are a new chat picking this up: read this whole file
before doing anything else, then check `FEATURE_DOCUMENTATION.txt` (for
the ML feature set) or the code's own docstrings for implementation-level
detail this file deliberately doesn't duplicate.

Companion document: `METHODOLOGY_NOTES.md` is the human-facing (Rae's)
notes-to-self for an eventual paper methods section. It covers the same
algorithm from a scientific-writeup angle rather than a
software-engineering angle. Worth reading if you need to understand the
*scientific* motivation for a design choice in more depth than this file
gives.

---

## 1. What this project is

Rae is rewriting **SpinSpotter** (Holcomb et al. 2022) from scratch. The
original tool measures stellar rotation periods by fitting a single
parabola to a pre-selected cutout of the light curve's autocorrelation
function (ACF), centered on an initial period guess. That approach fails
when the initial guess is bad (period unknown a priori, or the star's
true period is far from any reasonable guess) or when the light curve's
structure is complex (multiple periodicities, weak/noisy signal, gaps).

The rewrite's core idea: instead of needing a good initial guess to fit
*one* parabola, generate a broad pool of *candidate* periods from several
independent, cheap methods, then fit a **joint comb of evenly-spaced
parabolae** (one per expected ACF peak) to *every* candidate, and let the
fit quality itself arbitrate which candidate is right. No single
candidate-generation method needs to be reliable on its own — it only
needs to not leave the right answer off the list.

The eventual goal is to run this pipeline across ~1,000,000 simulated
SMARTS light curves (real TESS backgrounds + injected synthetic spot
signals, known true periods) to generate training data for a gradient-
boosted ranking model that picks the best candidate period more robustly
than the current hand-tuned reliability gates.

**Broader goals (Rae, 2026-11-09).** SpinSpotter v2 must work on **TESS and the Roman GBTDS** (Kepler bonus light
curves and ground-based surveys are a wishlist), stay efficient at ~millions of light curves, flag non-rotating
periodic variables and eclipsing binaries, and be well documented with a low start-up cost for beginners.
**Deadline: deployable by the end of Roman GBTDS Season 1**, for a quick Season 1 rotators paper. SMARTS is the
first training set, not the only one: it has no non-rotators or false positives, and over-tuning to it is a standing
risk. The agreed roadmap and sequence are at the top of `docs/TASKS.md`.

**Two end products, and a layered design (Rae, 2026-12-15).** Rae's TESS and Roman catalogs, and an open-source tool anyone can run on their own
light curves from any mission with adequate cadence and coverage. Agreed direction: a layered tool (core with no training; a general ranker with no
population period prior; optional mission packs; an injection / calibration kit; an out-of-range warning; hand arbitration as fallback). Architecture:
`docs/TASKS_DISCUSSIONS.md` D6; user-facing plan: `docs/PUBLIC_PACKAGE_PLAN.md`.

---

## 2. Code map

All files live in a single flat package (`claude_files/` in the
`rae-holcomb/ss_redevelopment` GitHub repo).

| File | Role |
|---|---|
| `acf_utils.py` | Gap-aware ACF via masked-FFT autocorrelation. Handles NaN-filled cadences without interpolating or discarding data. |
| `guesses.py` | **Stage 1**: candidate-period generation. Every `guess_*` function. Never touches fitting or computes a phase. |
| `comb_fit.py` | **Stage 2**: joint comb-of-parabolae fitting and multi-candidate arbitration. `fit_rotation_period` is the main entry point. Imports `InitialGuess` from `guesses.py`. |
| `preprocessing.py` | Raw SMARTS FITS → pipeline-ready `(time, flux)`. Re-detects the original per-orbit gaps (SMARTS ships gap-*interpolated*), lets you drop bad orbits and/or degrade to a sparser TESS-like sector pattern, regrids to even cadence. `load_smarts_fits()` is the one-call entry point. |
| `tess_lc.py` | Real-TESS loader (P27): per-sector TESS-SPOC / QLP FITS → `PreprocessedLightCurve` (zero-centred relative flux, 30-min grid with NaN slots). `load_tess_star(paths, flux_column="SAP_FLUX"\|"PDCSAP_FLUX", quality=...)`; refuses short-window-detrended columns (`KSPSAP_FLUX`, TGLC `cal_*`). `keep_levels=True` (P112) uses one constant per star, so real level changes between sectors survive: TESS-SPOC only (SAP is aperture-corrected with CROWDSAP/FLFRCSAP); QLP and TARS files are refused because they no longer carry the level. |
| `pixel_injection.py` | Known signals into TESS cutouts before extraction (P126): `inject` / `with_injection`, signals (`Sinusoid`, `EvolvingSpots`, `Tabulated`), star images, injection records, FITS copies, `survival` (how much is left). Pipelines sit behind `Extractor`; adapters and usage in `tools/injection/`. |
| `plotting.py` | Diagnostic plots mirroring every pipeline stage. |
| `alias_metrics.py` | Shared ACF-window / phase-fold alias metrics (T9 features; moved out of `ml_features.py` in T18 so `comb_fit` can use them without a circular import). `half_lag_contrast_terms` drives the half-lag consistency gate. |
| `ml_features.py` | Flattens a fitted `EnsembleResult` into a ~120-column-per-candidate feature table for ranking-model training. `extract_candidate_features()` is the entry point. Includes coverage-context features (T16e, Section H of FEATURE_DOCUMENTATION) computed from the light curve's own finite-flux sampling. |
| `FEATURE_DOCUMENTATION.txt` | The definitive reference for every ML feature: name, definition, rationale, literature references, pipeline stage. Read this instead of re-deriving feature meanings from code. |
| `ranking_model.py` | **Ranker v0** (T11): XGBoost learning-to-rank (`rank:ndcg`) over the T10 feature tables, one query per star, noise-TIC-grouped CV, and a decline threshold calibrated on out-of-fold training predictions. Trained by `tools/train_ranker.py`. |
| `evaluation.py` | **Scoring convention, single source of truth.** `REL_TOL=0.10`; `classify_period` → correct / half (P/2) / double (2P) / wrong / none; `best_outcome` for ranked candidate lists; `PERIOD_BIN_LABELS`. |
| `determinism.py` | Process setup for bit-reproducible runs (T14): `pin_blas_threads()` (call before importing numpy), `init_worker()` (ProcessPoolExecutor initializer), `blas_backend()`, `default_n_workers()` (one per physical P-core). Requires the OpenBLAS env `ss_openblas` (`environment.yml`); Accelerate is not reproducible. |
| `synthetic.py` | Synthetic spotted-star light curves (evolving spots, differential rotation, inclination, red noise, TESS-like orbit gaps and ramps) with known period, in the same format `load_smarts_fits` returns. `make_suite(n, seed)` is the benchmark population. `sectors=[...]` keeps only those sectors of the year, with `load_smarts_fits(sectors=...)` conventions (T16a). |
| `coverage.py` | Sector-coverage patterns (T16a): pattern parsing, coverage classes (`single`, `consecutive-/gapped-2`, `consecutive-/gapped-3-5`, `consecutive-/gapped-6-12`, `full`), real-star libraries per TESS year 1–7 plus a pooled default (`datasets/coverage/*_patterns.csv`, built by `tools/build_coverage_library.py`; `fit_to_year` maps 14–16-sector cycles into 13), `sample_patterns` for the scorecard's `--coverage`, and `coverage_descriptors` (baseline, longest contiguous span, largest gap, duty cycle), whose label-free time-sampling part is `sampling_descriptors` / `contiguous_segments` (shared with T16e's ML coverage features). |
| `example_messy_data.py`, `example_from_fits.py` | Worked examples: the pipeline on a gappy, noisy light curve, and end to end from a raw SMARTS FITS file (load → ACF → candidates → comb fit → ML features → plots). (`example_usage.py`, a synthetic-only demo, no longer exists; its last copies were in `claude_files/old/`, deleted 2026-11-11.) |

### `guesses.py` in more detail

Seven candidate-generation methods. Three run by default via
`gather_initial_guesses(..., methods=(...))`; four are opt-in only
(never run unless explicitly requested):

- **Always on**: `guess_pairwise_histogram` (ACF peak-spacing histogram,
  ranked by pairwise-support count), `guess_lombscargle` (light curve's
  own LS periodogram), `guess_acf_fft` (FFT of the ACF).
- **Opt-in**: `guess_wavelet` (Global Wavelet Power Spectrum, iterative
  Gaussian peak extraction — needs gap-free flux, more expensive),
  `guess_lombscargle_short` / `guess_acf_fft_short` (same methods,
  restricted to a short-period search band, added to address <10-day
  period underperformance), `guess_acf_fft_highpass` (high-pass filters
  the flux at several smoothing-window scales before computing the ACF,
  to expose short-period signal a longer-timescale trend would otherwise
  dominate).

Every `guess_*` function returns `list[InitialGuess]` (candidate period,
originating method, rank/strength within that method's own ranking, and a
method-specific `info` dict carrying the raw spectrum/histogram for later
inspection or feature extraction) and **never computes a phase (`t0`) or
does any curve fitting** — that's entirely Stage 2's job.

**Peak ranking (T5, 2026-11-11):** `guess_lombscargle` and `guess_acf_fft` (and the
`*_short`/`_highpass` wrappers) no longer keep the top-N peaks by raw power. They keep
half by raw power and half by power over the local continuum (median peak power
within ±0.5 dex; `guesses._select_peaks`, `rank_by="hybrid"`); `rank_by="power"` is the
old behaviour. On full-year baselines raw-power ranking let red-noise peaks crowd every
sub-day period out of the top 10. `rank` is therefore position in this list, not
power order; `strength` is still the peak's power.

### `comb_fit.py` in more detail

`fit_rotation_period(acf_lags, acf, initial_guesses)` is where the real
evaluation happens:

1. Sanity-filter and deduplicate candidates (tracking which raw guesses
   got merged into which survivor — see decision log below).
2. For each surviving candidate, seed a phase via a coarse grid search
   (`_grid_search_t0`), then run the actual joint least-squares fit
   (`_fit_single_candidate`): a shared `P`/`t0` with every window's
   parabola center algebraically tied to them via `lmfit` expressions,
   robust loss (`soft_l1`), iterative RANSAC-style rejection of
   badly-fitting windows.
3. Apply the reliability gates to every successfully-fit candidate:
   enough peaks survived (`n_peaks_used`, adaptive for few-peak long
   periods), fitted heights are genuinely positive bumps
   (`frac_positive_heights`), peaks are tall enough relative to noise
   (`min_mean_height_snr`), vertices inside their windows; plus (T18,
   2026-10-14) the half-lag consistency gate (every ACF h(kP) - h((k-1/2)P)
   term > 0, or mean >= 0.1) and, for few-peak candidates, raw ACF height
   at P >= 0.4. Then the factor-of-2 guard (half-tooth ratio < 0.7).
4. Among candidates passing all three gates, pick the lowest reduced
   chi-squared. **If nothing passes, return `success=False` with an
   explanation rather than a forced answer** — see decision log.

`assess_rotation_candidate` optionally adds two more diagnostics if given
`time`/`flux`/`acf_lags`: `phase_dispersion_stat` (Stellingwerf 1978 PDM,
evaluated on the light curve directly rather than the ACF — genuinely
different failure mode, not fooled by the half-period alias case that
fools redchi) and `acf_peak_prominence_diagnostics`
(G_ACF/H_ACF-style raw-ACF peak prominence, ROOSTER-inspired).

Outside `claude_files/` (see `docs/AGENT_WORKFLOW.md`): `tests/` (pytest), `benchmarks/`
(`scorecard.py`, the standard benchmark and the batch runner for any manifest; `check_goals.py`, `goals.json`,
`baselines/`), `reports/` (one folder per task), `tools/` (`build_feature_tables.py` for ranker tables,
`train_ranker.py`, `headline_card.py` (P28 fixed-definition headline card), dataset/side-table builders, `audit/` for data-audit scripts, `new_report.py`, `run_notebook.py`),
`.claude/agents/` (agent roles), `.claude/skills/write-report/`, `docs/TASKS.md` (roadmap + active tasks; `TASKS_PROPOSED.md`, `TASKS_DISCUSSIONS.md`, `TASKS_DONE.md` beside it),
`docs/TASKS_DONE.md` (finished tasks), `docs/CHANGELOG_ARCHIVE.md` (changelog before 2026-10-22).
The old per-method batch runners (`batch_test_guesses.py`, `batch_test_acf_fft_highpass.py`,
`run_debug_baseline*.py`) were retired 2026-11-11 (P30): the scorecard's `per_method.csv` gives per-method Stage-1
recall and ranks, and its `per_star.csv` the full-pipeline answer.

---

## 3. Key design decisions and why (chronological, high level)

This section is deliberately terse — it's a map of *what was decided*,
not a full justification. Search this project's conversation history for
the full reasoning behind any entry if you need it.

- **Two-stage split (candidate generation vs. fitting/arbitration)**,
  rather than each method self-validating: earlier versions had each
  `guess_*` function cross-check its own candidates against the ACF via a
  cheap "comb score." That score was gameable (a candidate with very few
  "teeth" in range could win on weak evidence) and made each function
  harder to reason about independently. Splitting "propose" from
  "evaluate properly" fixed both problems.
- **Honest failure over a forced answer**: `fit_rotation_period` can
  return `success=False`. A best-available answer that didn't clear basic
  plausibility checks is often worse than no answer, especially since
  this pipeline is meant to feed automated, unsupervised large-scale
  processing where a silently-wrong period is far more costly than a
  flagged non-detection.
- **`frac_positive_heights` gate**: added after discovering a comb could
  achieve deceptively low reduced chi-squared by fitting parabolae to the
  ACF's smooth near-zero-lag decay envelope rather than genuine periodic
  peaks — technically a great fit, not a real signal.
- **Gap-aware ACF via masked-FFT autocorrelation** (`acf_utils.py`)
  instead of interpolating gaps or restricting to one contiguous segment:
  interpolating a multi-week TESS downlink gap injects a fabricated
  trend; restricting to one segment is often shorter than a single
  rotation period for realistically gappy data. The masked approach
  (zero out gaps, separately autocorrelate the validity mask to get a
  correct per-lag pair count, divide) handles this correctly in
  O(N log N) with no interpolation artifact.
- **Adaptive ACF-peak-finding prominence** (5x the standard deviation of
  the ACF's second difference) rather than a fixed threshold: a fixed
  value doesn't generalize across targets with very different noise
  scales — it let ~7000 spurious noise wiggles through on one real TESS
  light curve while being simultaneously too strict for a noisier SMARTS
  target.
- **`guess_pairwise_histogram` ranks by raw pairwise-support count**
  (not a cross-validated "comb score"): with m found peaks, the true
  fundamental spacing is supported by up to (m-1) pairs, a harmonic 2P by
  only (m-2), etc. — support count strictly decreases with multiple, so
  this is inherently resistant to harmonic ambiguity without needing any
  extra cross-checking, and is simple enough to explain and debug (this
  replaced an earlier, more complex "coverage fraction" scheme that had
  its own bugs and was hard to reason about).
- **Cross-candidate/cross-method agreement is one of the strongest
  informal signals found for "this is probably the real period"** across
  every real-data test case in this project (SMARTS, TESS, FITS files)
  — the correct period was rarely any single method's #1 pick, but
  consistently had support from more than one method. This motivated
  `n_agreeing_candidates`/`n_agreeing_methods` and
  `n_duplicate_guesses`/`n_contributing_methods` as ML features (see
  `FEATURE_DOCUMENTATION.txt` Section E), and motivates favoring
  ensemble/cross-method approaches generally over single-method tuning.
- **Pre-fit deduplication in `fit_rotation_period` used to silently
  discard cross-method agreement**: candidates within `dedup_rel_tol`
  were merged before fitting with no record of what got merged. Fixed by
  having `CandidateResult` track `n_duplicate_guesses`/
  `contributing_methods` from the merge step itself.
- **LombScargle default `samples_per_peak` lowered from 10 to 1**:
  candidate generation only needs a coarse estimate (the joint fit
  refines it), so a finely-oversampled frequency grid was pure wasted
  cost — ~5x speedup confirmed with no meaningful accuracy loss.
- **Zero-fill FFT vs. LombScargle for speed**: tested empirically (not
  just reasoned about) against real gappy data, including checking the
  gap pattern's own "spectral window" for coherent aliasing structure.
  Found low risk for the specific (irregular) SMARTS/TESS gap patterns
  tested, but flagged that a genuinely *regular*, periodic gap pattern
  (e.g. strict ground-based day/night cadence) is the real stress test
  and hasn't been tried — see open issues.
- **ML feature set deliberately over-generated** (~100 columns/candidate
  as of this writing), including intentional redundant families (e.g.
  rank + fractional-power + significance per spectral method): the plan
  is to prune based on real feature-importance analysis once training
  data exists, not to guess in advance which features matter.
- **Training-label circularity avoided by construction**: training labels
  come from SMARTS's known *injected* periods, not from periods measured
  on real TESS data by other pipelines — avoids training a model to
  reproduce potentially-biased existing measurements on the very data
  this pipeline is meant to analyze independently. (SMARTS light curves
  = real TESS backgrounds + injected synthetic signal, so noise/gap
  characteristics are realistic without the label itself being circular.)
- **`comb_fit.py`/`guesses.py` module split**: `comb_fit.py` had grown to
  2109 lines. Split along the Stage 1/Stage 2 boundary already implicit
  in the code's own design. One non-obvious call: `comb_score`,
  `default_comb_weight`, `_grid_search_t0`, `_teeth_count` were
  positioned with the guess-side code but are actually only ever called
  by `fit_rotation_period` (phase-seeding/sanity-filtering right before a
  fit) — moved to `comb_fit.py` to match actual usage, not just their old
  physical location in the file.
- **Multi-mission layering and no population prior in the ranker (Rae, 2026-12-15)**: "mission" splits into sampling (known from the
  timestamps: unitless features), systematics (partly known: a per-mission list of systematic periods, P92) and the population period prior
  (differs between surveys: kept out of the general ranker by log-flat training weights, P91; a survey prior, if wanted, is a later explicit step).
  **Batch is built on single**: a star's answer never depends on the rest of the batch, so one-target users get the same answer as a catalog run (P93).
  Scientific reasoning in `METHODOLOGY_NOTES.md` s7; layers in `TASKS_DISCUSSIONS.md` D6.

---

## 4. Open issues and to-do items

Roughly in priority order as of this writing — re-prioritize freely.

1. **Short-period (<10 day) recovery is still weak.** On an 8-file hard
   test batch, all methods hit 0/8 at strict 3% tolerance even after
   adding the short-period-focused methods; at a looser, more
   operationally realistic 15% tolerance (matching the joint fit's own
   ±30% refinement window), `guess_acf_fft_highpass` reaches 5/8 — best
   of six methods tested, but not solved. One file in that batch
   (~5.6 points/cycle) appears to be a fundamental Nyquist/cadence
   resolution wall, not fixable by search strategy at all.
   **Update (T5, 2026-11-11):** on dev_medium the full-year <1 d Stage-1 deficit was
   top-10 crowding by red-noise peaks, now fixed (union recall 0.44 → 0.70). The
   remaining bottleneck is arbitration: `half_lag_consistency` rejects the rescued
   candidates (P32), so the gain reaches answers via the ranker (P31).
2. **No corpus-scale (~1M-star) run yet, and none planned soon** *(refreshed 2026-11-11)*. Largest runs so far:
   dev_medium (1,000 stars) in both coverage modes, `train_3k` (3,000 stars) and 4,708 non-rotator negatives
   through `tools/build_feature_tables.py`, all run locally by Rae. The ranker's learning curve is flat from 1k to
   3k stars (`reports/2026-11-11_ranker-3k-learning-curve/`), so corpus-scale tables are parked until the
   candidate pool and features settle (midway review rec. 7). The real driver for scale is Roman deployment.
3. *(Resolved 2026-11-10 by T10/T11; see the changelog. Ranker v0 exists: `ranking_model.py`,
   `tools/train_ranker.py`. Its open part, the decline stage, is issue 12.)*
4. **Feature pruning** *(refreshed 2026-11-11)*. No longer blocked on data: ranker v0 (T11) gives a first
   importance ranking (alias features and the wavelet/LS spectra matter most; gate flags and the
   `acf_fft_highpass`/`pairwise_histogram` spectra least). A systematic pass (permutation importance on
   noise-TIC-grouped folds, within-family correlation first) hasn't been done; the deliberately redundant families
   stay until it is.
5. **Per-star cost at scale** *(refreshed 2026-11-11)*. About 1.16 s/star on the i5 at 10 workers (2026-10-13
   timing), i.e. hundreds of CPU-hours per million stars. Parallelism is settled: `ProcessPoolExecutor` with BLAS
   pinned to 1 thread per worker (`determinism.py`), as in the scorecard and the table builder. The efficiency pass
   (T12) is parked until the pool and features settle; ranker v0 says which methods and features are cheap to drop.
6. **Multi-sector support is incomplete.** `R_var` (in `ml_features.py`)
   accepts a `sectors` parameter for proper per-sector-then-combine
   treatment; the other star-level variability features (`flicker_std`,
   `flux_std`, skewness/kurtosis, `duty_cycle`, `von_neumann_eta`,
   `fliper_band_*`) don't yet, pending Rae adding multi-sector *input*
   handling to the main pipeline (currently light curves are passed in as
   a single already-sector-combined timeseries).
7. **Zero-fill-FFT-vs-LombScargle aliasing risk for regularly-gapped
   data** was flagged as untested — the empirical checks so far used
   real SMARTS/TESS gap patterns, which turned out to be irregular enough
   not to trigger the classic aliasing failure mode. A synthetic light
   curve with a strictly periodic gap pattern (e.g. rigid ground-based
   day/night cadence) would be the real stress test, and hasn't been run.
   **Scoped 2026-10-13 (Rae):** only the TESS ~13.7 d orbit-gap periodicity
   matters for now (task T8, low priority); revisit other cadences if the
   pipeline is applied to other missions (e.g. Roman).
8. *(Resolved 2026-10-13 by T4; kept as a placeholder so later issue
   numbers stay stable. See the changelog.)*
9. *(Resolved 2026-11-11 by P30: `batch_test_acf_fft_highpass.py` was deleted together with
   `batch_test_guesses.py`; see the changelog.)*
10. **Low-SNR stars get confident wrong answers instead of declines.** *(Largely addressed
   2026-10-14 by T18's half-lag consistency gate: synth200 wrong 0.060 -> 0 on seed 0, 0.090 -> 0.015 on
   held-out seed 1; red-noise FP 21/60 -> 0/60. The remaining few are noted in the T18 report.)* On the
   synthetic baseline, 7/200 stars with SNR 1–3 and P = 18–36 d got a
   ~0.2–0.5 d period that passed all reliability gates. The gates don't seem to
   account for noise-driven short-lag ACF structure. Task T6.
   **Much worse on patchy coverage (T16a, 2026-10-14):** on single-sector synthetic stars, 36/100 get
   a 0.13–0.42 d wrong answer, at every SNR (10 of the 36 have SNR > 5), and most often when P exceeds
   the longest contiguous span. Task T16b.
   **T16b (2026-10-21):** after T18 these are declines, and the gates are *not* the main cause of the short-coverage
   over-decline. Declined stars' "correct" candidates mostly have no half-lag ACF structure (noise-like), and only
   3-6/200 per short class are structured combs blocked by the few-peak height guard, height SNR or vertex. Gate
   relaxations that are free on synthetic data admit more confident wrong answers than successes on dev_medium (T20).
11. **Differential rotation vs the P_eq label: addressed in scoring
   (2026-10-13), still open for ML labels.** SMARTS `PERIOD` is equatorial,
   but spot-latitude periods can differ a lot (shear up to +/-1, latitudes to
   80 deg). Scoring now counts a period inside the active band's range as the
   `diffrot` success outcome. The ranker's training label still uses P_eq only
   (see T10 in TASKS.md). Detecting and measuring differential rotation itself
   is future feature F1.
12. **Arbitration loses correct candidates; now mostly a decline problem** *(refreshed 2026-11-11)*. History: on
   synth200, Stage 1 recall was 0.84–0.98 per bin but final correctness 0.63–0.84; T9 traced most of the loss to the
   gates, and T18 rescued the stars lost to ~0.2 d noise combs. On real SMARTS, ranker v0 orders candidates well
   (dev_medium full-year no-decline top-1 0.441 vs an oracle 0.764) but its single global decline threshold
   over-declines correct long-period answers. A perfect decline would add at most +0.106 of all stars full-year and
   +0.059 assigned (midway review, Fig. 1). Next step: ranker v1's star-level, period-aware decline model (P24).
   Hand-gate tuning (P1, P7, T16d) is paused.
13. **Bit-reproducibility holds within a machine, not across chips.** Verified on the Intel i5 (T14, T31), and on the M5 Pro
   by the determinism tests in `ss_arm64` (2026-12-21); between chips, floats differ in the last digits. Under
   `ss_openblas` on the i5, runs are bit-identical. The wavelet residue (P4) is fixed on the T31 branch. `guess_acf_fft`
   still uses the complex `np.abs` that flipped in T31 (P39). numpy's and scipy's macOS arm64 wheels use Accelerate,
   whose `ddot` was alignment-dependent here (on x86_64; not tested on arm64),
   so `ss_arm64` takes them from conda-forge with OpenBLAS (`environment_arm64.yml`).
14. **Long periods on short baselines: addressed 2026-10-13, edges remain.** The comb
   fit used to need >= 4 ACF peaks within B/3 (P <~ B/12), so most 1-2 sector TESS stars
   could never get a period above ~2-5 d. It now reaches P ~ 0.3 B (see changelog).
   Still open: (a) P = B/3 sits on the ACF coverage edge (min_valid_frac=0.3 -> ~0.67 B);
   (b) [addressed by T18's few-peak ACF-height guard: red-noise few-peak FPs 0 on all pb_scan sets] few-peak (`few_peaks=True`) answers had no extra noise guard, and red noise produced
   long few-peak false positives (1/60 eval, 3/30 dev seeds); (e) runtime +30-60%; (c) the factor-2 guard's 0.7 ratio
   threshold is hand-set; (d) `guess_acf_fft` misbehaves on long ACFs (hence two-view Stage 1).
15. **The comb's lag-0 tooth is an implicit noise filter (found 2026-10-13).** For short
   candidate periods, `_grid_search_t0` puts the n=0 tooth on the trivial lag-0 ACF peak. Removing
   it everywhere made 5 low-SNR synth200 stars return confident ~0.2-0.5 d answers. This
   is likely part of open issue 10's mechanism, and any T6 fix should account for it.
16. **SMARTS galaxy-noise reuse and corrupt galaxies (found 2026-10-15, T1).** Each noise galaxy is
   reused ~800 times; there is no galaxy ID, but `Simulation Number` < 800k vs >= 800k separates two
   disjoint galaxy pools, so train/holdout can be galaxy-disjoint (T2). Dev vs holdout separation
   needs per-file galaxy IDs (TASKS.md P15). ~12% of galaxies contain corrupt orbits (relative flux
   far from 1); `load_smarts_fits` drops nearly all of it, but raw-flux and WAVELET consumers don't.
17. **No non-rotators, and no detectability ceiling (2026-11-09).** Every SMARTS star is a rotator, so the
   false-positive rate on real non-rotators and variables is unmeasured (T27, then T29 for variable/EB flags). Also,
   dev_medium declines 65% of stars, and we can't yet tell how many are undetectable (T26).
18. **Single-mission so far (2026-11-09).** Everything is built and tuned on TESS/SMARTS. Roman (required) has no
   loader, data or scorecard yet (T28), and the core should become mission-agnostic (T30).

---

## 5. How to maintain this document

This file is meant to accumulate across chats in this project, not be
rewritten from scratch each time. When you (a chat in this project) make
a notable decision, resolve an open issue, or discover something future
chats should know:

- **Add a dated entry to the changelog below**, newest at the bottom.
  Keep entries terse (a few lines) — this is a pointer/index, not a full
  writeup. If the full reasoning matters, it belongs in code docstrings,
  `FEATURE_DOCUMENTATION.txt`, or `METHODOLOGY_NOTES.md`, and the
  changelog entry can just say so.
- **If an open issue from Section 4 gets resolved**, move it out of
  Section 4 and note the resolution in the changelog (don't just delete
  it silently — the history of "we tried X, it didn't work, here's why"
  is often as valuable as the eventual fix).
- **If a new open issue is discovered**, add it to Section 4.
- **Keep the changelog short enough to read at start-up.** When it grows past roughly 100 lines, move the
  oldest entries verbatim to `docs/CHANGELOG_ARCHIVE.md` and update the pointer at the top of the changelog.
- **If the code map (Section 2) or a design decision (Section 3)
  meaningfully changes**, update that section directly rather than
  leaving it stale and only noting the change in the changelog — Section
  2/3 should always reflect current reality; the changelog is the
  history of how we got here.

### Changelog

Entries before 2026-10-22 (project start through T21/T16b/T20 phase 2: the agent/TDD setup, REL_TOL 0.10,
diffrot scoring, T4, T14, T15, T9, the ACF long-period limit, T18, T1, T16a, T2, T16e, T21, T16b, T20 phases 1–2)
are in `docs/CHANGELOG_ARCHIVE.md` (moved 2026-11-11, P30). Newest entries are at the bottom.

- **2026-10-22: D4 decided (coverage-aware searchable range).** Searchable limit is **P_max = R/2**, with R the ACF reach (valid-pair fraction >= 0.3; ~0.69x the longest contiguous segment; it does not bridge sector gaps). On T16b's data, success is flat to P/R = 0.5 and zero beyond (dev_medium 0/323). Start: `searchable_range()` per contiguous batch; Stage 1 uncapped, with beyond-R/2 candidates tagged `beyond_reach` and skipped by the fit; the range is recorded for D1; a P/R ranker feature (T16c). End: per-star `searchable` = low end of the success band <= R/2, with R frozen in `evaluation.py` (independent of pipeline defaults); report all-star and searchable-subset metrics, plus wrong/decline rates on unsearchable stars, and propose searchable goals alongside the existing ones (T23). Wrong answers on unsearchable stars are mostly short false detections, which a search limit doesn't fix. Multi-season/clustered sectors: batch-wise search with testability-aware cross-batch comparison vs a stacked within-batch ACF (T16h; the GP option is optional). See TASKS.md D4.
- **2026-10-22: Rae's decisions on T20 phase 2** (all as recommended): flag every training/evaluation table with the
  per-file noise-source flags; exclude contamination (known-variable + crowded) and, for now, unexplained
  source-specific sources from ranker training (197 sources, 114,829 files = 11.5%); keep the 8 common-mode
  systematics; keep the current `periodic` flags but store signal-strength metrics; new tasks T24 (`noise_period`
  scoring outcome) and T25 (dev_medium quiet-noise subset metrics); T16b's replay unblocked; D3 points at the flags.
  Open: Rae asks Zach about the 242 near-LMC sources.
- **2026-10-22: T20 full independent-FFI check done; T20 merged.** Of 150 testable (P < 5 d) sources, Gaia
  known-variable contamination is confirmed in independent QLP/TASOC/ELEANOR-LITE light curves 38/60 (p = 4e-5 vs a
  4/26 shuffled-period quiet null), crowded 13/34 (p = 0.05), but `source_specific_unexplained` only 4/25 (chance):
  their signal may be specific to Zach's reduction. Exclusion kept, since training uses the SMARTS light curves.
  `noise_source_flags.csv.gz` on the drive now carries `exclude_from_training` and the signal-strength metrics (T24/T25 read it).
- **2026-10-22: T16c done (draft, awaiting review).** `coverage.searchable_range(time, flux)` (P_min = 2 cadences, R at valid-pair fraction 0.3, P_max = R/2; per batch, time sampling only). `fit_rotation_period(max_period="auto")` skips deduplicated candidates with P0 > R/2 (R from `acf_counts`), keeps them in `EnsembleResult.beyond_reach_candidates`, and records `EnsembleResult.searchable_range`; new decline kind `all_beyond_reach`; ranker feature `P_over_reach`. Bit-identical on all 7 before/after scorecard pairs (dev_medium full-year + assigned, 5 synthetic coverage classes): the uncapped fit never reported P/R > 0.51 anyway. Fit time -3% overall (-17% gapped-2). R/2 confirmed per class (success 0 past 0.5 everywhere). `min_valid_frac` 0.25 not recommended (no success gain, +0.4-0.5 pp wrong on dev_medium). pairwise_histogram returns no candidates for ~2/3 of 1-2-sector stars; LS window aliasing not a measurable population failure. Report: `reports/2026-10-22_t16c-searchable-range/`.
- **2026-11-09: T16c accepted and merged.** Rae kept every recommendation: a single R/2 for all coverage classes, `min_valid_frac` 0.3, and the draft goals (added once scorecard v4 is on main). `coverage.PMIN_CADENCES` changed 2 to 4 (the guesses' real floor; recorded only, no result change).
- **2026-11-09: Scorecard v4 (T22+T23) merged.** `SCORECARD_VERSION` 4 adds the `final.by_band_width`, `final.by_coverage_class`, `final.searchable.*` and `final.unsearchable.*` breakdowns, per-star `acf_reach`/`P_over_reach`/`searchable`, and a completeness map. The new baselines are `benchmarks/baselines/*_v4.json`, and every v3 key is unchanged. On merged main, synth200 reproduces `synth200_s0_v4.json` exactly. The goal proposals (v4 report + T16c report) are not yet in `goals.json`.
  - The new cross-check test (P22a) found that `coverage.searchable_range` lacked the 0.7 × baseline lag cap that `compute_acf` and `evaluation.acf_reach` apply. This moved R by one cadence on contiguous data, and only for the `P_over_reach` ML feature. It is now fixed (`coverage.REACH_MAX_LAG_FRAC`, measured on the full array's baseline). The comb fit and scoring were unaffected.
- **2026-11-09: Big-picture roadmap (Rae + Claude, outside the coordinator).** Rae restated the goals (Section 1:
  TESS + Roman, efficiency, variables/EBs, beginner-friendly, deadline = Roman GBTDS Season 1). Agreed sequence, now at
  the top of `docs/TASKS.md`: (1) close the SMARTS detour with T24/T25 + new T26 (detectability ceiling; dev_medium
  full-year is 0.25 success / 0.09 wrong / 0.65 declined); (2) a rough **ranker v0** soon (T10/T11), with gate-failed
  candidates and noise-only non-rotator negatives (new T27); (3) **Roman track** (new T28; one GBTDS season ≈ one
  contiguous batch, so multi-year combination is off the Season 1 critical path); (4) then the rotation-like/EB flags
  (new T29), T16h, T12, own butterpy sims, and the mission-agnostic API (new T30). Gate hand-tuning (T16d, P1, P7, P21)
  is paused in favour of the ranker. D2 leaning: per-batch candidates aggregated into fixed-size features before the
  ranker. New open issues 17–18.
- **2026-11-10 — T10 ranker v0 feature tables** (`reports/2026-11-10_t10-ranker-feature-tables/`):
  `tools/build_feature_tables.py` (every candidate incl. gate-failed / fit-error / beyond-reach,
  gates as features, graded `relevance` 2/1/0, `star_id` + `noise_tic` per row; schema
  `docs/FEATURE_TABLE_SCHEMA.md`; reproduces the scorecard's final answer bit-for-bit on dev_medium).
  `datasets/train_v0.csv`: 3,000 SIM_ID < 800k **strict-quiet** stars (coherent-quiet sources
  excluded, Rae 2026-11-10), nested `nested_1k`. Alias check: T9 features don't penalize diffrot
  within a star, but the half-lag gate passes 32% of diffrot vs 52% of correct candidates.
  Pitfall: spawned pool workers re-import modules, so module-global overrides don't reach them.
- **2026-11-10 — T11 ranker v0** (`reports/2026-11-10_t11-ranker-v0/`): `claude_files/ranking_model.py`,
  `tools/train_ranker.py` (resumable; noise-TIC-grouped 5-fold CV for all selection; decline threshold from OOF).
  `rank:ndcg` (depth 3, eta 0.1, 150 rounds; pairwise tied) on train_1k: dev_medium full-year success 0.248 → 0.267
  at matched precision (strict-quiet 0.254 → 0.275, wrong 0.035 → 0.016), assigned 0.148 → 0.188. Ordering is the
  strength (no-decline top-1 0.441 vs oracle 0.764); the global decline threshold is the weakness (over-declines
  correct long-period answers, P24). Alias features + wavelet/LS spectra matter most; gate flags and
  `acf_fft_highpass`/`pairwise_histogram` spectra least (T12). Label ablations only move the threshold.
- **2026-11-10 — T27 non-rotator negatives** (`reports/2026-11-10_t27-nonrotator-negatives/`): `datasets/negatives_v0.csv`
  (4,708 rows: T20 A+B noise stacks of 743 train-pool + 434 dev_medium quiet/SCM sources, 3 class-balanced coverage draws
  + full-year; pools TIC-disjoint), builder `--nonrotator` mode (relevance 0, `is_rotator` False), tables on the drive
  (`extracted/t27_negatives/`). Stacks are fair (imprint at chance, p2p = single files). Hand-arbitration FP rate 2.5–3.1%
  assigned, ≤ 0.8% full-year (gates `mean_height_snr`, `half_lag_consistency`); ranker v0 1.6–1.8% on dev_medium.
  All-zero queries give `rank:ndcg` no gradient, so negatives only help a decline model: an exploratory star-level
  decline head (prec 0.89 at 1:1) gives full-year 0.251/0.050 wrong/0.5% FP vs hand 0.248/0.088/0%. Many "quiet" FPs are
  consistent weak real periods (label noise). Open: precision target and negative:rotator ratio (Rae).
- **2026-11-10, scorecard v5 (T24/T25/P22b; branch claude/t24-t25-scorecard-v5-84eca3, report
  `reports/2026-11-10_scorecard-v5-noise-period/`):** noise-source join (`benchmarks/noise_sources_dev.csv`, built by
  `tools/build_noise_table.py`) gives per-star `noise_*` columns and `final.noise.*` (wrong split into noise_period vs other:
  65 of dev_medium full-year's 88 wrong match the noise source's P_ref), `final.quiet_noise` / `final.quiet_noise_strict`
  (drops 22 coherent-quiet stars) / `final.periodic_noise`; `--noise-subset`; `per_candidate.csv` `beyond_reach` rows (P22b).
  All v4 keys bit-identical; `*_v5.json` baselines committed. Open for Rae: halves/doubles of the noise period, quiet-class
  P_ref matches, quiet-subset goals.
- **2026-11-10: Scorecard v5 (T24+T25+P22b) merged.** Rae chose "merge as is": `noise_period` (a breakdown of `wrong`) matches the noise source's `P_ref` for every class, quiet included (65/88 dev_medium full-year wrongs; 12 of them on quiet-class sources); halves/doubles are a diagnostic only. The quiet subsets are `final.quiet_noise` and `final.quiet_noise_strict` (drops the 34 coherent-quiet sources, which Rae has since decided to reclassify as `periodic_low_amplitude` and exclude from training). All v4 keys are bit-identical. The `noise_sources_dev.csv` table must be rebuilt from the regenerated flags once the reclassification lands.
- **2026-11-10 — T20 reclass + quiet-noise periods** (`reports/2026-11-10_quiet-noise-periods/`). Rae's decision applied:
  new T20 class `periodic_low_amplitude` (quiet, P_ref < 5 d, time-split local LS S/N > 20 in both halves; reproduces
  the note review's 34 sources), excluded from training. Now 240 periodic sources / 141,056 files; 27,828 of the
  200,000 ≥800k-pool files excluded. `noise_source_flags.csv.gz` regenerated (new column `tsplit_min_snr`). Remaining
  quiet P_ref values look like red-noise/common-mode peaks of the fixed noise realization: dev_medium's 10 remaining
  quiet `noise_period` wrongs are 5× chance (null mean 2.0) but none of their sources is time-coherent or has a Gaia/FFI
  match. Weak injected signals let the pipeline lock onto the noise peak. Recommended: no further exclusions.
- **2026-11-10 — Decline operating point deferred (Rae).** The precision target / non-rotator mix for the ranker's
  decline threshold stays open until more of the pipeline is in place. Working default: match hand arbitration's OOF
  training precision; reports plot the full purity–completeness curve instead of asking Rae to pick a point (T11).
- **2026-11-11 — T27 open questions 4–7 settled (Rae took the coordinator's recommendations).** Persistent-weak-period
  "quiet" stacks leave the negatives (done in ranker v1); common-mode full-year FPs go to T29; the 125 spike stacks stay
  out; no synthetic red noise for now. Non-rotator:rotator ratio only needs to be good enough for now (Rae expects new
  negative sources, e.g. Roman and variable-star false positives); use all three coverage draws per source.
- **2026-11-11 — Ranker v1 direction (Rae).** Adopt T27's star-level decline model; no full-year training table until v1
  shows whether long-period full-year stars still lag (then build one for the 1k subset). Noise-level proposal filed (P25).
  Candidate recall by method (`reports/2026-11-11_candidate-recall-by-method/`): <1 d is limited by Stage 1 itself (all 7
  methods: 44% full-year, 63% assigned), and every method loses <1 d stars on full-year baselines; `acf_fft_highpass` is
  the best short-period addition (+0.10 full-year), `wavelet` the best long-period one (+0.12–0.19 at > 30 d).

- **2026-11-11 — Collected goal proposal** (`reports/2026-11-10_goals-proposal/`, `benchmarks/goals_proposed.json`). G13–G19 + 3 guard additions from the v4, T16c and v5 drafts, graded on the v5 baselines (4 pass, 3 fail); `goals.json` untouched, awaiting Rae's thresholds.
- **2026-11-11 — Ranker 3k learning-curve point** (`reports/2026-11-11_ranker-3k-learning-curve/`). `train_3k` built
  (drive `extracted/t10_tables/train_3k`, superset of train_1k). 1k → 3k: dev_medium success at matched precision
  0.267 → 0.273 full-year, 0.188 → 0.197 assigned; no-decline flat. The curve has plateaued: ranker v1 should train on
  train_3k, but gains must come from the decline stage, Stage 1 recall and new kinds of training data. `runs/t11_ranker`
  now lives in the main checkout.
- **2026-11-10 — T26 detectability ceiling** (`reports/2026-11-10_t26-detectability/`, branch `claude/t26-detectability-7f7523`).
  Per-star D_band·√N_cyc from the injected signal (SMARTS flux / T20 stack) vs the noise on rotation timescales, on the
  pipeline's cadences; AUC for success 0.86 FY / 0.88 assigned vs 0.81 / 0.79 for the T1 amp proxy. Proposed `detectable` ≥ 5:
  56% (FY) / 44% (assigned) of dev_medium; detectable FY success 0.43, wrong 0.10, declined 0.47. Undetectable quiet-noise stars
  are declined 97% of the time (correct); wrong answers on undetectable stars are mostly contaminated noise sources (41/47).
  The "correct P in any candidate" ceiling is mostly chance (0.76 vs 0.65 shuffled); only <1 d is informative, and there half of
  detectable stars have no correct candidate (agrees with the candidate-recall report). Scorecard flag proposed as P26.
- **2026-11-10 — Scorecard v6: `detectable` flag (T26/P26, Rae's request).** Committed side table
  `benchmarks/detectability_dev.csv` (`tools/build_detectability_table.py`; T20 stacks on the drive, read-only) keyed by
  (star_id, loaded sectors) for dev_small + dev_medium in both coverage modes. The scorecard joins it into per-star
  `detectability`/`detectable` (`--detectable-threshold`, default 5) and reports `final.detectable`, `final.undetectable`,
  `final.detectable_searchable`; all earlier metric keys are bit-identical (dev_small v5 vs v6). Rae: undetectable stars are
  **not** ranker negatives; noise-only stack light curves (T27) are the negatives.
- **2026-11-11 — T5 short-period recovery** (`reports/2026-11-11_t5-short-period-recovery/`). Full-year <1 d deficit
  = top-10 crowding (3–4× more spectral peaks, red-noise power rising to long P), not a grid/min-period limit.
  Hybrid raw-power / local-SNR peak ranking in `lombscargle`/`acf_fft` (default; `rank_by="power"` = old): dev_medium
  <1 d Stage-1 union 0.442 → 0.698 full-year, 0.634 → 0.779 assigned; fitted ceiling 0.33 → 0.65 / 0.59 → 0.69;
  final success ~flat, wrong flat, all guards pass; synth200 success 0.730 → 0.755 (G1 passes). No extra compute
  (paired 0.93×). Optional methods add no fitted <1 d / 1–3 d recall on top of the fixed pool (not pooled).
  Follow-ups P31 (rebuild ranker tables), P32 (half-lag gate), P33 (pairwise on long baselines).
- **2026-11-12 — Headline-card period population = dev_medium (Rae).** `tools/headline_card.py` defaults to
  `dev_medium` (period-bin shares of `datasets/dev_medium.csv`, 17% per bin below 30 d, 31% above), not the
  McQuillan+2014-like population: Kepler is light on M dwarfs, so it has almost no P < 1 d stars, and the project must stay
  sensitive to fast rotators. Not physical, but it weights every period range we care about. Card regenerated
  (`reports/2026-11-12_headline-card/`): assigned R2 success 0.080 hand / 0.137 ranker v0, full-year 0.251 / 0.267.
- **2026-11-11 — Baselines refreshed for T5 (Rae OK).** `benchmarks/baselines/{dev_medium_fullyear,dev_medium_assigned,synth200_s0}_t5.json` (+ `_tables/`) are T5's after-fix scorecards (v5 keys), now the baselines for `check_goals.py --baseline`; `_v5` files stay as the pre-T5 reference. Reused rather than re-run: same pipeline code as main. v6 (`detectable`) baselines will come from the speed-up pass's "before" run.
- **2026-11-11 — P30 repo and docs diet** (`reports/2026-11-11_p30-repo-docs-diet/`). Deleted `claude_files/old/`
  (11 files) and the retired runners `batch_test_guesses.py`, `batch_test_acf_fft_highpass.py` (open issue 9 resolved)
  and `run_debug_baseline*.py`; the scorecard (`per_method.csv` / `per_star.csv`) and `tools/build_feature_tables.py`
  cover them. Last commit with all of them: `d3f73e6`. Lost capability: the per-smoothing-window breakdown of
  `acf_fft_highpass` and new `summary.csv` files for `analyze_batch_processing.ipynb` / `run_full_analysis.py`
  (existing outputs still load). Pruned 15 superseded baseline entries, 21 files (listed in `benchmarks/baselines/README.md`).
  Done tasks moved to `docs/TASKS_DONE.md`, changelog entries before 2026-10-22 to `docs/CHANGELOG_ARCHIVE.md`; §2 code
  map (adds `ranking_model.py`, drops `example_usage.py`) and §4 issues 2–5, 9, 12 refreshed. Coordinator's merge step
  now includes the TASKS status + changelog update (`docs/AGENT_WORKFLOW.md`); report TL;DRs capped at ~150 words.
  dev_small scorecards (assigned and full-year) bit-identical before/after; pytest passes.
- **2026-11-12 — P28 headline card + P29 Roman-season proxy** (`reports/2026-11-12_headline-card/`). New
  `tools/headline_card.py` (+ `tests/test_headline_card.py`): fixed 6-row card (raw; TESS coverage mix P ≤ 30 d;
  period-population-weighted success; correct-only; precision at prevalence 0.1/0.3/0.5; Claytor-style within 10%/20%
  at the most credible half) from any `per_star.csv` / ranker top-1, re-scored via `classify_period`, bootstrap SEs.
  dev_medium assigned hand T5 / ranker v0: 0.115 / 0.198 (cov. mix, P ≤ 30 d), 0.051 / 0.102 (`mcq14_like`); full-year
  ranker R5 0.51 / 0.64 vs Claytor+2022 0.46 / 0.69. T5 moves no row > 1 SE. P29: `consecutive-3-5`, P ≤ 30 d =
  0.205 hand / 0.284 ranker (unchanged by T5); a true 70 d window needs a per-star-sectors manifest + a
  `--max-span-days` dataset option (~14 min to score, not run). Population default, prevalences and goals H1–H5
  (proposed, `goals.json` untouched) await Rae.
- **2026-11-12 — T28 scoping: WG6 variable-star set** (`reports/2026-11-12_wg6-dataset-scoping/`; new `docs/WG6_REFERENCE.md`,
  draft `docs/ROMAN_REFERENCE.md`).
  - The RGES PIT WG6 download is **archival, not Roman-simulated**: 68,824 OGLE I/V + UKIRT H/K light curves of known
    bulge variables, plus 390 TESS 20-s flare M dwarfs. No GP resampling or Roman noise has been applied, despite the
    README, and the files store no truth.
  - Truth comes from the OGLE OCVS catalog tables (`tools/fetch_ogle_truth.py`, 106 MB on the drive, Rae OK), joined
    for 99–100% of each OGLE class.
  - 3,172 OGLE spotted rotators (ROT) with reliable photometric periods: 88/89 measurable stars agree with a quick LS
    check. EB/ELL catalog periods are orbital, and their light curves show P_orb/2.
  - The pipeline can't run on the raw OGLE sampling (the ACF coverage cut), so Roman-like resampling comes first (P34).
  - A Roman-like 70 d × 12.1 min season costs ~0.7 s per star on the i5.
  - Extraction (22 GB) lives on the drive under `wg6_roman_data_raw/extracted/` (`tools/extract_wg6.py`).
  - Follow-ups P34–P37.
- **2026-11-12 — T28 Part 2: WG6 Roman-resampled set** (`reports/2026-11-12_wg6-dataset-scoping/`, Part 2;
  `docs/WG6_REFERENCE.md` §8; `docs/ROMAN_REFERENCE.md` corrected).
  - Received at `/Volumes/Data_Vault/wg6_roman_data_resampled/` (42 GB in zips, read in place, not extracted). The raw
    set moved to `wg6_roman_data_raw/` and the tool defaults follow it.
  - It is GP-resampled OGLE/UKIRT variables on WG6's Roman grid: 6 consecutive 71-d seasons (2027–2030), F146 at
    12.1 min, F087/F213 at 6 h.
  - Two noise variants, both white Gaussian at a quoted σ(mag) on the same light curve:
    - **simple:** bright, one σ(mag) curve, 1.0 mmag floor; "shifted" = +8 mag;
    - **improved:** shifted into F146 ~14–21, with per-star σ scatter (blending). **Use improved.**
  - **No ROT.** The FL TESS M-dwarf templates (54 with literature P, 0.2–5 d) are the only Roman-cadence rotators.
  - Pipeline: 1.1 s per star-season. 14/16 contaminants get confident periods.
  - Follow-ups P34–P37 revised.

- **2026-11-12 — T12 efficiency pass** (`reports/2026-11-12_t12-speed-up/`):
  - **1.5–1.6× per star, results unchanged.** dev_medium at 4 workers: full-year median 2.66 → 1.73 s, assigned
    1.56 → 1.07 s; the feature build is 1.62×, the production path 1.31×. dev_medium full-year now takes ~7 min at 4 workers.
  - **Six changes:**
    - `two_view_guesses` skips the long view for `@acf_independent` methods;
    - vectorized `_grid_search_t0`;
    - concatenated comb residual/Jacobian;
    - exact-bytes `compute_acf` cache;
    - block `np.std` in `_s_ph`;
    - identity-cached spectrum tables in ml_features.
    
    Equivalence tests are in `tests/test_t12_speedups.py`. The harness is `benchmarks/profile_pipeline.py`, and
    `tools/compare_runs_exact.py` does value-by-value run comparison.
  - **Scorecard v6 baselines** `benchmarks/baselines/*_v6.json` (+ tables) are now current. Their v5 keys are
    bit-identical to `_t5`.
  - **Found:** `guess_wavelet` isn't bit-reproducible even on unchanged code. `_morlet2_kernel`'s `np.exp` returns
    allocation-state-dependent last bits (numpy 1.26.4, AVX-512), which explains P4. Wavelet top-1 / candidate count
    flip on ~2% of stars between runs, and it reaches the ranker's `wavelet_nearest_peak_*` features. Final answers
    are unaffected.
  - Keep 4 workers. Ranker-table rebuild (9,708 stars) ≈ 2.5 h on the drive at 4 workers.
  - **Pitfall:** time before/after back to back on an idle machine. The first "before" runs ran ~1.9× slow under
    background load.
- **2026-11-13 — T31: wavelet determinism + comb-fit / CWT speed variants** (`reports/2026-11-13_t31-comb-fit-speed/`,
  draft, not merged).
  - **Part A (P4):** numpy 1.26.4 SIMD float64 `np.exp` and complex `np.abs` gave process- and allocation-dependent
    last bits. `guess_wavelet` now uses a complex-exp kernel, `_abs2` and `_det_exp`. A dev_medium rerun is bit-identical.
    Candidate `_v6w` baselines are committed, pending Rae.
  - **Part B:** `COMB_VARIANTS` / `SS_COMB_VARIANT` and `CWT_VARIANTS` / `SS_CWT_VARIANT` switches; defaults unchanged.
    - `local_screen2` (local closed-form fit screens, lsq refits candidates failing ≤ 2 gates) gives main's answers
      at 2x production-path speed.
    - `local` is 6x faster but has a near-vacuous vertex gate (P40).
    - CWT `lean` is bit-identical and 1.25x faster.
  - **Pitfalls:** `taskpolicy -b` throttles to ~0.5 core; use `nice -n 15`. Time only on a quiet machine: after a
    re-login, Spotlight slowed everything by ~40%.
- **2026-11-13 — Machine safety; T31 done; T32 logged; coordinator handoff.** WindowServer watchdog hang logged Rae
  out overnight (not a reboot; moderate thermal, heavy memory compression). New standing rule in `CLAUDE.md` Hardware
  (`nice -n 15`, 3 workers, one heavy job at a time). T31 (`claude/t31-comb-fit-speed-e7e5bb`, unmerged): wavelet made
  bit-reproducible (P4 resolved); Rae adopts `local_screen2` as the default comb fit at merge. T32 (drift-robust `local`)
  logged. See `docs/HANDOFF.md`.
- **2026-11-13 — T31 merged; new defaults; `_v7` baselines** (`fd6e716`, `5d14f3f`). Rae: default comb fit
  `local_screen2`, default CWT `lean`, `_v6w` replaces `_v6`. dev_medium both modes + synth200 rerun on the new defaults
  and committed as `_v7` (current judging baseline). Versus `_v6w`: 0 metric values differ; final answers identical
  except 009530 (P moved 0.04%, still correct). **Pitfall for the ranker rebuild (P31):** declined candidates that fail
  > 2 gates under the `local` screen keep the local fit's diagnostics, so `decline_gates` / `best_success_*` differ
  for ~170–300 stars and candidate-level features of screened-out candidates now come from the local fit.
  `info["wavelet_power"]` is gone by default; pass `cwt_variant="full"` for `plotting.py`'s 2D wavelet panel.
  dev_medium timing at 3 workers: 7.6 min full-year, 5.3 min assigned.
- **2026-11-13: Context diet (start-up token cost).** Reports/figures were not the problem (nothing auto-reads them);
  the cost was the docs every session reads at start. `TASKS.md` split: Proposed → `docs/TASKS_PROPOSED.md`, Open
  discussions → `docs/TASKS_DISCUSSIONS.md`, merged T5/P28/P30 → `TASKS_DONE.md` (84 KB → ~35 KB). `CLAUDE.md`
  14.5 → ~8.5 KB: hardware/drive/debug-set detail moved verbatim to `docs/LOCAL_SETUP.md`, rules kept. Agent role
  files now read only their own task's section and PROJECT_CONTEXT §1–4 + recent changelog, and no longer re-read
  `CLAUDE.md` (auto-loaded). Archive-at-merge rule restated in TASKS.md and AGENT_WORKFLOW.md; repo-curator gets a
  context-budget check. Untracked the gitignored `results_products/batch1/*.csv` (~100 MB, still on disk; history
  not rewritten) and tracked `.DS_Store` files.
- **2026-11-15 — T32 merged: drift-robust `local` comb variants; default -> `local_tol`** (`reports/2026-11-13_t32-local-drift/`).
  Drift in `local`'s gains is mostly a seed-period error (peaks fan out linearly from frozen n*P0 windows); its
  none->wrong stars scatter randomly. New `COMB_VARIANTS`: `local_track`, `local_tol(_lin/_width)`, `local_quad` (drift
  `a` -> `drift_a_frac` diagnostic), `local_snrw`, `local_scatter`, and combos; new gates `frac_vertex_tol` /
  `vertex_scatter` (`EXTRA_GATE_NAMES`). `local_tol` vs `_v7`: success -0.003 / -0.002, wrong 0.088 -> 0.067 /
  0.055 -> 0.048, 2.5-2.9x faster production path than `local_screen2`. Rae adopted it as the default (2026-11-15);
  baselines need a `_v8` refresh and the ranker tables (P31) a rebuild on it. Follow-up P43 (decayed-tail losses;
  P41 on the branch). **Pitfalls:** the vertex-scatter separation seen on dev_small (50 stars) vanished on dev_medium;
  no threshold scans on dev_medium (Rae: keep the judging set clean).
- **2026-11-16 — Develop and judge only on noise-clean stars** (Rae). 126 of dev_medium's 1,000 stars (3 of dev_small's
  50) sit on a SMARTS noise source flagged `noise_exclude` (T20 `exclude_from_training`: contaminated before the rotation
  was injected); they hold 55 of the 88 full-year `_v7` wrongs. New `datasets/dev_{small,medium}_clean.csv
  (`tools/build_clean_manifests.py`); `scorecard.build_tasks` refuses manifests with such stars (`--allow-noise-excluded`
  for audits); goals.json dataset strings and the headline card now name the clean manifests; judging baselines
  `dev_medium_clean_{fullyear,assigned}_v7.json`, derived from `_v7` tables with `tools/rescore_subset.py` (exact; no
  rerun). Three profile stars swapped for clean ones. **Re-scoring T31/T32/P43 on the clean stars** (from their per-star
  tables) keeps every variant's ranking; on clean stars `local_tol` is success 0.252 / 0.143, wrong 0.019 / 0.024 vs
  `_v7` 0.254 / 0.146, 0.038 / 0.029 (full-year / assigned), and `local_tol_tail` 0.262 / 0.152, wrong 0.023 / 0.029.
  No reruns needed. train_v0 and the negatives were already clean; the holdout (no sim_id) must be filtered when opened.
- **2026-11-19: WG6 manifest gains CEP** (branch `claude/wg6-cep-rebuild-b097cd`; report section in `reports/2026-11-13_p35-wg6-loader/`). The improved-noise Cepheid zip Rae added to the drive holds only the same 24 OGLE-BLG-CEP stars as the simple-noise set (the ~300 planned in P35 do not exist), so all 24 are in `wg6_roman_v0.csv` as a contaminant class (19 dev / 5 holdout by star, seasons 1-3, `P_phot_expected = P_true`, 0.25-4.5 d so none `beyond_reach`; truth was already in the scoping `truth.csv.gz` from OGLE OCVS `cep`). The builder is seeded and hash-based: all 14,253 non-CEP rows are unchanged. Manifest still v0, not frozen. Note `wg6r_contam_*` now includes 19 dev CEP stars per season.
- **2026-11-13: P35 WG6 Roman loader + v0 manifest** (`reports/2026-11-13_p35-wg6-loader/`, branch `claude/p35-wg6-loader-ef0d37`). `claude_files/wg6.py` (`load_wg6_roman` reads zips in place, mag to NaN-safe relative flux, 1-indexed 71-d season cut, returns a `PreprocessedLightCurve` subclass with `flux_err`/`meta`; `load_wg6_raw`), `datasets/wg6_roman_v0.csv` (improved noise, seasons 1-3 assumed early, split by FL template/OGLE star, EBs flagged `is_eb`, no CEP in the improved set), builder `tools/build_wg6_manifest.py`, scorecard dataset strings `wg6r_fl_v0_improved_s<k>` / `wg6r_contam_v0_improved_s<k>` (dev only). Non-rotator outcome scoring is an open question (contaminant 'correct' = false positive). No full scorecard run yet.
- **2026-11-12 — P27 real-TESS validation set scoped** (`reports/2026-11-12_validation-set-scoping/`). Zach's 23,332 TIC IDs
  (`datasets/external/`) are exactly the Claytor+2024 SCVZ TASOC noise-template cut (TIC 5800–6000 K dwarfs, Tmag 6–15),
  not red clump and not vetted non-rotators (14% of such Kepler stars rotate). Literature: CMD-only red clump has 2–15%
  rotators + ~0.3 d oscillations; use seismic HeB + Kepler-quiet; WDs are a faint (157 at G < 14) control; Kepler
  non-detections are the best negative pool. Draft manifest `datasets/proposed/p27_validation_draft.csv` (480 stars) and
  catalogue tools in `tools/validation_set/` (stdlib VizieR/MAST clients; Gaia IDs parsed as exact Int64, since float64
  silently corrupted 19-digit IDs). TGLC `cal_*` and QLP `KSPSAP` fluxes are 1-d detrended: read raw SAP/PSF flux only.
- **2026-11-13 — P34 scoping: Roman-cadence rotators** (`reports/2026-11-13_p34-roman-rotators/`, branch
  `claude/p34-roman-rotators-accd50`, unmerged). Forecast GBTDS rotators are old bulge F–late-K dwarfs at F146 ~18–23
  (Claytor & Tayar 2026, ~1.7M periods); OGLE ROT is giant-dominated (~72% est. saturated in F146), so it is not the
  Roman rotator truth. New `tools/make_roman_rotators.py`: celerite2 `RotationTerm` GP (exact numpy SHO fallback) on
  WG6's season grid with improved σ(F146), two latitude bands so truth has P_eq + DIFFROT `period_range`; regenerated
  from seed. celerite2 0.3.2 installed in ss_openblas (numpy/scipy unchanged); **`environment.yml` pin still to add**.
  Prototype 30 star-seasons: 14 correct / 2 wrong / 14 declined; old G/K dwarfs (P 18–30 d, Rvar ≲ σ) decline, so
  long periods are the central Roman design issue. Proposed `romrot_v0` (3,375 stars, ~2–3 CPU-h).
- **2026-11-19 — Merged P35 (WG6 Roman loader + v0 manifest), P27 (real-TESS validation scoping), P34 (Roman rotator
  scoping)** (Rae). Rae's decisions: P27 skips the 70–180 d block for now (freeze is next); P34 keeps the giants stratum
  (many unsaturated GBTDS giants expected), does long periods both ways but **single season first** (the first Roman paper
  uses season-1 data; occasional 3-season checks plus a 3-season yield estimate for that paper: P46), says yes to the
  Kepler realism check (P47) and logs running the pipeline on Kepler (P48) and a survey of existing Roman
  noise/systematics models (P49); the F146 ×0.7 amplitude factor is discussion D5; Rae is asking Zach for his GBTDS
  synthetic population. **Roman training philosophy:** `romrot_v0` is "good enough" for development; once GBTDS season-1
  data exist, inject rotation into quiet GBTDS stars SMARTS-style and retrain, so training stays consistent across
  surveys (and follows any change to the TESS approach). **WG6 CEP:** Rae added the improved-noise Cepheid zip
  (`improved noise/RGES_filters_CEP_lightcurves_final-*.zip`); the WG6 manifest needs a rebuild with CEP before freezing.
  P34's proposals renumbered P43/P44 -> P46/P47 (P44/P45 are taken by the two decayed-tail branches).
- **2026-11-19 — P34 Q6 decided** (Rae): Roman GP rotator truth stays P_eq; the "best-achievable" period (from a long
  noise-free draw of the same GP) becomes a diagnostic column in `romrot_v0.csv`, not a scored label.
- **2026-11-19 — P27 real-TESS validation set frozen, v1** (`reports/2026-11-19_p27-freeze/`, branch `claude/p27-freeze-27f7e1`):
  `datasets/tess_validation_v1.csv` (480 stars; `tools/build_tess_validation.py --check`; v0 superseded, never scored), loader
  `claude_files/tess_lc.py`, `tools/download_tess_validation.py` (resumable, atomic, `--dry-run`; destination
  `$TESS_VALIDATION_ROOT`, default Data_Vault; the 4,078-file, 2.06 GB download is Rae's job). Rae's answers applied: a seeded,
  stratified **30% holdout is locked** (`split` column; no scorecard string selects it; never score without Rae); the 72
  unscorable stars and 7 crowded EBs were replaced (strata unchanged); pulsators come from the Gaia DR3 class, not Teff;
  QLP stays fallback-only. New additive outcomes in `evaluation.py` / `scorecard.py` (`metrics['tessval']`: per-class FP rate,
  `pulsation`, `expected_undetectable` detection rate, EB lock); `final.*` unchanged (dev_small_clean full-year identical to
  main, `check_goals` PASS). Scorecard strings `tessval_v1_{sap,pdcsap}[_eb|_neg|_eu]`. Zach vetted subset: open.
- **2026-11-16 — P43 blind clean rerun: `local_tol_trim` recommended** (`reports/2026-11-16_p43-clean-rerun/`, branch
  `claude/p43-clean-rerun-1340c3`, not merged). Judged on dev_medium_clean only. New switches on `local_tol` in
  `COMB_VARIANTS`: `tol_teeth="positive"`, `trim_novertex` (decayed-tail trim also drops trailing vertex-less teeth,
  then refits) and `center_search` (vertex-less teeth centred within the jitter bound). `local_tol_trim` success
  0.265 / 0.153, wrong 0.024 / 0.030 (full-year / assigned) vs `local_tol` 0.252 / 0.143, 0.019 / 0.024 and `_v7`
  0.254 / 0.146, 0.038 / 0.029; +0.5% runtime; check_goals PASS vs both. Main loss mechanism: under `local` the
  lag-0 tooth (no free vertex) is pinned at the vertex-line intercept, fits 2-5x worse than under `lsq`, and MAD
  rejection drops it, so `mean_height_snr` fails (13 of 26 lost star-modes); `frac_vertex_tol` blocks only 7.
  Independently matches the earlier P43 attempt's mechanism and its `local_tol_tail` numbers; differs only in the
  recommendation (Rae to decide). Follow-ups P44 (lag-0 tooth in SNR gate / rejection), P45 (synth >30 d star).
- **2026-11-15 — P43: `local_tol`'s decayed-tail losses; `drift_a_frac` ranker feature** (`reports/2026-11-15_p43-decayed-tail/`,
  branch `claude/p43-decayed-tail-22a749`, not merged). Main cause of the losses is NOT the vertex test: the MAD
  residual-RMS window rejection (`_fit_single_candidate` step 4) under the local solver drops the TALLEST teeth of a
  decaying ACF (n = 0 first, then a cascade), so mean height SNR falls below 1. The same loop drops the lag-0 tooth of
  noise combs, which silently keeps the SNR gate honest (ACF(0) = 1 props up any comb's mean SNR). New variant keys
  (`tol_count`, `tol_tail`, `reject`, `height_fit`, `snr_skip_lag0`); `local_tol_tail` +0.009 / +0.008 success,
  +0.005 / +0.009 wrong, no stars lost; `local_tol_norej_tail_snr0` 0.256 / 0.064 full-year but fails the 10-30 d
  guard vs `_v7`. Recommendation: keep `local_tol`. `drift_a_frac` (`comb_fit.comb_drift_frac`) added to
  ml_features (NaN for lsq / < 4 vertices). Synthetic-200 `>30d` 1/8 regression vs `_v7` belongs to `local_tol` itself.
- **2026-11-19 — P50 Toeplitz-LS evaluated** (`reports/2026-11-19_toeplitz-ls-eval/`, draft): not adopted. At our sizes
  (30-min regrid, N ≈ 2k–16k, Nf ≤ 21k) float64 `tls` is no faster than astropy `autopower` (fast method); LS is only
  1–3% of per-star time. Found that astropy's `fast` method is approximate (up to 1e-4 in power vs the exact sum;
  `tls` is exact), harmless so far (1 of 20 top-10 lists differ in the 10th slot). **Rae: not adopted; kept as a note
  for adapting the pipeline to sparser surveys** (dense grids or multiharmonic LS are where it would pay; P50).
- **2026-11-19 — Default comb fit -> `local_tol_trim`; `_v8` baselines** (Rae, after the blind clean reruns of T32 and
  P43). `local_tol` + the decayed-tail trim of trailing vertex-less teeth (`trim_novertex`). Clean dev_medium success
  0.265 / 0.153, wrong 0.024 / 0.030 (full-year / assigned) vs `_v7` 0.254 / 0.146, 0.038 / 0.029; ~2.8x faster than
  `_v7` on the production path. The T32 clean rerun (keeping the old 0.8 threshold) found the same trim independently;
  `local_tol`'s 0.6 threshold predates the no-new-thresholds rule. `drift_a_frac` ranker feature merged from the first
  P43 branch (its other variants not merged). Synth200 `>30d` loses one star (P45). Toeplitz-LS (P50) not adopted;
  noted for sparser surveys. Baselines `benchmarks/baselines/*_v8*`.
- **2026-11-19 — Goal checker: one star can't fail a bin; P27 freeze merged; Roman noise survey started** (Rae).
  `check_goals.py`'s regression guard no longer trips on a drop worth fewer than `MIN_STARS_TO_TRIP = 2` stars (from the
  group's `n`); such drops are printed, not failed (synth200 `>30d` 1.000 -> 0.875 is one star). The single long-period
  synthetic failure (P45) is deferred until there are more to study as a group. Real-TESS validation set v1 merged
  (30% stratified locked holdout; unscorable stars replaced; Gaia-class hot stars; QLP fallback only; crowded EBs
  dropped; additive outcome definitions); download + first scoring of the 70% is P52. T32 clean rerun kept as a report
  only (P53/P54). P49 (survey of existing Roman noise/systematics models) running.
- **2026-11-19 — P49 Roman noise/systematics survey** (`reports/2026-11-19_roman-noise-survey/`, branch
  `claude/p49-roman-noise-survey-2e5f2d`). All published GBTDS forecasts use white noise + ~1 mmag floor;
  that budget is 1.06–1.24× WG6 improved σ at F146 16–20. No model covers 1–50 d systematics; proposed P55
  (stress layer) and P56 (blend dilution). D5's ×0.7 is consistent with blackbody spot contrasts. **Merged; Rae's
  decisions:** `romrot_v0` white floor raised to Wilson's 1.3 ppt (σ_WG6² + 0.9² mmag²); per-star blend fraction (P56);
  keep ×0.7 (D5 closed); no 1–50 d systematics model until season-1 data (P55 parked). **Lag-0 tooth (P44): Rae says
  leave it out** of window rejection and the height-SNR mean; new cutoff to be set on a fresh drive dev set.
- **2026-11-20 — P57 second dev set `dev_medium_b_clean`** (`reports/2026-11-20_p57-dev-medium-b/`; merged, Rae): 1,000 noise-clean stars, seed 20261120, T2 stratification, disjoint from dev_small /
  dev_medium / holdout / train_v0 (`tools/build_dev_medium_b.py`, `--check`; `tests/test_dev_medium_b.py`); files in
  `data/smarts_dev/`. Baselines `dev_medium_b_clean_{fullyear,assigned}_v8`: 0.274 / 0.034 and 0.167 / 0.020 vs
  dev_medium_clean 0.265 / 0.024 and 0.153 / 0.030, all within CIs: **no sign of overtuning**. Use: tune on one set, judge
  on the other. Caveats: noise TICs are shared (the >= 800k pool has 719); the < 1 d bin is all solar shear; the drive's
  flags (updated 2026-11-10) exclude the 24 coherent-quiet stars that dev_medium_clean keeps (noise table extended with
  `--keep-existing`; refresh P58 deferred to the next baseline change). Rae accepted the shared TICs and solar < 1 d bin.
- **2026-11-20: P44 merged; default is now `local_tol_trim_l0x` (Rae).** New comb-spec key `lag0_tooth="exclude"` leaves the lag-0 tooth (centre < P/2) out of the MAD window rejection and the `mean_height_snr` mean; variants may carry their own `min_mean_height_snr`. Variant `local_tol_trim_l0x`, cutoff 1.02 set on dev_medium_b_clean full-year (first tune-on-B / judge-on-dev_medium use). dev_medium_clean full-year 0.265/0.024 -> 0.270/0.019, assigned flat; B flat; synth one star. Under the old rejection the lag-0 tooth was already dropped for ~80% of candidates, so the old and new gates trace nearly the same purity-completeness curve. Rae adopted it as the default (full-year cutoff kept); `_v9` baselines on dev_medium_clean, dev_medium_b_clean (both modes) and synth200_s0. P59 (lag-0 out of `n_peaks` / `frac_positive_heights`) approved. Report: `reports/2026-11-20_p44-lag0-out/`.
- **2026-11-21: P59 merged as opt-in variants; default unchanged (Rae).** Spec key `lag0_gates` takes the lag-0 tooth out of `n_peaks`, `frac_positive_heights` and `frac_vertex_in_window`; variants may carry `min_peaks_required` / `min_frac_positive_heights`. On dev_medium_b_clean the new definition traces the same purity-completeness frontier as the old one; the B full-year rule's pick (min_peaks 2, frac_pos 0.6, SNR 1.06) did not transfer to dev_medium_clean (wrong 0.019 -> 0.027 fy, 0.030 -> 0.049 as; min_peaks 2 also disables the few-peaks guard). Rae kept `local_tol_trim_l0x` / `_v9`, queued P60 (`frac_positive_heights`), and set a standing tuning rule: a threshold tuned on one dev set must keep wrong at or below its baseline in **both** coverage modes (the full-year-only budget let P59's pick overfit). Report: `reports/2026-11-20_p59-lag0-gates/`.
- **2026-11-21: T11 ranker v1 (branch `claude/ranker-v1-5e0e39`, draft, not merged).**
  - **Model:** `rank:ndcg` ranker on `train_3k`, plus a star-level decline model (P24) trained with T27 negatives (all 3 assigned draws). The 43 / 743 persistent-weak-period sources are dropped. T20's `persist` flag is True for 93% of sources, so the drop uses a time-split S/N > quiet-population 95th-percentile rule instead.
  - **Thresholds:** per reported-period-bin. The two-set rule picks OOF precision 0.86 (negatives 1:1).
  - **Results vs `_v9`:** dev_medium_clean full-year 0.270/0.019 -> 0.312/0.016, assigned 0.154/0.030 -> 0.201/0.025; dev_medium_b_clean full-year 0.272/0.032 -> 0.328/0.015, assigned 0.168/0.019 -> 0.218/0.013. `check_goals` PASS on all four.
  - **Brief's default fails:** matching hand's training precision (0.761) fails the both-modes wrong rule (wrong 0.035-0.054).
  - **Regressions:** > 30 d full-year success, by 1 and 3 stars; full-year dev non-rotator FPs, 6/434 vs 1/434. Losses are mostly correct top-1s declined at > 30 d (no full-year training data).
  - **`half_snr_min` ablation: no gain.** Ported from `quiet-noise-followups`, now on astropy `fast`. Side tables come from `tools/build_half_coherence_table.py`; the drive tables' copies sit on the drive next to them (`p31_tables_l0x/<t>/half_coherence/`). At the two-set pick, success moved by -0.007 to +0.001 and wrong did not move. **Rae: leave it out (2026-11-21):** splitting in time ties the feature to baseline versus spot lifetime (SMARTS `TSPOT` 1-10 rotations), so it means different things in full-year and assigned coverage. Treat other time-split candidate features with the same suspicion. Code and side tables deleted (in git history at `5a049ee`).
  - **Rae's decisions (2026-11-21), all as recommended:** operating point 0.86 per-bin, and a pick must pass in both tuning directions; keep the persistent-source cut; keep 0.7 negatives per rotator; build the full-year training table (P62). The loss audit (`loss_categories.py`) produced P65-P68.
  - Report: `reports/2026-11-21_ranker-v1/`.
- **2026-11-22: P62 (full-year training rows for ranker v1).** Built a full-year feature table for `train_v0` `nested_1k` (1,000 stars, 17 min on the drive at 1 worker; `<drive>/extracted/p31_tables_l0x/train_1k_fullyear/`, copied to `runs/p31_l0x_train_tables/`). `tools/train_ranker_v1.py --train-full` adds them (star_id suffix `-full`, same folds) plus the 700 full-year train negatives at 0.7/rotator; v1 still reproduces byte-for-byte with `--train-full none`. At the two-set pick (per-bin 0.85) success rises +0.009 to +0.022 over v1 on all four dev tables, wrong stays under hand, and > 30 d full-year now beats hand. The persistent-source cut makes no difference. The training-pool FP rate rises (P69), and declined-right at > 30 d looks like a score-overlap problem (P67). **Rae (2026-12-14): adopted at per-bin 0.85, now the trainer's default;** keep the persistent-source cut; P69 and P70 stay proposed, not now. `reports/2026-11-22_p62-fullyear-train/`.
- **2026-11-22: P65 noise-period audit (branch `claude/p65-noise-periods-c39360`, draft).** 34 of ranker v1's 64 answered-wrong star-tables sit on a coherent signal of their own noise stack (min-half LS S/N >= 5 at the reported period; shuffled-source null 1.8): 13 at `P_ref`, 21 at a secondary line/hump that is not the stack's top peak (the 0.97 d / 1.40 d / 0.96 d repeat offenders). 69 kept-class noise sources carry such a signal at S/N >= 20 (the `periodic_low_amplitude` rule only tests `P_ref`). The 22 `periodic_low_amplitude` stars still in dev_medium_clean hold 36-41% of v1's dev_medium wrong answers; without them wrong is v1 0.011 fy / 0.015 as, hand 0.018 / 0.022. Recommends P58 at the next baseline change; proposes P71-P73. Report: `reports/2026-11-22_p65-noise-periods/`.
- **2026-11-22: P68 missing-candidate pool diagnosed** (`reports/2026-11-22_p68-missing-candidates/`, draft). Of the 430 searchable star-tables with no correct candidate, 80% have no detectable signal (contrast at P at chance level vs per-star nulls; a comb fit seeded at the true P passes for 0/430, controls 55%; low-amplitude tail). No method fix; P74 (a `detectable` flag, Rae's call) and P75 (low-priority long-period near misses) proposed. The category's 319 half/double candidates are mostly chance hits.
- **2026-12-14: P62, P65, P68 merged (Rae).** The ranker is now P62's retrain at per-bin 0.85 (`tools/train_ranker_v1.py` default). Second-signal noise sources stay in training and
  get a ranker feature (P72). Undetectable stars stay in the denominators; the v6 `detectable` flag already covers them (P74: fill dev_medium_b). New idea P76: a stand-alone pixel/catalogue
  source check for reported rotators. P73: the repeat 1.4 d wrong answer is in the SMARTS noise light curve but not in the TESS pixels, so not a blend; two other repeat periods are real on-sky
  sources. `reports/2026-12-14_p73-pixel-check/`.
- **2026-12-14: P58 noise-flag refresh** (`reports/2026-12-14_p58-noise-refresh/`; merged, Rae). `benchmarks/noise_sources_dev.csv` now has the drive's 2026-11-10 flags
  (24 stars newly excluded, 236 `quiet` -> `systematic_common_mode`). Judging set is `dev_medium_clean_v2` (852 stars; `dev_small_clean_v2` 45), baselines `dev_medium_clean_v2_*_v9` by rescoring: hand
  0.272 / 0.018 full-year, 0.157 / 0.022 assigned; ranker 0.338 / 0.012, 0.214 / 0.016. The 0.85 pick holds. v1 files kept as history; `goals.json` names v2 (Rae). Hint: hand's wrong rate is higher on common-mode noise (8/229 vs 7/621 full-year).
- **2026-12-14: new ideas from Rae logged.** Noise-free simulation experiment (P77, plan in `reports/2026-12-14_noise-free-experiment-plan/`), a "circle back" finer LS pass for long periods (P78), and TARS
  as a comparison catalogue (P79). Training-set decisions are in D3: clusters validate, they don't train. butterpy 1.1.0 installed. Pilot: noise-free stars with no shear still show ACF drift, and
  periods come out ~4% short when spots decay in 5 rotations. **(The 4% bias was wrong: a fluke of 8 stars. See the next-but-one entry.)**
- **2026-12-14: ownership split.** The coordinator takes all of Rae's new ideas (`docs/HANDOFF_IDEAS.md`) except the noise-free experiment (P77), which its own session runs. fleck 1.1.3 installed;
  it matches butterpy to 3e-13 for identical spots.
- **2026-12-14: correction to the noise-free pilot (P77).** No short-period bias: with 40 stars per group the median error is -0.2% (decay time 5 rotations) and -0.6% (10). Spot growth time doesn't
  matter much. The period scatter (2.9% / 1.5%) matches no-shear SMARTS stars with noise (3.0% / 1.7%), so spot evolution, not noise, probably sets the precision of correct answers.
- **2026-12-14: noise-free experiment built and rehearsed** (P77, `reports/2026-12-14_noise-free-build/`). `claude_files/spot_sim.py` (spots to light curve, visible-spot period; matches butterpy and
  fleck) and `tools/run_noise_free.py` (3,150 stars, 6,645 runs, resumable). Full run not started. Lead (P80): slow brightness trends may cause declines at 40 d; 8 stars only.
- **2026-12-14: spot counts made independent of rotation period in the noise-free simulator** (Rae; P77). `spots_at_once` replaces activity; covering fraction is recorded; stars get a burn-in of 3 spot decay times; detrending stage added
  (7,405 runs). Spot growth keeps its 2-day minimum and spot lifetimes at 0.3 and 1 d are set in days (2-50 d), after a literature check (`docs/BIBLIOGRAPHY.md`). **SMARTS itself has the flaw** (P81): median spots at once ~3 below 1 d, ~350 beyond 90 d, and amplitude grows with period at fixed activity.
- **2026-12-14: M-dwarf-like stars added to the noise-free experiment** (Rae; P77 stage G, 375 stars). Active M dwarfs are 20-50% covered yet vary little, so the experiment adds many small spots covering 25%, a giant polar spot, and a high-latitude band, with long-lived spots and almost no shear (`spot_sim.random_spots`). Sources in `docs/BIBLIOGRAPHY.md`.
- **2026-12-14: noise-free experiment results** (P77, `reports/2026-12-14_noise-free-results/`). Without noise the pipeline is rarely wrong (1.7% of runs outside the hand-placed patterns) but declines 32%. In 99% of declines the true period was proposed and the comb checks (half-lag, peak positions) rejected it. Spot lifetime in rotations sets success (2% to 95%); the period error's spread falls with spot lifetime and with the number of rotations observed (about 5% to 2% at 15-40 d). Gaps cause declines, not orbit aliases. A cubic detrend lifts 40 d success from 50% to 73%. A finer LS grid gives no gain. Follow-ups P83 and P84.
- **2026-12-14: Rae's decisions on the noise-free follow-ups.** P83 (comb checks that tolerate evolving spots) and P84 (uncertainty from spot lifetime) approved. P80 (long-period detrending) on hold: in real TESS data, long-term trends are probably dominated by sector-to-sector offsets. P78 (finer LS grid) deprioritized until slow rotators are visibly being missed.
- **2026-12-14: P64, first real-TESS test of the ranker** (`reports/2026-12-14_p64-ranker-tess/`; merged, Rae). Frozen model, unlocked 70%. SAP rotators (n=190): ranker 48 right / 28 wrong,
  hand 47 / 18; the SMARTS gain does not transfer. PDCSAP (n=130): 64 / 8 vs 58 / 11. Cause: orbit-locked ramps (~13.7 d), mostly on QLP-only stars, absent from SMARTS noise. Fix P90 approved (real TESS noise for training), third in the order.
  `build_feature_tables.py` now takes `tessval_v1_*`.
- **2026-12-14: P34, `romrot_v0` generator and star table** (`reports/2026-12-14_romrot-v0-build/`; branch `claude/p34-romrot-v0`, in review). 3,375 simulated Roman rotators (2,700 dev / 675 holdout),
  each at F146 17/19/21, regenerated from `datasets/romrot_v0.csv`; strings `romrot_v0_m*`, `romrot_quick_v0_m*`, `romrot_beyond_v0_m*`. Blending from Penny+2019 star counts. Rehearsal (150 star-seasons) clean.
  Even noise-free, 9% of reachable stars' own seasons give a period outside the success window (few rotations, short-lived spots). Full run pending (Rae, ~20 min).
- **2026-12-14: `romrot_v0` on hold; bibliography rule.** Rae: rebuild the Roman rotator set after the noise-free spot fixes (P81) before using it. Every task now adds its sources to
  `docs/BIBLIOGRAPHY.md` in the same commit (CLAUDE.md, write-report skill, HANDOFF brief rules); `$ADS_API_TOKEN` is set for ADS queries.
- **2026-12-14: roadmap reordered after the noise-free results** (Rae). Roman rotator rebuild, spot-count check (P81) and evolving-spot period checks (P83) now come before
  real TESS training noise, so the ranker is retrained once; P84 last. P80 on hold, P78 deprioritized. `docs/TASKS.md` Roadmap.
- **2026-12-14: `romrot_v1` built (P34 rebuild; merged 2026-12-15, Rae).** Roman rotator set on butterpy spots (`tools/make_romrot_v1.py`, `datasets/romrot_v1.csv`, 3,375
  stars paired by seed with v0; strings `romrot[_quick|_beyond]_v1_m<k>` in the scorecard). Constant spot count (P81 fixed), growth >= 2 d, decay =
  max(tau_rot x P, 3-20 d floor), isotropic inclination; amplitude scaled on spot area to hit the target Rvar in the season (long-run scaling left a
  period trend). `spot_sim.py` is now also a dataset generator (docstring). Rehearsal 17/14/5 of 50 vs v0's 22/16/7. Open: lifetime priors (P85),
  amplitude scaling, giant coverage. `reports/2026-12-14_romrot-v1-build/`.
- **2026-12-15: multi-mission design agreed (D6), discussion with Rae.** Layered tool; the ranker should learn no population period prior (P91, before the
  real-TESS-noise retrain; expected fix: log-flat weights, keeping `log_period` unless its SHAP split shows it acts only as a prior); mission config for TESS constants (P92, waiting on the coordinator);
  single-target front door and the "batch is built on single" rule (P93). User-facing plan in the new `docs/PUBLIC_PACKAGE_PLAN.md`, read only when building the public package.
- **2026-12-15: P85, spot lifetimes calibrated to Giles' ACF e-folding time; `romrot_v1b` built** (merged 2026-12-15).
  On 837 noise-free spot_sim stars, Giles' τ_ACF (Eq. 2 fit to lag 2.5 P) depends on decay/P, growth/P and shear only, crossing τ_ACF = decay near 3 rotations;
  `spot_sim.predicted_tau_acf` predicts it to 0.03 dex and is inverted per star. Spot count does not change τ_ACF. v1's realised τ_ACF was 0.15 dex longer than
  nominal, not shorter. **Rae (2026-12-15): spots present at once vary per star, log-uniform 3–100**, in v1b; the report recommends a fixed ~20 (few-spot
  stars fail as declines; giants' coverage reaches 70% at p90). `datasets/romrot_v1b.csv`, strings `romrot[_quick|_beyond]_v1b_m<k>`; v1 untouched.
  `reports/2026-12-15_p85-romrot-lifetimes/`.
- **2026-12-15: P81 and P91 (ranker priors; merged 2026-12-15).** P81 (`reports/2026-12-15_p81-spot-count-features/`): the ranker does not use
  SMARTS's amplitude-grows-with-period trend for the alias choice (amplitude features ~1% of the correct-vs-alias SHAP push); the decline model uses
  amplitude as an SNR proxy (4%), and dropping or decorrelating the features costs 0.03 success. Real TESS rotators show no such trend. Keep them.
  P91 (`reports/2026-12-15_p91-period-prior/`): the period prior is learned from the training mix through many period-unit features (log P rebuilt
  with R² 0.998 without any period column), so dropping `period`/`log_period` doesn't remove it; only training weights do (tilt test). Log-flat
  weights cost 0.01–0.02 success on the SMARTS dev sets; no default change. New: `ranking_model.log_flat_weights` / `decorrelation_weights`,
  `train_ranker_v1.py --drop-features/--query-weights/--weight-tilt/--add-p-over-cadence` (defaults unchanged), `tools/compare_ranker_variants.py`.
  Open for Rae: train P90 log-flat (D6)? Seed noise at the operating point is ~0.01 (P94).
- **2026-12-15: Rae's decisions after P85/P81/P91** (coordinator #4). Keep 3–100 spots in the Roman set; add a second slow-rotator mode with lifetimes
  in days, next to lifetimes in rotations, to measure whether detection needs long-lived spots, plus a giant coverage cap (P96). Keep the amplitude
  features. Train the P90 retrain with log-flat query weights. Mission config (P92): try only the small version; Rae is not convinced by the design yet
  and wants to think through what varies between missions first.
- **2026-12-15: P83, comb checks that tolerate evolving spots** (`reports/2026-12-15_p83-evolving-spots/`, merged 2026-12-15; Rae: adopt as the
  default at the next baseline refresh, batched with other changes; queue in `TASKS.md`). New variant
  `local_evo_l0x` (constants `P83_EVO_*` in `comb_fit.py`). A candidate failing `half_lag_consistency` / `frac_vertex_tol` passes both if its first 2
  half-lag terms are > 0.04 and >= 60% of its first 4 teeth are within tolerance. Wrong candidates fail the half-lag test at k = 1 (2922 of 2980), true ones
  later. dev_medium_clean_v2: success 0.272 -> 0.289 (full-year) and 0.157 -> 0.174 (assigned), wrong unchanged. b_clean: +1 wrong star in full-year, its
  noise source's own period. Gate values are unchanged; only pass flags move. Not the default yet (Rae). Noise-free gain is small: `mean_height_snr`
  blocks those (P97).
- **2026-12-15: Rae: answers at a systematic's period become their own outcome** (P98). An answer matching the noise source's period (or a
  known systematic such as TESS's ~13.7 d orbit) is counted apart from `wrong`, to measure how often systematics cause errors and decide whether
  the catalog runs need pre-conditioning or post-selection. Queued for the next baseline refresh with P83's default switch; settles P83's open question 2.
- **2026-12-15: long-term roadmap agreed; no pre-computed SMARTS light curves in the final ranker** (`docs/ROADMAP_LONG_TERM.md`, Rae with
  coordinator #5). Only the downloaded SMARTS files are excluded; our own SMARTS-style butterpy light curves are fine (Rae's clarification). The final ranker
  trains on our own set: our spot simulations in real TESS noise, realistic periods with log-flat weights, corrected spot counts (P99, replaces P90's
  SMARTS injections). SMARTS stays a cited influence and a development set. Before the freeze: efficiency review (P100) and feature pruning (P101).
  Other periodic variables: see the next entry (superseded).
- **2026-12-15 (P94):** `tools/compare_ranker_variants.py` trains variants with several seeds and applies the two-set rule to the seed mean; single-seed path unchanged.
  Judge ranker retrains with >= 3 seeds. Default model against itself: 95% of 3-seed success differences are below 0.013-0.022 (set/mode), the max-min "resolved" flag fires
  11-28% of the time, and "no regression" passes only ~2%. See `reports/2026-12-15_p94-ranker-seed-averaging/`.
- **2026-12-15: P96 `romrot_v1c` built** (`tools/make_romrot_v1c.py`, `datasets/romrot_v1c.csv`, `reports/2026-12-15_p96-romrot-v1c/`): giants' peak spot coverage capped at 50% by lowering amplitude (spot count stays log-uniform 3–100); `lifetime_mode` rotations/days (days = lifetime constant in days above P = 10 d, Giles+2017 / Basri+2022), both on the same seeds for the 1,875 stars with P > 10 d. Rehearsal (55 slow stars × 3 mags): days 7/5/3 vs rotations 10/7/4 correct at F146 17/19/21; v1b outcomes identical to rotations. The build is not resumable and took ~2 h under contention. Full scorecard is Rae's run (~40 min).
- **2026-12-15 (P96, after Rae's review):** `romrot_v1c` giants over the 50% coverage limit now get their amplitude redrawn from the prior truncated at their maximum (clipping had piled 178 stars up at exactly 50%). Against McQuillan+2014, the romrot F/G/K amplitude priors are 3-5x too low. Rae: drop stellar types in the next Roman set and draw from broad type-free ranges that exceed the literature (P104).
- **2026-12-15: P104 `romrot_v2a` built** (`tools/make_romrot_v2a.py`, `datasets/romrot_v2a.csv`, `reports/2026-12-15_p104-romrot-v2a/`): Roman rotator set with no stellar types; period, amplitude, spot decay time, shear, latitudes and spot count drawn independently from broad ranges, amplitude truncated per star at 50% spot coverage. Dataset strings `romrot[_quick|_beyond]_v2a_m<17|19|21>`. Full scorecard not yet run.
- **2026-12-16: merges and decisions (Rae, coordinator #5).** P94 merged. P96/P104 merged: `romrot_v2a` is the working Roman set, v1c history;
  v2a's lifetime and decay-time choices and its shear/latitude ranges accepted as stated assumptions. P104 was logged on its branch as P97 and
  renumbered (P97 is the early-teeth comb checks). Two-set rule gains a noise tolerance for ranker judgements: "regress" means a change larger
  than the 95% seed-noise range of the default model against itself (P94); deterministic scorecards keep the strict rule (CLAUDE.md).
- **2026-12-16: the ranker finds any periodic signal; type is flagged separately** (Rae, from a side chat with coordinator #5). The ranker answers
  "is there a trustworthy period, and which candidate is it" for any periodic signal and declines only quiet stars, noise and systematics. EBs and
  pulsators enter the training set (P99) labelled with their true period, not as negatives; EBs' true period is orbital (light curves repeat at
  P_orb/2). The type flag (T29) is a separate classifier after the ranker. New scoping task P103 (audit rotation assumptions, probe OGLE-truth EBs
  and pulsators) runs before P99's design is fixed. Fixes a contradiction in `docs/ROADMAP_LONG_TERM.md`. Same day: ambiguous near-sinusoidal EBs
  train on the light curve's repeat period (type flag applies x2); pulsator scope set (P103: Tier 1 gamma Dor, RR Lyr, red-giant SR/OSARG < 100 d,
  delta Sct >= 0.1 d, Cepheids; Tier 2 SPB, Be, beta Cep); out-of-range variables trained as "decline, out of range"; solar-like oscillations
  as "no trustworthy period" + `pulsation`.
- **2026-12-16 (P94 addendum):** multi-seed ranker verdicts use the noise tolerance: both sides pick their target against one fixed cap, and rise / regress / resolved mean
  beyond the null 95% range in `benchmarks/baselines/ranker_seed_null_p94.csv` (rebuild with `--make-null` when the default model or its tables change). The first null test
  was off centre because only the variant re-picked. 3-seed ranges: 0.011-0.020 success, 0.003-0.006 wrong; an unchanged model passes no-regression ~92% per direction.
- **2026-12-16: P102 quiet-star noise selection (merged 2026-12-21).** First step of P99. A 500-cone stratified
  sky sample of TIC stars, Tmag 8–15, gives 18,978 candidates with SPOC or QLP light curves (`datasets/proposed/p102_noise_candidates.csv.gz`;
  class, reasons, coverage signature, all-sky weight). Catalogue classes: 15,272 `quiet`, 1,889 `contaminated_neighbour`, 1,817 `variable` (TARS Table 2 applied; Table 4 not used).
  On a 200-star pilot, 72% of catalogue-quiet stars stay in the noise pool (`quiet` 40%, `systematic_common_mode` 33%), and the kept set keeps the
  13.7 d orbit hump. New survey-agnostic module `claude_files/noise_pool.py`. Its persistence test (joint S/N across independent segments)
  catches 76% of the 34 T20 coherent-quiet misses; top-peak matching caught 26%. Noise pools of 2k / 5k / 10k stars cost 8.5 / 19.3 / 39.3 GB
  uncapped (6.0 / 16.5 / 33.8 GB at a 12-sector cap); more than ~12k needs more cones. Rae chose 10k, no sector cap and one pipeline per star (SPOC only if it covers every sector, else QLP; never mixed). Downloaded: 14,147 stars, 37 GB. EBs and pulsators are kept out as
  future labelled periodic variables (true period), not negatives (Rae, 2026-12-16). `tess_lc` bins mixed cadences by averaging; proposed: inject at native cadence, then bin. Report: `reports/2026-12-16_p102-quiet-stars/`.
- **2026-12-16: P102 batch 1 + variable-neighbour evidence (merged 2026-12-21).** Checks on 1,002 bulk stars (31 cones, every sector, one
  pipeline per star; `tools/quiet_stars/bulk_checks.py`) keep 65.6% (pilot 71%), so the 10k draw gives ~9,300 noise stars. The persistence test
  holds with many segments (kept fraction flat in segment count). The excess-noise flag partly catches cone-wide sector systematics;
  a proposed rule (not applied) would return 48 stars. 753 of 14,147 drawn stars are SPOC; 2,510 switch to QLP. Variable neighbours leak well
  beyond the ΔG < 4 cut (neighbour's period found in 75/63/52/38% at ΔG <2/2–4/4–5.5/5.5–7 vs 15% by chance; `nb_variables.py`). The cut, the
  excess-noise rule and running the other 13,145 stars wait for Rae. Report: `reports/2026-12-16_p102-quiet-stars/`.
- **2026-12-16: P103 scoping, what breaks for EBs and pulsators** (`reports/2026-12-16_p103-periodic-vars-scope/`,
  merged 2026-12-21). Nothing clips points; eclipses survive the 30-min regrid (median depth kept 0.82). On the 33
  unlocked TESS EBs (existing run) the label-rule period is proposed for 28 but passes the comb gates for 8; 21 are declined (19 of them P_orb > 3 d):
  the parabola-tooth gates (`mean_height_snr`, `frac_positive_heights`, `half_lag`) reject the narrow eclipse ACF spikes. Delta Sct below ~0.125 d
  can't be fit on the 30-min grid (comb window < 4 points). RRab, gamma Dor and T2CEP probe stars were correct; the ellipsoidal landed at P_orb/2.
  `ranking_model.is_nonrotator` would make EBs and pulsators negatives, so P99 needs class-aware truth (`label_period`). TESS EBs are 56% detached
  with unequal eclipses, 21% contact/ellipsoidal and 13% near-equal (Prša+2022). Probe (30 stars, round 2 with Rae's OK): 14/19 pulsators
  correct, 8/8 contact/ellipsoidal/near-equal EBs at P_orb/2, 0/3 detached-unequal EBs. Short-period floor = 6 x grid cadence (TESS 30 min:
  0.125 d; Roman: 0.05 d); recommended cadence-dependent `p_min` + "decline, out of range" below it, 10-min pass later (P106). Detached-EB gates vs ranker: P105.
- **2026-12-17: light-curve sources (Rae).** QLP is out for the final training set and catalog (a comparison point only). Robby's TGLC-like pipeline
  is in: access agreed, a ~1k quiet-star TIC list for him is due 2026-12-17 (P110), and rotation-recovery findings go back to him. Cutout-based
  reductions and the full catalog run move to the Roman Research Nexus / TIKE (P111). P107 phase 1: merged 2026-12-21.
- **2026-12-17: P102 noise pool (merged 2026-12-21).** Full light-curve checks on all 14,147 drawn stars (476 cones, 4.8 h, v3 rules:
  `contaminated_neighbour` only when the star's own light curve shows a catalogued variable neighbour's period; excess noise shared by
  the cone discounted, Rae 2026-12-16). 9,445 kept (66.8%; `quiet` 2,991, `systematic_common_mode` 6,454, almost all QLP);
  `datasets/proposed/p102_noise_pool_v3.csv.gz`. SPOC stars keep 85%, QLP 66%. Rae (2026-12-17): common mode capped at 1/3 per coverage
  stratum, 1/2 in CVZ and single-year 200 s (`noise_pool.cap_class_share`): pool 4,257 (3,635 QLP, 622 SPOC). Rae leans away from QLP for the final catalogue, so the
  final noise pool will be redrawn from the chosen pipeline.
- **2026-12-17: P107 phase 1, light-curve pipeline census** (`reports/2026-12-17_p107-pipeline-phase1/`, merged 2026-12-21).
  TARS covers 95% of its T < 16, < 500 pc targets (49% >= 4 sectors); QLP 50%, TESS-SPOC 23%, other HLSPs only parts of S1-26. TARS files have bad
  cadences pre-removed (98.9% of SPOC-good kept, 87% of default-flagged dropped), sector jumps ~4x smaller than SPOC SAP, white noise ~2x higher
  (`APERTURE = 1`), long-period power 9-16x below SAP/QLP (systematics or signal: phase 2). Only 21% of the P102 pool lies inside TARS's selection.
  Own reductions: CPU cheap, TESScut access dominates. `tess_lc` reads TARS files; QLP `DET_FLUX` refused. Follow-ups P108, P109.
- **2026-12-20: P110 TIC list for Robby, part 1 (Tmag 8-15; merged 2026-12-21).** 861 stars (125 per 1-mag bin, 111 at 8-9), all 28 sky
  cells, at most 5 per cone (10 in the CVZ), stars with 13+ sectors first, then probability proportional to sectors
  (`tools/quiet_stars/robby_list.py`, `datasets/proposed/p110_robby_tic_list.csv` + `p110_robby_tics.txt`). Part 2 (Tmag 15-16, 125
  catalogue-only stars, every sky cell >= 2 then many-sector first) added 2026-12-20: 986 stars in all; 8-15 unchanged.
  Bug found: the CfA VizieR mirror's outage pages were cached as empty results in the P102 parent build (38 queries, 29 cones); now
  rejected and retried (`catalogs.check_asu`); the list uses re-vetted classes for those cones.
- **2026-12-20: P102 pool v3.1 (merged 2026-12-21).** The 345 drawn stars in the 14 affected cones re-vetted (`tools/quiet_stars/revet_pool.py`,
  `datasets/proposed/p102_noise_pool_v3_1.csv.gz`): 1 star becomes `variable`; the 37 stars with newly found variable neighbours were
  leak-tested on their light curves (`--leak`): no class changed. Pool 4,256 (v3: 4,257); v3 membership kept, not redrawn.
- **2026-12-21: new workstation (M5 Pro) checked; histogram tie order fixed (Rae: keep longer first).** Native env `ss_arm64` (`environment_arm64.yml`, conda-forge
  OpenBLAS); determinism tests pass; 12 exact-match tests now accept 1e-12 relative rounding between CPUs (`tools/table_match.py`). `guess_pairwise_histogram` left tied support counts to NumPy's
  CPU-dependent sort; ties now go longer period first (stable sort). Reproduces the `_v9` success and wrong rates except one star. `reports/2026-12-21_histogram-tie-order/`.
  `CLAUDE.md` and `LOCAL_SETUP.md` now describe this machine and env; the worker limit is now 6 (was 3): 1.5x faster, identical results at 3, 6, 9 and 12.
  Other periodic variables enter training with their true period, not as negatives (Rae, 2026-12-16; line corrected 2026-12-22), and as type flags (T29) in the catalog.
- **2026-12-21: P102, P103 and P107 phase 1 merged; two decisions (Rae).** The shortest period searched will depend on cadence (P103 recommends 6 x cadence: 0.125 d
  on TESS's 30-min grid, 0.05 d on Roman's); not implemented yet (P106). `unpopular` and `tglc` may be installed, in their own env (P109). Still open: the
  phase-2 pipeline candidates (P107), gates vs ranker for detached EBs (P105), the near-equal EB label (P103 report, question 2).
- **2026-12-21: Robby's list redrawn, even in Teff; Gaia matching fixed; TIC giant label dropped (Rae).** 999 stars, 8 per 0.25 mag in each of four Teff
  bins from < 4000 to 7000 K plus 1 hotter (`robby_list.py`); 276 are catalogue-only, since QLP covers only cool dwarfs past Tmag 13.65. Tmag 8-10 stays short.
  `build_parent.target_gaia` had trusted DR2 ids reused in DR3; `rematch_gaia.py` reran all 121,412 stars: no noise-pool class changes. The list now
  has Teff, radius and expected neighbour light. Section P110 of `reports/2026-12-16_p102-quiet-stars/`.
- **2026-12-21: next steps agreed (Rae).** Order in `docs/TASKS.md` ("Next up"): own light-curve pilot with `unpopular` and TGLC, published CDIPS as a
  comparison (P109, P112), and a SPOC-only quiet-star list (P113); then `_v10` with the small mission config (P92) and cadence-dependent shortest period
  (P106); then an EB second look on declined stars only (P114, P115; rotators first); then the SPOC ranker and the variable classifier (T29).
- **2026-12-21/22: SPOC-only quiet-star list (P113, P116, P117; merged 2026-12-22, Rae).** `datasets/proposed/p113_spoc_quiet_stars.csv.gz`: 2,807 of 3,785 stars with TESS-SPOC full-frame light
  curves pass on their SPOC sectors only (943 with 4+ sectors, 372 with 13+; an eclipsing binary the screen missed, TIC 233738966, was dropped by hand after the merge, Rae). `bulk_checks.py --pipeline spoc --persist-min-frac 0.3 --topup`; the P102 default is unchanged. **Found:** the persistence
  test's chance-rejection rate grows with the number of sectors (1% at 5, 26% at 16, 68% at 32), which P102's report had missed. **Rae (2026-12-21): a period must appear in 30% of the sectors;** stars whose
  QLP period shows in their SPOC data are dropped (121, rows kept; Rae, 2026-12-22: including 17 that QLP called variable); 522 multi-sector stars were added, and the 384 passing
  ones without QLP data to test are kept (Rae, 2026-12-22). Lesson: `excess_rms` fits its reference over the whole run, so adding stars moved the noise threshold
  of the others (16 class changes); `fit_on` pins it to the original sample. In SAP flux 54% of the passing stars have a persistent signal, nearly all shared with neighbours, but above ~4 d sharing cannot
  tell systematics from rotation. `reports/2026-12-21_p113-spoc-quiet-stars/`.
- **2026-12-21: `unpopular` and TGLC timed (P109, draft).** `reports/2026-12-21_p109-lc-timings/`. One-pixel `unpopular` with TARS settings matches the published
  TARS light curve of one star to 0.005 ppt in three sectors, so TARS-like light curves can be made for stars TARS lacks. TGLC's cost is per field, not per star.
  `ss_lcpipe`'s OpenBLAS ignores `OPENBLAS_NUM_THREADS`: pin with `determinism.pin_blas_threads()`.
- **2026-12-21: light-curve pilot prepared, not run** (P112, `reports/2026-12-21_p112-lc-pilot-prep/`). `tess_lc.load_tess_star(keep_levels=True)` keeps level changes
  between sectors (TESS-SPOC only; default unchanged): published QLP, TARS, TGLC and CDIPS files have lost the level. 40 stars in `datasets/proposed/p112_pilot_stars.csv`,
  measurements in `tools/lc_pilot/`. On one star `unpopular` with TARS settings removed half or more of 60-120 d signals; its polynomial term keeps them.
  **Rae: TGLC only on the three most crowded rotators** (no cleaner than `unpopular` on P109's star, at 70-210x the CPU). Run the next night (next entry).
- **2026-12-22: light-curve pilot run** (P112, draft, `reports/2026-12-21_p112-lc-pilot-results/`). 40 stars, 2% sinusoids injected into the pixels. `unpopular` 3x3 without the polynomial
  term found all 10 cluster rotators and 15 d in 26/30 injections, but 30 d in 13/30 and keeps under 15% of 60-120 d signals; with it, 30-120 d keep 97-99% but 15 d is found in 1/30 (false
  trends, 2P). TGLC on three crowded rotators: noisier, ~290x the CPU per star-sector, truer amplitudes. Own apertures leave ~5% level steps between sectors (SPOC 1.8%). Follow-ups P122, P123.
- **2026-12-22: large downloads are logged in `docs/DATA_LOG.md` (Rae).** Search it before downloading, run big downloads one at a time, and propose moving
  the data to Data_Vault or deleting it when the task ends.
- **2026-12-22: reports now open with a "Key Question/Problem" section (Rae)**, above the TL;DR, so the purpose of a session is easy to recall. `write-report` skill and `tools/new_report.py`; the old
  "Question / goal" section became "Task and goals" (IDs and scope only). Existing reports are unchanged.
- **2026-12-22: brightness assumed for injections** (P131, draft, `reports/2026-12-22_p131-injected-brightness/`). 176 stars in the pilot cutouts are 9% brighter (median 1.086, 16-84% 1.05-1.11) than 15,000 e-/s
  at Tmag 10, so signals injected with the real PRF were ~8% weak. P112/P122/P124 amplitudes are right in 3x3 (their Gaussian cancels it); fractions kept are not affected. The first estimate (14%) had used the faintest pixels as background: fit the local background instead. **Default raised to 16,300 e-/s (Rae)**; to match the pilot pass `GaussianPSF()` and `zero_point=15000` together.
- **2026-12-22: reusable pixel injection** (P126, draft, `reports/2026-12-22_p126-pixel-injection/`). `claude_files/pixel_injection.py` + `tools/injection/`; bit-identical to the pilot through
  `unpopular`. The official TESS PRF (`TessPRF`, MAST files in `data/tess_prf/`, 184 MB) matches real stars far better than the 0.8-px Gaussian (misfit 0.68% against 1.65% per pixel, 43
  star-sectors); **default since 2026-12-22 (Rae)**, `GaussianPSF()` with `zero_point=15000` for comparisons with the pilot; it changes injected amplitudes by +8% (1 pixel) and -4 to -5% (3x3) but not
  fractions kept within sectors (<0.01). The pilot's `between` (difference of sector medians) is unreliable; use `between_paired`.
- **2026-12-22: `unpopular` tuned for 7-30 d** (P122, draft, `reports/2026-12-22_p122-unpopular-tuning/`). Protocol fixed first; 8 stars to tune, 7 held out. Regularisation 1 with 200 blocks beats the current setting
  (203 vs 194 of 252 injections); adding a polynomial version and taking the stronger answer gives 218. 1-d signals unharmed. False periods of the polynomial settings gather at the 13.7-d TESS orbit. A shortlist for an
  evolving-spot test (P124), not adopted. `tools/lc_pilot/fast_unpopular.py` solves all injected versions at once (the correction is linear in the target's flux). **Rae:** TGLC paused until Robby's pipeline can be compared.
- **2026-12-22: outdated documents corrected (Rae).** Roman's longest searchable period is **24.8 d** for a 71-d season (`coverage.searchable_range`), not 35.5 d: the ACF's reach is 0.7 of the season. The Roman sets'
  "P <= 35.5 d" groups therefore hold stars at 24.8-35.5 d that the pipeline can only decline; sets and past reports unchanged. `METHODOLOGY_NOTES.md` now describes the current period limits, solver and checks.
- **2026-12-22: false periods on 100 quiet stars** (P124, merged, `reports/2026-12-22_p124-false-periods/`). Current `unpopular` version 0 of 100 (95% range 0-4%), triple 15 of 100, 13 of them within ~10% of 0.5, 1 or 2 TESS
  orbits and all from a single one of its versions. By the rule fixed beforehand the triple is not worth it. **Rae: stay with the current version, drop the triple.** Lesson: look for orbit systematics at 7 and 27 d too, not only at 13.7 d. Slow rotators stay open (P128).
- **2026-12-22: `unpopular` shortlist tested on evolving spots** (P124, draft, `reports/2026-12-22_p124-evolving-spots/`). Success at 7-30 d: current 44%, A + B 52%, A + D 55%, triple 57%, no pixels 71%. The rule fixed
  beforehand keeps the current version (A + B, A + D lose 1-3 d rotators; the triple adds bad answers, though it is right as often when it answers). Lesson: steady sinusoids hid the fast-rotator loss; test settings on
  evolving spots, with a no-pixel run as reference. Nothing adopted; Rae decides on the triple and on 200 more quiet stars (94 GB).
- **2026-12-22: `_v10` baselines installed (Rae); `_v9` kept as history.** `reports/2026-12-22_v10-refresh/`. (1) `local_evo_l0x` is the default comb variant (P83): success +0.9 to +1.7 points in
  the four dev runs; wrong stars +3 / +1 on `dev_medium_b_clean`; **Rae (2026-12-22): adopt it anyway**. (2) Shortest period searched and reported = max(6 x cadence, 1 h), defined in
  `coverage.shortest_period` (P106). (3) `claude_files/mission.py` holds name, systematic periods and sector length (P92). (4) Wrong answers are split into systematic
  and other; goals judge the total (P98). Lesson: `guess_wavelet` measures its noise level over its whole trial grid, so changing the grid's range changes which peaks survive.
- **2026-12-22: eclipse second look on declined stars, tested and not adopted** (P135/P136, draft, `reports/2026-12-22_p135-eb-sample/`). 295 EBs and pulsators, tuning and judging halves fixed first.
  Unequal-eclipse EBs: right period proposed for 100 of 115, passes the checks for 42; the P83 default changes no answer. The second look adds 10 right, 4 double and 0 wrong EB periods on the judging
  half, but wrong dev stars rise 15 to 26, 20 to 27, 35 to 50 and 20 to 32, and 18 of 2,841 quiet stars gain a period. Relaxing the comb gates is worse. `claude_files/eclipse_look.py` stays off.
  One EB found in the quiet pool and one in a SMARTS noise source (P138). **Rae: leave EBs to the ranker**; near-equal eclipses keep the label P_orb/2; the quiet star leaves the pool.
- **2026-12-22: eclipsing stars left in the quiet pool** (P138, draft, `reports/2026-12-22_p138-quiet-star-eclipses/`). The old screen keeps one sector per star, often one with a single eclipse, and so misses orbits beyond ~12 d. New separate check
  `claude_files/eclipse_screen.py` (61 of 62 known binaries, 11 of 300 quiet stars flagged): of 2,807 pool stars 4 have real dips, 2 are doubtful; nothing removed yet, Rae decides. All 4 were in the saved own rankers' training and quiet test stars, but false-period counts do not change.
  Lessons: SAP needs SPOC's scattered-light flags (`quality="hard"`) for any dip search; never rank on astropy BLS `depth_snr` (uninitialised where no dip fits), use `power`.
- **2026-12-22: noise source TIC 10002408980 flagged, and `check_goals.py` guards wrong answers (Rae).** It is an eclipsing binary (2.817 d). Judging sets are now `dev_medium_clean_v3` (851) and
  `dev_medium_b_clean_v2` (996), `dev_small_clean_v3` (44) for quick checks; `_v10` baselines rescored, not rerun, wrong stars unchanged (15 / 20 / 35 / 20). The scorecard refuses the older lists.
  Sources flagged after T20 go in `benchmarks/noise_exclude_extra.csv`. The regression guard watches `final.overall.wrong`: 1-3 more wrong stars in a run warn and Rae decides, 4 or more fail (Rae, 2026-12-22, replacing the same day's "any rise fails"); it also prints the total rise since the `_v10` baselines. Tuning keeps the strict rule.
- **2026-12-22: SPOC training set designed, not built** (P99, draft, `reports/2026-12-22_p99-spoc-training-design/`). Only 22% of SPOC stars can be searched to 13.7 d (4% to 30 d), so slow signals go mainly on many-sector stars.
  PDCSAP could remove up to 28% of a 10-d signal and 59% at 13.7 d (upper bound from trends recovered from stars on the same CCD), so injecting into finished PDCSAP is too kind to slow rotators. Rae decides on the pilot (P139) and the pass and reject limits.
- **2026-12-22: SPOC training-set pilot** (P139, draft, `reports/2026-12-22_p139-spoc-pilot/`). 300 quiet stars, SAP and PDCSAP. Stop rule 3 fired in PDCSAP: 9 more wrong than the current ranker on
  130 real rotators, because it declines too rarely; at the same quiet-star limit it is ~6 right behind in PDCSAP and ~5 right ahead (3 more wrong) in SAP. SAP has false 13.7-d periods on 4 of 100 searchable quiet stars, PDCSAP none. Full build waits for Rae.
- **2026-12-22: PDCSAP removes about three quarters of rotation signals at 12-24 d** (P140b, draft, `reports/2026-12-22_p140-pdc-loss/`). 195 Kepler rotators against Kepler's amplitudes: kept 0.91 at 5-8 d, 0.78 at 8-12 d,
  0.27 at 12-16 d, 0.22 at 16-24 d; not measurable beyond. Larger than the design's supposed worst case. SAP shows no drop up to 24 d, but with wide intervals.
- **2026-12-22: training on 1,493 real SPOC stars does not beat the current ranker** (P139 step 2, draft, `reports/2026-12-22_p139-spoc-step2/`). Same quiet-star limit, 130 real rotators, right / wrong: PDCSAP 63 / 21 against 67 / 16;
  SAP 58 / 18 against 47 / 14, but it fails the committed stop rule. Best overall: the current ranker on PDCSAP. No full build recommended; flux and one last test with weakened signals wait for Rae.
- **2026-12-22: PDCSAP reports many slow rotators at half their period** (P139 last tests, draft, `reports/2026-12-22_p139-last-tests/`). Current ranker on 195 Kepler rotators (1-40 d), quiet-star limit, right / wrong: below 10 d SAP 64 / 7, PDCSAP 75 / 8 (testable stars);
  above 10 d SAP 10 / 3, PDCSAP 8 / 11. No clear preference overall. A cut at 10 d reported period does not remove these errors. Training with weakened signals failed its fixed rule (it had to beat the SMARTS-trained ranker on both test sets).
- **2026-12-22: our own training light curves from now on (Rae).** We leave the pre-computed SMARTS light curves behind. They have too many known problems, even though the ranker trained on them scores slightly better today. Our own training light curves (our spot signals in real quiet TESS stars) are the starting point, with their flaws, and we improve from there. The SMARTS-trained ranker is a comparison, **not a bar our own ranker has to clear**. This replaces the "stop" that followed from the P139 rules. Next steps: P141.
- **2026-12-22: directions for TESS and Roman (Rae).** (1) TESS: keep working on **real** stars with a wide range of ideas (pre-treatment, features, candidate selection, a second look after ranking); the pipeline's current structure is not fixed (P147). (2) The Roman ranker is preliminary and is rebuilt on real Roman noise once we have it (P145); no ranker or training set is built on the M13 or LMC commissioning data, which probably won't resemble Season 1; scoping them is on hold, at most for file formats (P146).
  (3) SAP and PDCSAP: report periods found in only one, and PDCSAP periods near or above 10 d, with a flag, instead of withholding them (P144). First look on 195 Kepler rotators: PDCSAP's half periods sit at a *reported* 8-10 d (14 right, 11 wrong), so the flag should start at about 8 d.
- **2026-12-22: first full Roman scorecard** (P145, draft, `reports/2026-12-22_p145-roman-scorecard/`). `romrot_v2a`, no ranker. Stars up to 24.8 d, F146 17 / 19 / 21: right period for 47% / 41% / 28% (correct 32% / 27% / 19%), 98-99% of reported periods right.
  Failures come from amplitude / noise below ~0.3 and spots lasting under ~5 rotations. About 700-770 stars per magnitude are declined with the right period fitted, but part of that is luck: a ranker's ceiling is about 68-70% / 61-63% / 47-48%.
  84 of 100 false periods are below 0.35 d, mostly on slow rotators (P155). Lesson: check "right candidate in the list" against chance before calling it headroom (P156). Merged; its six runs are the Roman baseline, `benchmarks/baselines/romrot_*_v10` (Rae).
- **2026-12-22: own TESS rankers saved, and where they lose real rotators** (P141 part 1, P147 step 1, draft, `reports/2026-12-22_p147-real-star-losses/`). `runs/own_ranker_v0/{sap,pdcsap}`, rebuilt by `tools/own_ranker/train.py`. Of 325 known rotators 176 are right in at least one flux;
  83 of the other 149 are too slow for the search range, 40 ranked too low or declined, 19 not visible, 7 never proposed or lost in the fit. Matched in period, amplitude and sectors, PDCSAP does as well on real stars as on fakes (45% / 47% right), but gives more wrong answers (11% / 3%).
  Same period in both fluxes: 125 of 143 right, 1 of 1,493 quiet stars. Lesson: a sine-fit amplitude does not measure visibility in SAP (drifts leak in); use the share of variance after removing slow variation. Nothing adopted; trials P151-P153, fresh stars P154.
- **2026-12-22: preliminary Roman ranker** (P145, P156, draft, `reports/2026-12-22_p145-roman-ranker/`, `tools/roman_ranker/`). Trained on 2,000 new simulated stars (`datasets/romrot_ranker_v0.csv`, no overlap with `romrot_v2a`), plan and models committed before judging. Stars up to 24.8 d, F146 17 / 19 / 21: right period
  for 59% / 53% / 37% (hand-set checks 47% / 41% / 28%), 85 bad answers instead of 100 in 9,000 light curves, false periods below 0.35 d on slow rotators 81 to 0, five seeds agree. Lucky matches in the labels hardly matter, but no-signal stars must stay in training. Doubling the training stars adds 0.7 points, so no larger set is
  recommended. White noise only: redo on real Roman noise (swap `noise.py`, run `run_all.sh`). **Adopted as the working preliminary Roman ranker, strict (main) decline limit (Rae, 2026-12-22);** pipeline defaults unchanged. Next: less ideal noise (P158). Retesting M dwarf-like spot patterns is not a priority (Rae).
- **2026-12-22: the Roman ranker on less ideal noise** (P158, draft, `reports/2026-12-22_p158-roman-ranker-noise/`, `tools/roman_ranker/{NOISE_PLAN.md,stress.py,unseen.py}`). Trends, jumps, outliers and gaps do not make it report false periods; noise correlated over 0.1-3 d does (227 of 848 no-signal light curves, 2 on white noise).
  Retrained on mixed noise (`runs/roman_ranker_noise_v0`), test stars with all five types: bad answers 207 to 75 at the strict limit, right periods 37.3% to 37.2%; cost on white noise 1 point. 31 of 848 remain with correlated noise alone (P160). Noise levels are guesses. Lesson: a limit tied to the hand-set checks' errors loosens
  as the noise gets worse; fix the number instead. Binaries come out at half the orbital period in 60 of 100, with high confidence. Adoption waits for Rae.
- **2026-12-22: the Roman ranker retrained on mixed noise is the working one, with its strict limit (Rae).** `runs/roman_ranker_noise_v0/`, limits in `tools/roman_ranker/frozen_roman_ranker_noise_v0.json`; replaces `roman_ranker_v0`. It is still fooled by noise correlated over hours to days (31 of 848 no-signal light curves at the middle level; hand-set checks 9), and telling that from rotation (P160) waits for real Roman data (Rae). Outliers (P161) and the coarse long-period search (P157) come first.
  Fresh TESS rotators merged too: 285 development and 285 judging stars (`tools/own_ranker/fresh_stars.csv`, `data/p147/`); never tune on `judge`. Lesson: test files run in separate processes can hide module-name clashes; run the full suite in one process before a push.
- **2026-12-22: SAP and PDCSAP together beat either one; a simple rule does it about as well as a new ranker** (P151, P144, draft, `reports/2026-12-22_p151-two-flux-ranker/`, `tools/own_ranker/{PROTOCOL_TWO_FLUX.md,two_flux*.py}`). 285 fresh judging stars, scored once, 21 of 1,493 quiet stars allowed, right / wrong:
  SAP 103 / 26, PDCSAP 101 / 23, simple rule (both agree, or one very confident) 115 / 25, two-flux ranker (`runs/two_flux_v0/A`) 118 / 24. Recommended: the simple rule; waits for Rae. On all 570: both agree 172 of 196 right, SAP only 43 of 69, PDCSAP only 19 of 26.
  Our own PDCSAP ranker rarely reports half periods (4 of 241), so the 7 d half-period flag is not useful as such. Lesson: 22 of the 30 periods wrong in both fluxes are real signals below 1 d on slow rotators, so agreement does not prove rotation. Both fresh sets have now been seen for this comparison. False periods on 770 quiet stars never used in training (P165): simple rule 9, two-flux ranker 15, 11 expected.
- **2026-12-22: list of real eclipsing binaries and pulsators for training drafted and downloaded** (P142, draft, `reports/2026-12-22_p142-variables-list/`, `tools/periodic_training/`). 300 EBs, 200 pulsators, 106 spares; every period confirmed by a second catalogue; 2,707 TESS-SPOC files, 1.62 GB, in `data/p142/lc` (Rae's OK). Labels checked in the light curves (P171): 565 of 606 confirmed, 19 swaps proposed; only 4 of 25 red giants repeat at their label. Per-sector scaling destroys periods above ~27 d, and one file (TIC 120893542, sector 81) has a near-zero flux level.
  Lessons: the TESS EB catalogue contains transiting planets (screen on VSX type EP and the TOI list); "near-equal" depths do not mean the light curve repeats at P_orb/2 (13 of 45 in P135 have eclipses off the half-way point, P170). MAST's `Mast.Tic.Crossmatch` matches 300 positions to TIC ids in 12 s; its search by Gaia id times out.
- **2026-12-22: outlier removal and finer long periods for Roman, as options** (P161, P157, draft, `reports/2026-12-22_p161-p157-roman-outliers-long-periods/`, `tools/roman_ranker/{FIXES_PLAN.md,fixes.py,shapes.py}`). `preprocessing.clip_outliers` and `guess_lombscargle(long_mode=...)`, both off by default; default results unchanged (`tests/test_roman_fixes.py`).
  Judged once on 3,000 new stars with all five noise types: outlier removal 35.6% to 38.5% right, bad answers 69 to 82 (limit 81, missed by one); finer long periods 152 to 167 right at 10-24.8 d, nearly all only within the star's own spread; both retrained 39.8% but 106 bad. Suggested: outlier removal yes, the other two not yet; waits for Rae.
  Lessons: running-median clipping removes up to 49% of the points of fast or strong signals; a bad-answer limit counted against an unfixed ranker is hard on a fix, because the unfixed one declines more.
- **2026-12-22: four results adopted (Rae).** (1) The simple rule on SAP and PDCSAP is the working TESS method, with flags for agreement, possible factor of 2 and periods below 1 d (`two_flux.report`; P151, P144). From 1 d up, 201 of its 217 periods on the fresh rotators are right; below 1 d, 28 of 52.
  (2) Real binaries and pulsators for training: 19 swaps, 21 red giants left out, 300 + 184 stars (`p142_training_vars_final.csv`). (3) Six stars with dips left the quiet pool: 2,801 pass (P138).
  (4) Outlier removal is on in the Roman scripts, although it missed the plan's limit on bad answers by one; **to be re-evaluated on real Roman data** (`tools/roman_ranker/working.json`). The finer long-period search and the retrained ranker are not adopted.
- **2026-12-22: literature on stars with two periodic signals** (P174 stage 1, `reports/2026-12-22_p174-two-signal-literature/`). Published rates run from 2% to 77% of periodic stars, mostly because of the definition; 2-17% if the periods must be well separated. Causes depend on star type; the share from neighbours is unknown for ordinary TESS rotators.
  Nothing injected or measured. Lessons: TARS judges second peaks without removing the main signal, so it finds almost none on fast rotators; VizieR's columns for Santos et al. 2019 Table 5 are mislabelled (`Sph1` is the second period). Stage 2 waits for Rae.
- **2026-12-22: second signals in 480 real rotators** (P174 stage 2, `reports/2026-12-22_p174-two-signal-real-stars/`, code `tools/two_signals/`). 30 of 477 (6.3%) have a clear second period; for 19 of the 30 a neighbour within 3 arcmin has the same period (Gaia DR3 variables, TARS). Kepler light curves of the 25 clear cases in the Kepler field: 24 signals gone, 1 unclear, none confirmed as the star's own (0 of 361, below 1.1%); all 19 neighbour matches held. The period was then found in the neighbours themselves (Gaia 20 of 20, Kepler 8 of 8). On K2 stars with two known periods the search finds the second in 9 of 12 like our rotators, 30 of 67 in all. K2 lists none of the second periods of our cluster rotators it measured (0 of 13). The rotator lists are preselected against real two-signal stars, so this is no rate for ordinary stars.
  Not blind: the first rules gave 18.7%, about half of it leftovers of an evolving main signal. Lesson: a false-alarm limit set on quiet stars can't warn of such leftovers. Match periods against Gaia variables, not only TARS, which lists rotators only. No rates proposed for training stars yet.
- **2026-12-23: most wrong TESS periods below 1 d are a neighbour's light** (P164, `reports/2026-12-23_p164-short-periods/`, `tools/short_periods/`). Of 24 wrong ones among 52, 19 are a variable star 24-141 arcsec away (16 shown by two or more tests),
  3 are published K2 rotation periods of cluster stars, 2 are unknown. A wave below 0.53% (limit from the development stars) marks 9 of 10 development and 11 of 14 judging errors and no right answer, but it would also mark many real fast field rotators, so it may only warn.
  A second look recovers 2 of 21. The proposed flag split is not adopted (Rae). Lessons: a neighbour beyond ~80 arcsec can enter through the background correction, upside down; light centred on the star does not rule out a neighbour;
  the ranks saved in `runs/p151/scored_*.pkl` are out of date (compute them again); 9 of 15 quiet stars with a period below 1 d are red giants. Not a blind test.
- **2026-12-23: second periods stay out of the training stars for now (Rae).** The checks behind it are written up for the paper in `docs/METHODOLOGY_NOTES.md` 6.6, and
  the sources of both studies (P174, P164) are in `docs/BIBLIOGRAPHY.md`. The catalogue-based short-period flags proposed in P164 are **not adopted**: a
  contamination check must rest on our own analysis, stay separable from single-star runs, and scale its search distance by mission (D9, P180). Both reports are merged; the check's settings get their own section, apart from the small `mission.py`.
- **2026-12-23: a neighbour check from our own data, first round** (P180, draft, `reports/2026-12-23_p180-neighbour-check/`, `claude_files/neighbour_check.py`, `neighbour_settings.py`, `tools/neighbour_check/`). Optional, connected to nothing. For each Gaia star nearby it calculates from
  brightness, TESS light spread, aperture and background pixels whether it could make the signal, and tests whether the centre of light and the background move as that star would make them. Counted once: 15 of 19 neighbour cases caught (cheap flags alone 12), 0 of 125 right signals flagged. Beyond ~80 arcsec it says "not this star" but
  names many candidates. None of the 16 wrong, half or double periods of 1 d and longer is flagged; at most one or two are contamination. Not blind, and no test yet on weak real fast rotators (P181). Lessons: SPOC light-curve files mark aperture (2) and background (4) pixels, and with the PRF predict the centre of light to 0.05 pixel;
  a comparison of stars after a full run would miss most TESS sources, which are too faint to have light curves; a short list of named sources can still be wrong.
- **2026-12-23: the neighbour check on weak, real, fast rotators** (P181, same report). 50 Kepler stars, limits unchanged: 2 of 40 signals seen in TESS are wrongly blamed on a neighbour (1-17%), "unclear" by the rule set beforehand. 0 of 24 down to Tmag 13.5, the range of the first round; 2 of 16 fainter. **Rae: keep it as an optional, unconnected remark for stars brighter than Tmag 13.5;** fainter stars read "not checked" (`faintest_tested`).
  Lesson: both signals do come from the star; the light model fails in crowded fields around faint stars, which shows as a miss of the measured centre of light and could be tested by the check itself. Single sectors blame a neighbour wrongly in 6% of tries for weak signals. TESS-SPOC files grow from 0.16 MB (sectors to 26) to 0.41 (27-55) and 1.2 MB (from 56), and only about a sixth of the Kepler fast rotators have two or more sectors: price downloads per sector range.
- **2026-12-23: neighbour check merged; faint stars are an open issue (Rae).** Optional and unconnected, TESS-SPOC down to Tmag 13.5. The brightness limit is a stopgap: before the catalogs or the tool ship we need an answer for fainter stars and for other light curves
  (Roman, Robby's), possibly a likelihood that the signal is the target's, a neighbour's or a blend's (P191).
