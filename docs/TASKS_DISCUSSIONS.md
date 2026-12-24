# Open discussions (Rae to decide; not ready for an agent)

Split out of `docs/TASKS.md` on 2026-11-13 to keep the board short (agents read only the section they need). Coordinators read these only when a task depends on one.

---

### D1. Report the searched parameter range ("no periodicity below X d")
- **Raised:** 2026-10-14 (from T16d). Rae likes it: it tells an astronomer what
  range of period space the data and pipeline effectively searched.
- **Leaning:** a reported output (e.g. a per-star `searched_period_range` plus
  "no significant periodicity in [a, b] d"), **not** part of scoring.
- **Update 2026-10-22 (D4 decided):** the upper end of the range is **R/2**, where R is the ACF reach. T16c computes it per
  batch (`searchable_range`); for multi-batch stars, see T16h. What "no significant periodicity" means statistically
  is still open.
- **To decide:** how to define the range (sampling/Nyquist, longest contiguous span,
  ACF valid-pair coverage, T16c's `max_period(coverage)`), what "no periodicity"
  threshold means statistically, and the output format.

- **Related:** Astraea (Lu+2020) shows what can be inferred about periods beyond the
  searched range from short light curves plus stellar parameters.

### D2. Combining widely separated sectors in real data
- **Raised:** 2026-10-14. SMARTS spans one year, so the pipeline has never seen
  multi-year gaps (e.g. a star observed in Cycle 1 and again in Cycle 3+).
- **To decide, before running on real TESS data:**
  - analyze each observing season separately and combine the results, or run on
    the stitched light curve (spots evolve, so phase coherence across years is lost);
  - how to treat inter-season normalization offsets;
  - how much the window function's clumping (see the window_function figures and
    PROJECT_CONTEXT changelog 2026-09-01) affects long periods;
  - whether to simulate it by stitching separate SMARTS light curves, or by
    generating multi-year synthetic data.
- **Relates to:** open issue 6 (multi-sector support), T16, F2.
- **Leaning (Rae, 2026-10-15):** strong prior for **season-by-season analysis, then combining**
  (phase coherence across multi-year gaps is unlikely given spot evolution; per-season agreement is a
  reliability signal). Still to be *tested* on T16g's multi-season simulations before it's final.
  Now needed before T16c/T16d, since the pipeline will run on the whole extended mission.
- **Architecture leaning (2026-11-09):** generate candidates per batch (plus T16h's stacked ACF), then **aggregate
  into fixed-size star-level features** (n_batches_testable, n_batches_agree, n_batches_half, per-batch period
  scatter) **before** the ranker. Not stitch-everything (spot evolution breaks phase coherence), not compare-only-at-the-end
  (that throws away cross-batch agreement as a learnable signal), and no variable-length per-batch inputs to the model.
  Off the Roman Season 1 critical path (one season = one batch).

### D3. Training data beyond SMARTS
- **Raised:** 2026-10-15. Rae wants to eventually add other sources of training data, so the ranker and
  validation aren't solely reliant on SMARTS.
- **To discuss:**
  - candidates: fresh butterpy simulations (T16g), SMARTS DR2 (Kepler-based), real stars with
    trusted literature periods as a *validation* set (beware label circularity; see PROJECT_CONTEXT s3),
    other simulators;
  - how to combine sources without the ranker learning source-specific artifacts (e.g. source as a
    grouping/held-out factor);
  - whether dev and holdout sets should span sources.
- **Relates to:** T10/T11 (ranker), T16g, T3 (realism).
- **Recorded option (2026-10-21; Rae: keep as an option, not committed): generate our own "SMARTS-like" light
  curves** from quiet TESS galaxy light curves + butterpy. Purposes: (1) multi-year baselines beyond SMARTS's
  13 sectors (for D2 / T16g); (2) **more short-period training light curves**, since SMARTS is thin there (P uniform
  0.1–180 d, so only 1.6% < 3 d).
  - **Why it's feasible:** of the 8,156 bright stars in `target_df_shortform.csv`, 90% are observed in ≥ 2 TESS
    years and 63% in ≥ 3; CVZ-like stars get 4–5 years (median 41 sectors). SMARTS's noise sources are southern-CVZ
    galaxies with known TIC IDs (Zach's `galaxy_files.csv`; SMARTS_REFERENCE s7), so the *same* sources have
    ~4–5 years of FFIs. T20 vets which are truly quiet: **use only sources with `periodic == False`** in
    `<root>/extracted/galaxy_ids/noise_source_flags.csv.gz` (or `sources.csv` in
    `reports/2026-10-21_t20-noise-sources-phase2/data/`), and prefer sources away from the LMC (`near_lmc`).
  - **Rae's choices:**
    - **Use the newest butterpy** (v1.1.0 as of 2025-10; has activity cycles, butterfly, diffrot, spot evolution,
      any duration, plus temperatures/filters including a Roman filter curve). Best tools over exact equivalence
      with the 2021 version SMARTS used. Its install requirements include `cartopy` (plotting only), so install
      without it if possible; any install needs Rae's OK.
    - **Noise light curves: Option B first.** Use existing FFI products (TESS-SPOC, QLP, GSFC-ELEANOR-LITE, TGLC,
      ...) for the 1,719 noise TICs. Prefer SAP-like products (PDC-style detrending suppresses long periods). Check
      availability first: these mostly target stars, with magnitude cuts. **Fall back to Option A** (reproduce
      Zach's TESScut + regression-corrector reduction; possibly hundreds of GB of cutouts; ask Zach for his script)
      only if availability is poor. Bin mixed FFI cadences (30 min / 10 min / 200 s) to a common cadence.
  - **Recipe:** vetted quiet noise light curves (T20) → butterpy signals over the full span (SMARTS Table 1
    distributions, with the period prior adjusted as needed, e.g. oversampling short periods, and per D4) → combine
    with the operation T20 determines (additive vs multiplicative) and SMARTS's normalization. Optionally match the
    noise level to real stars' magnitudes, since SMARTS's SNR distribution is somewhat arbitrary.
  - **Validate before scaling:** 1-year sims with SMARTS's exact parameters on the same galaxies, compared with
    SMARTS files (amplitudes, ACF properties, pipeline outcomes). Also SMARTS file minus T20's recovered galaxy
    light curve (= the injected signal) vs fresh butterpy output for the same parameters. Expect small
    differences from the newer butterpy; that's acceptable.
  - **Unknowns:** the combination operation (T20); noise-product availability (cheap MAST check, could ride
    along with T20's lookups); butterpy speed per multi-year light curve (unmeasured); storage, est.
    ~0.4 MB per 5-year 30-min light curve, ~40 GB per 100k (estimate, not measured).
  - **Rae's decisions (2026-12-14):**
    - **Star clusters are for validation, not training.** `tess_validation_v1` already has 178 cluster rotators.
    - **Choose quiet stars by catalogue and pixel checks,** not only by flat light curves; picking the flattest would make the noise unrealistically clean.
    - **Include known contamination as a labelled subset,** so the method can learn to handle it.
    - **Aim for what SMARTS lacks:** fast rotators, contamination, real multi-year coverage. The ranker gained nothing from 1k to 3k more SMARTS stars. (Rae, 2026-12-16: likely stale; ranker, gate features, weights and
      parameter distributions have all changed since, and P94 shows ~0.013–0.022 success differences were unresolvable then. Retest with a learning
      curve on our own training set, P99.)
    - **Use TARS** (P79). Wait for the noise-free experiment (P77) to show which signals are hard.
  - **Measured since:** butterpy 1.1.0 takes 2-32 s per 5-year light curve, depending on activity. SMARTS's combination is multiplicative (T20).

### D4. Coverage-aware expectations: searchable period range, at the start and at the end
- **Raised:** Rae, 2026-10-21. A long-standing concern, reinforced by T16b: about half of the single-sector
  declines are 10–30 d / > 30 d periods that one sector simply can't measure. **Don't penalize the algorithm
  for not finding a 30 d period in 20 d of data.** Needs a joint strategy (Rae + Claude) before T16c/T16d build
  on it.
- **Two places it enters:**
  1. **Start of the pipeline:** what period range is searchable for *this* star's sectors and their
     clustering, and how that steers candidate search, gates and the ranker.
  2. **End of analysis:** recovery rates across a sample should be judged against what was searchable
     (completeness), not against all injected periods.
- **Options for the start, to discuss (not exclusive):**
  - **A. Explicit pre-search "search plan" step.** From the time sampling alone (contiguous segments, their
    lengths and spacing, ACF valid-pair coverage, cadence), compute `[P_min, P_max_reliable, P_max_possible]`,
    pass it as min/max_period to the guess_* methods and the fit, and record it for D1 ("no periodicity in
    [a, b] d").
  - **B. Soft, learned limits:** search everywhere, but give every candidate its detectability context
    (cycles observed, teeth available, P/longest segment; T16e already has these) and let the gates/ranker
    weigh it. More flexible, but less transparent.
  - **C. Hybrid:** hard limits only where physics forbids (fewer than ~2 cycles in any segment); soft
    weighting between "possible" and "reliable".
  - **D. Two-tier output:** a confident period inside the reliable range; beyond it, a lower limit or
    "possible long period" flag (cf. Astraea, Lu+2020, for single-sector long periods).
  - **E. Empirical limits:** set P_max per coverage pattern from measured recovery curves (T16c), e.g. where
    success drops below X or wrong rises above Y, rather than from first principles.
- **Options for the end:**
  - A per-star **`searchable`** truth flag (true P inside the star's reliable range). Report recovery among
    searchable stars separately. A decline on an unsearchable star counts as a **correct decline**, and a
    success there as a bonus. This touches `evaluation.py` / scorecard metric definitions, which are Rae's.
  - **Completeness maps:** recovery vs (P, amplitude, coverage), injection-recovery style, for science
    (occurrence-rate work) as well as development.
  - Restate goals accordingly (e.g. G7 "declines among measurable stars"; T18's open question).
- **Relates to:** D1 (report searched range), D2 (multi-season), T16b (finding), T16c (limits), T16d (policy),
  T16e (features), T18 open questions, G7, `evaluation.py`.
- **DECIDED (Rae + Claude, 2026-10-22).** Implementation: T16c (start), T23 (end), T16h (multi-batch).
  - **Grounding** (T16b's `stars.csv.gz`: synthetic 1/2-sector classes ×200 plus held-out seed 1, and dev_medium assigned):
    - **Reach.** The ACF reach R (the largest lag with valid-pair fraction ≥ 0.3) is ≈ 0.69× the longest contiguous segment.
      The ACF does **not** bridge sector gaps: on gapped-2, R / total baseline = 0.12. On gapped-6-12, R can exceed the longest
      segment.
    - **Cliff at R/2.** Success is flat up to P/R = 0.5 and then collapses:
      - synthetic short coverage: 0.46 / 0.38 / 0.46 at P/R ≤ 0.25 / 0.25–0.4 / 0.4–0.5, then 0.07 at 0.5–0.6 and 0 beyond;
      - dev_medium: 0 successes at P/R > 0.5 (n = 323).
      - This is the comb fit's own limit: it needs ≥ 2 teeth inside R. It agrees with pb_scan (~0.94 correct up to P/B = 0.33).
    - **Wrong answers on unsearchable stars are short false detections, not mis-measured long periods.**
      - 25–50% of all wrong answers are on stars with P > L/3 (dev_medium 44%). Almost all are 0.2–7 d answers for true
        periods of 20–170 d.
      - So a search limit doesn't remove them; they belong to the T16b/T20 false-detection problem.
    - **Effect of scoring on searchable stars.** Single-sector success goes 0.33 → 0.43 among searchable stars, and 93–100%
      of unsearchable stars are already declined. dev_medium only goes 0.15 → 0.22, so the search range isn't the main
      real-data bottleneck.
  - **Start (options A + C, with E as T16c's validation):**
    - a `searchable_range()` computed from the time sampling alone, per contiguous batch (T16h): P_min, the reach R, and
      **P_max = R/2** (Rae: R/2 is the line).
    - **Stage 1 stays uncapped**:
      - candidates beyond R/2 are kept and tagged `beyond_reach`, and the comb fit skips them at entry;
      - this keeps the information for a later "possible long period" flag (option D, deferred) and for ranker features,
        and keeps Lomb-Scargle cross-gap candidates testable;
      - most of the speed of a hard cap is kept.
    - The range is recorded as pipeline output (D1).
    - Add a P/R ranker feature (option B as a complement).
    - Gates are unchanged by D4; T16d's coverage-aware tweaks key on teeth available, which is consistent with R.
  - **End:**
    - **Per-star `searchable` truth flag:** true when the **low end of the success range** (P_lo of the active-latitude band,
      i.e. the lowest period that scores success) ≤ R/2. That means some success answer is reachable.
    - **R is frozen in `evaluation.py`** (valid-pair fraction 0.3, from the sampling only), **not** taken from the
      pipeline's `compute_acf` default, so the pipeline can't move its own goalposts. If T16c lowers `min_valid_frac`, the
      extra reach shows up as bonus successes.
    - **Report both:** every metric on all stars and on the searchable subset, plus a correct-decline rate and a wrong rate
      on unsearchable stars. Wrong answers on unsearchable stars still count as `wrong`.
    - **Goals:** keep the existing goals and propose searchable-subset goals alongside them (Rae-owned).
    - **Completeness maps:** recovery vs (P/R, amplitude, coverage class) as a scorecard figure.
  - **Multi-season / clustered sectors (Rae's batch approach):** recorded as **T16h**.

### D5. F146 amplitude factor for Roman rotators (Rae, 2026-11-19; from P34)
- **Raised:** P34 scales Kepler-band variability amplitude by ×0.7 to F146 (spot contrast ~53% in F146 vs ~76% in the
  optical; Claytor & Tayar 2026). Most forecast Roman rotators sit near σ per point, so this factor directly moves the
  detectable fraction. Rae wants to discuss it further.
- **To discuss:** where the factor comes from (spot temperature contrast, Teff dependence, faculae), whether it should vary
  by type or be drawn from a distribution, and how a P47 Kepler check or real GBTDS data could calibrate it.
- **Decided (Rae, 2026-11-19): keep ×0.7.** P49 found it consistent with blackbody spot contrasts (0.65–0.80);
  Weiss+2025 use 0.54–0.60 for oscillations. Season-1 F087/F213 colours can measure it directly later.

### D6. Multi-mission design: a layered tool (Rae, 2026-12-15; direction agreed, details open)
- **Raised:** the two end products are Rae's TESS and Roman rotation catalogs and an open-source tool anyone can install and run on their own light
  curves (Kepler, other TESS reductions, ARIEL, possibly high-cadence ground-based data). A ranker trained on one survey bakes in that survey.
  Rae's two starting options were (1) a mission-agnostic ranker plus optional mission add-ons, and (2) retraining per mission with tools that make
  retraining easy. **Agreed direction: a hybrid of both, in layers.**
- **Key point: "mission" is three different things.**
  - *Sampling* (cadence, baseline, gaps) is known from the timestamps: use unitless features, vary sampling widely in training.
  - *Systematics* (TESS 13.7 d orbits, Kepler quarters, Roman seasons) are partly known: a per-mission list of systematic periods (P92).
  - *Population prior* (how often stars have period P) differs between surveys: keep it out of the ranker (P91). A survey prior, if wanted, is applied
    later as an explicit, optional step on calibrated scores.
  - Distinguish the prior from *physics in days* (what a star with period P looks like): the ranker should learn physics, but SMARTS's physics is a
    modelling assumption (spot lifetimes in units of P; spot counts grow with P, P81).
- **Layers, and where each stands (checked 2026-12-15):**
  1. *Core, no training:* `guesses.py`, `comb_fit.py`, `acf_utils.py`. Mostly in place; the gate thresholds were hand-tuned on SMARTS/TESS.
  2. *Base ranker:* trained on deliberately varied sampling and noise, unitless features, no population prior. Today's ranker is a SMARTS/TESS
     specialist; a general one can be pooled later from the mission specialists' training sets.
  3. *Mission packs:* config (P92), optional vetting add-ons (contamination, systematics; the non-rotator / eclipsing-binary flags of T29), optional
     specialist ranker. Loaders exist and share `PreprocessedLightCurve`; no config or add-ons yet. Rae's catalogs use the specialist packs.
  4. *Injection / calibration kit:* mainly "measure completeness and false-positive rate on your data"; retraining is an advanced use. Parts exist
     but are internal (`synthetic.py`, `spot_sim.py`, `coverage.py`, the noise flags, `scorecard.py`, builders in `tools/`). P90's injection step is
     its first real piece. Pulling noise from real light curves needs a contamination screen (the `noise_exclude` lesson).
  5. *Out-of-range warning:* is this light curve inside the training range? Inputs exist (`coverage.sampling_descriptors`); not built.
  6. *Fallback:* hand arbitration in `fit_rotation_period`; keep it supported once the ranker is wired in.
- **Standing rule: batch is built on single.** A star's answer never depends on what else is in the batch (P93). Population-based checks (e.g. "is
  this period shared by many stars on the same camera and sector?") ship as precomputed tables from the catalog runs.
- **How to judge generality:** leave-one-mission-out tests, e.g. SMARTS resampled to Kepler-like and Roman-like sampling, compared with TESS sampling.
- **User-facing plan:** packaging, the single-target front door and the layered user guide are in `docs/PUBLIC_PACKAGE_PLAN.md`.
- **Open:** whether catalogs report periods both with and without a survey prior (decide nearer the catalogs); when to build the general base ranker.

### D7. Gaia DR4 after detection: types, populations, checks (Rae, 2026-12-17; idea, not scheduled)
- **Rae (2026-12-17): likes the coordinator's suggestions below; keep them as the starting plan.**
- **Rae's position:** stellar parameters stay out of the ranker. Simulating them realistically for training is hard, they would bias the ranker
  toward populations, and the tool must not depend on stars with no or poor parameters (early Roman data). Use Gaia DR4 *after* periods are found.
- **Coordinator's suggestions** (check DR4's actual contents and release date against the Gaia documentation before planning; nothing here is verified):
  - **An optional layer after the ranker**, like the survey prior in D6: it adds columns and flags and never changes the ranker's answer.
  - **Type flag (T29):** the colour dependence of the amplitude separates the classes. Spot modulation is stronger in BP than in RP, pulsators
    have their own colour and phase patterns, and eclipse depth ratios depend on colour. Gaia's variability classes are truth, or features, for
    the flag classifier; keep them out of its test truth if they are used as features.
  - **Is P right? A v sin i check.** Radius plus P gives the equatorial velocity. If v sin i is above it, the period is too long; this catches a
    reported 2P. RVS line broadening (DR3 `vbroad`) gives v sin i for brighter stars. A per-star sin i also feeds inclination studies.
  - **Epoch photometry:** 5.5 years of sparse G/BP/RP points per source can confirm or break an alias, especially for long periods.
    Gaia resolves stars at sub-arcsecond scale, so its epoch photometry of the *neighbours* shows which star varies (see D9).
  - **Binarity:** non-single-star orbits, epoch radial velocities, RUWE and the binary sequence flag binaries. These matter for tidal
    synchronisation, for stars with two rotation periods (D8) and for blends (D9).
  - **Populations:** kinematics (thin or thick disk, halo), GSP-Spec metallicity, ages, cluster and comoving-group membership (coeval
    benchmarks for gyrochronology), activity from the Ca II triplet index. These are the catalog paper's science.
  - **Selection function:** per-star completeness from our injections can be expressed in Gaia parameter space, so the catalog states which
    populations it measures well and which it misses.
- **Roman:** Gaia barely reaches GBTDS dwarfs at F146 18–23, so this is mainly a TESS-side add-on and the pipeline must not need it.
  **Rae (2026-12-17):** where Gaia and the GBTDS fields do overlap (few stars, the brighter end), Gaia's colours, parameters and BP/RP epoch
  photometry help interpret the colour dependence of the variability in the GBTDS's bluer and redder filter light curves. They calibrate
  the spot-versus-pulsation-versus-eclipse colour signatures that the type flag then applies to the Roman stars without Gaia.
- **When:** Phase 5 (catalog science), or a catalog add-on in Phase 4. Bibliography entries for DR4 once it's used.

### D8. Stars with more than one period (Rae, 2026-12-17; idea, not scheduled)
- **Rae (2026-12-17): likes the coordinator's suggestions below; keep them as the starting plan.**
- **Cases:** two stars in one aperture or an unresolved binary (each rotating), an EB with a spotted component, pulsators with several modes,
  rotation plus differential rotation (already a band, not a second period).
- **Coordinator's view:**
  - **First measure the harm.** How often does a second signal make the pipeline report the wrong period for the main one? P99's injections can
    include two-signal stars (a spotted rotator plus a weaker second rotator or EB). This is cheap once P99 exists, and it says whether the
    machinery is needed.
  - **Cheap version:** after the ranker picks P1, report the best remaining candidate that is not a harmonic or alias of P1 as `P2`, with its
    score and an `independent_second_signal` flag. It uses the ranker scores we already compute and needs no retraining. It is enough for the
    catalog to say "this star has a second signal".
  - **Full version: prewhitening.** Remove P1's signal and rerun on the residuals. This is easy for EBs and coherent pulsators (subtract a
    phase-folded template) and hard for evolving spots (they need a per-segment smooth fit or a GP). It also needs two-truth labels in the
    scorecard (protected files: propose, don't edit).
  - **Worth it?** The cheap version, yes, around the catalog stage. The full version only if the harm measured in the first step is large, or
    for the EB-plus-rotator science case. Unresolved binaries are common, so the catalog should at least flag them.

### D9. Contaminated stars: whose signal is it? (Rae, 2026-12-17; extends P76, P72 and P102)
- **Rae (2026-12-17): likes the coordinator's suggestions below; keep them as the starting plan.**
- **Rae's question:** a ranker feature, or an extra layer at the end that looks at the neighbours and decides?
- **Coordinator's recommendation: an attribution layer after the ranker, not ranker features.**
  - It fits the standing decisions. The ranker finds any trustworthy periodic signal in the light curve (2026-12-16). The pipeline depends only
    on the input light curve (P76). A star's answer doesn't depend on the batch (D6). The ranker answers "is there a real period here?"; the
    layer answers "which star is it from?".
  - Neighbour features inside the ranker would need realistic simulated contamination and catalogs the ranker can't rely on for Roman. They
    would also blur the two questions together.
- **The layer: cheap tiers first, pixels only for the doubtful cases.**
  1. **Catalog matching:** does the period match a known variable neighbour (Gaia, VSX)? Weight by ΔG and separation.
  2. **Our own catalog:** after a full run, compare each star's period with its neighbours' periods. The source is usually the one with the
     largest dilution-corrected amplitude. This ships as a precomputed table (D6 rule).
  3. **Amplitude plausibility:** if the signal came from a neighbour with flux ratio f, that neighbour's real amplitude would be A_obs / f. If
     that is impossible for its type, the target is the source.
  4. **Gaia DR4 epoch photometry** of the neighbours (D7): at sub-arcsecond resolution, it shows which star varies at P.
  5. **Pixels** (TESScut or TPF): per-pixel periodogram maps or difference images, only for flagged stars. The P73 `pixel_check.py` is the seed.
- **Output:** `source = target / neighbour <TIC> / ambiguous`, with a probability and the tier that decided it.
- **Data to calibrate it already exists:** P102's 1,899 star–neighbour pairs with "neighbour's period found" and a chance-rate control.
- **Relation to P72:** the coherence feature helps the ranker reject non-spot lines. It doesn't say where a signal comes from, so it doesn't
  replace this layer.
- **Roman:** the bulge is crowded, so this is needed there too. The tiers change (no Gaia; the GBTDS source catalog and difference imaging instead).
- **Rae's direction (2026-12-23), after the short-period study (P164).** The catalogue-based flag split proposed there is **not adopted**.
  - Whatever we build must rest wholly on our own analysis: faint TESS stars and Roman fields will often have no published variables.
  - It must be separable, so a single-star run is never held up by it.
  - The distance that counts as contamination differs by mission (3 arcmin is far too wide for Roman, except near the very brightest stars).
  - Rae's ideas: a layer run after the pipeline that compares the signal's strength at the detected period in neighbouring stars to find the source;
    helper functions for single stars, using a catalogue if there is one or measuring afresh; cheap contamination flags in the bottom layer.
- **What P164's 19 contaminated stars say about that design** (coordinator's count from its per-star table, 2026-12-23; limits chosen after seeing the data):
  - Light-curve files alone: a centre-of-light shift above 7.8 arcsec marks 8 of 19 and 0 of 28 right periods, all with the neighbour within 65 arcsec.
    A background share above 0.5 at more than 3 sigma marks 4 others and 0 of 28.
  - The source is often too faint to have its own light curve: 4 of the 19 neighbours have G <= 13.5 and 6 are fainter than 16. So "no source found" must not
    be read as "clean", and TESS will need pixels or extracted neighbours.
  - Compare the measured signal at P (also P/2 and 2P), not reported periods: in P174 the TARS rotation catalogue alone matched 4 neighbours, Gaia variables 20.
- **Coordinator's suggestion:** set the search distance from the instrument and the signal, not a fixed radius: a neighbour matters if its brightness ratio times
  its leaked light could produce the observed size. Use catalogues and Kepler only as the answer key when testing. Task P180.
- **First version merged (Rae, 2026-12-23), question stays open.** The check works for bright TESS-SPOC stars and is optional. Rae wants to return to it for fainter stars and other light-curve pipelines (Roman, Robby's) and does not want the final
  product to give up on faint stars. Idea to explore: a likelihood that the signal comes from the target, a neighbour or a blended star. Task P191.
