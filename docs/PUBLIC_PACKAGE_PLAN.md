# Public package and user documentation plan

**Who reads this:** not every agent. Read it when building the public package, its API or its user documentation, or when a task changes
something a user would see (entry points, loaders, outputs, shipped models). Started 2026-12-15 from a design discussion with Rae; the architecture
behind it is `docs/TASKS_DISCUSSIONS.md` D6. Add to this file as user-facing decisions are made, and date them.

---

## 1. Goals

- **Two end products (Rae):** (1) TESS and Roman rotation catalogs that Rae publishes; (2) an open-source tool, SpinSpotter 2.0, that anyone can
  install and run on their own light curves.
- **Any mission whose cadence and coverage are good enough:** TESS (SPOC and other reductions), Roman, Kepler, future ARIEL light curves,
  possibly high-cadence ground-based surveys.
- **Low start-up cost for beginners**, without hiding the deeper layers from experts.

## 2. Who uses it, and what they need

| User | Needs | Layers they touch |
|---|---|---|
| **One target** (most common) | One call, a period, a figure showing the evidence, a confidence they can interpret alone | Core + ranker, chosen automatically |
| **Catalog builder** (Rae, others) | Batch runs, resumable, mission-specialist rankers, completeness and reliability | All layers |
| **New mission or reduction** | Know whether the tool can be trusted on their data; calibrate it; retrain if needed | Out-of-range warning, injection kit |
| **Method expert** | Every candidate, every fit, every feature | Core, plotting, feature tables |

## 3. Rules for the public design

- **Batch is built on single.** The batch runner loops over the single-star call. A star's answer never depends on what else is in the batch, so no
  feature is normalized against the batch (P93 adds a test).
- **The front door needs no knowledge of the layers.** Mission packs, add-ons and the injection kit are opt-in.
- **Always return something sensible.** Data outside the ranker's training range falls back to hand arbitration with a warning, not an error.
- **Shipped models are versioned** and the version is recorded in every output, so results can be reproduced and cited.
- **Training assumptions are stated where the user meets them** (section 6).

## 4. The front door (single target)

- `find_period(path)` or `find_period(time, flux)` (names provisional). From a file, the loader reads the header (e.g. `TELESCOP`) and picks the
  mission config; plain arrays get the general config.
- Returns: the period (or a decline, with the reason), a calibrated confidence, the candidate list, the searched period range (D1), and any
  out-of-range or add-on warnings.
- One summary figure by default: light curve, ACF with the comb fit, candidates. `plotting.py` already covers each stage.
- Runtime: seconds per star (~1.5 s per star per worker on dev_medium in 2026-12).
- Later: injection-recovery on the user's own light curve ("how often would a signal like this be recovered in *your* data?"), around 100
  injections in a few minutes. This is the most useful confidence for a single-target user.

## 5. Layers as the user sees them

1. **Core** (no training): candidate generation and comb fit. Works on any evenly gridded light curve with gaps.
2. **Base ranker**: general, trained on varied sampling and noise, no population period prior.
3. **Mission packs**: config (cadence, known systematic periods, flux column), optional specialist ranker, optional vetting add-ons
   (contamination, systematics, non-rotator and eclipsing-binary flags). Population-based checks ship as precomputed tables (e.g. periods common to
   many stars on one camera and sector); checks that query Gaia or the TIC need a network and must fail gracefully offline.
4. **Injection / calibration kit**: inject simulated rotators into the user's own noise light curves, measure completeness and false-positive rate;
   retrain as an advanced option. Must screen noise light curves for real signals first.
5. **Out-of-range warning**: per star, compares the light curve's sampling (and later feature density) with the ranker's training range.
6. **Fallback**: hand arbitration.

## 6. Documentation

- **Entry page: "which layer do I need?"** Route by user type (section 2) to a short page per layer.
- **Quick start**: one target, one call, one figure, in under a page. Then a batch example.
- **Per mission**: supported products and flux columns (e.g. SAP vs PDCSAP for SPOC, QLP), known systematics, what the pack adds.
- **Assumptions each layer must state:**
  - the ranker's training data (SMARTS + real TESS noise, etc.) and its period weighting (log-flat; P91);
  - the physics inherited from the simulations (e.g. SMARTS spot lifetimes in units of P; spot counts growing with P, P81);
  - the searchable range and why long periods are declined (D4);
  - what the confidence means and what it was calibrated on.
- **Worked examples**: today's `example_from_fits.py` and `example_messy_data.py` are the seeds; they need public-data versions.
- **Citing**: the paper, the package version, the model version.

## 7. Packaging (not started as of 2026-12-15)

- `claude_files/` is a flat internal directory with no `pyproject.toml`; it needs a real package name and layout.
- Dependencies to review for weight and install pain: lmfit, xgboost, astropy, scipy; butterpy only for the injection kit (avoid its `cartopy`
  plotting dependency).
- Trained rankers ship as data files inside the package.
- Determinism: the project pins BLAS threads for bit-reproducibility (`determinism.py`); decide how much of that a public user needs.
- Internal pieces that must become public API: the loaders (`load_smarts_fits`, `tess_lc.load_tess_star`, `wg6.load_wg6_roman`), the injection
  pieces now in `tools/`, and the batch runner (now `benchmarks/scorecard.py`, which also does scoring).

## 8. Open questions

- Report catalog periods with and without a survey period prior? (D6)
- Function and package names.
- Which missions get specialist packs at first release (TESS and Roman certain; Kepler likely).
