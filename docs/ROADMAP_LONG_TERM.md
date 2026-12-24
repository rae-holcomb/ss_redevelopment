# Long-term roadmap: to the paper, the catalogs and SpinSpotter 2.0

Agreed with Rae 2026-12-15 (coordinator #5). This is the long view; the near-term order lives in `docs/TASKS.md` ("Current order"), and the
task details in `docs/TASKS_PROPOSED.md`. Update this file when a phase finishes or Rae changes the plan.

**End products:** (1) Rae's TESS and Roman rotation catalogs; (2) the open-source SpinSpotter 2.0 tool; (3) papers: a methods paper, the catalog
paper(s) and a Roman GBTDS Season 1 rotators paper. **Deadline:** deployable by the end of Roman GBTDS Season 1.

## Standing decisions that shape the plan (Rae, 2026-12-15)
- **Our own training light curves are the starting point now (Rae, 2026-12-22),** even though the SMARTS-trained ranker still scores slightly better. We improve from there; the SMARTS-trained ranker is a comparison, not a bar to clear (P141).
- **No pre-computed SMARTS light curves in the final ranker's training set** (Rae, 2026-12-15; clarified the same day). What is excluded is only the **pre-computed SMARTS light curves** downloaded to the Data_Vault drive. Allowed: generating our own light
  curves with butterpy in a SMARTS-like way (Claytor's recipe, multiplicative combination, SMARTS's parameter tables as a reference), injecting them
  into fresh quiet-star light curves, and using the SMARTS dev sets for development, diagnostics and comparison.
  SMARTS (Claytor et al. 2022, 2024) is cited as a core influence. The final ranker trains on our own set: our spot simulations (`spot_sim.py`, butterpy) injected into real TESS noise, with a
  realistic period distribution (trained with log-flat weights, P91), the corrected spot-count distribution, and no butterfly pattern needed.
  (P99.)
- **Answers at a systematic's period are their own outcome** (`wrong_systematic`, P98), so we can decide on pre-conditioning or post-selection for
  the catalogs.
- **Baselines are refreshed in batches**, not per change (queue in `TASKS.md`).
- **Roman set:** priors without a spectral-type box (`romrot_v2a`, in progress); results are quoted by period, amplitude/noise and lifetime, not
  by type.

## Phase 1: finish the method core
- Roman set (`romrot_v1c`, then the type-free `romrot_v2a`) and Rae's scorecards.
- Seed-averaged ranker comparisons (P94), a check set without a period prior (P95), the small mission config (P92).
- Baseline refresh to `_v10`: new comb check as default (P83), `wrong_systematic` (P98), possibly the early-teeth checks (P97).
- **Scope periodic variables first (P103):** can the pipeline find EB and pulsator periods, and what assumes rotation? Before P99's design is fixed.
- **Choose the light-curve pipeline (P107; moved up by Rae, 2026-12-16):** which FFI reduction the catalog run uses, so the training noise
  pool matches it. Discussion session first, then quick tests. Before P99's training set and the P90 retrain are fixed.
- **Build our own training set (P99)** on real TESS noise. Decline negatives are quiet stars, noise and systematics; EBs and pulsators enter
  labelled with their true period (see "Other periodic variables" below). This replaces the SMARTS injections in P90.
- **Ranker retrain on it (P90)**, log-flat weights; wire the ranker into `fit_rotation_period` for TESS.

## Phase 2: breadth (what a catalog needs)
- Rotating vs other periodic variables (T29), see below.
- Largest ranker losses (P66, P67); period uncertainty from spot lifetime (P84); catalog quality flags, including a known-systematic-period flag.
- **Whose signal is it, for faint stars too (P191; Rae, 2026-12-23):** today's neighbour check covers only bright TESS-SPOC stars. Extend it, possibly as a likelihood for target, neighbour or blend, and per light-curve source.
- Optional: detecting differential rotation (F1).

## Phase 3: tune, validate, freeze
- **Feature pruning (P101):** after the final training set exists, drop ranker features that are clearly useless (be generous about keeping
  the rest). Retrain and check no regression.
- **Efficiency review (P100):** profile the full pipeline and take the easy gains before the freeze (results must not change; CLAUDE.md
  "Performance changes"). Also sets the catalog compute budget.
- TESS validation on the locked 30% (once, at the end); outside catalogs (TARS etc.); the holdout only with Rae's word; final Roman scorecards and
  the multi-season yield estimate.
- **Before the freeze:** an answer for faint stars in the neighbour check (P191). "Not checked" for all of them is not acceptable in the final product (Rae, 2026-12-23).
- **Freeze a method version** that the papers and catalogs cite.

## Phase 4: catalog production
- **Ideas parked for this phase (Rae, 2026-12-17; `docs/TASKS_DISCUSSIONS.md`):** D7 Gaia DR4 as an after-detection layer (types,
  v sin i check, populations); D8 second periods (cheap `P2` flag first); D9 a source-attribution layer for blends (extends P76).
- TESS catalog: Rae's runs at scale (likely after the move to the Apple Silicon workstation, F2), with systematic-period post-selection and flags.
- Roman Season 1 catalog: the same frozen pipeline once the data exist.
- **Light-curve source (Rae, 2026-12-17): not QLP** (kept only as a comparison point). Leading options: TARS (`unpopular`, within 500 pc) and
  Robby's in-house TGLC-like pipeline (access agreed 2026-12-17; already run on ~3M light curves; he can tweak it for rotation recovery, so feed
  findings back to him). Cutout-based reductions run on the Roman Research Nexus / TIKE (STScI cloud next to the MAST buckets): build training
  light curves there and download them for local dev work; run the full catalog there (P111).
- **Earlier note (Rae, 2026-12-16): the TESS catalog's light-curve source is not chosen.** Candidates are FFI reductions (TESS-SPOC FFI, QLP,
  TGLC, eleanor-lite, ...). P107 (Phase 1) chooses; the training noise pool should match the choice. Training uses one pipeline per star (P102).

## Phase 5: SpinSpotter 2.0 release (can overlap Phases 3–4)
- Packaging (`PUBLIC_PACKAGE_PLAN.md` Sec. 7), single-target front door with "batch is built on single" (P93), public loaders, injection and
  calibration kit, out-of-range warning, rankers shipped as data, docs and tutorials. Open: names, mission packs at first release, catalog periods
  with or without a survey prior.

## Phase 6: papers
- Methods paper (pipeline, ranker, simulated benchmarks, noise-free experiment, TESS validation), tied to the release.
- TESS catalog paper (or folded into the methods paper). Roman Season 1 rotators paper.

## Other periodic variables (rotators vs EBs, pulsators, etc.)
"Detect everything, then flag the type" (T29). **Rae (2026-12-16):** the ranker answers "is there a trustworthy period, and which candidate
is it" for **any** periodic signal; it declines only quiet stars, noise and systematics. The type flag is a **separate** step after the ranker.
For eclipsing binaries the true period is the **orbital** period (their light curves repeat at P_orb/2).
1. **Scoping (Phase 1, P103):** audit what in the pipeline assumes rotation (clipping, binning, period floor, comb checks, features, scorecard
   truth) and probe 5–30 OGLE-truth EBs and pulsators, before P99's design is fixed.
2. **Training (Phase 1, P99):** EBs and pulsators enter labelled with their true period, not as decline negatives. Quiet stars, noise and
   systematics are the negatives.
3. **Flags (Phase 2, T29):** a separate rotation-like / EB / pulsator / other classifier on each detection. Develop on the 1,417 Roman-cadence
   WG6 objects (truth from OGLE OCVS) and on known TESS EB and pulsator catalogs.
4. **Catalog (Phase 4):** every reported period carries the type flag; EB periods are reported as orbital.

**Scope and labels (Rae, 2026-12-16; details in P103):** ambiguous near-sinusoidal EBs are trained on the light curve's repeat period (P_orb/2)
and the type flag applies the factor 2; detached EBs on P_orb. In-scope pulsators (0.1–100 d, common): Tier 1 gamma Dor, RR Lyrae, red-giant
semi-regulars/OSARGs < 100 d, delta Sct >= 0.1 d and hybrids, Cepheids; Tier 2 SPB, Be, beta Cep. Out-of-range variables are trained as
"decline, out of range"; solar-like oscillations in giants as "no trustworthy period" with a `pulsation` flag.

## Risks
- Over-tuning to simulations: guarded by real TESS noise, the prior-free check set and validation on real rotators.
- Compute: ~1 s/star x 1M stars is ~12 CPU-days; plan a bigger machine or cluster for Phase 4.
- Season 1 timing: keep Phase 5 parallel so the tool isn't the bottleneck.
