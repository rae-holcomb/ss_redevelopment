# Design: SPOC training set and SPOC ranker

**Date:** 2026-12-22 · **Author:** SPOC training-set design session · **Branch:** `claude/p99-spoc-training-design-7285f5` · **Status:** draft. Rae approved the pilot with the limits in section 7 (2026-12-22); all eight design decisions are made; SAP or PDCSAP is open.

> **Update 2026-12-22 (Rae), after this report:** the SPOC training set is **not** closed. We leave the pre-computed SMARTS light curves behind. They have too many known problems, even though the ranker trained on them scores slightly better today. Our own training light curves (our spot signals in real quiet TESS stars) are the starting point, with their flaws, and we improve from there. The SMARTS-trained ranker is a comparison, **not a bar our own ranker has to clear**. The measurements below stand; only the "stop" and "keep the current ranker" conclusions are replaced.

## Key Question/Problem
The ranker chooses one candidate period per star, or declines. It learned from simulations, and on real TESS light curves that learning did not carry over. How should we build a
training set from our own spot signals placed in real quiet TESS-SPOC stars, and how will we know whether the ranker trained on it is better?

## TL;DR
**Recommendation: go ahead, starting with a 300-star pilot that could show the design is wrong.** The full set would use about 2,860 quiet stars with 2 to 6 injected signals each. It is
cheap: about 20 minutes of computing per flux type on this laptop, plus one long read of the drive. Three findings shaped the design.

1. **Few SPOC stars can show slow rotation.** We search up to half the length over which a light curve overlaps itself. Only 36% of SPOC stars reach 10 d, 22% reach 13.7 d and 4% reach
   30 d. So long periods must go mainly on the many-sector stars, which makes the 522-star top-up important.
2. **Adding signals to finished PDCSAP light curves is too kind to slow rotators.** PDC, SPOC's trend correction, can remove real rotation. I estimated the most it could remove: about 9% of
   the signal at 5 d, 28% at 10 d and 59% at 13.7 d (medians). The true loss lies between zero and that. I propose giving each star a random loss in this range, then measuring
   the real loss on Kepler stars with known periods. SAP does not have this problem, but its noise is about four times larger in the examples.
3. **A star's equatorial period can be the wrong label.** If spots sit at high latitudes on a strongly sheared star, the light curve shows another period. In 4% of draws even twice the
   equatorial period would count as partly right. I propose labelling with the period the visible spots show.

The quiet-star list is still being rechecked, so counts are provisional. The recipe works for SAP or PDCSAP.

**Still to decide:** SAP or PDCSAP. (SPOC's trend vectors are no longer needed.) The eight design points are decided (below).

## The proposed set on one page

| | Proposal | Basis |
|---|---|---|
| Light curves | TESS-SPOC full-frame, every sector, 30-min grid, one flux type per ranker | decided, except SAP or PDCSAP |
| Quiet stars | about 2,860: 2,460 passing now + about 400 expected from the top-up | provisional |
| Split, by sky region | 70% train (2,000) / 10% tune (290) / 20% judge (570) | proposal |
| Signals per star | 2; or 6 where 13.7 d is searchable (796 stars). 8,900 in all, 6,200 in training | decided; learning curve tests it |
| Period | per star, log-uniform: 85% from 0.125 d to its own limit, 15% from there to 100 d | decided |
| Amplitude (5-95% range) | log-uniform 0.03-20%, at most half the star covered | covers 99% of TARS |
| Spot decay time | 3-300 d for P < 10 d; 0.3-30 rotations for slower stars | the Roman set's ranges |
| Spots at once; inclination | log-uniform 3-100, independent of period; isotropic | the Roman set's ranges |
| Latitudes; shear | band edges 0-80 deg; -0.3 to +0.6 | assumptions |
| Label | the period of the visible spots | decided |
| PDC loss (PDCSAP only) | random per star, around the loss measured on Kepler stars | decided (Rae, 2026-12-22); no trend vectors needed |
| Declines | every quiet star once without a signal; systematics stay in | decided |
| EBs and pulsators | stage 3: about 300 + 200 real stars with checked periods | decided that they are positives |
| Weights | log-flat in period; quiet stars total 1 per rotator | log-flat decided |
| Comparison | mean of 3 seeds, tolerance measured on the new judging sets | decided |

**Training stars by class** (full build, before weights): 5,300 searchable rotators, 930 rotators beyond the star's range, 2,000 quiet stars, 300 EBs, 200 pulsators.

## Decisions for Rae
All eight are decided. Points 2 to 6, 8 and the change to limit C reached this session through the coordinating session. They apply to the full build: the pilot keeps its own protocol (2 signals per star, no simulated PDC loss). If the pilot or the
Kepler test argues against one, it comes back to you. **Still open: SAP or PDCSAP.** Rae leans towards PDCSAP (2026-12-22): fewer but more
trustworthy periods with stated detection limits, useful for fast rotators and for comparison with other PDCSAP catalogs, including SpinSpotter 1.0. **Not decided** until the 1,493-star trial is in.
**The trial is in (2026-12-22, `reports/2026-12-22_p139-spoc-step2/`): its rules do not justify the full build for either flux.** Rae decides.
**Last tests (2026-12-22, `reports/2026-12-22_p139-last-tests/`):** weakened signals did not change that, and the Kepler stars favour neither flux: PDCSAP reports many slow rotators at half their period.

1. **Run the 300-star pilot (P139)?** **Decided: yes** (Rae, 2026-12-22). No download, under an hour in a session. It stops the project if any test in "Stages" fails.
2. **PDC loss: a random loss per star, between none and the maximum?** **Decided: yes** (Rae, 2026-12-22), if PDCSAP is chosen. It needs SPOC's published trend vectors: that download still has to be priced and approved.
   **Update, same day: the Kepler-star test argues against this maximum.** PDCSAP kept only 0.27 at 12-16 d and 0.22 at 16-24 d, less than the "worst case" of 0.41 (`reports/2026-12-22_p140-pdc-loss/`). **Decided instead (Rae, 2026-12-22): if PDCSAP is
   chosen, weaken signals by the measured loss.** This replaces the maximum above and needs no trend vectors. Beyond 24 d the loss was not measured, so the value used there is an assumption (next section).
   Alternative: accept the bias and trust PDCSAP periods only below about 8 d.
   The draw is spelled out under "How each star's PDC loss is drawn".
3. **Measure the real loss on about 200 Kepler stars with known periods (P140)?** **Decided: yes** (Rae, 2026-12-22; plan in `tools/spoc_training/KEPLER_PLAN.md`). About 0.7 GB of TESS-SPOC files, none of them validation stars.
4. **Slow rotators beyond a star's range: keep their true period, as 15% of injections?** **Decided: yes** (Rae, 2026-12-22). The ranker then learns to decline because no candidate is right.
   Alternative: mark them "decline" outright, which would punish a correct answer.
5. **Label with the visible spots' period instead of the equatorial one?** **Decided: yes** (Rae, 2026-12-22), and never count twice or half the period as partly right.
6. **More signals on many-sector stars (6 against 2)?** **Decided: yes** (Rae, 2026-12-22). Otherwise only 37 of 4,920 signals fall within 10% of 13.7 d on stars that can show them; with it, and the top-up, 140 of 8,904.
7. **Are the pass and reject limits below right?** **Decided: yes** (Rae, 2026-12-22), with limit C changed the same day.
8. **Does "SPOC" mean the TESS-SPOC full-frame light curves?** **Decided: yes, for now** (Rae, 2026-12-22). The 2-minute light curves are a separate later job (P143). The signal draws, labels, sky split
   and judging table would carry over; the star list, download, noise stars, trend vectors and 1-hour shortest period would not.

SAP or PDCSAP stays open until you have seen the quiet-star session's figure. The table under question 3 says what each choice means here.

## The nine questions

### 1. Signals
![params](figures/fig_params.png)
Orange is what TARS measured for 538,000 stars brighter than Tmag 13.5; blue is proposed. Check that blue covers orange with room to spare. It is flat on purpose: a realistic mix would teach the ranker which periods are common.

| Range | Evidence | Status |
|---|---|---|
| Period, 0.125-20 d | TARS measures 0.1-20 d. The lower limit is our shortest searchable period at 30 min | supported by TESS |
| Period, 20-100 d | Kepler periods reach 70 d; TARS stops near 20 d | supported by Kepler only |
| Amplitude, 0.03-20% | TARS: 5-95% of stars lie at 0.14-3.5%, converted from its sinusoid amplitudes | supported by TESS |
| Decay time | Kepler decay times are tens of days to beyond 100 d; AB Dor's spots last 10-20 d (TESS) | broad, partly supported |
| Number of spots, latitudes, shear | none checked | assumptions, as in the Roman set |

TARS periods are not independent truth: they come from TESS data with their own trend correction, and pile up at preferred periods. I use them only to check that our ranges are wide enough.

**Slow rotators.** Each star has its own limit, set by its sectors:

![coverage](figures/fig_coverage.png)
The right panel is the important one: the share of stars that can be searched to each period. The orange top-up stars carry nearly all the information beyond 20 d.

- **Inside the limit: ordinary positives,** even when hard to see. If the right candidate does not come out on top, the decline step learns to decline.
- **Beyond the limit: keep the true period.** No candidate is right, so the right action is to decline. Signals just above the limit also show us whether the limit is honest.
- **No link between coverage and period within a star.** Each star's periods are log-flat over its own range, so "many sectors" alone does not favour long candidates.
- **Beyond about 40 d** our loader adds a loss of its own: it divides each sector by its median, which keeps about 90% of a 40-d signal within a sector, 69% at 60 d and 45% at 100 d.

**Labels.** "Right" means within 10% of the period the visible spots show; inside their central period range counts as partly right. One example star has a 5.1 d equator, but its spots show 7.9 d, and the
pipeline reported 7.9 d. That is a good answer with a bad label. *Main alternative:* cut the shear range, which would be simpler but would hide real cases.

### 2. Inject into light curves or pixels?
**Recommendation: into light curves.** Pixels gain almost nothing here, because we cannot rerun SPOC.
- **SAP is a plain sum of pixels,** so adding the signal to the sum is the same as adding it to the pixels, as long as the aperture stays fixed. The signal must be scaled by the target's share of the light (`CROWDSAP`).
- **PDCSAP is SAP minus a fitted mix of trends shared by the CCD.** A real slow signal is partly fitted and removed. Injecting afterwards skips that.

![pdc](figures/fig_pdc.png)
Fraction of a sinusoid that survives. The black line is what injecting after the correction assumes. The blue line is the worst case, where the trends are fitted freely. Bands are 16-84% over phases and 15 CCD-sectors.

| Period (d) | 3 | 5 | 7 | 10 | 13.7 | 20 | 30 |
|---|---|---|---|---|---|---|---|
| Kept, worst case (8 trends) | 0.95 | 0.91 | 0.78 | 0.72 | 0.41 | 0.41 | 0.28 |
| Kept, if only 4 trends are used | 0.98 | 0.96 | 0.89 | 0.87 | 0.65 | 0.68 | 0.50 |

- **How I got this:** each star's correction (SAP minus PDCSAP) is a mix of the same trends, so I recovered the trends from 13-16 stars per CCD. As a check, the trends from the other stars explain a median 99% of a star's correction.
- **Limits:** eight trends is my assumption for SPOC's setting, and PDC limits its fit with a prior meant to reduce such distortion, so real losses should be smaller. It is a bound for sinusoids, not a measurement.
### How each star's PDC loss is drawn (PDCSAP only)
That signals are weakened by the measured loss is decided. **The details below are recommendations for Rae, not decided.** Numbers: `reports/2026-12-22_p140-pdc-loss/` (`kept.csv`, `scatter.csv`).

| Period | Typical fraction kept | Star-to-star scatter, factor (1 sigma) | Basis |
|---|---|---|---|
| up to 5 d | 1 | none | reference |
| 6.5 d | 0.9 | 1.4 | measured |
| 10 d | 0.77 | 1.4 | measured |
| 14-20 d | 0.25 | 1.8 | median measured; scatter partly assumed |
| 29 d and longer | 0.12 | 1.8 | **assumption** |

Straight lines in log period between these points. Each star draws one random deviation, used in all its sectors; the kept fraction never exceeds 1.

- **Not all the scatter is SPOC's.** Kepler observed years earlier, so spots have changed. Stars below 5 d lose almost nothing to PDCSAP, yet scatter by a factor of 1.3: that is spot changes plus measurement error. I subtract it (in quadrature)
  from the scatter at longer periods. That leaves a factor of about 1.4 at 5-12 d and 2.4 at 12-24 d (95% interval 1.7-3.6).
- **At 12-24 d I use 1.8, near the low end,** because the leftover is an upper limit: signals there are weaker and so noisier, and slow rotators may have changed more. This is a judgement, not a measurement.
- **Beyond 24 d the loss was not measured,** because the SAP check failed. PDCSAP itself read 0.12 at 24-40 d, so I use that and hold it for longer periods. If it is too low, the ranker declines more slow rotators; if I held 0.22 instead and
  the truth were lower, it would trust slow signals too much. The first error is the safer one.
- **Weaken each part of the signal by its own period.** A 16-d rotator often also varies at 8 d. PDCSAP removes most of the 16-d part and little of the 8-d part, which can make half the period look right. Scaling the whole curve by one number
  would hide that. The injected curve is therefore split into periods, and each part gets the fraction for its period.
- **Not modelled:** the loss also depends on the sector, the CCD and the phase of the signal.
- *Main alternative:* no scatter, only the typical fraction. Simpler, but every slow signal would then lose the same share, which the Kepler stars contradict.

- **What to do for PDCSAP** *(replaced 2026-12-22 by the loss measured on Kepler stars, decision 2)***:** for each star, remove a random fraction (0 to 1) of the part the trends could absorb. The ranker then sees both extremes. SPOC publishes the trend vectors for these light curves.
- **How to measure it:** take Kepler stars with periods of 1-40 d and compare their amplitude at the known period in SAP and PDCSAP, by period and brightness. Kepler's periods owe nothing to TESS.
- *Main alternative:* a fixed loss with period. Simpler, but the scatter from phase to phase is as large as the trend.

### 3. SAP or PDCSAP: what each choice means
| | SAP | PDCSAP |
|---|---|---|
| Is injection faithful? | yes | below about 5 d; slower signals need the random loss |
| Typical noise range (24 example stars) | 1.6% | 0.4% |
| Star-sectors with a strong peak at 5.5-8 d, near half the orbit (passing stars) | 45% | 3% |
| What the ranker must learn | to reject orbit systematics | to accept weakened slow signals |
| "Quiet" stars | 47% of the stars that pass have a persistent signal in SAP, probably mostly systematics (median 7.1 d): useful declines, but a real slow signal could hide among them | cleaner, as the stars were chosen in PDCSAP |
| Current ranker, 130 real SPOC rotators | 44 right, 8 wrong | 64 right, 8 wrong |
| Extra download | none | none (was: trend vectors) |

The recipe differs in one step, so both sets can use the same stars, signals and splits. Building both costs little and gives a paired comparison. The peak shares come from a search that stopped at 9.6 d, so they say nothing about 13.7 d itself.

### 4. Noise stars
- **Use every passing star; do not pick the flattest.** Each appears once without a signal and 2 or 6 times with one.
- **Brightness:** the list is short of bright stars (10% at Tmag 8-10, against 18% of SPOC stars), because bright stars fail the quiet test more often. Weights restore the mix when we quote rates. Stars brighter than 8 or fainter than 15 are untested.
- **Crowding:** keep it as it is. In SAP the signal is diluted by the star's own crowding value.
- **Sectors, gaps and cadence eras** come from the real light curves. 58% of the stars have 30-min data, 62% 10-min and 51% 200-s.
- **Not represented:** 13% of SPOC stars are catalogued variables, so they are absent from the quiet pool, and 26% of SPOC stars are giants against 21% of the list.
- **With 2-minute targets instead:** a new star list, a new download, brighter stars and different trend vectors. The recipe would stay the same.
- *Main alternative:* cut many-sector stars into short pieces to make more "stars". The pieces are not independent, so only as a fallback if the top-up fails.

### 5. Class mix
- **Rotators and quiet stars first.** Weights make quiet stars count 1 per rotator, as in the current ranker. The truth for the sky is probably more quiet stars, so rates are quoted for several mixes.
- **Systematics are not a separate class.** They come with the quiet stars.
- **EBs and pulsators, stage 3:** real stars, so their shapes are real. EBs from the Prsa et al. TESS catalogue; pulsators from Gaia, kept only if a second source agrees on the period. Labels follow P103's rules.
- **Independence:** exclude all 295 stars of `p135_periodic_vars.csv` (both halves), P103's test stars and the validation set.
- **Out of range:** pulsators below 0.125 d enter as declines.
- *Main alternative:* simulated eclipses in quiet stars. No download and exact truth, but idealised shapes; useful to fill empty period bins.

### 6. Leakage
- **Split by sky region, not by star.** Stars on one CCD share systematics. The nearest neighbouring field is typically 4.8 deg away and a CCD is 12 deg wide, so splitting by field is not enough. Blocks about 24 deg wide give 115 groups.
- **Near the ecliptic poles** most many-sector stars lie close together. Split those caps into quadrants, and report how many CCD-sectors are still shared.
- **All versions of a star stay on one side,** in the splits and in the cross-validation folds.
- **Validation set:** no quiet star is in it (checked by the quiet-star session). Drop training stars within 1 deg of a validation star (2% of the list). Nearly half lie within 12 deg, too many to drop, so some systematics are shared.
- **The locked 30% and `datasets/holdout.csv` are never read.** A test in the builder should refuse them.

### 7. Judging: fix this before any training
Compared: the new ranker, the current ranker and the hand rules, on the same light curves and today's code. Each new ranker is the mean of 3 seeds.

| Judging set | Pass | Reject |
|---|---|---|
| **A. Real TESS rotators,** the 130 SPOC stars of the unlocked 70% | at least as many right **and** no more wrong than the current ranker | more wrong, or fewer right, beyond the seed noise |
| **B. Held-out quiet stars,** about 570 | false periods no more common than with the hand rules | more common than with the current ranker |
| **C. False periods within 10% of 13.7 d,** on the stars of set B that can be searched to 13.7 d | at most 2% of those stars, and no more than the current ranker | above 5% |
| **D. True rotators near 13.7 d,** held-out injections | success at least 80% of that in the neighbouring bins | below 50%: it has learned to ban the orbit |
| **E. Held-out injections,** log-flat (the check set without a period prior) | no period bin below 10 d worse than the current ranker | any such bin clearly worse |
| **F. SMARTS dev sets** | reported only | never decides alone; a large drop must be explained |

- **All of A-E must pass to adopt.** A result between pass and reject means "not shown", and the current ranker stays.
- **Limit C was changed on 2026-12-22 by Rae** (relayed by the coordinating session), before any result existed. It used to count all judging stars (pass at 1%, reject above 2%), most of which cannot show
  such a period. About 160 stars should be searchable that far; the exact number follows with the final quiet-star list.
- **C and D belong together:** a ranker can reach zero false 13.7-d periods by never answering there.
- **Set A is small and has been looked at before.** It can catch harm, but may not prove a small gain. The locked 30% is the final test, once, with your word.
- **Set B's precision:** with 570 stars a true rate of 1% would be measured as 0.4-2.2%.

![power](figures/fig_power.png)
How well a false-period rate can be measured with a given number of quiet stars. At 570, rates of 1% and 5% are clearly apart; 1% and 2% are not.

### 8. Size, cost and stages
**Learning curve:** 250, 500, 1,000 and 2,000 quiet stars at 2 signals each; then 1, 2 and 4 signals at 1,000 stars; then the full set. Three seeds each. Stop growing when a doubling gains less than the seed noise.

| Stage | What | Time | Who |
|---|---|---|---|
| 0 | Fix the limits above; freeze the final quiet-star list and the split | short | Rae, then a session |
| 1. **Pilot (P139)** | 300 quiet stars (100 with many sectors), both flux types; score hand rules and current ranker; first small ranker | under 1 h | session |
| 2. **PDC loss (P140)** | Kepler rotators (trend vectors not needed) | **done 2026-12-22** | session |
| 3. **Full build (P141)** | read 15,600 star-sectors once into a local copy, then build and train | about 1-1.5 h reading; 20 min per flux; about 1 h training | Rae's local run |
| 4. **EBs and pulsators (P142)** | about 500 real stars | about 2 GB download | session, after your OK |

- **Measured:** 0.28 CPU-seconds per star with 1-3 sectors and 0.91 with 9 or more (24 stars, two flux types, two processes). The estimate assumes 6 workers scale perfectly. Reading time is scaled from the quiet-star run (58 min for 11,500 files).
- **Disk:** about 0.35 GB of tables per flux. The raw files are about 9 GB and stay on the drive. Injected light curves are not stored; seeds rebuild them.
- **Resumable:** one file per star, written atomically, as the current table builder does.

**The pilot stops the project if:**
1. The hand rules and the current ranker already give almost no false 13.7-d periods on SPOC quiet stars. That is possible: most of the known ones were on QLP light curves, and 78% of SPOC stars cannot be searched that far. The set would then have to earn its place on other errors.
2. Injected rotators are recovered much more often than real ones of similar period and amplitude. The injections would be too easy.
3. A ranker trained on 300 stars is clearly worse than the current one on real rotators.

### 9. Reuse
| Carries over unchanged | SPOC-specific |
|---|---|
| signal draws, seeds and labels | the quiet-star list (each pipeline needs its own check) |
| injection function: takes any list of (time, flux) pieces | `CROWDSAP` dilution and the PDC-loss step |
| splits, class rules, weights, judging table | quality flags |
| learning-curve and seed-averaging code | brightness limit near Tmag 13.5 |

For `unpopular` or Robby's light curves the pixels are ours, so signals can go into the pixels before the correction (`pixel_injection.py`), and the loss is exact instead of bounded.

## What I checked
![examples](figures/fig_examples.png)
Seven of the 24 example stars, first 60 days; grey is the injected light curve, blue the signal. In the third row a 9.9-d rotation is obvious by eye but declined: with one sector our limit is about 9 d.

![outcomes](figures/fig_outcomes.png)
What today's pipeline (hand rules) does with the 24 examples. On these stars every success is below 6 d. Clear, strong signals beyond that are declined, mostly because of coverage. This is an illustration, not a success rate.

- 24 example stars, both flux types: 7 right in SAP and 11 in PDCSAP, counting answers in the shear band; 1 wrong (SAP).
- Coverage and brightness come from the 4,666 SPOC stars of the quiet-star candidate table, weighted to the whole sky.
- Tests: 925 passed, 2 skipped. No pipeline code was changed.

## What didn't work, and caveats
- **Real rotators already on disk can't show the PDC loss.** Beyond 13 d their PDCSAP amplitude is 0.2-0.4 of SAP's, but SAP's amplitude there is mostly systematics.
- **The top-up numbers are expectations.** I assumed 400 of 522 pass, the figure in the quiet-star report. Its recheck was still running, and its newer code also drops stars with QLP periods, so the total may fall.
- **Searchable limits** were computed from ideal sectors. Real gaps make them slightly shorter.
- **Example PDCSAP light curves have no PDC loss applied,** so their slow signals look too good.

## Reproduce
```bash
PY="nice -n 15 /Users/raeholcomb/micromamba/envs/ss_arm64/bin/python"; R=reports/2026-12-22_p99-spoc-training-design; POOL=$R/data/pool_snapshot_9c63225.csv.gz
${=PY} $R/pdc_bound.py $POOL     # Data_Vault, 1 process, about 1 min
${=PY} $R/examples.py $POOL      # Data_Vault, 2 processes, about 30 s
${=PY} $R/summaries.py /Users/raeholcomb/Documents/GitHub/ss_redevelopment
${=PY} tools/run_notebook.py $R/notebook.ipynb --kernel ss_arm64
```
`pool_snapshot_9c63225.csv.gz` is the quiet-star list at commit `9c63225` of its branch.

## Citations
Full entries in `docs/BIBLIOGRAPHY.md`: Boyle et al. 2026 (TARS); Caldwell et al. 2020 (TESS-SPOC); Smith et al. 2012 and Stumpe et al. 2014 (PDC); McQuillan et al. 2014 (Kepler periods); Giles et al. 2017 and
Ioannidis & Schmitt 2020 (spot lifetimes); Prsa et al. 2022 (TESS EBs). Our own reports: P64, P91, P94, P102, P103, P104, P113, P135.
