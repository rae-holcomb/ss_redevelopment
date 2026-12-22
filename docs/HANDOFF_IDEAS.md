# Rae's ideas, for the coordinator (2026-12-14)

From a brainstorm between Rae and a side session. **You own everything here except the noise-free simulation experiment (P77),** which stays with that side session.

"Decided" means Rae said so in that chat. "Suggested" means the side session recommended it and Rae hasn't ruled on it. Confirm suggested items, and any launch, with Rae in your own session.

## Suggested order
Rae hasn't confirmed this. It should feed the roadmap rewrite.
1. Score the ranker on the unlocked 70% of the real-TESS validation stars (P64). It's the first real-data test of the ranker.
2. Build the Roman rotator set (P34), which is on the critical path.
3. Run known non-rotating variables through the pipeline, then build the two flags (T29).
4. Explore the finer long-period Lomb-Scargle pass (P78 with P75), once P77's grid test is in.
5. Make our own TESS injections (D3), once P77 shows which signals are hard.

## 1. Choosing candidates

| Rae's question | Answer | Next |
|---|---|---|
| Mix peaks of highest power with peaks highest above the local background? | **Already done** (T5). Lomb-Scargle (LS) and the ACF spectrum fill half their slots each way; `_select_peaks` in `guesses.py`. The background is a median of nearby peaks, not a noise model. | None |
| String length methods? | Suggested: skip for finding candidates. Sensitive to point-to-point noise, and evolving spots smear the fold. We already have phase dispersion (`phase_dispersion_stat`). Folding is more useful for P vs 2P and eclipsing binaries. | Consider under T29 |
| Are we using GLS? | Yes in effect: astropy fits a floating mean. We don't weight by flux errors. | Suggested: test weights when sectors differ in quality, or on Roman data |

**"Circle back" (Rae's idea, logged as P78).** If a star looks long-period, rerun LS on a finer grid at long periods.
- Our LS grid is coarse (`samples_per_peak=1`). On pure sines over 27 d, its highest point had a median power of 0.79 and a worst case of 0.41, where 1.0 is perfect.
- A finer grid only at long periods adds tens of frequencies. Compare running it on every star with running it only when triggered.
- Expect a modest gain: P75 estimated at most ~10 dev star-tables. Rae had deferred P75 until after P66 and P67, so ask whether this idea moves it up.

## 2. Better training and validation data (D3, P79)
**Decided:**
- **Star clusters are for validation, not training.** `tess_validation_v1` already has 178 cluster rotators.
- **Inject our own butterpy signals into quiet TESS stars.** Aim for what SMARTS lacks: fast rotators, contamination, and real coverage beyond one year.
- **Pick quiet stars by catalogue and pixel checks,** not only by flat light curves. Choosing the flattest would make the noise unrealistically clean.
- **Include known contamination as a labelled subset.**
- **Use TARS** (P79; Boyle, Bouma & Mann 2026): about 1 million TESS periods within 500 pc, up to ~25 d. Use it for comparison, for finding fast rotators, and for removing known rotators from the quiet list. It comes from the same TESS data, so agreement isn't independent proof. Nothing has been downloaded.

**Useful facts:** the ranker didn't improve from 1,000 to 3,000 SMARTS stars (Rae, 2026-12-16: likely stale; to be retested with a learning curve on our own training set, P99). butterpy 1.1.0 takes 2–32 s per 5-year light curve. Its quirks are listed in the [experiment plan](../reports/2026-12-14_noise-free-experiment-plan/README.md).

## 3. Periodic variables that aren't rotators (T29)
**Rae's question:** detect every periodic variable and sort by type later, or look only for rotators?

**Suggested: detect everything, then flag the type.** Spotted binaries are real rotators, so discarding early loses science. This matches the two flags Rae approved in November ("rotation-like" and "likely eclipsing binary"). Rae hasn't answered this directly, so confirm it.

**What we have to test on:**
- **Roman cadence:** 1,417 distinct non-rotating variables and binaries, as 4,251 single-season light curves (`wg6_roman_v0`). The side session first told Rae "about 4,250 variables", which counted light curves, not stars.
- **TESS:** 50 eclipsing binaries, but only 6 Gaia-class pulsators.
- **Gap to fill:** real TESS pulsators, from Gaia DR3 variability classes or similar.

**First look, hand arbitration, unlocked 70%:** the pipeline gave 29% of the non-rotator dwarfs a period (10 of 35), 6% of red-clump giants (2 of 34), and no white dwarfs (0 of 15).

## 4. Roman data
**Update (Rae, 2026-12-22):** scoping is P146, on hold (file formats only, no training use). Earlier: Rae's own task, exploring the available data and how to access it.
- Commissioning data was due to go public on 2026-12-08 through Roman's web nexus ([Astronomy](https://www.astronomy.com/science/nasa-releases-first-images-from-nancy-grace-roman-space-telescope/)). Science operations are due to begin in early January ([Spaceflight Now](https://spaceflightnow.com/2026/12/07/first-images-from-nasas-roman-telescope-capture-unprecedented-detail-of-the-cosmos/)). Neither has been checked against the archive itself.
- It should help with file formats and crowding more than with rotation, which needs long time series.
- No release date was found for bulge survey light curves.

## Working alongside the noise-free experiment
- **Its files:** `reports/*noise-free*`, new simulation modules and their tests. It won't edit pipeline code, `datasets/`, `benchmarks/` or `docs/HANDOFF.md`.
- **Task numbers:** it uses **P80–P89**. Start yours at P90.
- **Compute:** the rule of one heavy job at a time covers both sessions. Its full run (under an hour of pipeline time) is Rae's local job, so agree on a slot.
- **Environment:** butterpy 1.1.0, fleck 1.1.3 and shapely 2.2.0 were added to `ss_openblas` with Rae's OK. Numpy, scipy and astropy are unchanged.
- **Results it will send you:** the LS grid test (for P78), how period scatter depends on spot lifetime, coverage aliases, and which signals can't be recovered even without noise.
- **SMARTS spot counts grow with the rotation period (P81):** spots appear at a fixed daily rate but last a fixed number of rotations, so slow rotators have up to 100 times more spots and larger amplitudes. Check whether the ranker relies on this, and avoid it in our own butterpy training stars.
- **Already worth knowing:** **correction:** an earlier version said short-lived spots make periods about 4% short. That was a small-sample fluke (8 stars); with 40 there is no bias. The scatter is real (about 3% when spots decay in 5 rotations) and matches SMARTS.
