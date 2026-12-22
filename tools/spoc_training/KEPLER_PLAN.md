# How much slow rotation does PDCSAP remove? Kepler-star test (P140b): plan, committed before any of these light curves is read

Rae approved the test on 2026-12-22 (relayed by the coordinating session). FFI light curves (TESS-SPOC) only.

## Problem with the stars already on disk, and why this sample avoids it
Beyond 13 d, PDCSAP keeps only 0.2-0.4 of the SAP amplitude of our known rotators, but SAP itself is mostly systematics there, so that ratio is not a loss.
Here **Kepler's amplitude is an independent third reference**, measured by another instrument that has no 13.7-d orbit.

## Stars (`kepler_stars.py select`, seed 140; catalogue values only)
- Period and amplitude (`Rper`) from McQuillan+2014; the period must agree within 10% with Santos+2019/2021, which also drops every factor-of-two case. Stars with a Santos binary/pulsator flag (`flag1`/`Fl1`) are dropped, except below 3 d (see the revision).
- 1-40 d, seven period bins (edges 1, 3, 5, 8, 12, 16, 24, 40 d), 30 stars each, half with Rper 0.3-0.7% and half with 0.7-2%, so that amplitude does not change with period.
- Kepler magnitude below 14, Tmag 8-13.5, TIC contamination ratio below 0.2 (CROWDSAP corrects for it), at least 2 TESS-SPOC FFI sectors.
- None in `tess_validation_v0/v1` (either split), among the SMARTS noise stars (which covers the holdout without opening it), or in the EB lists.

## Measurement
1. **Amplitude per sector:** least-squares fit of a constant plus sine and cosine at the known period (plus the first harmonic when the period is below 13.7 d) to the 30-min light curve;
   A is the 5-95% range of the fitted curve over the sector's own cadences. SAP is divided by CROWDSAP; PDCSAP is already corrected for dilution.
2. **Remove systematics on average:** the same fit, at the same periods, to the pilot's quiet stars gives the squared amplitude A0^2 that systematics and noise produce alone (median, by flux type, period and Tmag half).
   Per star: A^2 = mean over sectors of A^2, minus A0^2, floored at zero.
3. **Kept fraction** of a period bin = median of A / Rper, divided by the same median in the 3-5 d bin. This cancels the TESS/Kepler colour difference and the different amplitude definitions.
   95% interval: bootstrap over stars, both bins resampled.

## Reading the result, fixed now
- **Validity check:** SAP should keep everything. In a bin where the SAP kept fraction lies outside 0.75-1.33 with an interval that excludes 1, the method has failed there and the PDCSAP value is "not measured".
- Otherwise the PDCSAP kept fraction is the measured loss. It is set against the design's upper bound (kept, 8 trends: .95, .91, .78, .72, .41, .41, .28 at 3, 5, 7, 10, 13.7, 20 and 30 d).
- Expected precision (corrected before any light curve was read; first written as 20%): with 30 stars per bin, 16 in the reference bin and a factor-2 star-to-star scatter, the 1-sigma error is about 30%.
  That can show the 59% loss expected at 13.7 d and beyond, but not the 28% at 10 d, nor anything smaller.
- **Known weakness:** Kepler observed 2009-2013 and TESS from 2019, so each star's spots have changed. Only medians over many stars mean anything, and they assume the change does not depend on period.
- Also reported: SAP and PDCSAP amplitudes against period star by star, the split by Kepler amplitude, and the number of stars whose A^2 is floored.

## Revision, 2026-12-22, before any light curve was read
The first catalogue query gave only 70 stars, one of them below 3 d. Two causes, two changes:
- **My shortcut** drew 400 stars per cell before cutting on brightness, and most were too faint. The Kepler magnitude cut now comes first.
- **Bright 1-3 d stars are nearly all flagged** as possible close binaries or pulsators. The reference bin is therefore 3-5 d, unflagged. Flagged stars fill the 1-3 d bin, which is a **check only**:
  their signals are steadier than spots, so they should keep about the same fraction as the reference, and any difference shows how much spot changes since Kepler matter.
- **Cost of the new reference:** by the design's upper bound PDC may remove 5-9% at 3-5 d, so the kept fractions could be up to 9% (relative) too high. That is well below the precision, and it is stated with the result.
- **Second draw: 108 stars** (10 in the 3-5 d bin). **Wider cuts:** about half the bright stars have fewer than 2 TESS-SPOC sectors, so the Kepler magnitude limit went from 13.5 to 14 and the contamination limit from 0.1 to 0.2. Up to 60 candidates per cell are checked. Cells that still hold fewer than 15 stars stay short, and their intervals will be wider.
- **Final draw: 195 stars**, 1,087 files, 0.49 GB (`kepler_stars.csv`). Every bin has 29-30 stars except 3-5 d, which has 16. If the 1-3 d check bin agrees with it within its interval, the result is also given with both bins as the reference (46 stars), as a secondary number.

## Method test on fake signals, 2026-12-22, before any Kepler-star amplitude was measured
`kepler_measure.py test` puts sinusoids with a known loss into quiet stars. PDCSAP kept fractions come back at 1.04, 0.78, 0.80, 0.45, 0.38 and 0.32 for true values of 1.05, 0.84, 0.74, 0.42, 0.42 and 0.32
(1-3, 5-8, 8-12, 12-16, 16-24, 24-40 d). 95% intervals are wide, about a factor of 1.5-2 each way.
**The SAP check is weaker than planned:** SAP systematics scatter its kept fraction between 1.1 and 1.6 even when nothing is lost, with intervals of a factor of 2. It can only catch a gross failure, so passing it is weak support.
Quiet stars for the background: the 300 pilot stars, at most 4 sectors each.
