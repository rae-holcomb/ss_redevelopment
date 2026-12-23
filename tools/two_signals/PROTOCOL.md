# Second signals in real TESS light curves: rules, fixed before measuring (P174 stage 2, 2026-12-22)

Rae said "Start stage 2" on 2026-12-22. **Real light curves only: no fake signals, not even in unit tests.** Definition and reasons: `reports/2026-12-22_p174-two-signal-literature/`.

## Stars (all on disk, TESS-SPOC full-frame light curves)
- **Known rotators, 480:** 195 Kepler stars (`tools/spoc_training/kepler_stars.csv`) and the `dev` half (285) of `tools/own_ranker/fresh_stars.csv`. The `judge` half is dropped as soon as the file is read. The TESS validation set is not used.
- **Quiet stars, 1,494** (`tools/spoc_training/step2_stars.csv`): only to set the level that noise reaches. Those with at least 2 sectors are split by TIC order into two halves, alternating: *calibration* and *check*.
- Ordinary stars, K2 stars with two published periods, and pixel cutouts need downloads, so they wait for Rae's OK.

## Search, for one star and one flux
1. 30-min grid, each sector on its own, first 14 sectors. **PDCSAP is the main result**; SAP is reported beside it.
2. **Main period P1:** the published one, refined within 10% on the light curve. For a quiet star: the period of a random rotator, so that the same amount of freedom is removed.
3. **Remove** P1 with 4 harmonics, each allowed to change linearly through the sector, and variation much slower than the trial period.
4. **Strength** at trial periods 0.1-12.3 d: the share of the remaining variance that a sine explains, all sectors together, free phase and strength in each. S = this share / the 95th percentile of the 100 calibration quiet stars closest in brightness with at least as many sectors (cut to the same number).
5. **Take the highest S.** If it is not a separate second signal (rules below), remove it as well and look again, at most 4 times.

## Rules for a second signal
- S at or above a limit k. **k is the only tuned number:** the smallest value (steps of 0.05) at which at most 1% of the calibration stars pass all rules. It is then tested once on the check half.
- **Repeats:** in at least 2 sectors, the best period within a factor 1.3 agrees with P2 to 10% and passes the single-sector 95% level.
- **At least 3 cycles** in the longest sector.
- **Class by period,** first match wins: *close pair* if the ratio to P1 is below 1.3; *harmonic, ambiguous* if within 5% of 2-5 times P1 or P1/2-P1/5; *instrument* if within 10% of 13.7 or 6.85 d (27.4 d is outside the search); *separate* otherwise.
- **The rate is that of separate signals.** Also reported with 1.2 and 1.45 in place of 1.3.
- P1 counts as visible if the light curve before removal has S >= k within 10% of P1 or P1/2. The rate is given for all stars and for those with P1 visible.

## Causes, from catalogues only at this step
- *Neighbour hint:* a TARS star within 3 arcmin has P2 (or half or twice it) within 3%. The chance rate comes from the same match with the P2 values shuffled between stars.
- *Companion hint:* RUWE > 1.4 or a Gaia non-single-star flag. *Pulsation hint:* Teff >= 6500 K and P2 < 3 d.
- Everything else is "unknown". Hints are not proof; the pixel check decides later.

## Reported whatever comes out
Rates with 95% intervals, the false-alarm rate on the check half, every separate case plotted, and the comparison with the published 2% (TARS, Kepler field) and 5-13% (clusters). Differences above a factor of 2 are explained or left open.

## Amendment 1 (2026-12-22, made AFTER seeing the first result)
**First result, kept in `runs/p174/first_rules/` and in the report:** 89 of 477 rotators (18.7%) had a separate signal in PDCSAP, with 5 of 557 false alarms in the check half. Too many to believe: about half lie at 4-6 d beside a main period of 6-14 d, are not seen in SAP, and pile up near 5 d, where the search changes how much slow variation it removes. They look like leftovers of a main signal that changes shape. Quiet stars have no main signal, so they could not warn of this.
- **New rule, checked before all others:** a period is *unresolved from the main signal* if its frequency is within 2/T of the main one or its harmonics 2-4 (T = longest sector). Reason: a sector of length T can't separate signals much closer than 1/T, and a removed signal with a linear change leaves remains up to about 2/T. Also reported with 1.5/T and 3/T.
- At most 6 looks instead of 4, so leftovers don't use them up. The limit k is set again by the same rule on the calibration half.
- Because this rule was chosen after seeing the data, the new rate is not a blind measurement. Independent confirmation (Kepler light curves of the same stars) is proposed.

## Amendment 2 (2026-12-22, made AFTER looking at the pages of the second result)
**Second result, with amendment 1:** 49 of 477 (10.3%, 7.9-13.3%) in PDCSAP, 4 of 557 false alarms in the check half. The rate above stays the result of the rules. But the pages show two kinds of case: narrow peaks standing alone, and tops of a broad hump of leftovers, mostly at P2 above 1 d.
- **Grade added, no case removed:** *isolation* = S at P2 / the 90th percentile of S within a factor 2 in period, leaving out the peak itself (1.5/T in frequency), with only the main signal removed. A case is *clear* at 3 or more; the value 3 was set before the isolations were computed. Rates are given for all cases and for clear ones.
- **Gaia variables added to the neighbour hint:** the published DR3 period of any variable star within 3 arcmin, matched in the same way as TARS (P2, half or twice it, 3%), with the same shuffled chance rate. TARS lists only rotators, so it misses eclipsing binaries and RR Lyrae stars.
