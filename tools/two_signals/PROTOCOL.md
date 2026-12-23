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

## Kepler check (2026-12-22, fixed BEFORE any Kepler light curve was opened)
Rae approved the download ("Download them"): Kepler long-cadence light curves of the 33 Kepler stars with a separate second signal in either TESS flux. Real light curves only. **Question for each star: is the TESS second signal there in Kepler, and as strong?** Kepler's pixels are 4 arcsec (TESS: 21), so a neighbour's signal should vanish or shrink.
- **Light curves:** every quarter, points with SAP_QUALITY = 0, cut into pieces of 27 d (at least 20 d long), on the same 30-min grid. Same flux as the TESS detection: PDCSAP, or SAP divided by the header's CROWDSAP for stars found in TESS SAP only.
- **Same search functions as for TESS.** P1 is refined within 10% on Kepler and removed with the slow variation. The peak is the highest share within 0.5/27 cycles per day of the TESS P2.
- **Present in Kepler:** isolation there of 3 or more (the value already used for *clear*). **Strength ratio:** Kepler / TESS amplitude at P2, measured in the same way in both, with only P1 removed.
- **Verdicts:** *stays* = present and ratio at least 0.5; *gone* = ratio below 0.2, present or not; *unclear* = anything else.
- **Chance rate:** the same test on each star at the P2 of every other star, leaving out periods within 2/27 cycles per day of its own P2 or P2 x 2 and those that `period_class` does not call separate from P1. Reported: how often "present" comes out.
- **Expected if the catalogue causes are right:** the named neighbours are gone. This tests the method; a named case that stays is looked at on its own.
- **What it can't show:** a neighbour within a few arcsec also stays. Spots change in ten years, so a rotation signal may shrink without being a neighbour's; an eclipsing binary or RR Lyrae star would not. *Gone* is therefore strong evidence only for short, steady signals.
- The 6.3% rate is not changed by this check. It is reported beside it: how many of the clear Kepler-field cases stay.

**Added AFTER the first Kepler result** (none of the 33 stays): a control on whether the test can find a real signal in Kepler at all. The main period itself, up to 12 d and with nothing removed, goes through the same isolation test at its TESS value, and its amplitude is compared between the two missions. No verdict or threshold was changed.

## K2 recovery test (2026-12-22, fixed BEFORE any of these light curves was opened)
Rae approved the download. **Question: when a star is known to show two periods, how often does the TESS search find the second one?** Stars: `k2_stars.csv`, 67 stars of the Pleiades, Praesepe and Taurus with two published K2 periods (Rebull et al. 2016, 2017, 2020) that our rules would call separate, a second period of 0.1-9 d, and at least 2 TESS-SPOC sectors. Validation and `judge` stars are left out before anything is listed.
- **The search runs unchanged:** same limits k, same rules, main period = the published first one, PDCSAP the main result and SAP beside it. **Nothing may be tuned on the outcome.**
- **Found:** a separate case that passes all rules and lies within 5% or 0.5/27 cycles per day of a published second, third or fourth period. *Found and clear:* isolation of 3 or more as well. *Another period:* a separate case that matches none of them.
- **Is it in the TESS data at all?** *Present* = isolation of 3 or more at the published second period with only the main one removed (the Kepler-check test). Missed but present = the rules lose it. Not present = TESS does not show it, or shows it too weakly.
- **Main number:** stars as bright and uncrowded as the 480 rotators (Tmag 8-13.5, contamination ratio below 0.2). All 67 are given beside it; most are fainter than the rotators.
- Limits known beforehand: K2 periods are not perfect truth, spots change between the missions, and young cluster stars vary more than field stars.

## Neighbour test (2026-12-22, fixed BEFORE any neighbour's data was opened)
Rae asked whether the period is really found in the neighbour, not only lost from the main star. For every Kepler star whose Gaia neighbour has the same period:
- **A. Kepler light curve of the neighbour itself,** where the Kepler Bonus set has one (Martinez-Palomera et al. 2023, one light curve per Gaia source, PSF photometry): same pieces and same test as the Kepler check, nothing removed. *Found* = isolation of 3 or more at P2.
- **B. Gaia's own brightness measurements of the neighbour** (G band, DR3): two sines (the published period and its half) fitted. *Found* = they explain more than in 99% of 1,000 shuffles of the measurements among the times.
- **C. Same clock:** the TESS signal of the main star, all sectors tied together in absolute time, at the neighbour's exact frequency. Coherence = |sum of the sectors' vectors| / sum of their lengths: 1 if every sector keeps the neighbour's beat. *Same clock* = higher than for 99% of 1,000 frequencies drawn within 0.5/27 cycles per day. The exact frequency comes from Gaia. Needs at least 3 sectors.
- **D. Bright enough:** the share of the neighbour's light that must fall into the TESS aperture = TESS amplitude / (neighbour's amplitude x its brightness relative to the main star). Above 1 rules the neighbour out as the only source.
- Reported for every neighbour, also where a test fails. The unnamed cases (no neighbour with that period in the catalogues) would need light curves of every star around them, a larger download that needs Rae's OK.
- **Change made after opening the files but before any measurement:** some Kepler Bonus light curves hold only the first 10 days, so for test A pieces need 8 d instead of 20 d, and the 0.5/27 window and isolation use the longest piece instead of 27 d.

**Added AFTER the K2 and neighbour results:** the cluster stars among the 480 rotators are looked up by position (3 arcsec) in the same K2 tables, to see whether K2 lists the second periods found with TESS. A match uses the *Found* rule above. No rule or threshold was changed.
