# What are the periods below 1 d that the working TESS method reports? Plan, fixed before looking at any light curve (P164, 2026-12-22)

**Known before writing this:** the counts (28 right of 52; 7 more on the 770 set-aside quiet stars), the four folded examples in the P151 report, P151's table of periods wrong in both fluxes, and P174's result that short second signals in the Kepler field mostly vanish in Kepler. **Nothing here is a blind test:** all 570 stars and the 770 quiet stars have been seen before.

## Stars
- `known`: every period below 1 d from `two_flux.report` on the 570 fresh rotators (285 dev, 285 judge), right and wrong.
- `quiet`: every period below 1 d the same rule gives the 770 set-aside quiet stars. Kept apart: there is no known period, so none is called right or wrong.
- The locked part of the TESS validation set is not opened. A neighbour that is on the validation list is reported without its ID.
- Real light curves only: no fakes, no injections. Pixel files are not downloaded.

## Possible causes, and what would support or rule out each
| Cause | Supports it | Speaks against it |
|---|---|---|
| **Neighbour's light** | a catalogued variable within 3 arcmin has P, P/2 or 2P; the light's centre moves with the wave, away from the star; the wave is much weaker or gone in Kepler; its strength changes with the aperture from sector to sector | centre of light stays on the star; the wave is as strong in Kepler |
| **Pulsation of the star** | hot enough (Teff 6500-10000 K for delta Scuti and gamma Doradus; giants excluded by position in the colour-brightness diagram), several independent narrow peaks, steady phase | one frequency plus harmonics; Teff below 6000 K |
| **Close or eclipsing companion** | steady phase, dips or two unequal halves at 2P, RUWE above 1.4, Gaia binary flag, star above the main sequence; signal on the star | centre of light moves to a neighbour |
| **Rotation of an unresolved second star** | changing shape, RUWE or position above the main sequence, cluster star, a second period published | steady phase over years |
| **Leftover or harmonic of the known rotation** | P within 2/T of a harmonic (2-5) of the known period, T = longest sector; the wave goes when the known period and its harmonics are removed | P far from every harmonic |
| **TESS systematic** | same period in other stars at the same time; exactly 1 d or a fraction of it, or of the 13.7 d orbit; present in few sectors, follows the background | seen in most sectors at one phase |
| **Published period wrong or incomplete** | the reported period is as strong as rotation usually is; TARS or another survey lists it; the known period has no signal in the light curve | the known period is clearly present as well |
| **Unknown** | nothing above, or the tests disagree | |

## Measurements, same for every star
1. **Refined period:** highest point of the sine power summed over all PDCSAP sectors within 2% of the reported period. Then a coherent version (one phase for all sectors), and the share of the per-sector power it keeps: near 1 means a steady signal.
2. **Wave:** peak-to-peak size after removing slower variation, in PDCSAP and SAP; strengths of the first four harmonics; difference of the two halves at 2P.
3. **Further frequencies:** the number of separate peaks between 0.1 and 1 d left after removing P with its harmonics, with P174's level from quiet stars if it can be reused, otherwise four times the local median amplitude.
4. **Known period:** wave size and power at the published period, in the same light curve.
5. **Centre of light** (`MOM_CENTR1/2` in the light-curve files): fit the folded wave to the centroid after removing slow variation and pointing (`POS_CORR1/2`). The slope, divided by the relative flux wave, is the distance in pixels from the aperture's centre of light to the source of the wave. The error comes from the same fit at 60 nearby periods. Combined over sectors on the sky. *Off the star:* more than 4 sigma and more than 0.5 px from the star's own position. *On the star:* within 0.5 px with an error below 0.25 px. Otherwise it says nothing. **Control: the right short periods and the main signals of other rotators should be on the star.** If they aren't, the test is dropped or corrected before it is used on the wrong ones, and this is reported.
6. **Neighbours:** all Gaia DR3 stars within 3 arcmin down to G = 20.5; variables from Gaia DR3, VSX, ZTF (Chen et al. 2020), the Kepler eclipsing-binary list, published Kepler rotation tables and TARS. Match: P, P/2 or 2P within 1%. **Chance rate:** the same match with the periods shuffled between stars, 1,000 times. A match counts as possible only if the neighbour's light in the aperture can produce the wave (its flux as a share of the star's must exceed the wave's relative size). Known contamination comes from much farther for very bright stars, so variables brighter than G = 12 out to 10 arcmin are also listed, as a weaker hint.
7. **Star:** Tmag, Teff, Gaia colour and absolute magnitude, RUWE, binary flag, contamination ratio, published second period.
8. **Kepler:** for stars whose Kepler light curves are on disk, P174's comparison (gone below 0.2 of the TESS strength, stays from 0.5).

## Labels
One label per star: `neighbour`, `pulsation`, `companion (eclipses or shape)`, `second star's rotation`, `leftover of the rotation`, `systematic`, `published period in doubt`, `rotation` (right answers), `unknown`. With one of three grades:
- **shown:** two independent tests agree, e.g. a possible neighbour match and a moved centre of light, or either one and the wave gone in Kepler.
- **likely:** one direct test, and nothing against it.
- **hint only:** circumstantial, e.g. temperature alone. These are counted with `unknown` in the headline and listed separately.
Conflicting direct tests give `unknown`. The right answers go through the same tests, so that the rate at which a test misfires is known.

## What separates right from wrong?
- **Main measure, chosen now for its physics: the size of the wave.** Cool stars that spin in less than a day are at the activity limit and normally vary by about 0.5% or more; 0.01-0.07% would be very unusual for them.
- Also looked at: centre of light, neighbour match, crowding, steadiness of phase, agreement of SAP and PDCSAP size, Teff.
- **Known trap:** nearly all right ones are cluster stars and all agreed wrong ones are Kepler stars chosen with long periods. A measure may just tell clusters from the Kepler field. So the wave size of real rotators below 1 d in the general field is checked from published tables (Kepler rotation catalogues, TARS): what share would a limit lose?
- **Threshold:** set on `dev` only. The limit is the middle (in log) of the gap if the two groups separate; otherwise the value that catches the most wrong ones with at most one right one caught. Then one count on `judge`.

## Ways to handle them (proposed, not adopted)
1. **Better flag:** the `below_1d` flag split in two, "likely rotation" and "likely something else".
2. **Second look:** for the second kind, drop all candidates below 1 d (and separately: remove the short wave, then run the same pipeline again), and apply the same frozen rule with the same limits to what is left. Count right and wrong periods gained, and how many more quiet stars get a period (1,493 training and 770 set-aside), because a second look is a second chance for a false period.
3. Both.
Each is given as right, wrong and unanswered stars for `dev` and once for `judge`. Dropping the period outright is shown for comparison only: Rae prefers flags.

## Not allowed to change
Pipeline defaults, the adopted rule and its limits, goals, scorecard, evaluation, dataset lists, baselines, existing tests. Changes to this plan after looking at light curves go below, dated, as amendments.

## Amendment 1 (2026-12-22, AFTER the first look at the measurements, before any label was given)
- **A centre of light on the star does not speak against a neighbour.** All 28 right answers sit within 3 arcsec of the star, so an offset is trustworthy. But 5 of the 10 wrong development stars also look centred, although their wave is gone in Kepler. Light from a far or bright neighbour can fall over the whole aperture, or come in through the background, and then it moves nothing. So: *off the star* counts as a direct test for a neighbour; *on the star* counts for nothing by itself.
- **Kepler counts as a direct test:** a short, steady signal that is gone there does not belong to the star.
- **Shown** therefore needs two of: possible catalogue match, offset of the light, gone in Kepler.
- The VizieR home site was down, so VSX came from the AAVSO's own interface and ZTF and the Kepler eclipsing binaries from the Harvard mirror. Same catalogues.

## Amendment 2 (2026-12-23, AFTER the neighbour match, before the background test and before any label)
- **TARS matches are not evidence.** TARS uses the same TESS pixels, so a TARS "neighbour" with our period may only show our own star's light. They stay in the table but do not count.
- **"The star itself" is now anything within 10 arcsec** (half a TESS pixel), not 6: NS Tau at 6.2 arcsec is the right star TIC 67787912.
- **Red giants:** the plan left them out of "pulsation". Four of the seven quiet stars are giants, which oscillate at periods of hours to a day. `pulsation` now includes them when P lies within a factor of 2 of the period expected from size and temperature.
- **New direct test, eclipse times:** a match with a published epoch is confirmed when the wave dips within 0.1 of a cycle of the predicted eclipses (chance 1 in 5), or half a cycle away from them (the same chance), see next point.
- **New direct test, background.** Several waves of far neighbours (87-141 arcsec) turned out to be upside down: brightest when the neighbour is in eclipse. Expected if the neighbour lies in the pixels used for the background: its light is then subtracted from every star around. Prediction, written before looking: adding the subtracted background (`SAP_BKG`) back removes the wave in those stars, and changes nothing in the right ones. *Background share* = the part of the SAP wave that is minus the wave in `SAP_BKG`; near 1 = made by the background correction. Counts as a direct test when it is above 0.5 and more than 4 sigma.
- **Position within a neighbour's direction:** for waves off the star, the angle between the shift and the matched neighbour is reported.

## Amendment 3 (2026-12-23, after the background test, before the limits were set)
- **Further frequencies count for a match too:** TIC 164527291 has several frequencies, and its strongest extra one is that of a bright pulsator 65 arcsec away. A match through a further frequency needs 0.2% agreement.
- **Second measure for the flag:** the *typical shift* = distance of the median position over sectors from the star. The weighted mean is dominated by single sectors when the aperture changes. Its limit is set like that of the wave size, on `dev` only, for the wrong stars that the size limit misses.
- **Red giants stay "hint only" star by star:** agreement within a factor of 2 with an expected period is weak. The group is compared with the share of giants in the pool.
- **Eclipse times:** the chance of agreeing with either "on time" or "half a cycle off" is 2 in 5, not 1 in 5, so for `shown` the sense must also fit the place: on time for a neighbour within 80 arcsec, half a cycle off beyond.
