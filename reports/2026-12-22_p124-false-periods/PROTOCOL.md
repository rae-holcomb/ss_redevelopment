# Protocol: false periods of the current `unpopular` version and the triple (second half of P124)

Written on 2026-12-22 and committed **before any cutout was downloaded**. Code: `tools/lc_pilot/false_periods.py` (stars, download, answers, checks) and `false_rates.py` (rates and decision). The settings and the triple's
vote are those of the tuning, unchanged.

1. **Stars.** 100, from the P102 noise pool: catalogue-quiet and passed its light-curve checks (`quiet` or `systematic_common_mode`), before the later cap on the pool's composition (`in_pool`), which was a random thinning and
   not a check. Not used in P112, P122 or P124; no validation or holdout star.
2. **Draw** (seed 124, `data/stars.csv`). In random order, each star takes a free place: 50 per era (30-min: Sectors 1-26; 10-min: Sectors 27-55), by brightness 12 at Tmag 10-11.5, 19 at 11.5-12.5, 19 at 12.5-13.5. At most
   3 stars per sky field and era, because neighbours share systematics. Sectors: a random run of 4 consecutive ones with a published light curve that MAST also serves as a cutout. How quiet a star looks plays no part.
3. **Versions.** *Current*: no polynomial. *Triple*: current without and with the polynomial, plus C; the period most of them agree on. The parts and the plain aperture are reported too.
4. **What is counted.** Any period our pipeline (`_v10`) reports. Each one is then checked, because the star may really rotate: the pool was vetted for periods up to about 13 d only, from other light curves.
   - *Likely real*: our pipeline finds the same period (within 15%) in a published light curve of the star (SPOC or QLP on disk, same or other sectors), and it is not 12.5-15 d. Near the TESS orbit, agreement proves nothing,
     since other pipelines share the systematics.
   - *False*: no published light curve and not the plain aperture gives that period, and at that period an uncorrected light curve of the same sectors (plain aperture, SPOC SAP or QLP SAP) varies by less than half of ours.
     The correction must have made the signal.
   - *Uncertain*: everything else.
5. **Rates** with exact binomial 95% ranges, by era and period, and for 13-14 d. The headline counts *false* and *uncertain*. "All reported" and "false only" are given beside it.
6. **Comparison.** Both versions see the same stars, so the difference is taken star by star; its 95% range comes from resampling sky fields.
7. **Is it worth it?** Reliability = right periods / all reported periods, from P124's spot results at 7-30 d and the false rates here, for a share of stars without rotation. The triple is *worth it* if, at a share of
   50%, its reliability is at most 3 points below the current version's at **both** ends of the range of the difference; *not worth it* if it is lower at both ends; otherwise *unclear*, and that is what would call for
   more stars (Rae decides). The curve over all shares is shown, since we don't know the share. The 3 points and the 50% are my choices. 1-3 d is reported beside it with the same formula and does not enter the rule.
8. **Neighbours.** Light from TIC stars out to 150 arcsec, weighted by the part that falls into the 3x3 aperture (real TESS PRF), and the measured aperture flux against the flux expected from the star's magnitude. Recorded for
   every star; no star is dropped for it. Rates are also given without the stars that have more foreign than own light.
9. **Limits.** Download stops above 55 GB, or if the sizes predict more. Stars come in random order, so a partial set would still be a fair sample. Stars that cannot be scored are listed.
