# What are the periods below 1 day that the TESS method reports?

**Date:** 2026-12-23 · **Author:** short-period session (Claude) · **Branch:** `claude/p164-short-periods-6b51fb` · **Status:** merged (Rae, 2026-12-23); **the proposed flag split is not adopted**, because a neighbour check must not depend on published variables (P180)

## Key Question/Problem
Our working TESS method is reliable from 1 day up, but nearly half of the periods it reports below 1 day disagree with the published rotation. What are these short periods really, and how should we treat them?

## TL;DR
**Most of the wrong short periods are the light of another star.** Of 52 periods below 1 d on known rotators, 28 are right and 24 wrong. The 24 are:

- **19: a variable star nearby,** 24-141 arcsec away. 16 of these pass at least two independent tests. In 15 it is an eclipsing binary seen at half its orbital period.
- **3 (all the wrong cluster stars): real rotation.** Our period is in the published K2 tables, as a second period or as a value that was later passed over. They are not errors of our method.
- **2: unknown.**

**Neighbours beyond about 80 arcsec act in an unexpected way.** They lie in the pixels used to measure the background, so their light is *subtracted*, and the wave appears upside down.

**Two simple signs separate the groups.** I set the limits on the development stars only.

| Sign | Development: wrong / right caught | Judging: wrong / right caught |
|---|---|---|
| Wave smaller than 0.53% | 9 of 10 / 0 of 15 | 11 of 14 / 0 of 13 |
| A catalogued variable within 3 arcmin has the same period (or twice, or half) | 10 of 10 / 0 of 15 | 9 of 14 / 0 of 13 |

The judging stars missed by the size limit are the three cluster stars, so all 11 Kepler stars there are caught.

**A second look for the real rotation recovers little:** 2 of the 21 flagged stars, both development stars.

**Nothing here is a blind test:** all these stars had been seen before. The size limit would also mark many real fast rotators in the general field, so it should warn, not reject.

**You need to decide** whether to split the "below 1 d" flag as proposed. Nothing was adopted.

## Task and goals
P164 in `docs/TASKS_PROPOSED.md`. No goal in `goals.json` applies, and no pipeline code changed, so there is no scorecard to compare. Not used: the locked validation stars, fake light curves, new light-curve or pixel downloads.

## What I did
1. **Wrote the plan before looking at any light curve** (`tools/short_periods/PROTOCOL.md`, commit 8f24b6d). Three amendments followed, each made after seeing results and dated there.
2. **Rebuilt the list** from the saved scores: 28 right of 52, as reported before, plus 7 false periods on the 770 quiet stars.
3. **Tested each star** for: a catalogued variable with the same period (Gaia, VSX, ZTF, Kepler eclipsing binaries); a shift of the light's centre in step with the wave; eclipse times; the subtracted background; and the same star in Kepler, where the light curves were on disk.
4. **Set limits on the 285 development stars,** then counted once on the 285 judging stars.

## Results
### What they are
![causes](figures/fig_causes.png)

| Group | Cause | Stars | How sure |
|---|---|---|---|
| Wrong, Kepler field (21) | neighbour | 16 | shown (two or more tests) |
| | neighbour | 3 | likely (one test) |
| | unknown | 2 | one has no sign of any cause, in the other the tests disagree |
| Wrong, clusters (3) | second star's rotation | 2 | likely |
| | published period in doubt | 1 | likely |
| Quiet stars (7) | red giant oscillating | 4 | hint only |
| | neighbour / background light / unknown | 1 / 1 / 1 | likely / likely / - |

No case looks like pulsation of the star itself among the known rotators, or like a leftover of its known rotation.

### Typical cases
![examples](figures/fig_examples.png)
Left: the wave in TESS (SAP). Middle: what the background correction added. Right: the same star in Kepler. Look at rows 3 and 4: the wave is *brightest* at phase 0, when the neighbour is in eclipse, and in row 3 the background shows the same shape.

### Four independent signs of a neighbour
**1. Same period.** 19 of the 21 Kepler stars have a catalogued variable with a matching period within 0.2%. Periods borrowed from the other stars match 0.25 times. (One of these 19 is the star where the tests disagree. One further star matches through its second frequency: a bright pulsator 65 arcsec away.)

**2. Gone in Kepler.** Kepler's pixels are 4 arcsec wide, TESS's 21. All 10 wrong development stars have Kepler light curves on disk, and none shows the wave.
![kepler](figures/fig_kepler.png)
The green points are only the noise in Kepler. The wave is at least 6 times weaker there, typically 35 times.

**3. The light sits off the star.**
![positions](figures/fig_positions.png)
All right answers (blue) lie within 3 arcsec of the star. Several wrong ones lie more than half a pixel away, along the line to the matched neighbour. The test only works one way: a wave centred on the star can still be a neighbour's.

**4. Eclipses on time, or exactly upside down.**
![senses](figures/fig_two_senses.png)
Left: neighbours within 65 arcsec dip when their eclipses are due. Those beyond 87 arcsec are close to half a cycle off. Right: where it can be measured well, the background correction explains the whole wave of the far ones, and none of the right answers. I wrote this prediction down before testing it.

### The three cluster stars
| Star | Ours | Adopted period | Published as well |
|---|---|---|---|
| TIC 440694910, Pleiades | 0.370 d | 0.472 d | 0.3702 d as second period (Rebull et al. 2016); both are in our light curve |
| TIC 436640602, Hyades | 0.431 d | 7.49 d | 0.43 d as second period (Douglas et al. 2019); Gaia's RUWE of 8.3 suggests a close pair |
| TIC 456892137, Hyades | 0.904 d | 8.8 d | 0.90 d from K2 (Douglas et al. 2019); 8.8 d is an older ground-based value |

Counting them as real, every cluster period below 1 d is a rotation signal (31 of 31).

### Is the size of the wave a fair test?
![size](figures/fig_size.png)
Left: contamination makes small waves, and 0.53% lies in the gap. The one large orange point is an eclipsing binary only 43 arcsec away. A shift of the light by more than 7.8 arcsec catches it and no right answer, but that second limit rests on this single star.

**The trap:** all right stars here are young cluster stars, and all contaminated ones are in the crowded Kepler field. Right: in published catalogues, 24-34% of the cool stars and 59-66% of the hotter ones with periods below 1 d lie under the limit. Some of those are contaminated or pulsating themselves, but not all. So a small wave alone is a reason for doubt, not proof.

### Can the real rotation be found instead?
![handling](figures/fig_handling.png)

- **The known period is among the candidates of 15 of the 24 wrong stars,** but rarely strong enough to report.
- **Second look on the flagged stars:** 2 right on the development set, none on the judging set. Leaving out candidates below 1 d adds one wrong period, removing the wave and running everything again adds one (half the real period).
- **Most of the drop in wrong periods comes from withholding the short period,** not from the second look.
- **No extra false periods:** 0 of the 15 quiet stars with a short period get a new one.
- **It must stay limited to flagged stars.** Used on every short period, it would replace right answers by wrong ones.

### Quiet stars: many are red giants
![giants](figures/fig_giants.png)
Of all 15 quiet stars that get a period below 1 d (8 training, 7 set aside), 9 are red giants, against 17% of the quiet stars overall. By chance that would happen about 3 times in 10,000. Red giants oscillate at periods of hours to a day, and 8 of the 9 periods lie within a factor of 2 of the value expected from size and temperature. For a single star this is only a hint.

## Proposal
| Option | Gain | Loss |
|---|---|---|
| **A. Split the flag (recommended):** "neighbour has this period" (catalogue match), "small short wave: doubtful" (below 0.53%), otherwise "short period" | points at 10 of 10 and 11 of 14 wrong periods | none of 28 right ones here; a quarter to two thirds of real fast field rotators would be marked doubtful |
| **B. Second look for flagged stars,** shown as an extra candidate | 2 more right periods in 570 stars | 1 more wrong one |
| Withhold flagged periods (for comparison) | wrong periods 15 to 5 and 25 to 14 | hides real fast rotators in the field |

I recommend A now, with the catalogue match as the stronger of the two flags. B is too little gain to be worth its cost.

## What didn't work, and caveats
- **"On the star" proves nothing.** I had planned it as evidence against a neighbour. Five development stars pass it although their wave is gone in Kepler.
- **Eclipse times** of a few catalogue entries are too old or imprecise. I used the best source per star.
- **The background test** is too noisy in most stars (7 of the 21 are precise enough to plot).
- **The 0.2% match tolerance** was picked after seeing the matches; the plan said 1%, where chance gives 1.7 matches in 21 stars instead of 0.25.
- **These stars exaggerate the problem.** The Kepler stars were chosen with periods of 3.5 d or more, so every short answer there is wrong by construction, and the field is crowded.
- **Contamination is probably not limited to short periods.** Only periods below 1 d were checked.
- **P151's saved files hold outdated ranks** (`runs/p151/scored_*.pkl`, saved before that report's own fix). My scripts compute them again. None of the 570 stars changes.

## Open questions for Rae
1. **Split the short-period flag as in option A?** *Recommend yes.*
2. **Correct the reference periods of the three cluster stars?** *Recommend* marking them "more than one published period" and not counting them as wrong. This changes past counts slightly, so I left them alone.
3. **Should red giants leave the quiet pool?** There are 395 among the 2,263 stars here. *Recommend* deciding after a closer look (P178).
4. **Two small downloads, if you want certainty.** Neither is needed for the proposal.
   - Kepler light curves of the 11 wrong judging stars: about 80 MB. Would settle the 3 "likely" cases and the 2 unknown ones.
   - TESS pixel cutouts (15x15 pixels) of the two unknown stars, TIC 158272619 and TIC 120253373, 11 sectors: roughly 120 MB, a rough estimate.

## Reproduce
```bash
PY=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python; T=tools/short_periods; R=reports/2026-12-23_p164-short-periods
$PY $T/sp_stars.py
$PY $T/sp_catalogs.py                    # small lookups, cached in data/p164/cache; about 5 min the first time
nice -n 15 $PY $T/sp_measure.py          # 8 s; needs Data_Vault for the 7 quiet stars (read only)
$PY $T/sp_kepler.py && $PY $T/neighbours.py && $PY $T/eclipse_times.py
nice -n 15 $PY $T/second_look.py         # 30 s
$PY $T/labels.py $R/data && $PY $R/examples.py && $PY $R/make_figures.py
```
Per-star table with every measurement and label: `data/per_star.csv`. All headline counts: `data/headline.json`, computed from it by `labels.py`.

## Citations
Gaia DR3 eclipsing binaries and RR Lyrae stars: Mowlavi et al. 2023, Clementini et al. 2023. VSX: Watson et al. 2006. ZTF variables: Chen et al. 2020. Kepler eclipsing binaries: Kirk et al. 2016. Matching periods to find contamination: Coughlin et al. 2014. Cluster periods: Rebull et al. 2016 (papers I and II), Douglas et al. 2019. Field rotators: McQuillan et al. 2014, Santos et al. 2019, 2021, Boyle et al. 2026 (TARS). Oscillation periods of giants: Kjeldsen & Bedding 1995. All in `docs/BIBLIOGRAPHY.md`.
