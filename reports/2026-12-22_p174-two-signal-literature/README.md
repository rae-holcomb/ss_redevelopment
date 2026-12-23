# Stars with two periodic signals: what the literature says

**Date:** 2026-12-22 · **Author:** two-signal literature session · **Branch:** `claude/focused-easley-3859af` · **Status:** accepted and merged (Rae, 2026-12-23): second signals stay out of the training stars for now

## Key Question/Problem
Some stars show two periodic signals, either because two stars share the light curve or because one star varies in two ways. Before we put second signals into our training stars, we need to know how often this happens in real data, what causes it, and what the pairs look like.

## TL;DR
**Published rates run from 2% to 77% of periodic stars, and most of that spread is the definition.** If the two periods must be well apart, the range narrows to about 2-17%.

- **Rates.** Well separated second periods: 5-13% in young clusters, 1.7% in Kepler K and M dwarfs. Any second peak: 14-30% in clusters, 77% in active Kepler stars when only peaks within 30% of the first were searched.
- **Causes depend on star type.** In M dwarfs a second period nearly always means a companion. In F-K stars, close pairs of periods are mostly one spotted star. In A-F stars it is mostly pulsation.
- **Neighbours are the big gap.** I found no study that gives the share caused by neighbours for ordinary TESS rotators. In a special Kepler sample it was at least 52%, and TESS pixels are five times wider.
- **Period ratios are published and usable. Strength ratios are not:** the one large table leaves out weak second signals by construction.
- **Rates from K2 seem to carry over to TESS for well separated periods, but not for close pairs.**

**Proposed definition:** a repeatable periodic signal that remains after the main one is removed, is not a harmonic, alias or instrument period, and differs from the main period by a factor of 1.3 or more. Closer pairs are counted separately.

**Proposed next step:** measure real stars only: 480 known rotators, then 500-1,000 ordinary stars picked without looking at their variability, with a pixel check of 50.

**For Rae:** whether to start stage 2, the 1.3 split, and the ordinary-star sample. Nothing was injected and no light curve was measured.

## Task and goals
Stage 1 of P174 in `docs/TASKS_PROPOSED.md`: literature only, then stop. It builds on D8 (stars with several periods) and D9 (whose signal is it). No pipeline code, goals, baselines or manifests changed.

## What I did
- Searched ADS by keyword and by citations to the key papers, and read the relevant sections of about 40 papers. How much of each I read is in `docs/BIBLIOGRAPHY.md`.
- Downloaded eight published tables (about 12 MB) and used our copy of the TARS catalogue, to recount rates and redraw distributions.
- **Labels used below:** "published" is a paper's own number; "recount" is my count from its published table; "inference" is my reading.

## Results

### 1. How common?
![Published rates](figures/fig_rates.png)

*Compare the orange points with each other, and blue with blue. Bars are 95% counting errors only. Sources: the papers named; counts from their tables or text.*

| Study | Stars and selection | Second signal means | Share of periodic stars |
|---|---|---|---|
| Reinhold+ 2013 | 24,124 active Kepler stars, range ≥ 0.3%, 0.5-45 d | any peak within 30% of the first | 77% |
| Rebull+ 2016 | 759 K2 Pleiades, signals ≳ 0.003 mag | any, by eye and periodogram | 26%; well separated 5% |
| Rebull+ 2017 | 809 K2 Praesepe | same | 20%; 9% |
| Douglas+ 2017 | 677 K2 Praesepe | more than 20% from the first | 10% |
| Rebull+ 2018 | 1,077 K2 Upper Sco and ρ Oph | as Rebull+ 2016 | 22%; 9% |
| Rebull+ 2020 | 159 K2 Taurus, some foreground | same | 30%; 13% |
| Rebull+ 2022 | 3,278 **TESS** UCL/LCC, obvious confusion removed | same | 14%; 9% |
| Rebull+ 2026 | 325 periodic K2 stars in the Lagoon | two or more periods | ~25% |
| Rappaport+ 2014 | 178 Kepler M dwarfs with P < 2 d | two or more unrelated short periods | ~17% |
| Santos+ 2019 | 15,910 Kepler K and M dwarfs | well separated, seen in two apertures | 1.7% |
| Fetherolf+ 2023 | 84,046 **TESS** 2-min variables, T < 14, low contamination, 0.01-13 d | second sine improves the fit; harmonics kept | 13% |
| Boyle+ 2026 (TARS) | 1,046,317 **TESS** periods, T < 16 | another period in some sector | 19% |
| same | 879,911 of them with no sign of a binary in Gaia | second peak with power above 0.2, not a harmonic | 2.0% |

- **The same cluster shows the effect of the definition.** Praesepe with K2 gives 20% for any second period. It gives 9% and 10% in two independent studies once the periods must be well apart.
- **The TARS 19% is not a rate of second signals (inference).** It also counts drifts and wrong periods in single sectors.
- **For F and G stars,** the table of Santos+ 2021 flags 727 with multiple signals and 1,947 as polluted, but gives no periods for them.
- **Why Kepler field stars show 1.7% and clusters 5-13% is not settled.** Young stars are more active and rotate faster, which makes a companion's signal easier to see. Santos+ also kept only clearly separate signals.

**Second signals hide under strong first ones.**

![TARS second peak](figures/fig_tars_second_peak.png)

*Look at the left panel: almost no second peaks when the main period is below 1 d. Recount of TARS Table 2 (Boyle+ 2026), stars with no sign of a binary in Gaia.*

TARS judges the second peak while the main signal is still in the light curve. A strong main signal then leaves the second with little power. That probably explains the near-zero rate at short periods, where Rappaport+ found ~17% in M dwarfs (inference; the star types differ). The rate also rises from 3% with one sector to 17% with 11 or more. **So we must remove the main signal first, and always quote rates by brightness and number of sectors.**

### 2. What causes them?

| Cause | Evidence | How convincing |
|---|---|---|
| **Unresolved companion** | Upper Sco: 129 multi-period stars imaged, 70 resolved; the authors infer that essentially all below 1 solar mass are binaries (Tokovinin & Briceño 2018). M dwarfs with two periods sit too bright for single stars (Stauffer+ 2018). | Strong for young M dwarfs. Median separation 11.6 au, so no TESS pixel test can see it. |
| **One star, several spot groups or differential rotation** | Usual for close pairs in F-K stars (Rebull+ 2016, Stauffer+ 2018). In a blind test, recovered shear barely matched the true shear, and was reported where none existed (Aigrain+ 2015). | Good for "one star", weak for "differential rotation" as the reason. |
| **Pulsation** | In A-F stars about 64% of classified TESS variables pulsate (Skarka+ 2022). 58 of 611 γ Dor stars also show surface rotation (Li+ 2020). | Strong for hot stars. |
| **Eclipses plus spots** | 816 of 2,278 Kepler eclipsing binaries have measurable rotation; 79% with orbits under 10 d are synchronised (Lurie+ 2017). | Strong. Most synchronised pairs would look like one period. |
| **Neighbour in the aperture** | 87 of 168 Kepler red giants with an odd extra signal (52%) were chance alignments (Colman+ 2017). Only 5-10% of TESS candidates with two sets of eclipses pass the position test (Kostov+ 2022). | Strong for those samples, which were picked for odd signals. Not a rate for ordinary stars. |
| **Unknown** | Santos+ 2019 and 2021 leave the cause open. | - |

**No study I found gives shares of all these causes for ordinary rotators.** Studies also disagree on close pairs. Early Kepler work read them as differential rotation; Aigrain+ 2015 and Rebull+ 2016 warn that changing spots make the same double peaks.

![Rates by colour](figures/fig_colour.png)

*Left: close pairs are very common in F and G stars with K2 and rarer with TESS. Right: well separated pairs agree between the missions. Recount of the five Rebull+ tables.*

### 3. Period and strength ratios
![Period ratios](figures/fig_period_ratios.png)

*Look at the shape to the right of the orange line. Redrawn from the published tables; ratios above 32 are not shown.*

- **Clusters:** half of the pairs are within a factor of 1.2 (Pleiades) to 2.0 (UCL/LCC, TESS), with a long tail beyond 5.
- **Santos+ 2019:** median ratio 7.4, because only clearly separate pairs were kept.
- **Fetherolf+ 2023:** a third of the pairs lie within 10% of a ratio of 2, so many are probably one signal with its harmonic (inference). 37% of the stars are larger than 3 solar radii.
- **Reinhold+ 2013** searched only near the first period, so its shape says nothing about wider pairs.

![Strength ratios](figures/fig_strength_ratio.png)

*Look at the missing left side. Redrawn from Fetherolf+ 2023, Table 2.*

The middle 90% of second signals have 0.40-0.98 of the first one's strength. The selection forces this, because the second peak had to be strong. **We should not copy it into training stars.** The strengths in Santos+ 2019 don't help either: each is measured on a light curve that still holds both signals (inference from their method section).

**Tables we can use,** all under 15 MB: the five Rebull+ tables (1,039 pairs), Santos+ 2019 (245 pairs), Fetherolf+ 2023 (10,887), Reinhold+ 2013 (18,616) and Rappaport+ 2014 (~30 stars).

### 4. What carries over to our TESS-SPOC light curves
| | Carries over? | Why |
|---|---|---|
| Rate of well separated pairs from companions | Probably, for stars of similar age and type | K2 and TESS agree in the figure above; a companion is unresolved in both. The clusters are not the same ones. |
| Rate of close pairs | No | One 27 d sector can't separate periods closer than about 20% at 5 d (inference: period / time span). |
| Share caused by neighbours | No, expect more | Pixels are 21″ against 4″. A strong variable can reach stars several pixels away (Higgins & Bell 2023, Stafford+ 2026). 53% of TARS stars have at least one neighbour that could make the signal (recount). |
| Weak second signals | No, expect fewer | TESS is noisier. The UCL/LCC authors list noise and short coverage among reasons for their lower rate. |
| Slow second signals | Not in PDCSAP | Our own test: PDCSAP keeps about a quarter of the signal at 12-24 d. SAP keeps it, along with drifts. |

SPOC's crowding value is not enough to rule out a neighbour. Contaminants more than 5 magnitudes fainter can matter (Pedersen & Bell 2023), and contamination has been seen at a listed ratio of 0.34% (Skarka+ 2024).

### 5. What multi-period stars have in common
- **Colour:** close pairs peak in F-G stars. Well separated pairs show no clear trend from K to M.
- **Position in the colour-magnitude diagram:** M dwarfs with two periods are brighter than single stars.
- **Fast rotation:** 59% of Kepler stars with periods of 1.5-7 d are at least 0.3 mag too bright, against 28% overall (Simonian+ 2019).
- **Strength:** Pleiades stars with several periods vary less (mean 0.025 mag) than single-period ones (0.040).
- **Crowding and sky position:** the neighbour cases among Kepler giants gather near the Galactic plane. The TARS second-peak flag shows no such trend (recount), which may only mean that the flag misses neighbour signals.

### 6. Proposed definition (inference, for Rae to change)
A star has a **second signal** when all of these hold:

1. **It remains after the main signal is removed,** including the main signal's harmonics and slow changes in shape.
2. **It is stronger than 99% of quiet stars show** at the same period, brightness and coverage. We record its strength relative to the main one.
3. **It repeats:** the same period within 10% in two or more separate sectors, with at least three cycles observed. One-sector cases are listed as "candidates" and not counted.
4. **It is not the main signal again:** its period is not within 5% of 2-5 times the main period, or of 1/2-1/5 of it, and not a sampling alias.
5. **It is not the instrument:** not near 13.7 d, its half or its double, and not shared by unrelated stars on the same detector at the same time.
6. **The two periods differ by a factor of 1.3 or more.** Closer pairs go in a separate class, "close pair, probably one star" (for fast M dwarfs, "possible companion").

- **Why 1.3:** published limits are 20% (Douglas+), 30% (Reinhold+) and 45% (Rebull+). Of the 1,039 cluster pairs, 727 are kept at 1.2, 654 at 1.3 and 562 at 1.45, so I would report all three.
- **Why 5% for harmonics:** real pairs also land near whole-number ratios. Of the cluster pairs above 1.3, a 10% window would throw out 37%, and 5% throws out 19%. Those are listed as "ambiguous", not dropped silently.

Whose signal it is comes afterwards, as a separate label: same star, companion, neighbour or unknown.

### 7. Plan for stage 2 (not started)
**Real light curves first. No fakes at any step below.**

1. **Write down the rules** above, then test them on real stars with two known periods: the K2 cluster pairs that also have TESS-SPOC light curves (a small download, not yet counted; validation and `judge` stars are left out). Quiet stars show how often the rules raise a false alarm.
2. **Known rotators, 480 stars, already on disk:** 195 Kepler stars and the `dev` half (285) of the fresh rotators. These were chosen for one clean period, so their rate is a lower limit. The fresh ones also have little listed contamination (below 0.2).
3. **Ordinary stars:** 500 drawn at random from the TESS-SPOC target list by brightness, colour and coverage, whatever their variability. About 1.4 GB, scaled from our last download. Go to 1,000 if too few cases turn up.
4. **Sort the causes,** cheapest evidence first: pulsation or eclipse shape, Gaia binary signs and excess brightness, the same period in a neighbour, then pixels.
5. **Pixel check of 50 random second signals,** plus the main signals of the same stars. Companions can't be separated this way, so "on target" means "same star or companion".
6. **Compare with the published rates** at matched definition, star type and brightness, and explain differences larger than a factor of 2.
7. **Only then** propose rates and ratios for fakes, for Rae to approve.

| Sample | If the true rate or share is | We would measure (95%) |
|---|---|---|
| 480 known rotators | 5% | 3.4-7.3% |
| 480 known rotators | 2% | 1.1-3.8% |
| 1,000 stars that have a main period | 5% | 3.8-6.5% |
| 30 pixel-checked cases | half are neighbours | 33-67% |
| 50 pixel-checked cases | half are neighbours | 37-63% |

**A limit to know beforehand:** most ordinary stars have no detectable main period. TARS reports one for about 14% of its targets. So 1,000 ordinary stars may give about 140 rotators and only a handful of second signals. They show whether the known rotators are typical; they can't give precise shares of causes.

## What didn't work
- **Strength ratios:** no published distribution is free of its own selection limit.
- **Shares of causes for ordinary TESS stars:** not found, after also searching the papers that cite the main studies.
- **VizieR's column names for Santos+ 2019, Table 5, are shifted:** the column called `Sph1` holds the second period. I went by value ranges and units, and `make_tables.py` says so. Check this before using the table elsewhere.
- **Signal limits** are often not stated as an amplitude, so the rates can't be put on one common scale. "None found in the text" in the first figure means I found none in the parts I read.

## Open questions for Rae
1. **May stage 2 start?** It would use real light curves only, in the order above.
2. **Is a factor of 1.3 the right split between "second signal" and "close pair"?** I suggest 1.3, with 1.2 and 1.45 also reported.
3. **Is a download of about 1.4 GB for 500 ordinary stars fine?** The 480 known rotators come first and are already on disk. The K2 test stars and the pixel cutouts are extra, and I would give their sizes before downloading.

## Reproduce
```bash
PY=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python
D=reports/2026-12-22_p174-two-signal-literature
$PY $D/make_tables.py --cache <folder for 12 MB of tables> --tars data/p107/tars_table_2.csv.zip  # main checkout's data/
$PY $D/make_figures.py
$PY tools/run_notebook.py $D/notebook.ipynb --kernel ss_arm64
```
The notebook only redraws the figures from `data/`; nothing was measured. The counts used to choose the 1.3 and 5% limits come from the same cluster tables.

## Citations
Aigrain+ 2015 (arXiv:1504.04029), Boyle+ 2026 (2603.05586), Colman+ 2017 (1705.00621), Douglas+ 2017 (1704.04507), Fetherolf+ 2023 (2208.11721), Higgins & Bell 2023 (2204.06020), Kostov+ 2022 (2202.05790), Li+ 2020 (1910.06634), Lurie+ 2017 (1710.07339), Pedersen & Bell 2023 (2304.05706), Rappaport+ 2014 (1405.1493), Rebull+ 2016 (1606.00055), 2017 (1703.07031), 2018 (1803.04440), 2020 (2004.04236), 2022 (2205.13083), 2026 (2610.29006), Reinhold+ 2013 (1308.1508), Santos+ 2019 (1908.05222), 2021 (2107.02217), Simonian+ 2019 (1809.02141), Skarka+ 2022 (2207.12922), Skarka & Henzl 2024 (2406.12578), Stafford+ 2026 (2601.17116), Stauffer+ 2018 (1810.08548), Tokovinin & Briceño 2018 (1808.02544). Full entries, with what was read, are in `docs/BIBLIOGRAPHY.md`.
