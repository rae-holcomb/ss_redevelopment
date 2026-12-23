# Second signals in 480 real TESS rotators

**Date:** 2026-12-22 · **Author:** two-signal session (Claude) · **Branch:** `claude/focused-easley-3859af` · **Status:** accepted and merged (Rae, 2026-12-23): second signals stay out of the training stars for now

## Key Question/Problem
How often does a real TESS star with a known rotation period show a second, separate period, and where does it come from: the star itself or a neighbour? We need to know before deciding whether to add second signals to the training stars. This is stage 2, on real light curves only.

## TL;DR
**About 6% of known rotators show a clear second signal in TESS. Most of these signals belong to a neighbour, and none is confirmed as the star's own.**

What became of the 30 clear cases (of 477 stars, 6.3%, 95% range 4.4-8.8%):

| Outcome | Cases |
|---|---|
| Traced to a neighbour with the same period | 19 |
| Gone in Kepler, source not identified | 5 |
| Not among the periods K2 found for the star | 3 |
| Unclear in Kepler | 1 |
| Not tested (Hyades, Blanco 1) | 2 |

- **The period really is in the neighbours.** It shows up in Gaia's own measurements for all 20 matched neighbours (the 19 above and one found in SAP only), and in Kepler for all 8 that have a usable light curve of their own.
- **The search does find real second signals.** Of 12 K2 stars like our rotators with two known periods, it finds the second one in 9 (75%, 95% range 47-91%). Of all 67 test stars, most of them fainter, it finds 30.
- **Our rotators are not a fair sample for real second signals.** The Kepler list leaves out most stars flagged as possible close binaries or pulsators, and only 1 of the 84 cluster rotators measured with K2 has a separate second period there. So "none confirmed" holds for these stars, not for all TESS stars.
- **Typical contamination looks distinctive:** a second period of 0.12-0.8 d beside a longer main period.

**The 6.3% is not blind.** My first rules gave 18.7%, about half of it leftovers of a main signal that changes shape. I added a rule (10.3%), then a grade for peaks standing alone (6.3%), both after seeing results. The rules of the Kepler, K2 and neighbour tests were fixed before their light curves were opened, except the additions named below.

**For the training stars:** contamination by a short-period neighbour in crowded fields is the only kind of second signal these stars support.

## Task and goals
Stage 2 of P174 in `docs/TASKS_PROPOSED.md`, after Rae's "Start stage 2" (2026-12-22). No goal in `benchmarks/goals.json` applies. Limits: no fake light curves, no judging half of the fresh rotators, no TESS validation set. Rae approved the Kepler and the K2 downloads afterwards, and asked for the neighbours' light curves.

## What I did
1. **Wrote the rules before measuring** (`tools/two_signals/PROTOCOL.md`, commit `1afe097`). Amendments 1 and 2 in that file were made after seeing results.
2. **Searched 480 known rotators** (361 in the Kepler field, 119 in clusters), TESS-SPOC light curves already on disk. The search removes the main period with its harmonics and slow variation, then looks for a sine between 0.1 and 12.3 d in all sectors together. Three stars have fewer than 2 usable PDCSAP sectors, which leaves 477.
3. **Set the detection limit on quiet stars:** at most 1% of 562 quiet stars may pass. Then tested it on 557 others.
4. **Graded each case:** the height of the peak over its surroundings. 3 or more is *clear*; I fixed the value before computing any.
5. **Looked for causes in catalogues:** neighbours with the same period (or half or twice it, within 3%) in TARS and among Gaia DR3 variables, signs of a companion, and hot stars that may pulsate.
6. **Checked the 33 Kepler stars with a second signal in either flux against their Kepler light curves** (573 files, 239 MB; rules in `PROTOCOL.md`, commit `e21437b`). Kepler's pixels are 4 arcsec wide, TESS's 21, so a neighbour's signal should vanish or shrink. *Stays*: present with at least half the TESS strength. *Gone*: below a fifth. *Unclear*: the rest.
7. **Tested the neighbours themselves:** their own light curves from the Kepler Bonus set (10 files, 50 MB) and Gaia's brightness measurements (20 neighbours).
8. **Tested the search on 67 K2 stars with two published periods** (237 TESS files, 137 MB; Pleiades, Praesepe, Taurus), with no change to the search. Rules of 7 and 8: commit `fc65d08`.

## Results
| PDCSAP, 477 stars | Stars | Rate | 95% range |
|---|---|---|---|
| First rules (not trusted) | 89 | 18.7% | 15.4-22.4% |
| Amended rules, every case | 49 | 10.3% | 7.9-13.3% |
| **Clear peaks** | **30** | **6.3%** | **4.4-8.8%** |
| Clear, neighbour with the same period | 19 | 4.0% | 2.6-6.1% |
| Clear, no such neighbour known | 11 | 2.3% | 1.3-4.1% |

False alarms on the 557 untouched quiet stars: 4 (0.7%) pass the amended rules, 1 (0.2%) is also clear. In SAP the rate is 23 of 480 (4.8%); 22 of those 23 are clear.

![Rates beside published ones](figures/fig_rates.png)
The lowest orange point is close to the published 2%, but the Kepler check below shows that this is no confirmation: 5 of those 11 stars have signals that are not their own or did not last.

![Main and second periods](figures/fig_periods.png)
The pile near a second period of 5 d on the left is what the resolution rule removed. On the right, the orange group at the bottom is contamination.

### Field and clusters
| | Every case | Clear | Clear, neighbour named |
|---|---|---|---|
| Kepler field, 361 stars | 31 (8.6%) | 25 (6.9%) | 19 |
| Clusters, 116 stars | 18 (15.5%) | 5 (4.3%, 1.9-9.7%) | 0 |

The cluster rate lies near the published 5-13%, but that is no confirmation: K2 lists none of the second periods it could check (see below). Two of the five cluster cases are Pleiades stars with periods of 0.36 + 0.64 d and 0.40 + 0.30 d. Both have Gaia signs of a companion, so they may be two spun-up stars in one binary.

### Kepler check: do the signals belong to the stars?
| Second signal in TESS | Stars | Stays | Gone | Unclear |
|---|---|---|---|---|
| Clear, neighbour with the same period | 19 | 0 | 19 | 0 |
| Clear, no such neighbour known | 6 | 0 | 5 | 1 |
| Broad hump | 6 | 0 | 1 | 5 |
| Found in SAP only (both clear) | 2 | 0 | 2 | 0 |

![Strength in Kepler against TESS](figures/fig_kepler.png)
The crosses are the control: main signals are about as strong in Kepler as in TESS (median 1.13 times). The second signals below 1 d are 7 to 1,000 times weaker.

![TESS and Kepler side by side](figures/examples_kepler.png)
Rows 1-2: a known eclipsing neighbour, and a star with no known neighbour whose signal vanishes in the same way. Row 3: a weak signal, also gone. Row 4: the one unclear case, on a broad hump in both missions.

- **Rate of confirmed second signals in the Kepler field: 0 of 361 stars** (95% upper limit 1.1%, not counting the unclear case). This is for signals strong enough for our TESS search.
- **By chance** a Kepler light curve passes as "present" at another star's second period in 6 of 821 tries (0.7%).
- **How sure is "gone"?** For TIC 137411036 (0.30 d, 100 times weaker) contamination is by far the likeliest cause. For the 0.52, 0.67 and 0.75 d signals nothing is present in Kepler and the limit is about a seventh of the TESS strength. A neighbour is likely, but a signal that changed in ten years is possible. The 4.66 d case (TIC 270704681) proves little, because spots change.
- **One day exactly:** two of the 33 have a second period of 1.000 d (one hump, one found in SAP only). That points to the Earth's daily cycle in TESS data rather than to a star.
- **The humps** stay undecided: Kepler shows a similar broad hump, not a peak.

### Is the period really in the neighbour?
| Test | Passed | Tried |
|---|---|---|
| Found in the neighbour's own Kepler light curve | 8 | 8 |
| Found in Gaia's measurements of the neighbour | 20 | 20 |
| The TESS signal keeps the neighbour's exact beat over 1-5 years | 16 | 19 |
| The neighbour is bright enough to cause it | 19 | 20 |

![The signal in the main star and in the neighbour](figures/examples_neighbours.png)
Left: what TESS sees in the main star. Middle and right: the neighbour alone. Period and shape agree, and the signal is about 20 to 400 times weaker in the main star. Row 1 is an eclipsing binary, row 2 an RR Lyrae star, row 3 a faint eclipsing binary.

- **The three that miss the beat test** have only 3-5 sectors and just miss the limit (better than 97% of trial periods; 99% is needed).
- **The one that misses the brightness test** (TIC 26538131) needs 106% of the neighbour's light, which is within the error of comparing Gaia with TESS brightness. It passes the other three tests.
- **Kepler Bonus files:** 10 of 20 neighbours have one; two of those are too short to use. I shortened the minimum length from 20 to 8 d after opening the files, before measuring.

### Can the search find a real second signal?
| K2 stars with two known periods | Stars | Found | Rate | 95% range |
|---|---|---|---|---|
| Like our rotators (Tmag 8-13.5, uncrowded) | 12 | 9 | 75% | 47-91% |
| All brighter than Tmag 13.5 | 25 | 17 | 68% | 48-83% |
| Fainter | 42 | 13 | 31% | 19-46% |
| **All** | **67** | **30** | **45%** | **34-57%** |

![Which second periods are found](figures/fig_k2.png)
Every second period it finds is also graded clear. Of the 37 it does not find, 23 are not visible in TESS and 14 are visible but not reported: too weak for the limit, too few sectors that agree, or another period ranked first (4 stars).

- **For the Kepler field** this means the limit of 1.1% should be read as roughly 1.5%, for signals as strong as these young stars have. Weaker ones would be missed more often.
- **The cluster cases, checked against the same K2 tables** (added after these results): K2 measured 13 of our cluster stars that have a second period in TESS, 3 of them clear. It lists none of those periods.

### Causes
- **Neighbours: at least 19 of 30 clear cases.** Across all 52 cases in either flux, Gaia variables match 20 and shuffled periods match 1.7. TARS alone matches 4: it lists rotators, and misses eclipsing binaries.
- **Companions: unclear.** 18 of the 52 cases have a sign of a companion. I did not measure how common that is in rotators without a second signal, so this says nothing yet.
- **Pulsation: none hinted.** No case is hotter than 6500 K, but these samples hold few such stars.

### What the cases look like
![Six cases](figures/examples_1.png)
Rows 1-2: contamination by an RR Lyrae star and an eclipsing binary; the peak is narrow. Rows 3-4: clear, no neighbour known. Rows 5-6: tops of a broad hump, probably not real second signals.

![The grade](figures/fig_isolation.png)
Almost everything below 0.6 d stands far above the line. Above 1 d few cases do, and four of those are only just clear.

### Splitting at 1.2 or 1.45 instead of 1.3
Little changes: 50 or 46 cases instead of 49. The resolution rule matters more: 62 or 41 cases for a narrower or wider zone.

## What didn't work
- **The quiet-star limit can't catch leftovers.** Quiet stars have no changing main signal, so a 1% false-alarm rate there says nothing about the main problem.
- **Long second periods can't be judged in one sector at a time.** Of 19 humps, 18 have a second period of 1 d or longer. Real second signals there would be missed or graded down.
- **Close pairs are not measured.** Within one sector most can't be told from a main signal that changes shape, so the 5 found are a lower limit.
- **A bug, fixed before any result used it:** stars without a TARS neighbour were compared with the whole catalogue. A test now covers it.
- **Kepler can't settle everything:** a neighbour within a few arcsec would stay in Kepler too, and long, changing signals stay unclear.
- **The K2 test is small** where it matters most: 12 stars like our rotators. The limits were not tuned on it.
- **Not done:** ordinary stars and the pixel check. Both need downloads.

## Open questions for Rae
1. **Leave second signals out of the training stars for now?** I suggest yes. Short-period contamination could become its own topic.
2. **Do you want the 5 unidentified Kepler cases traced as well?** It would need the Kepler Bonus light curves of every star around them, about 1.3 GB for the four with short periods. I suggest no: it would not change the conclusion.
3. **Can the 500 ordinary stars (1.4 GB) and the pixel check wait?** They are the way to a fair rate of real second signals, because our rotators are preselected. I suggest waiting until such a rate is needed for the training stars.

Side finding: `tools/validation_set/vo.py` sends the project's name to outside services in its request header. I did not use or change it.

## Reproduce
```bash
PY=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python; RUN=/Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs/p174
nice -n 15 $PY tools/two_signals/search.py spectra --n-workers 6   # quiet-star levels
nice -n 15 $PY tools/two_signals/search.py stars --n-workers 6     # about 4 min
$PY tools/two_signals/rates.py $RUN && $PY tools/two_signals/causes.py $RUN && $PY tools/two_signals/grade.py $RUN
$PY tools/two_signals/kepler_fetch.py plan && $PY tools/two_signals/kepler_fetch.py go   # 239 MB, only with Rae's OK
nice -n 15 $PY tools/two_signals/kepler_check.py --n-workers 6     # 10 s
$PY tools/two_signals/kepler_show.py reports/2026-12-22_p174-two-signal-real-stars/figures/examples_kepler.png 120962988 137411036 271548021 158844448
$PY tools/two_signals/neighbour_fetch.py && $PY tools/two_signals/neighbour_test.py
$PY tools/two_signals/k2_fetch.py plan <cache of the literature report> && $PY tools/two_signals/k2_fetch.py go && nice -n 15 $PY tools/two_signals/k2_test.py
$PY tools/two_signals/k2_lookup.py <cache of the literature report>
$PY tools/two_signals/neighbour_show.py reports/2026-12-22_p174-two-signal-real-stars/figures/examples_neighbours.png 120962988 416266231 122300895
cd reports/2026-12-22_p174-two-signal-real-stars && $PY make_tables.py && $PY make_figures.py
```
The first-rules result is kept in `runs/p174/first_rules/`; its code is commit `1afe097`.

## Citations
Boyle et al. 2026 (TARS); Jenkins et al. 2010 (Kepler light curves); Martinez-Palomera et al. 2023 (Kepler Bonus light curves); Rebull et al. 2016, 2017, 2020 (K2 periods); Eyer et al. 2023, Mowlavi et al. 2023, Clementini et al. 2023 and Gaia Collaboration, Vallenari et al. 2023 (Gaia DR3); Coughlin et al. 2014 (matching periods between neighbours). Published rates: see the stage 1 report, `reports/2026-12-22_p174-two-signal-literature/`. All are in `docs/BIBLIOGRAPHY.md`.
