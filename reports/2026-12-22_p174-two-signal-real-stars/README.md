# Second signals in 480 real TESS rotators

**Date:** 2026-12-22 · **Author:** two-signal session (Claude) · **Branch:** `claude/focused-easley-3859af` · **Status:** draft

## Key Question/Problem
How often does a real TESS star with a known rotation period show a second, separate period, and where does it come from: the star itself or a neighbour? We need to know before deciding whether to add second signals to the training stars. This is stage 2, on real light curves only.

## TL;DR
**About 6% of known rotators show a clear second signal, and most of those signals come from a neighbouring star.**

- **30 of 477 stars (6.3%, 95% range 4.4-8.8%)** have a second period that stands out as a peak of its own.
- **19 of those 30 have a neighbour within 3 arcmin with the same period** in the Gaia or TARS catalogues, mostly eclipsing binaries and three RR Lyrae stars. Chance would give about 2. All 19 are in the crowded Kepler field.
- **The other 11 (2.3%, 1.3-4.1%) have no such neighbour in the catalogues.** That is close to the published 2%. Some may still be neighbours, because the catalogues are incomplete.
- **Typical contamination looks distinctive:** in 18 of the 19, a second period of 0.12-0.6 d beside a main period of 3-37 d.

**These numbers are not blind.** My first rules gave 18.7%, which I did not believe. About half of the cases were leftovers of a main signal that changes shape. I added a rule, which gave 10.3%, and then a grade that marks peaks standing alone, which gave the 6.3%. Both were added after seeing results.

**For the training stars:** nothing here supports adding second signals as a common property of single stars yet. If we add any, contamination by a short-period neighbour is the best supported kind. I propose no rates until the cases are confirmed.

**Rae decides:** whether to download Kepler light curves of the 33 Kepler stars among the cases (about 0.2 GB). They are an independent check, and Kepler's smaller pixels separate most of these neighbours.

## Task and goals
Stage 2 of P174 in `docs/TASKS_PROPOSED.md`, after Rae's "Start stage 2" (2026-12-22). No goal in `benchmarks/goals.json` applies. Limits: no fake light curves, no judging half of the fresh rotators, no TESS validation set, no new light-curve downloads.

## What I did
1. **Wrote the rules before measuring** (`tools/two_signals/PROTOCOL.md`, commit `1afe097`). Amendments 1 and 2 in that file were made after seeing results.
2. **Searched 480 known rotators** (361 in the Kepler field, 119 in clusters), TESS-SPOC light curves already on disk. The search removes the main period with its harmonics and slow variation, then looks for a sine between 0.1 and 12.3 d in all sectors together. Three stars have fewer than 2 usable PDCSAP sectors, which leaves 477.
3. **Set the detection limit on quiet stars:** at most 1% of 562 quiet stars may pass. Then tested it on 557 others.
4. **Graded each case:** the height of the peak over its surroundings. 3 or more is *clear*; I fixed the value before computing any.
5. **Looked for causes in catalogues:** neighbours with the same period (or half or twice it, within 3%) in TARS and among Gaia DR3 variables, signs of a companion, and hot stars that may pulsate.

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
Compare the lowest orange point with the blue ones: once known neighbours are set aside, our rate agrees with the published 2%.

![Main and second periods](figures/fig_periods.png)
The pile near a second period of 5 d on the left is what the resolution rule removed. On the right, the orange group at the bottom is contamination.

### Field and clusters
| | Every case | Clear | Clear, neighbour named |
|---|---|---|---|
| Kepler field, 361 stars | 31 (8.6%) | 25 (6.9%) | 19 |
| Clusters, 116 stars | 18 (15.5%) | 5 (4.3%, 1.9-9.7%) | 0 |

The cluster rate agrees with the published 5-13% within its wide range. Two of the five cluster cases are Pleiades stars with periods of 0.36 + 0.64 d and 0.40 + 0.30 d. Both have Gaia signs of a companion, so they may be two spun-up stars in one binary.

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
- **Not done:** the test on K2 stars with two published periods, ordinary stars, and the pixel check. All need downloads.

## Open questions for Rae
1. **May I download Kepler light curves of the 33 Kepler stars with a second signal?** About 0.2 GB (one star measured: 15 files, 6 MB). A contaminating signal should vanish or shrink there, and a real one should stay. I recommend doing this first.
2. **Is a K2 test set worth about 0.3 GB?** TESS light curves of roughly 100 stars with two published periods would show how many real second signals the search misses.
3. **Can ordinary stars wait?** The 1.4 GB for 500 stars would give only about 10-30 cases. I suggest waiting until the search is confirmed.

Side finding: `tools/validation_set/vo.py` sends the project's name to outside services in its request header. I did not use or change it.

## Reproduce
```bash
PY=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python; RUN=/Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs/p174
nice -n 15 $PY tools/two_signals/search.py spectra --n-workers 6   # quiet-star levels
nice -n 15 $PY tools/two_signals/search.py stars --n-workers 6     # about 4 min
$PY tools/two_signals/rates.py $RUN && $PY tools/two_signals/causes.py $RUN && $PY tools/two_signals/grade.py $RUN
cd reports/2026-12-22_p174-two-signal-real-stars && $PY make_tables.py && $PY make_figures.py
```
The first-rules result is kept in `runs/p174/first_rules/`; its code is commit `1afe097`.

## Citations
Boyle et al. 2026 (TARS); Eyer et al. 2023, Mowlavi et al. 2023, Clementini et al. 2023 and Gaia Collaboration, Vallenari et al. 2023 (Gaia DR3); Coughlin et al. 2014 (matching periods between neighbours). Published rates: see the stage 1 report, `reports/2026-12-22_p174-two-signal-literature/`. All are in `docs/BIBLIOGRAPHY.md`.
