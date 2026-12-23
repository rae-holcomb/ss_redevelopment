# Second signals in 480 real TESS rotators

**Date:** 2026-12-22 · **Author:** two-signal session (Claude) · **Branch:** `claude/focused-easley-3859af` · **Status:** draft

## Key Question/Problem
How often does a real TESS star with a known rotation period show a second, separate period, and where does it come from: the star itself or a neighbour? We need to know before deciding whether to add second signals to the training stars. This is stage 2, on real light curves only.

## TL;DR
**About 6% of known rotators show a clear second signal in TESS, but in the Kepler field none of them is confirmed as the star's own.**

- **30 of 477 stars (6.3%, 95% range 4.4-8.8%)** have a second period that stands out as a peak of its own. 25 of them are in the Kepler field, 5 in clusters.
- **Kepler light curves of the same stars show almost none of these signals.** Of the 25, 24 are gone (below a fifth of the TESS strength) and 1 is unclear. None stays.
- **The neighbour matches were right:** all 19 clear cases with a neighbour of the same period are gone in Kepler.
- **The catalogues miss some contamination:** 5 of the 6 clear Kepler-field cases without a known neighbour are gone too.
- **The test can find real signals:** it finds the main rotation in all 18 stars where it can be tried.
- **Typical contamination looks distinctive:** a second period of 0.12-0.8 d beside a longer main period.
- **The 5 cluster cases are untested.** They have no Kepler light curves here.

**The 6.3% is not blind.** My first rules gave 18.7%, about half of it leftovers of a main signal that changes shape. I added a rule (10.3%), then a grade for peaks standing alone (6.3%), both after seeing results. The rules of the Kepler check were fixed before any Kepler light curve was opened.

**For the training stars:** these stars give no support for adding second signals as a property of single stars. If we add any, short-period contamination from a neighbour is the kind we have evidence for, in crowded fields.

## Task and goals
Stage 2 of P174 in `docs/TASKS_PROPOSED.md`, after Rae's "Start stage 2" (2026-12-22). No goal in `benchmarks/goals.json` applies. Limits: no fake light curves, no judging half of the fresh rotators, no TESS validation set. Rae approved the Kepler download afterwards ("Download them").

## What I did
1. **Wrote the rules before measuring** (`tools/two_signals/PROTOCOL.md`, commit `1afe097`). Amendments 1 and 2 in that file were made after seeing results.
2. **Searched 480 known rotators** (361 in the Kepler field, 119 in clusters), TESS-SPOC light curves already on disk. The search removes the main period with its harmonics and slow variation, then looks for a sine between 0.1 and 12.3 d in all sectors together. Three stars have fewer than 2 usable PDCSAP sectors, which leaves 477.
3. **Set the detection limit on quiet stars:** at most 1% of 562 quiet stars may pass. Then tested it on 557 others.
4. **Graded each case:** the height of the peak over its surroundings. 3 or more is *clear*; I fixed the value before computing any.
5. **Looked for causes in catalogues:** neighbours with the same period (or half or twice it, within 3%) in TARS and among Gaia DR3 variables, signs of a companion, and hot stars that may pulsate.
6. **Checked the 33 Kepler stars with a second signal in either flux against their Kepler light curves** (573 files, 239 MB; rules in `PROTOCOL.md`, commit `e21437b`). Kepler's pixels are 4 arcsec wide, TESS's 21, so a neighbour's signal should vanish or shrink. *Stays*: present with at least half the TESS strength. *Gone*: below a fifth. *Unclear*: the rest.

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

The cluster rate agrees with the published 5-13% within its wide range. Two of the five cluster cases are Pleiades stars with periods of 0.36 + 0.64 d and 0.40 + 0.30 d. Both have Gaia signs of a companion, so they may be two spun-up stars in one binary.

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
- **Not done:** the test on K2 stars with two published periods, ordinary stars, and the pixel check. All need downloads. So I don't know how many real second signals the TESS search misses.

## Open questions for Rae
1. **Next, a K2 test set (about 0.3 GB)?** TESS light curves of roughly 100 stars with two published periods. I recommend it: the check found no real second signal, so we need to know whether the search can find one when it is there. Until then "none confirmed" may partly mean "missed".
2. **Leave second signals out of the training stars for now?** I suggest yes, and treating short-period contamination as its own topic.
3. **Can the 500 ordinary stars (1.4 GB) and the pixel check wait?** I suggest yes. For the Kepler field this check replaces most of the pixel check.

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
cd reports/2026-12-22_p174-two-signal-real-stars && $PY make_tables.py && $PY make_figures.py
```
The first-rules result is kept in `runs/p174/first_rules/`; its code is commit `1afe097`.

## Citations
Boyle et al. 2026 (TARS); Jenkins et al. 2010 (Kepler light curves); Eyer et al. 2023, Mowlavi et al. 2023, Clementini et al. 2023 and Gaia Collaboration, Vallenari et al. 2023 (Gaia DR3); Coughlin et al. 2014 (matching periods between neighbours). Published rates: see the stage 1 report, `reports/2026-12-22_p174-two-signal-literature/`. All are in `docs/BIBLIOGRAPHY.md`.
