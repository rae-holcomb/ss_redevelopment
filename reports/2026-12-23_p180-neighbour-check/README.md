# Is the signal the star's own? A first neighbour check

**Date:** 2026-12-23 · **Author:** neighbour-check session (Claude) · **Branch:** `claude/p180-neighbour-check-7de225` · **Status:** merged 2026-12-23 as an optional check, not connected; faint stars and other light curves stay open (P191)

## Key Question/Problem
Most wrong TESS periods below 1 day are the light of a neighbouring star. Can we notice this from our own data, without a list of known variable stars, and say which neighbour is to blame? The check has to stay separate from the pipeline and work for other missions with their own distances.

## TL;DR
**Yes for most cases, at no cost to right answers.** For each star I calculate which neighbours are bright and close enough to make the signal. Then I test whether the light moves as it would if they were the source. This needs the light-curve files and star positions with brightnesses, no pixels and no variability catalogue.

| Counted once, on stars not used to set limits | Known neighbour cases caught (19) | Right signals wrongly flagged (125) |
|---|---|---|
| Two cheap flags, light-curve file only | 12 (63%, range 41-81%) | 0 (below 3%) |
| **Geometry test, with Gaia positions** | **15 (79%, range 57-91%)** | **0 (below 3%)** |

- **Close neighbours (within 65 arcsec):** 9 of 10 caught, and the right star comes first in 8 of them.
- **Far neighbours (beyond 80 arcsec), whose light enters through the background:** 6 of 9 caught. The check says "not this star", but its list holds 2 to 39 possible sources (middle value 13).
- **The four misses** all have very weak signals. They get "undecided", never "clean".
- **Without any catalogue** the cheap flags still work, but no source is named, and every other star reads "not checked".
- **Comparing stars after a full run could not be tested:** none of the 30 true sources has its own TESS light curve on disk.

Of the 125 right signals, 11 have too few cycles to be tested; the other 114 were.

**Not blind:** these stars and their causes were known before. Contaminated signals are also much weaker than the right ones, so the test on real, weak, fast rotators is still missing.

**Follow-up on weak, real, fast rotators (P181, same day):** of 40 such signals seen in TESS, the check wrongly blames a neighbour for **2 (5%, range 1-17%)**. By the rule fixed beforehand that is "unclear", not a pass. In both, my model of the light in a crowded field fails; the signal itself comes from the star. Both are fainter than any star of the first round; among the 24 stars of the old brightness range it is 0. See "Test on real fast rotators".

**I recommend** keeping the check unconnected, using it only down to Tmag 13.5 for now, and letting it say "not checked" where its light model fails. Rae agreed to the first two on 2026-12-23; the other questions are open.

## Task and goals
First round of P180 in `docs/TASKS_PROPOSED.md`, design notes in D9. No goal in `goals.json` applies and the working method is unchanged, so there is no scorecard to compare. Not used: validation stars, holdouts, fake signals, new light curves or pixels.

## How it works
Three parts, each usable alone (`claude_files/neighbour_check.py`):

| Part | Needs | Says |
|---|---|---|
| **A. Cheap flags** | the star's light-curve files | does the light's centre move with the signal? did the background correction make it? |
| **B. Geometry test** | A, plus positions and brightnesses nearby | which neighbours are able to do it, and does one of them fit better than the star itself? |
| **C. Comparison of stars** | light curves of the neighbours, after a full run | whose brightness changes most, in electrons per second, at P, P/2 and 2P? |

**There is no search radius.** A neighbour counts if the change it would need is no more than all its light. That follows from its brightness, the measured spread of TESS light, the pixels of the aperture and the pixels of the background.

**The light-curve files hold more than we had used.** They mark every aperture and background pixel. So for each neighbour I can predict three things: how much of its light enters, whether it arrives upside down, and which way the centre of light moves. The predicted centre of light agrees with the measured one to 0.05 pixel (median of 278 signals).

**Possible outcomes:** `another star's light` (with names), `another star's light, no source found`, `undecided`, `no listed star is bright enough`, `not checked` (with the reason). None is called clean.

**Settings** are in `claude_files/neighbour_settings.py`, which only this check reads: one record per mission, one per kind of light curve. TESS-SPOC is complete. QLP and Roman are deliberately incomplete and give `not checked`. For Roman only the pixel size (0.11 arcsec) and the width of a star's image (0.105 arcsec in F146) are filled in, both provisional.

![caught](figures/examples_caught.png)
Blue pixels: aperture. Beige: background. Star: the target. Orange ring: the true source. Green cross: the star the check names first. Red arrow: from the aperture's centre of light to where the signal comes from. In the second row the light curve goes down when the background goes up, which is the upside-down case.

## What I did
1. **Wrote the design and test plan first** (`tools/neighbour_check/PROTOCOL.md`, commit 00a5b02).
2. **Set limits on the development half,** 11 neighbour cases and 124 right signals, and committed them before measuring the rest.
3. **Counted once on the judging half:** 9 short-period cases, 10 second signals and 125 right signals.
4. **Opened the answer key** (published variables and Kepler, from the two earlier studies) after the outcomes were saved.

Two amendments are dated in the plan. The first came before the judging half: the background flag needed an upper end, and its lower limit of 0.5 is the known number from the earlier study. The second came after it and changes no count.

## Results
### Two clearly separate groups
![scores](figures/fig_scores.png)
Left: above the line a neighbour explains the data better than the star does. The highest right answer reaches 2.3, the limit is 3.47. A score of exactly 0 means that no neighbour is bright enough. Right: the cheap flags. The shift alone is safe but misses every case where the light enters through the background.

### Caught and missed, by place and brightness
![place](figures/fig_by_place.png)

| Judging cases | Cases | Cheap flags | Geometry | True source in the list | True source first |
|---|---|---|---|---|---|
| Within 65 arcsec | 10 | 9 | 9 | 8 | 8 |
| Beyond 80 arcsec | 9 | 3 | 6 | 6 | 2 |
| Source brighter than G = 15 | 6 | 4 | 4 | 4 | 3 |
| G = 15-16.5 | 4 | 1 | 3 | 2 | 0 |
| Fainter than G = 16.5 | 9 | 7 | 8 | 8 | 7 |

**Distance decides, not brightness.** Faint sources are found just as well, because the test never looks for their own light curve.

### What it gets wrong
![wrong](figures/examples_wrong.png)
- **Rows 1-4, the misses:** the wave is only 0.02-0.13% of the star's light, and the background it should show up in is far noisier. The background column has outliers that I did not remove, so there is room to improve.
- **Row 1:** the source sits where its direct light and its subtracted light nearly cancel, so little is left to test.
- **Row 2:** only 2 sectors. The link to the bright pulsator is itself only "likely" in the earlier study, through a further frequency.
- **Row 5, the most misleading case:** another star's light was rightly flagged, but the check names one single star, and it is the wrong one. A faint star lies in the same direction, closer in. **A short list is not proof.**
- **One development case is also missed** (TIC 272270711, the weakest wave of all, 0.009%), and one more is caught without its true source in the list (TIC 164828465).

### What the other stars get
![outcomes](figures/fig_outcomes.png)
"Undecided" is too broad. For 110 of 124 undecided right answers the star itself fits far better than any able neighbour (light blue, score below -9), and no known neighbour case looks like that. This could become its own outcome, "the star itself fits best". I noticed it after the count, so it needs new stars first.

### Could the test just be favouring stars with few neighbours?
![stress](figures/fig_stress_names.png)
Weak signals have many able neighbours, right answers few. So I let *every* Gaia star within 4 arcmin compete with the right answers, bright enough or not: typically 475 in the Kepler field. **None of 230 passes the limit.** With one sector alone, 17 of 1,093 do (1.6%). So single-sector stars need a stricter limit. Right: beyond about 80 arcsec many stars fit equally well.

### Wrong periods of 1 day and longer: mostly not neighbours
None of the 16 wrong, half or double periods is flagged. In 6 the star itself fits clearly best, and 3 have too few cycles to check. The answer key has one likely case: TIC 270953043 (1.157 d), with an eclipsing binary 107 arcsec away at twice the period, within 0.6%. The check gives it "undecided" with a score of 2.5, just under the limit. A second match (TIC 275496272) is a rotation period close to the star's own; 0.3 matches are expected by chance.

So contamination explains most errors below 1 d, but at most one or two of these.

### Comparing stars after a full run
The code works on made-up arrays, but real data could not test it:
- 28 of 300 signals have a neighbour with a light curve in the same sectors. For the 30 neighbour cases it is 2, and both times the neighbour on disk is not the source.
- On 25 right signals it says 11 times "no compared star is stronger" and 14 times "undecided". It never blames a neighbour.
- **Most sources are too faint for a normal run.** For TESS this part needs light curves extracted at the neighbours' positions.

## Test on real fast rotators (P181)
Plan, star list and code were committed before the download (`tools/neighbour_check/FAST_PROTOCOL.md`, commit ae518ca). Limits, pass mark and check are unchanged. All 297 files (183 MB, approved by Rae in two steps) were opened and verified before the final count.

**Stars:** the 50 weakest signals among the unused Kepler stars with a period of 0.1-1 d (Santos et al.) and two or more TESS-SPOC sectors. My proposal below assumed that stars brighter than Kp = 14 have such files; only 33 do. So I dropped that cut, which brought in fainter stars.

**Partial and full count. The partial one was seen first:** the download had stopped at the first approved size, and I ran the check before noticing. Files were fetched in order of TIC number, so the gap had nothing to do with the signal.

| | Stars with data | Seen in TESS | Wrongly flagged | 95% range |
|---|---|---|---|---|
| Partial, 209 files | 37 of 50 | 30 | 2 | 2-21% |
| **Full, 297 files** | **50 of 50** | **40** | **2** | **1-17%** |

The rule was: 0-1 flagged passes, 2-3 is unclear, 4 or more fails. So the result is **unclear, and Rae decides**. The full sample adds 10 signals, none flagged; the scores of the stars that were already complete did not change.

| Full sample | Seen in TESS | Wrongly flagged | 95% range |
|---|---|---|---|
| Wave below 0.5% | 31 | 2 | 2-21% |
| Same period in McQuillan et al. | 15 | 0 | below 20% |
| Brighter than Tmag 13.5, as in the first round (split made after the partial count) | 24 | 0 | below 14% |
| Fainter (split made after the partial count) | 16 | 2 | 4-36% |

The cheap flags flag none. In 10 more stars the signal does not stand out in TESS by the rule set beforehand, so there is nothing to check. Two of these, TIC 274127410 and 274127413, are 7.6 arcsec apart and have the same Kepler period: for at least one of them Kepler probably recorded the other's light. **So Kepler's period is not a perfect answer key.** Neither star was counted.

![fast scores](figures/fig_fast_scores.png)
**The more neighbours are bright enough, the higher the score** (rank correlation 0.8). Both flagged stars are among the 10 with 50 or more candidates.

### Why the two stars were flagged: the light model fails, the star is not to blame
![flagged 1](figures/fast_flagged_139154287.png)
![flagged 2](figures/fast_flagged_158495696.png)
Second panel: the measured place of the signal, straight from the files, without any light model. Third panel: how far the model misses the aperture's own centre of light, which has nothing to do with the signal.

- **TIC 139154287** (Tmag 14.0, score 9.5) lies 3 arcmin from the centre of the star cluster NGC 6819, with 2,023 Gaia stars around it. The signal is clear and comes **from the star itself**, within 0.2 pixel, in all four sectors with 3 or more aperture pixels (the other two have 1 and 2 pixels, too few to measure a place). But the model subtracts so much light of neighbours that in three sectors the star's share of the light comes out negative, which is impossible, and its centre misses by 0.6-2.6 pixels.
- **TIC 158495696** (Tmag 15.3, score 8.0) has a noisy signal and two sectors. One puts it on the star, the other 0.3 pixel away. The model misses by 0.2-0.4 pixel, two to four times the error I had allowed for.

**Could Kepler's period itself belong to a neighbour?** Nothing points to it, but I can't exclude it for stars closer than about 10 arcsec, which TESS can't separate either.
- No other Kepler rotator within 4 arcmin has the same period, half or double.
- No published variable near either star matches (VSX, ZTF and the other tables; Gaia's own variable tables did not answer).
- Each star has a Gaia star of similar brightness 8-9 arcsec away, about two Kepler pixels. Kepler pixels could settle this; none were downloaded.

So I read both as **real failures of the check**, and both count as flagged.

**This failure can be noticed by the check itself.** The files give the true centre of light. Only 3 of the 40 stars have a typical model miss above 0.3 pixel, and both flagged stars are among them. On the first round's development half (first sector of each star) no neighbour case misses by more than 0.14 pixel and 1 of 116 right answers by more than 0.3. A rule "model misses the centre of light: not checked" looks promising. I found it by looking at these stars, so it needs other stars to judge it. Nothing was changed.

### Stress test: one sector alone is not enough
Here every Gaia star nearby competes, bright enough or not, which is deliberately unfair to the star.
- **All sectors together:** 2 of 40 pass the limit, the same two stars. No new ones appear.
- **Each sector alone:** 15 of 246 pass it (6%, against 1.6% in the first round), from 7 stars. In the partial sample it was 14 of 175 (8%).
  - 4 are from TIC 139154287, the star with the broken model.
  - 6 are from TIC 27455075, one of the weakest signals (0.03%). With all 12 sectors it is clearly the star's own (score -28).
  - The other 5 are from 5 stars.

In plain words: for weak signals a single sector blames a neighbour wrongly about once in sixteen tries. Combining sectors repairs that, unless the light model itself is wrong. **A verdict from one sector should not be trusted for such stars.**

**A higher limit alone would cost real cases:** 5 caught neighbour cases of the first round score between 5 and 10.4. Better ideas, to be set on development stars only: "not checked" when the light model misses the centre of light, and three or more sectors.

**"The star itself fits best" (score below -9):** 22 of 38 undecided signals would get it, more than the half I had asked for; 19 of 24 bright stars, 3 of 14 faint ones. That makes it useful for bright stars. This sample can't show that it is safe, because it has no neighbour cases.

## What this doesn't show
- **Real, weak, fast rotators, in the first round.** (Now tested in part, see above.) All 28 right periods below 1 d are bright signals in clusters, and nearly all neighbour cases are in the crowded Kepler field. The 40 right judging signals in the Kepler field show that crowding alone does not trigger the test, but their waves are mostly larger.
- **Stars closer than about 10 arcsec** can't be told apart. They are left out of the list.
- **Light more than 6 pixels from its star** is not modelled, so very bright stars farther out are missed.
- **A precise catch rate.** With only 19 judging cases the ranges in the first table are wide.

## Proposal for the next step
**1. A fair test sample (done in part since, see above; the numbers here were too hopeful): real fast rotators in the same crowded field, outside clusters.** Kepler, with pixels five times smaller, measured 444 of its stars at 0.1-1 d (Santos et al.); 144 are brighter than Kp = 14, and for 71 of those a second study finds the same period. Many are probably close binaries, which is fine here: the signal is still the star's own. At the 5.6 sectors and 0.45 MB per file of our other Kepler stars, 71 stars are about 0.18 GB and 50 stars about 0.13 GB.

**2. Pixels for the open cases** (15 x 15 pixels; none is on disk, checked in `docs/DATA_LOG.md`):

| Group | Stars | Star-sectors | Size | Time at most |
|---|---|---|---|---|
| Missed neighbours | 5 | 26 | 0.44 GB | 6 min |
| Caught, source not settled | 11 | 66 | 1.27 GB | 15 min |
| Wrong answers left undecided | 8 | 42 | 0.81 GB | 10 min |
| **All** | **24** | **134** | **2.5 GB** | **31 min** |
| All, two cheapest sectors each | 24 | 48 | 0.42 GB | - |

Sizes are scaled from measured 50 x 50 cutouts; nothing was downloaded. Two sectors per star would be enough to start.

## Open questions for Rae
1. ~~Go on with the geometry test as an optional remark?~~ **Decided (Rae, 2026-12-23): yes, for stars brighter than Tmag 13.5, not connected to the pipeline.** Fainter stars read "not checked": `verdict(..., source=...)` applies the limit, stored as `faintest_tested` in `neighbour_settings.py`. The counts in this report were made without it.
2. **Let the check say "not checked" where its light model fails?** *Recommend yes,* as part of P182, on development stars. The new stars were used for judging, so they can't also set limits.
3. **Pixels for the 24 open cases, two sectors each (0.42 GB)?** *Recommend waiting* until the background noise is cleaned up, which costs nothing.
4. **Should "the star itself fits best" become its own outcome?** *Recommend yes for stars brighter than Tmag 13.5,* worded as "fits best", never as "clean".

## Reproduce
```bash
PY=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python; T=tools/neighbour_check; R=reports/2026-12-23_p180-neighbour-check
ln -s /Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/tess_prf data/tess_prf   # in a worktree
$PY $T/cases.py                                  # star lists; Gaia lookups about 3 min the first time
nice -n 15 $PY $T/measure.py dev && $PY $T/limits.py   # 5 s
nice -n 15 $PY $T/measure.py judge               # 7 s; refuses to run twice
$PY $T/outcomes.py $R/data && nice -n 15 $PY $T/stress.py $R/data && nice -n 15 $PY $T/compare.py $R/data
$PY $T/long_key.py $R/data && $PY $T/price.py $R/data && $PY $R/make_figures.py
```
Fast rotators (P181), after `fast_fetch.py list`, `plan` and `go`:
```bash
nice -n 15 $PY $T/fast_measure.py $R/data && $PY $T/fast_key.py $R/data && $PY $R/make_fast_figures.py   # 20 s
```
Every signal with its outcome: `data/graded.csv`, `data/fast_outcomes.csv`. Counts in the tables: `data/headline.csv`, `data/summary.json`.

## Citations
Locating a signal from TESS pixels: Higgins & Bell 2023. Aperture and background pixel marks: Twicken et al. 2020. Gaia to TESS brightness: Stassun et al. 2019. Positions: Gaia DR3 (Vallenari et al. 2023). Fast Kepler rotators: McQuillan et al. 2014, Santos et al. 2019, 2021. Roman numbers: NASA and STScI instrument pages. All in `docs/BIBLIOGRAPHY.md`.
