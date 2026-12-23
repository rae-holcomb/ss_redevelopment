# Is the signal the star's own? A first neighbour check

**Date:** 2026-12-23 · **Author:** neighbour-check session (Claude) · **Branch:** `claude/p180-neighbour-check-7de225` · **Status:** draft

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

**I recommend** going on with the geometry test as an optional check that adds a remark. It is not connected to anything yet. **You need to decide** on that, and on a download of about 0.13 GB for the missing test.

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

## What this doesn't show
- **Real, weak, fast rotators.** All 28 right periods below 1 d are bright signals in clusters, and nearly all neighbour cases are in the crowded Kepler field. The 40 right judging signals in the Kepler field show that crowding alone does not trigger the test, but their waves are mostly larger.
- **Stars closer than about 10 arcsec** can't be told apart. They are left out of the list.
- **Light more than 6 pixels from its star** is not modelled, so very bright stars farther out are missed.
- **A precise catch rate.** With only 19 judging cases the ranges in the first table are wide.

## Proposal for the next step
**1. A fair test sample: real fast rotators in the same crowded field, outside clusters.** Kepler, with pixels five times smaller, measured 444 of its stars at 0.1-1 d (Santos et al.); 144 are brighter than Kp = 14, and for 71 of those a second study finds the same period. Many are probably close binaries, which is fine here: the signal is still the star's own. At the 5.6 sectors and 0.45 MB per file of our other Kepler stars, 71 stars are about 0.18 GB and 50 stars about 0.13 GB.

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
1. **Go on with the geometry test as an optional remark?** *Recommend yes,* built as now, and not connected to the working method until the sample above has been tested.
2. **Download 50 real fast rotators from the Kepler field (about 0.13 GB)?** *Recommend yes, before any pixels.* It answers the main doubt.
3. **Pixels for the 24 open cases, two sectors each (0.42 GB)?** *Recommend waiting* until the background noise is cleaned up, which costs nothing and may solve some of them.
4. **Should "the star itself fits best" become its own outcome?** *Recommend yes,* if it holds on the new sample.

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
Every signal with its outcome: `data/graded.csv`. Counts in the tables: `data/headline.csv`, `data/summary.json`.

## Citations
Locating a signal from TESS pixels: Higgins & Bell 2023. Aperture and background pixel marks: Twicken et al. 2020. Gaia to TESS brightness: Stassun et al. 2019. Positions: Gaia DR3 (Vallenari et al. 2023). Fast Kepler rotators: McQuillan et al. 2014, Santos et al. 2019, 2021. Roman numbers: NASA and STScI instrument pages. All in `docs/BIBLIOGRAPHY.md`.
