# Eclipsing stars left in the quiet-star pool

**Date:** 2026-12-22 · **Branch:** `claude/p138-quiet-star-eclipses-a23b35` · **Status:** draft

**Decision (Rae, 2026-12-22):** all six stars left the quiet pool (2,801 pass).

## Key Question/Problem
Our TESS training set puts spot signals into real quiet stars and uses the same stars as examples with no period. One of them turned out to be an eclipsing binary that the screening had missed.
How did it slip through, and how many more are there among the 2,807 stars?

## TL;DR
**Four more stars in the pool have real eclipses or transit-like dips, and two are doubtful. I recommend removing all six. It would hardly change anything already measured.**

- **Why they were missed:** the old search does find the eclipses. The next step then keeps only one sector per star, the one where dips stand out most from bumps, and that is often a sector with a
  single eclipse. One eclipse is not enough to count, so the star passes as quiet. Orbits longer than about 12 days are at risk; shorter ones are caught by the box search or the separate periodicity test.
- **New check:** it uses all sectors together, in SAP and PDCSAP. On stars kept aside for judging it finds 61 of 62 known binaries (the old search 49), and flags 11 of 300 ordinary quiet stars.
  It is a separate module; no class or default has changed.
- **Full pool:** 90 of 2,807 stars are flagged. By eye: **4 clear, 2 doubtful, 84 artefacts.** The binary removed by hand is found too. None of the six is in the catalogues I checked.
- **The clear ones:** TIC 85790810 has two 20% eclipses 396 days apart. TIC 185014825, 33831432 and 349373467 have dips of only 0.1-0.3% every 5.07, 5.12 and 5.76 days.
- **Rankers:** all four clear stars were used to train both saved TESS rankers and as quiet test stars. None was given a period, so the number of false periods stays the same (for PDCSAP, 21 of 1,493
  becomes 21 of 1,489). The rankers were not retrained.
- **Limit:** dips shallower than about 0.3% are often missed, so a few such stars probably remain.

**Rae decides** whether the four, or all six, leave the pool before the full training set is built.

## Task and goals
The quiet-star part of P138 (`docs/TASKS_PROPOSED.md`). No goal in `benchmarks/goals.json` covers it. Nothing was removed, the drive was only read, and pipeline code, manifests and baselines are untouched.
The SMARTS noise sources, the other half of P138, are not covered.

## What I did
1. Ran the old search on 159 known binaries with TESS-SPOC data (from `datasets/proposed/p135_periodic_vars.csv`) to find the fault.
2. Wrote the new check (`claude_files/eclipse_screen.py`) and committed the rules for its limits before seeing any result (`tools/quiet_stars/ECLIPSE_CHECK.md`, commit `49e2464`).
3. Set the limits on one half of the known binaries and 300 quiet stars, committed them (`784ad48`), then ran the other half once.
4. Ran all 2,807 stars plus the removed one (16,634 star-sectors, no failures). It took 48 minutes, not a night.
5. Looked at every flagged star, checked the promising ones in sectors that had not been used to find them, and searched VSX, Gaia, the TESS binary catalogue and the TESS planet-candidate list.

## Results
### The fault
![fault](figures/fault.png)
Left: the red point is the only sector the old rule looks at for the binary removed by hand, and the only one with a single eclipse. Right: all misses sit beyond 11.9 d.

The task described the fault as the box search counting several eclipses as one. That is not what happens: for this star it counts 2 to 4 eclipses in 32 of 33 PDCSAP sectors.

| 159 known binaries | stars |
|---|---|
| Caught by the old box search | 100 |
| Missed by it, caught by the periodicity test | 52 |
| Missed by both | 7 (11.9 to 95.6 d) |
| ... because the kept sector shows one eclipse | 6, of which 4 have another sector that would have passed |

**A simple repair is not enough.** Accepting any sector with two eclipses would flag 13 pool stars in PDCSAP: the removed binary, TIC 85790810 and 11 artefacts. It misses the three shallow ones.
In SAP it would flag 1,127 stars.

### How well the new check works
![calibration](figures/calibration.png)
Left: red circles are missed dips; nearly all are shallower than 0.3% or have one eclipse. Right: known binaries sit far above the limit, quiet stars mostly below.

| Judging half (run once) | new check | old search |
|---|---|---|
| Known binaries, contact systems left out | 61 of 62 | 49 of 62 |
| Dips put into quiet stars, at least 2 eclipses, 1-10% deep | 123 of 123 | |
| same, 0.3-1% | 45 of 51 | |
| same, 0.1-0.3% | 31 of 66 | |
| same, below 0.1% | 3 of 31 | |
| One eclipse only, 1-10% deep | 11 of 12 | |
| Ordinary quiet stars flagged | 11 of 300 | |

- The one missed binary has a 95.6-d orbit.
- By period, the known binaries found are 28 of 28 below 3 d, 23 of 23 at 3-13 d and 10 of 11 above.
- Contact systems are not the target: the check flags 6 of 18, and the periodicity test catches all of them.
- The quiet stars come from the pool itself. Three of the four clear stars were among the 600 used here, so not every flag on them is false.
- Light curves turned upside down are flagged more often (163 in the full pool, against 90). So most flags were expected to be noise, and the eye check was needed.

### The four clear cases
![clear](figures/clear.png)
Top: two eclipses more than a year apart lie on top of each other. Below, right: blue points come from sectors that played no part in finding the dips, and show them at the same phase.

| TIC | Tmag | Dips | Evidence |
|---|---|---|---|
| 85790810 | 11.0 | 20%, 1.4 d wide, 396.0 d apart | same shape twice, background flat. The orbit is 396 d or a whole fraction of it, 24.8 d at the shortest of those the data allow. The catalogue flags it as a giant |
| 185014825 | 11.2 | 0.2-0.3% every 5.07 d | 9 dips in sectors 34-35, 3 more in sector 8. The wrong-phase test used below says nothing here, because with so few sectors other phases catch the same dips |
| 33831432 | 12.7 | 0.1-0.2% every 5.12 d | 84 more dips in 20 other sectors, S/N 18.5 (best at a wrong phase: 7.2) |
| 349373467 | 12.0 | 0.1% every 5.755 d | 76 more dips in 20 other sectors, S/N 15.4 (best at a wrong phase: 6.7). Absent in sectors 9-13, so the source may be a faint neighbour |

I can't tell planets, faint binaries and blended neighbours apart from these data. For the training set it does not matter: the light curves hold a repeating signal.

### Doubtful cases, and passing asteroids
![singles](figures/singles.png)
Compare the rows: when the background jumps as the star dims, something moved past it. For the two doubtful stars (left) the background stays flat.

- **Doubtful:** TIC 292516922 (one 0.7% dip, sector 18) and TIC 266658981 (one 0.5% dip, sector 34). Each has a single clean dip of 2-3 hours. They were flagged only because a scattered-light dip
  made up the pair.
- **Moving objects:** five stars, four of them shown. TIC 164451679 and 164405990 dim by 4-5% within half a day of each other, in the same sector.

### The artefacts
![edges](figures/edges.png)
Middle: the false folds pile up at one, two and three TESS orbits, while the real ones sit near 5 d. For 53 of the 59, every dip lies within half a day of the end of a data stretch.

All 90 plots are in [figures/all_suspects](figures/all_suspects) (stars flagged by single dips first, then by folds), and all verdicts with reasons in [data/suspects.csv](data/suspects.csv) (91 rows with the control star).

### What removing them would change
| | now | without the 4 clear | without all 6 |
|---|---|---|---|
| Stars in the pool | 2,807 | 2,803 | 2,801 |
| Share of the pool's sky weight removed | | 0.13% | 0.21% |
| Quiet test stars in the saved rankers | 1,493 | 1,489 | 1,489 |
| False periods, SAP: usual limit / strict | 59 / 14 | 59 / 14 | 59 / 14 |
| False periods, PDCSAP: usual limit / strict | 21 / 14 | 21 / 14 | 21 / 14 |

- All six are in the `multiyear` coverage group. No other star would enter or leave.
- The four clear stars also carry 16 of the 4,662 fake signals. The two doubtful stars were never used.
- Their confidences as quiet stars are 0.02-0.09, far below the usual limits of 0.26 (SAP) and 0.63 (PDCSAP), so the limits don't move either.
- These numbers come from the saved results. Retraining without the four stars was not tried.

## What didn't work
- **First version of the check:** no setting flagged fewer than 3% of quiet stars (the lowest was about 10%), because scattered light dims many stars at once in SAP. Applying SPOC's own scattered-light flags fixed it.
  The change was made on the tuning half and is recorded in `ECLIPSE_CHECK.md`. I deleted the result files of that first version; setting `QUALITY = "default"` in `eclipse_calibrate.py` remakes them.
- **First repeat test:** it allowed too small an error on the period and wrongly suggested that two of the real stars did not repeat. The figure above uses the corrected test.
- **Numbers from astropy:** its box search leaves random values in `depth_snr` where no dip fits. The new code avoids that column. The old search ranks on another column and is not affected.

## Open questions for Rae
1. **Remove the four clear stars from the pool?** I recommend yes, before the full training set is built (figure "clear").
2. **Remove the two doubtful ones too?** I recommend yes: they were never used, the pool is large, and a single clean dip can't be cleared (figure "singles").
3. **Rebuild the saved rankers for this?** I recommend no: no false-period count changes, and they will be replaced anyway.
4. **Report the four stars, or look at them further?** They may be new binaries or planet candidates. I searched four catalogues, not the literature.

## Data on disk
`data/p138` in the main checkout, 0.7 GB, copied or derived from Data_Vault, nothing downloaded except catalogue answers. `quiet_lc` and `lc` (0.7 GB) can be deleted once this is accepted.

## Reproduce
```bash
PY=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python; T=tools/quiet_stars; R=reports/2026-12-22_p138-quiet-star-eclipses   # Data_Vault plugged in
nice -n 15 $PY $T/eclipse_diagnose.py
nice -n 15 $PY $T/eclipse_calibrate.py measure --half tune --n-workers 6 && $PY $T/eclipse_calibrate.py tune     # then --half judge; "score --half ..." writes the tables
caffeinate -i nice -n 15 $PY $T/eclipse_recheck.py run --n-workers 6 && $PY $T/eclipse_recheck.py collect         # 48 min
for s in read period plot; do nice -n 15 $PY $T/eclipse_review.py $s; done
for s in events repeat catalog; do nice -n 15 $PY $T/eclipse_followup.py $s; done
$PY $T/eclipse_impact.py
$PY $R/make_data.py && $PY $R/make_figures.py
$PY tools/run_notebook.py $R/notebook.ipynb --kernel ss_arm64
```
`diagnose_missed_ls.csv` and `orbit_edge.csv` came from short one-off scripts: `noise_pool.persistent_periodicity` on the known binaries the old search missed (first 12 sectors), and the distance of each folded dip to the nearest stretch end.

## Citations
Kovács et al. 2002 (box search), Caldwell et al. 2020 (TESS-SPOC light curves), Prša et al. 2022, Mowlavi et al. 2023 and Watson et al. 2006 (binary and variable catalogues), Christiansen et al. 2025 (planet-candidate list).
Entries in `docs/BIBLIOGRAPHY.md`, lines marked P138.
