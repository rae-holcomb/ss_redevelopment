# Do our TESS light curves still give rotation periods when spots evolve?

**Date:** 2026-12-22 · **Author:** light-curve pilot session (Claude) · **Branch:** `claude/p124-unpopular-evolving-spots` · **Status:** draft

## Key Question/Problem

We tuned our own TESS light curves (made with `unpopular`) using steady sine waves, but real spots grow, decay and drift. Do the three best settings still find the rotation period on such signals, and does that change
which one we should use? It matters because this choice would be applied to every star we extract ourselves.

## TL;DR

**Yes, it changes the choice. By the rule fixed beforehand, none of the three options replaces the current version yet.** I injected 2,880 spotted light curves at each of three amplitudes into the pixels of our 15 quiet
stars. "Success" means the right period within the project's usual tolerance.

| | success, 7-30 d | half, double or wrong, 7-30 d | success, 1-3 d | false periods, nothing injected |
|---|---|---|---|---|
| current version | 44% | 10% | 76% | 0 of 15 |
| A + B (the tuning's choice) | 52% | 10% | 73% | 0 of 15 |
| A + D | 55% | 10% | 72% | 2 of 15 |
| triple (both current versions + C) | 57% | 12% | 80% | 1 of 15 |
| no TESS pixels, only white noise | 71% | 5% | 76% | 0 of 15 |

- **A + B and A + D lose fast rotators**, mostly when spots last about one rotation. The tuning could not see this, because its 1-day signals were steady.
- **The triple finds the most periods, fast and slow**, but also gives clearly more bad ones, which my rule does not allow. That rule counts bad answers without crediting the extra answers. When the triple reports a period it is
  right as often as the current version (82% for both). I noticed this after seeing the results, so it is an argument for you to weigh, not a pass.
- **Spots that last one rotation are hard for anyone:** at 7-30 d even the light curves without pixels give 30%. For longer-lived spots they give 89-95% and our best option 69-74%, so there the correction is what loses periods.

**To decide:** whether to carry the triple forward despite the rule, and whether to download more quiet stars. Fifteen cannot measure false periods. I suggest 200 stars: 94 GB, about 2.2 hours, deletable as we go.

## Task and goals

First half of P124 (`docs/TASKS_PROPOSED.md`), plus a price for the second half. No goal in `goals.json` applies. No downloads, no TGLC, no validation or holdout stars.

## What I did

1. Committed [PROTOCOL.md](PROTOCOL.md) (signals, outcomes, choice rule) and the code before any result (`0c71f9a`). Settings and combination rules are those of the tuning, unchanged.
2. Reran the tuning's sinusoids with today's pipeline default.
3. Injected spots into the pixels of the 15 quiet pilot stars: equatorial periods 1-30 d, spots lasting 1, 4 or 1000 rotations, 8 random patterns each, latitudes 10-40 deg, shear 0.2. One signal runs on across sectors.
4. Ran the same signals without pixels: same cadences, white noise at the star's own level.

**Definitions.** *Amplitude* (0.5, 1, 2%) is half the peak-to-peak range over the star's whole window. *Success* is within 10% of the equatorial period or of the period range of the spots' latitudes, the project's usual rule for
differential rotation. Ranges are 95%, from resampling the 15 stars.

**Options.** *Current*: the pilot's setting without a polynomial. *Both current*: with and without, stronger answer. *A*: stronger regularisation, 200 blocks. *B* and *D*: versions with a polynomial. *C*: like A with 100 blocks.
A + B and A + D take the stronger answer; the triple takes the period most versions agree on.

## Results

### The new pipeline default changes nothing here

With today's comb check the tuning's sinusoids give the same counts to within one signal for every option (`data/pipeline_change.csv`). What follows is an effect of the spots, not of the pipeline.

### Which periods are found

![Success by period](figures/success_by_period.png)

Look at the bottom row of each panel (no pixels) against the rows above. With spots lasting 4 rotations or more, all options are close to it up to 10 d and fall behind from 15 d. The current version falls furthest (13-19% at 30 d);
the triple holds 56-61%.

![All outcomes](figures/outcomes.png)

Look at the orange segments: half periods are the main error, and they are nearly absent without pixels. The left panel shows how little anyone finds when spots last one rotation.

The no-pixel run is a reference, not a ceiling. With one-rotation spots some options beat it at 1-10 d (at 1 d the triple finds 50%, the reference 38%). A likely reason, not tested, is that the correction removes slow changes that
hide the rotation. Leaving sector levels in place, instead of dividing them out, also changes the reference: 66% instead of 71% at 7-30 d, but 80% instead of 76% at 1-3 d.

### The choice

![Differences from the current version](figures/choice.png)

Look for orange. A + B and A + D lose at 1-3 d (right panel), and the triple adds bad answers at 7-30 d (middle panel). The rule therefore falls back to the current version (`data/choice.txt`).

- The fast-rotator loss of A + B is 3.1 points (1.4 to 5.1). It comes mainly from one-rotation spots (27% against 33%), with a smaller loss at 4 rotations (94% against 97%) and none for spots that do not evolve.
- The triple gains 12.5 points at 7-30 d (10.0 to 15.0) and adds 2.1 points of bad answers (1.5 to 2.9). It also gains 4.3 points at 1-3 d.
- A + D and the triple are not distinguishable at 7-30 d.

**Tuning and held-out stars agree.** Success at 7-30 d; the held-out stars had been scored once before, so this is a second look, not a fresh test.

| | 8 tuning stars | 7 held-out stars |
|---|---|---|
| current | 42% | 46% |
| A + B | 50% | 54% |
| A + D | 53% | 57% |
| triple | 55% | 58% |
| no pixels | 72% | 71% |

### Is a reported period right?

![Reliability](figures/reliability.png)

Left: when a period is reported, all single and combined versions are right 79-85% of the time, against 94% without pixels. Right: of the signals that can be found without pixels, the current version recovers 57% and the triple
73%. This figure was not in the protocol.

### Half periods come from the correction

![Half periods](figures/half_periods.png)

Look at the peak at 0.5. For periods of 15 d and more and spots lasting 4 rotations or more, 23% of the current version's answers are at half (rarely double) the period, 17% of the triple's, and 3% without pixels. The correction
weakens slow signals more than fast ones, so the likely cause is that it suppresses the rotation period more than its first harmonic.

### Examples that fail

![Failures](figures/failures.png)

Orange is what was injected, blue what comes out. All three are found without pixels. *Top:* the slow signal shrinks and the half period is reported. *Middle:* the version without the polynomial flattens a 25-d signal, the version
with it adds a false trend. *Bottom:* the triple's 18.0 d misses the 10% limit by a hair, so some "wrong" answers with one-rotation spots are near misses.

One star does badly throughout: TIC 255686276 gives 18-23% at 7-30 d with every option, against 72% without pixels. It is the faintest of the 15; I did not look into the cause.

### False periods

With nothing injected, on 15 stars: none for the current version, A, or A + B. *Triple* and *both current*: one, TIC 441715453 at 29.1 d. *A + D*: two, the same star and TIC 198212686 at 13.5 d, the length of a TESS orbit.
These counts cannot separate the options.

### What a useful false-period check would cost

![Precision](figures/precision.png)

Look at how the bars shrink. If the true rate is 7%, 15 stars would give a range of 0-32%, 100 stars 3-14%, 200 stars 4-11%, 300 stars 4-10%. 200 stars are enough to tell 2% from 15%.

| Plan | Download | Time, 3 streams |
|---|---|---|
| 100 stars, three cadence eras equally | 104 GB | 2.4 h |
| **200 stars, 30-min and 10-min eras (suggested)** | **94 GB** | **2.2 h** |
| 200 stars, three eras equally | 208 GB | 4.7 h |
| 300 stars, three eras equally | 312 GB | 7.1 h |
| 200 stars, 30-min era only | 46 GB | 1.1 h |

Sizes and times scale up the pilot's measured cutouts (50x50 pixels, 4 sectors per star).

- **Which stars:** the quiet stars of our noise pool with at least 4 consecutive sectors, not used before and not in any validation set. In the pilot's brightness range there are 261 for each of the two eras, 347 over all three.
  Each star's sectors still need checking against what MAST serves.
- **Disk:** cutouts can be deleted as they are processed, so a few GB are enough. A later change of settings would then need a new download.
- **What it leaves out:** the suggested plan has no 200-second data (Sector 56 on), where most of the volume is.

## What didn't work

- **Choosing with steady sinusoids.** They made A + B look harmless for fast rotators (all 1-d signals found) and gave higher success overall: 83% against 52% with spots at 7-30 d.
- **My rule on bad answers.** Counting them without regard to the number of answers penalises any option that answers more often. I kept the rule and report its result.

## Open questions for Rae

1. **Carry the triple forward?** The rule says stay with the current version. I would take the triple and the current version into the false-period check, adopt neither yet, and drop A + B and A + D.
2. **More quiet stars?** 200 stars, 94 GB, deleted as processed. Nothing has been downloaded.
3. **Are the spots realistic enough?** I assumed about 20 spots at once, seen equator-on, with a shear of 0.2. Fewer spots or inclined stars were not tested.

## Reproduce

```bash
PY=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python; R=reports/2026-12-22_p124-evolving-spots
nice -n 15 $PY tools/lc_pilot/spots_unpopular.py --part sinusoids --n-workers 4   # 42 s; needs data/p112/
nice -n 15 $PY tools/lc_pilot/spots_unpopular.py --part spots --n-workers 4       # 7 min
$PY $R/scripts/pipeline_change.py; $PY tools/lc_pilot/spots_compare.py; $PY $R/scripts/reliability.py; $PY $R/scripts/examples.py; $PY $R/scripts/price_quiet.py
$PY tools/run_notebook.py $R/notebook.ipynb --kernel ss_arm64
```

## Citations

`unpopular`: Hattori et al. 2022 (AJ 163, 284); entry in `docs/BIBLIOGRAPHY.md`.
