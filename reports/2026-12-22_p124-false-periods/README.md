# How often do our TESS light curves give a period for a star that has none?

**Date:** 2026-12-22 · **Author:** light-curve pilot session (Claude) · **Branch:** `claude/p124-false-periods` · **Status:** draft

## Key Question/Problem

One way of making our own TESS light curves, the "triple", finds more rotation periods than our current `unpopular` version. Does it also invent periods for stars that show no rotation, above all near the 13.7-day TESS
orbit, and is the gain worth that? Most stars in a large survey may show no measurable rotation, so false periods could swamp the real ones.

## TL;DR

**No, the triple is not worth it as it stands. The current version reported no period on any of 100 quiet stars; the triple reported one on 15.** By the rule fixed before the download, the answer is clear and no more stars are
needed.

| | current version | triple |
|---|---|---|
| quiet stars given a period | 0 of 100 (95% range 0-4%) | 15 of 100 (9-24%) |
| of these: false / uncertain / likely real | - | 4 / 10 / 1 |
| near the TESS orbit, 13-14 d | 0 | 3 |
| right period on spotted stars, 7-30 d (previous test) | 44% | 56% |
| reported periods that are right, 7-30 d, if half the stars don't rotate | 82% | 68% |
| the same for 1-3 d | 99% | 83% |

The last two rows leave out the one period that is likely real.

- **The current version is not simply silent.** With a 10-day signal of 0.1% added to the same light curves it gives the right period for 83 of 100 stars, and for all 100 at 0.5%.
- **The triple's false periods follow the TESS orbit:** 13 of 15 lie within about 10% of half, one or two orbits (7, 14, 27 d). Looking only at 13-14 d would have missed most of them.
- **All 15 come from one of the three versions, with no agreement from the others.** Requiring two to agree removes all 15, but also the gain (43% right at 7-30 d against 44%). I tried this after seeing the results.
- **The result depends on how many stars don't rotate.** By my rule the triple would pass only if fewer than about 19% did not. If only the four certain cases count as false, the rule would say "unclear".

**Decided (Rae, 2026-12-22):** stay with the current version; the triple is dropped as it is. The current version still misses more than half of the 7-30 d periods, so slow rotators remain the open problem.

## Task and goals

Second half of P124 (`docs/TASKS_PROPOSED.md`), with the neighbour check of P123 on these stars. No goal in `goals.json` applies. Rae approved 100 stars, about 47 GB. No validation or holdout stars.

## What I did

1. Committed [PROTOCOL.md](PROTOCOL.md), the star list and the code before any download (`51a6b19`).
2. Drew 100 stars at random within brightness bins from the P102 noise pool: 50 from the 30-min era, 50 from the 10-min era, Tmag 10-13.5, 4 consecutive sectors each, at most 3 per sky field and era.
3. Downloaded 400 cutouts (47.3 GB, none missing) and ran both versions with today's pipeline.
4. Checked every reported period against the QLP and SPOC light curves already on Data_Vault and against the plain aperture. There are no TARS light curves of these stars on disk.
5. Combined the rates with the spot results of the [previous report](../2026-12-22_p124-evolving-spots/README.md).

**The triple** runs three versions (current; current with a polynomial; C, a more strongly regularised one) and takes the period most of them agree on. If only one gives a period, that period is reported.

## Results

### How often a quiet star gets a period

![Rates](figures/rates.png)

Left: the current version is at zero; the triple's 14 (without the one likely real) are the sum of its two other parts. Right: they spread over all periods, most at 15-30 d.

| Triple, false or uncertain | stars | 95% range |
|---|---|---|
| all | 14 of 100 | 8-22% |
| 30-min era | 5 of 50 | 3-22% |
| 10-min era | 9 of 50 | 9-31% |
| 13-14 d | 3 of 100 | 1-9% |

The eras are not distinguishable. Star by star, the triple reports 14 points more than the current version (8 to 21, resampling sky fields).

### The zero is real

![Silent check](figures/silent_check.png)

A zero could mean that the version never reports anything. It does not: look at the first bar. The signal was added after the correction, so this tests noise and pipeline only, not what the correction removes. This check was not in
the protocol.

### They follow the TESS orbit

![Orbit](figures/orbit.png)

Look at the clusters at the dashed lines. The version with a polynomial gives all the periods near two orbits, C those near one and half. They are weak: 0.03 to 1.5 ppt, where the smallest spot signal in the previous
test was 5 ppt before correction.

**Are they real?** By the written rule 4 are false (no other light curve shows the period, and the uncorrected light varies by less than half as much), 10 uncertain, 1 likely real.

- *Uncertain* mostly means that the uncorrected light varies at least as much, usually through TESS systematics, so it cannot rule the period out. Nine of the ten lie near a multiple of the orbit. I think most are false, but the
  data do not prove it.
- The exception, TIC 220397966 at 0.63 d, is very weak (0.03 ppt) and could be real.
- The *likely real* one, TIC 220398895, is a loose match: 15.4 d here, 17.6 d in QLP from other sectors.

### Examples

![Examples](figures/examples.png)

The first star near each multiple, in download order. Compare the middle and right columns. *Top:* the polynomial follows the drifts of the plain aperture and leaves a 29-d wave. *Middle and bottom:* C leaves a faint
pattern at one and half an orbit that the current version removes.

### Is the triple worth it?

![Reliability](figures/reliability.png)

Look at how fast orange falls. The blue line is flat only because we saw no false period; with a true rate of 3.6%, the top of its range, it would fall too.

| Share of stars without rotation | 20% | 50% | 80% | 90% |
|---|---|---|---|---|
| current, 7-30 d | 82% | 82% | 82% | 82% |
| triple, 7-30 d | 78% | 68% | 45% | 29% |
| current, 1-3 d | 99% | 99% | 99% | 99% |
| triple, 1-3 d | 93% | 83% | 58% | 38% |

The rule allowed the triple to be 3 points less reliable at a share of 50%. It is 13 points less, and it fails at both ends of the range of the difference: **not worth it**. It passes only below a share of 19% at 7-30 d and 6%
at 1-3 d. Counting only the four certain cases, the limit is 45% and the rule says *unclear*.

At a share of 50%, for every 100 stars the triple adds 6 right periods and 8 bad ones at 7-30 d.

### What agreement would do (exploratory)

![Agreement](figures/agreement.png)

| | right, 7-30 d | bad, 7-30 d | right, 1-3 d | quiet stars given a period |
|---|---|---|---|---|
| current | 44% | 10% | 76% | 0 |
| triple | 56% | 12% | 80% | 15 |
| triple, two must agree | 43% | 7% | 75% | 0 |
| current, otherwise two agree | 46% | 10% | 76% | 0 |

The triple's gain comes almost entirely from periods that a single version reports, which is also where all its false ones come from. I thought of these rules after seeing the results, so they would need fresh stars.

### Light from neighbouring stars

![Neighbours](figures/neighbours.png)

The new check weights each neighbour within 150 arcsec by the light it puts into the aperture. Right: it follows the measured excess light. Left: most stars agree with the old 42-arcsec check, but some lie far above the line.

- 7 of 100 stars have more foreign than own light. The old check missed one of them (TIC 233738913: a star 1.9 mag brighter at 51 arcsec).
- Without the 7, the triple gives 13 of 93 (8-23%) and the current version 0 of 93. Neighbours do not explain the result.

## What didn't work

- **My classes "false" and "uncertain" separate poorly.** Comparing with uncorrected light rarely proves a period false, because systematics make that light vary too.
- **Expecting trouble only at 13-14 d.** Half and two orbits are at least as bad.

## Open questions for Rae

1. ~~Stay with the current version, and drop the triple as it is?~~ **Yes (Rae, 2026-12-22).**
2. **How to get the slow rotators?** The current version finds 44% at 7-30 d. Removing the signals tied to the TESS orbit before the period search might make C and the polynomial version usable. Proposed as P128; it can use these
   cutouts, but would need fresh stars to judge.
3. **The cutouts** (47 GB) can move to Data_Vault once you agree. Nothing was moved or deleted.

**Limits.** These stars were chosen as quiet, so a random star may do worse. No 200-second data. The previous test had no signal below 0.5%, so I can't say how the versions compare for weaker rotators.

## Reproduce

```bash
PY=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python; R=reports/2026-12-22_p124-false-periods
$PY tools/lc_pilot/false_periods.py draw && $PY tools/lc_pilot/false_periods.py fetch   # 47 GB, 2 h; skips files already in data/p124/
nice -n 15 $PY tools/lc_pilot/false_periods.py score --n-workers 1; $PY tools/lc_pilot/false_periods.py verify   # verify needs Data_Vault
$PY tools/lc_pilot/neighbour_light.py; $PY tools/lc_pilot/false_rates.py; $PY $R/scripts/extras.py; $PY $R/scripts/agreement.py
$PY tools/run_notebook.py $R/notebook.ipynb --kernel ss_arm64
```

## Citations

`unpopular`: Hattori et al. 2022 (AJ 163, 284); entry in `docs/BIBLIOGRAPHY.md`.
