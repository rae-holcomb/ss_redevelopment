# How much slow rotation does PDCSAP remove? 195 Kepler stars

**Date:** 2026-12-22 · **Author:** SPOC training-set session · **Branch:** `claude/p99-spoc-training-design-7285f5` · **Status:** draft, for Rae's review

## Key Question/Problem
SPOC's correction (PDCSAP) cleans TESS light curves, but it can also remove slow stellar rotation. How much? This matters for choosing between SAP and PDCSAP, and for making realistic training signals.

## TL;DR
**PDCSAP removes about three quarters of the signal for periods of 12-24 d. Up to about 8 d no loss is detected.**

- **Signal kept,** relative to stars at 3-5 d: 0.91 at 5-8 d, 0.78 at 8-12 d, **0.27 at 12-16 d** (95% interval 0.15-0.42) and **0.22 at 16-24 d** (0.16-0.32).
- **This is worse than the "worst case" in my design** (0.41 kept at 13.7 and 20 d). That number was not a true upper limit, and training signals weakened by at most that amount would still be too strong.
- **SAP shows no such drop up to 24 d,** as it should, but it is so noisy that this is weak support. Its interval at 12-16 d is 0.2-1.7.
- **Beyond 24 d the test fails,** by the rule set beforehand: SAP can't confirm the reference there. PDCSAP reads 0.12, but I call that "not measured".

**What it means:** PDCSAP rotators slower than about 12 d will mostly be missed or declined unless they are strong. SAP keeps them, but buries them in systematics. Neither is good for slow rotation.

**Decided (Rae, 2026-12-22):** if PDCSAP is chosen, training signals are weakened by this measured loss. That also makes the download of SPOC's trend vectors unnecessary.

## Task and goals
Part b of P140 in `docs/TASKS_PROPOSED.md`. Plan: `tools/spoc_training/KEPLER_PLAN.md`, committed with the star list and code before any of these light curves was measured. No pipeline code changed.

## What I did
- **Stars:** 195 Kepler rotators, 1-40 d, Kepler amplitude 0.3-2% with the same mix in every period bin. Two catalogues agree on each period within 10%. None is in the validation set.
- **Data:** 1,087 TESS-SPOC full-frame light curves (0.49 GB, `data/p140/`), all downloaded without failures.
- **Measured:** the amplitude at the known period in each sector, minus what quiet stars show at the same period, divided by Kepler's amplitude. The result is relative to the 3-5 d stars, which cancels the colour difference between the telescopes.
- **Tested first on fake signals** with a known loss: 0.45 measured for 0.42 true at 12-16 d, 0.38 for 0.42 at 16-24 d.

## Results
![kept](figures/fig_kept.png)
Left: red points are PDCSAP; compare them with the dashed line, my design's supposed worst case. Right: each star, with a clear drop in the red points just above 10 d.

| Period | Stars | PDCSAP kept (95%) | SAP kept (95%) |
|---|---|---|---|
| 1-3 d (check only) | 30 | 1.04 (0.84-1.33) | 1.11 (0.85-1.97) |
| 3-5 d (reference) | 16 | 1 | 1 |
| 5-8 d | 30 | 0.91 (0.66-1.19) | 0.91 (0.64-1.65) |
| 8-12 d | 30 | 0.78 (0.57-0.96) | 0.98 (0.47-1.71) |
| **12-16 d** | 30 | **0.27 (0.15-0.42)** | 0.78 (0.20-1.66) |
| **16-24 d** | 30 | **0.22 (0.16-0.32)** | 1.04 (0.40-1.62) |
| 24-40 d | 29 | *not measured* (0.12) | 0.00 (0.00-0.57) |

- **The reference holds:** the 1-3 d check stars agree with it. Using both bins as the reference (46 stars) changes nothing: 0.27 and 0.21 at 12-16 and 16-24 d.
- **It holds for weak and strong stars:** 0.15 and 0.31 at 12-16 d for the weaker and stronger half, 0.28 and 0.19 at 16-24 d.
- **It varies a lot from star to star:** at 12-24 d the middle half of the stars keeps 0.13-0.43. Part of that is spots changing since Kepler, not SPOC.

![examples](figures/fig_examples.png)
One typical star in each of four period ranges: grey is SAP, red is PDCSAP. At 6 d the wave survives, at 9.5 d it is weaker, at 13.8 d it is nearly gone. The bottom star's SAP is mostly systematics.

## What didn't work, and caveats
- **SAP as a check is weak.** Beyond 5 d, about a quarter of the stars (a third at 12-16 d) have no SAP signal left after subtracting the quiet-star level.
- **Kepler and TESS observed 6-15 years apart.** The result assumes that spot changes don't depend on period. If slow rotators had faded more than fast ones, part of the drop would be real. SAP argues against that, but weakly.
- **The sample is Kepler's field,** so the camera positions and sectors are not typical of the whole sky.
- **Two code fixes after the first run,** neither changing the method: passing rows between processes, and skipping resamples where the SAP reference is zero. The PDCSAP numbers did not change.

## Open questions for Rae
1. **If you choose PDCSAP, weaken the training signals by this measured loss?** **Decided: yes** (Rae, 2026-12-22), for the full training set. The 1,493-star trial already under way keeps its committed rules (no weakening). The draw for each star, how spot changes are kept out of it, and
   the assumption beyond 24 d are recommendations in the design ("How each star's PDC loss is drawn"). You had approved "between
   none and the maximum"; the maximum I gave you was too small. Alternative: download SPOC's trend vectors and simulate the correction, which follows each CCD better but would first have to reproduce this result.
2. **SAP or PDCSAP?** Still yours. PDCSAP is much better below about 10 d; above 12 d it has lost most of the signal. A mix (PDCSAP for short periods, SAP or our own extraction for long ones) is worth considering.

## Reproduce
```bash
PY=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python
$PY tools/spoc_training/kepler_measure.py test
$PY tools/spoc_training/kepler_measure.py run reports/2026-12-22_p140-pdc-loss/data
$PY reports/2026-12-22_p140-pdc-loss/make_figures.py
$PY reports/2026-12-22_p140-pdc-loss/scatter.py
```

## Citations
McQuillan et al. 2014 and Santos et al. 2019, 2021 (periods, amplitudes, flags); Caldwell et al. 2020 (TESS-SPOC light curves). All in `docs/BIBLIOGRAPHY.md`.
