# Are injected signals as bright as we say? (P131)

**Date:** 2026-12-22 · **Author:** pixel-injection session · **Branch:** `claude/awesome-bohr-ba2494` · **Status:** draft

## Key Question/Problem

When we add a known signal to TESS pixels, its size depends on how much light we think the star gives. We assume 15,000 e-/s for a magnitude-10 star. An earlier comparison suggested real stars are
14% brighter, which would make our injected signals too weak and our limits on the weakest detectable signal wrong. Is that true, and by how much?

## TL;DR

**Partly. Stars are about 9% brighter than we assume, not 14%, so injected signals are about 8% weaker than their nominal size.** This is the median of 176 stars (775 star-sectors), measured with the real TESS
PRF, with neighbours and the local background modelled.

- **My earlier 14% was too high because of a mistake in the background.** I had subtracted the level of the faintest pixels in each cutout, which is below the background at the star. Fitting the local
  background on the same 43 star-sectors gives 6%.
- **The method measures brightness correctly when the PRF is right.** I added 186 test stars of known brightness to the same images and got back 0.998 of their light.
- **The excess appears everywhere we could look:** it is 5-10% at every magnitude from 7 to 14.5, 6-9% in cameras 2 to 4, and 8-9% in early, middle and late sectors.
- **It is larger than the official uncertainty, but not wildly so.** The published zero point is 20.44 ± 0.05 mag, about 5% in brightness. Ours would be 20.53.
- **Fractions kept are not affected,** because they are ratios. Limits on the weakest detectable signal are.

**You decide:** whether to raise the assumed brightness to 16,300 e-/s for new injections. I recommend yes, and passing 15,000 when comparing with the pilot. Nothing has been changed yet.

## Task and goals

Task P131 in `docs/TASKS_PROPOSED.md` (Rae's OK, 2026-12-22). No goal in `benchmarks/goals.json` is involved and no pipeline code changed. Limits: cutouts and catalogues already on disk, no downloads, no
validation or holdout stars (559 TIC numbers excluded).

## What I did

1. Merged the TIC star lists we already had (quiet-star work, pilot, TARS table) into one list of 1.17 million stars.
2. Took the median image of 120 good cadences for each of the pilot's 174 cutouts.
3. For each star of magnitude 7-14.5 without a comparable neighbour within 4 pixels, fitted the central 5x5 pixels: brightness and a constant background free, catalogued neighbours fixed at their assumed brightness.
4. Added stars of known brightness at random places in the same images and measured them the same way.
5. Kept stars in cutouts with at least 20 TIC stars listed (beyond the TARS table), with neighbours giving under 5% of the 3x3 light and a misfit under 2% of the star's light per pixel. Each star counts once.

## Results

![Measured over assumed brightness](figures/brightness.png)

The grey test stars pile up at 1, so the method itself adds no bias. The real stars peak clearly to the right of 1. The median is 1.086, with a statistical error of 0.003 and a 16-84% range of 1.05 to 1.11.

![What changed since the earlier number](figures/correction.png)

The top two points use the same 43 star-sectors. Only the background treatment differs, and it accounts for more than half of the earlier 14%.

![Dependence on magnitude, camera and sector](figures/dependence.png)

Every group lies above 1. The brightest stars (5%) and camera 2 (6%) are lowest, so a single number is good to about 3%. There were no usable stars in camera 1.

**The cuts don't drive the answer.** Misfit limits from 0.5% to 5% give 1.082-1.087, and neighbour limits from 1% to 30% give 1.085-1.088. With no misfit limit it is 1.079. Fitting 7x7 pixels instead of 5x5 gives 1.077
instead of 1.083 (over star-sectors).

![One good and three failed stars](figures/examples.png)

The failed fits (270 of 1,165 star-sectors, 49 stars) are removed by the misfit limit. In the three shown, a bright star in the image is missing from our merged list (dark in the top row, absent
in the middle row). These are gaps in our list, not faint stars measured wrongly.

## What didn't work

- **The handbook itself.** I could not open the TESS Instrument Handbook (one link is dead, the PDF was too large for the reader). The 20.44 ± 0.05 comes from Fausnaugh et al. 2021, who cite it.
- **Finding the cause.** The catalogue's magnitudes, the zero point and the PRF's total light could each contribute, and this test can't separate them. The test stars use the same PRF, so they can't reveal an
  error in it. For injections the split doesn't matter much: what counts is the observed light of a star of a given catalogue magnitude.

## Open questions for Rae

1. **Raise the assumed brightness to 16,300 e-/s (Tmag 10) for new injections?** I recommend yes: it removes an 8% bias, and stars scatter by only about 3% around the new value. The number is recorded with every injection.
   The pilot's results stay as they are, and `zero_point=15000` with `GaussianPSF()` still reproduces them.

## Reproduce
```bash
# from the repo root; needs data/p112, data/p102_cache, data/p107 in the main checkout and data/tess_prf linked. About 2 minutes.
A=~/micromamba/envs/ss_arm64/bin/python; R=reports/2026-12-22_p131-injected-brightness
mkdir -p runs/p131; $A $R/scripts/catalogue.py
$A $R/scripts/brightness.py 0 & $A $R/scripts/brightness.py 1 & wait
$A -c "import pandas as pd; pd.concat([pd.read_csv(f'runs/p131/part{k}.csv') for k in (0,1)]).round(5).to_csv('$R/data/stars.csv', index=False)"
$A $R/scripts/figures.py
```
