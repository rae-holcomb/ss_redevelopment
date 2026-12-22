# Are injected signals as bright as we say? (P131)

**Date:** 2026-12-22 · **Author:** pixel-injection session · **Branch:** `claude/p131-injected-brightness` · **Status:** draft

## Key Question/Problem

When we add a known signal to TESS pixels, its size depends on how much light we think the star gives. We assume 15,000 e-/s for a magnitude-10 star. An earlier comparison suggested real stars are
14% brighter, which would make our injected signals too weak and our limits on the weakest detectable signal wrong. Is that true, and by how much?

## TL;DR

**Stars are about 9% brighter than we assume, not 14%. The amplitudes in our earlier reports are still right, but injections with the new PRF default were about 8% weaker than labelled until this was fixed.** The 9% is the median
of 176 stars (775 star-sectors), measured with the real TESS PRF, with neighbours and the local background modelled.

- **Earlier reports (pilot, tuning, evolving spots): no change.** They used the blurrier Gaussian, which puts too much light in the 3x3 pixels. That cancels the low brightness: for the 8 quiet
  stars I could check, the true amplitude is 1.00 times the label (range 0.94-1.09). Even a 12% error would move success by 1-3 points and change no ranking.
- **New injections were 8% too weak,** because the real PRF removed that lucky cancellation. Fractions kept are not affected.
- **My earlier 14% was too high because of a mistake in the background.** I had used the faintest pixels of each cutout. Fitting the local background on the same 43 star-sectors gives 6%.
- **One number is enough for injections.** The excess is 5-10% at every magnitude from 7 to 14.5 and 4-11% across the CCDs. Typical scatter is 3% from star to star and 2% from sector to sector. Units
  agree between the early and middle eras to 2%.
- **The method itself is unbiased:** 186 test stars of known brightness came back at 0.998.
- **Official value:** 15,000 e-/s at magnitude 10, from a zero point of 20.44 ± 0.05 mag (about 5%). Ours is 16,300, or 20.53 mag.

**Decided (Rae, 2026-12-22):** the default is now 16,300 e-/s (± about 3% per star). With it, the injected signal in 3x3 pixels is within 1% of its label for the median star. To reproduce the pilot, pass both `GaussianPSF()` and
`zero_point=15000`.

## Task and goals

Task P131 in `docs/TASKS_PROPOSED.md` (Rae's OK, 2026-12-22). No goal in `benchmarks/goals.json` is involved and the period-finding pipeline did not change. Limits: cutouts and catalogues already on disk, no downloads, no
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

Every group lies above 1. The brightest stars (5%) and camera 2 (6%) are lowest. By CCD the medians run from 1.045 (camera 2, CCD 1; 24 stars) to 1.113 (camera 4, CCD 4; only 5 stars). There were no usable stars in camera 1.

- **Saturation:** only six usable stars are brighter than magnitude 8.5 (the brightest is 7.6), and they give 1.03-1.08. I see no sign of lost light, but this says nothing about brighter stars. HEASARC expects the central pixel to
  saturate at about I = 7.5.
- **Background:** it is fitted for each star, so its level drops out. It is typically 113 e-/s per pixel (5-95%: 69-384).

![Sectors, and what amplitude does to success](figures/effect.png)

Left: the same stars compared with their own medians, so different star samples don't matter. Sectors agree within about 1-2%, except sector 35, which is 4% low; I don't know why. (Sector 28's error bar is large because a
few of its 16 stars disagree strongly.) For 29 stars seen in both the 30-minute and the 10-minute era, the later flux is 1.6% lower. Only one star links the 200-second era to the others, but that era gives 1.078 on its own
against 1.086 and 1.081, so there is no sign of a change in units.

### Are earlier results affected?

The pilot, the tuning and the evolving-spot test all injected with the 0.8-pixel Gaussian and 15,000 e-/s, and judged 3x3 pixels.

| what was injected | true amplitude / label, median star (range) |
|---|---|
| earlier reports, 3x3 pixels | 1.00 (0.94-1.09) |
| pilot's 1-pixel version | 0.78 (0.59-0.93) |
| real PRF with 15,000 e-/s, any aperture (default for part of 2026-12-22) | 0.92 (0.91-0.96) |
| **real PRF with 16,300 e-/s, the default now** | **1.00 (0.99-1.05)** |

This covers 33 star-sectors of 8 quiet stars; the other quiet stars had no clean fit here. The pilot's 1-pixel signals labelled 2% were really about 1.6%, but it only quoted fractions kept for them, which don't change.

**If the true amplitudes had been 12% lower,** success at a given true amplitude would be 2-3 points higher at 0.5% and 1-2 points higher at 1% in the evolving-spot test (right panel; tuning and judging stars together). All options move
together, and the current version stays lowest. In the tuning, every option changes by at most 14 points between 0.5% and 1%, a factor of two in amplitude, so 12% would matter little there too. No conclusion changes.

**The cuts don't drive the answer.** Misfit limits from 0.5% to 5% give 1.082-1.087, and neighbour limits from 1% to 30% give 1.085-1.088. With no misfit limit it is 1.079. Fitting 7x7 pixels instead of 5x5 gives 1.077
instead of 1.083 (over star-sectors).

![One good and three failed stars](figures/examples.png)

The failed fits (270 of 1,165 star-sectors, 49 stars) are removed by the misfit limit. In the three shown, a bright star in the image is missing from our merged list (dark in the top row, absent
in the middle row). These are gaps in our list, not faint stars measured wrongly.

## What didn't work

- **The handbook itself.** I could not open the TESS Instrument Handbook (the PDF is too large for the reader). The official numbers come from NASA's HEASARC page (15,000 e-/s) and Fausnaugh et al. 2021, Sect. 3 (20.44 ± 0.05 mag,
  average of four cameras, from bright isolated stars), who cite the handbook. Neither states an aperture.
- **Finding the cause.** The catalogue's magnitudes, the zero point and the PRF's total light could each contribute, and this test can't separate them. The test stars use the same PRF, so they can't reveal an
  error in it. For injections the split doesn't matter much: what counts is the observed light of a star of a given catalogue magnitude.

## Open questions for Rae

1. ~~Raise the assumed brightness to 16,300 e-/s (Tmag 10) for new injections?~~ **Yes (Rae, 2026-12-22).** Done. The value is recorded with every injection. In this report, "assumed" always means the old 15,000, and the scripts say so
   explicitly. The pilot's own code keeps 15,000.
2. **More stars?** Not needed for this decision. Missing are camera 1, stars brighter than 7.6, and the same stars seen in the 200-second era. The 100 new quiet-star cutouts could fill part of this later.

## Reproduce
```bash
# from the repo root; needs data/p112, data/p102_cache, data/p107 in the main checkout and data/tess_prf linked. About 2 minutes.
A=~/micromamba/envs/ss_arm64/bin/python; R=reports/2026-12-22_p131-injected-brightness
mkdir -p runs/p131; $A $R/scripts/catalogue.py
$A $R/scripts/brightness.py 0 & $A $R/scripts/brightness.py 1 & wait
$A -c "import pandas as pd; pd.concat([pd.read_csv(f'runs/p131/part{k}.csv') for k in (0,1)]).round(5).to_csv('$R/data/stars.csv', index=False)"
$A $R/scripts/figures.py; $A $R/scripts/effect.py
```
