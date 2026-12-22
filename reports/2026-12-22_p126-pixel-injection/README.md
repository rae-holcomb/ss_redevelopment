# Reusable signal injection into TESS pixels (P126)

**Date:** 2026-12-22 · **Author:** pixel-injection session · **Branch:** `claude/awesome-bohr-ba2494` · **Status:** draft

## Key Question/Problem

Corrections applied while making TESS light curves can erase or distort slow rotation signals. To see what survives, we add known signals to the pixels first, but the only code for that was
written for one pilot, handled sinusoids only, and spread the star's light with a rough stand-in. This work set out to make a tested tool we can reuse for any extraction pipeline. Rae then asked
whether the real TESS PRF (how TESS spreads a star's light over pixels) could be used instead of the stand-in.

## TL;DR

**We now have a tested module that puts any known signal into TESS pixels before a light curve is made, and it reproduces the pilot exactly.** For three stars, observed and with two
injected signals each, all 45 light curves from `unpopular` are bit-for-bit the same as the pilot's.

- **What it adds:** evolving-spot stars as well as sinusoids, one signal running on across sectors, several stars per cutout, a replaceable PRF, a FITS writer for pipelines that
  read files, and a record of what was injected saved inside each output. `unpopular` has an adapter; Robby's pipeline needs one.
- **The real TESS PRF now works in the injections, and it is clearly the best match to real stars**. In 43 star-sectors of uncrowded quiet
  stars, its typical misfit is 0.68% of the star's light per pixel, against 1.65% for the pilot's 0.8-pixel Gaussian. It wins in 42 of 43.
- **This hardly affects the pilot's conclusions.** On one star, the real PRF raised the injected signal by about 8% in a 1-pixel aperture and lowered it by 4-5% in 3x3. The fraction
  `unpopular` kept within sectors changed by less than 0.01 in every case.
- **The assumed brightness was 8% too low for the real PRF, and has been raised** to 16,300 e-/s at magnitude 10 (Rae, 2026-12-22; [brightness check](../2026-12-22_p131-injected-brightness/README.md)). This report's
  numbers used 15,000. Fractions kept are ratios, so they are not affected.
- **The pilot's between-sector fraction is unreliable.** On plain aperture sums, where nothing is removed, it is off by 9% typically and 90% at worst. I added a version that is off by
  0.7% and 4%. The pilot's report does not quote it.

**Decided (Rae, 2026-12-22):** the real PRF is now the default. To compare with the pilot, pass both `psf=GaussianPSF()` and `zero_point=15000`.

## Task and goals

Task P126 in `docs/TASKS_PROPOSED.md`. No goal in `benchmarks/goals.json` is involved, and the period-finding pipeline did not change, so there is no scorecard comparison. Limits: new files only, no
validation or holdout stars, and no change to the module's existing outputs when the PRF was added (checked against the version first merged into `main`). The default PRF changed afterwards, at Rae's request.

## What I did

1. Wrote `claude_files/pixel_injection.py` (injection, records, FITS, measurements), `tools/injection/unpopular_adapter.py` and `tools/injection/example_unpopular.py`. Usage is in
   [tools/injection/README.md](../../tools/injection/README.md).
2. Took the spots from existing code: `spot_sim.synthetic_spots`, which draws them with `synthetic.spot_signal`. Calling `synthetic.spot_signal` once per sector would give a different star each time,
   because it rescales over whatever times it is given.
3. Reran three pilot star-sectors through the new module: a quiet star, a crowded rotator and a 10-minute-cadence star.
4. Compared the Gaussian with 15 effective PSFs that TGLC had already fitted to our cutouts (P109 and P112 runs), and with real stars.
5. Downloaded the official TESS PRF models from MAST (Rae's OK, 2026-12-22) to `data/tess_prf/` in the main checkout, wrote a reader (`TessPRF`), and compared it with real stars.
6. Ran four sectors of TIC 308307384 through `unpopular` with all three PRFs.

Only pilot stars were used, no validation or holdout stars. The cutouts were only read.

## Results

### Example: a spotted star in a quiet star's pixels

![Example](figures/example.png)

Compare the grey and orange points in the bottom panel: `unpopular` removes the scattered light, but keeps only 48% of this 20-d signal within sectors (57% with the polynomial term).
The signal is distorted too: at the end of the first orbit (day 1884) the light curve turns up while the injected signal is at its minimum. The rms distortion is 0.94 times the signal. The blue line is not adjusted for each sector's
level, so small offsets there are expected. The top right panel shows exactly what was added to one pixel.

### Same light curves as the pilot

45 of 45 light curves are identical, so there is no difference to plot. The table is `data/pilot_match.csv`.

### How realistic is each PRF?

I fitted each model to the central 5x5 pixels of 43 median star images, with the brightness and a constant background free and the position fixed at the catalogue's.

![The Gaussian and the real PRF on one typical star](figures/prf_example.png)

Compare the top row: the real PRF is narrower than the Gaussian and not round. This star (TIC 255686276, sector 5) has 27% of its light in the central pixel; the real PRF predicts 27% and the Gaussian 21%. In the
bottom row, look inside the dashed box, the pixels used for the fit. The red outside it is light from other stars.

![Misfit for three stars](figures/prf_residuals.png)

Look along each row: what is left after subtracting the TESS PRF is nearly blank for the best star and small for the typical one. The bottom star is the PRF's worst case. A neighbour of similar
brightness two pixels away spoils every model there, so it says nothing about the PRF.

![PRFs against real stars](figures/prf_vs_stars.png)

The right panel shows the practical gain. The TESS PRF predicts the central pixel's share of the light with little scatter (16th to 84th percentile 0.92 to 1.00), because it follows the position on
the CCD. The Gaussian is 22% off in the median and scatters widely.

| model | misfit per pixel | central pixel / 3x3, observed over predicted | 3x3 flux, observed over predicted |
|---|---|---|---|
| **TESS PRF** | **0.68%** | 0.97 | 1.14 |
| TGLC, mean of 15 fields | 1.27% | 1.03 | 1.13 |
| Gaussian 0.65 | 1.53% | 1.01 | 0.97 |
| Gaussian 0.8 (pilot) | 1.65% | 1.22 | 1.06 |

The TGLC row uses one average for all fields. A TGLC fit to the star's own field would do better, but costs a TGLC run each time.

**The last column is about brightness, not shape, and it is too high.** It used the faintest pixels as background, which raises every value. With the local background fitted, the TESS PRF's 1.14 becomes
1.06 for these stars, and 1.09 for a larger sample ([brightness check](../2026-12-22_p131-injected-brightness/README.md)). The misfits in the second column had their own background fitted and are not affected.

**Is the PRF read correctly?** Our reader agrees with the independent `TESS_PRF` package to 0.1% of the star's light at 60 random places. Flipping or transposing the PRF makes the median misfit
1.13-1.25%. MAST's notes mention a 44-column offset between numbering systems, but the PRF files' own headers use the same columns as our cutouts (45-2092), so I apply none. The stars can't tell the
two apart (0.68% without, 0.66% with), because the PRF hardly changes over 44 columns.

![Average TGLC images and the Gaussian](figures/psf_images.png)

For reference, these are the Gaussian and four of the TGLC images (square-root brightness scale).

![TGLC images against real stars](figures/psf_vs_stars.png)

This is the earlier comparison without the TESS PRF. The TGLC images are right on average but scatter from star to star.

### Does it change what we conclude about a correction?

![Effect on the fraction kept](figures/psf_kept.png)

Left: with a realistic PRF, the 1-pixel signal is stronger than the pilot's (8% with the TESS PRF, 12% with TGLC) and the 3x3 signal slightly weaker (4-5% and 1%). Right: every point is on the line, because
the fraction kept is measured against the plain aperture, which has the same error. This is one crowded star. The between-sector fraction is less stable: at 30 d in one pixel it was 0.43
with the Gaussian and 0.60 with the TESS PRF. With four sectors, and sector levels that barely differ at this period, treat it as rough.

### The between-sector number

![Between sectors](figures/between.png)

Nothing is removed from these plain sums, so every point should lie on the dotted line. The pilot subtracts one sector median from another, and trends or steps inside a sector upset that. The new
number takes the median of the point-by-point difference. `transfer` still returns the pilot's number unchanged as `between`; the new one is `between_paired`, and `survival` uses it.

## What didn't work

- **Sector means instead of medians.** My first fix worked on plain sums, but failed a test in which each sector is divided by its median: it reported levels that had been erased.
- **Signals whose sectors all have the same average level** say nothing about levels between sectors. `survival` returns NaN there (as for the 20-d example) unless you lower its limit.

## Limits

- The added light stays put: spacecraft pointing jitter does not move it between pixels, and it brings no photon noise of its own. A real varying star does both.
- The TESS PRF is one fixed model from 2018 commissioning data, with the jitter of a 2-minute exposure. Changes within or between sectors are not followed. MAST quotes 1-5% for interpolating between places.
- The real-star test covers magnitudes 12.2-13.5 and cameras 2-4 only, because that is where the pilot's quiet stars are.
- By default the signal is taken at mid-exposure, as in the pilot. For periods below about 0.5 d, pass `exposure_days`.
- The adapter was tested on 10- and 30-minute data. 200-s cutouts were not run.

## Open questions for Rae

1. ~~Make the TESS PRF the default for new work?~~ **Yes (Rae, 2026-12-22).** Done in `with_injection`. A machine without the PRF files stops with an error rather than quietly using the Gaussian. `inject`, which takes
   bare arrays, now needs a PRF named, because arrays don't say which CCD they came from.
2. ~~Raise the assumed brightness?~~ **Yes, to 16,300 e-/s (Rae, 2026-12-22).** See P131.
3. **Move the pilot onto this module?** I recommend it once the `unpopular` tuning has finished. Its saved between-sector fractions should be recomputed then.

## Reproduce

```bash
A=~/micromamba/envs/ss_arm64/bin/python; L=~/micromamba/envs/ss_lcpipe/bin/python; R=reports/2026-12-22_p126-pixel-injection
C=/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p112/cutouts/198518002
$A -m pytest -q tests/test_pixel_injection.py
nice -n 15 $L -I tools/injection/example_unpopular.py $R/data/example $C/*.fits --ra 236.73569627904 --dec 61.5971652125049 --tmag 12.899 --period 20 --amp 0.015 --seed 1 --psf gaussian
for x in pilot psf pixels; do nice -n 15 $L -I $R/scripts/real_checks.py $x; done
nice -n 15 $A $R/scripts/psf_apertures.py
nice -n 15 $A $R/scripts/between_check.py
# TESS PRF files: tess_prf_camera_{1..4}.tgz from https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0001/ and start_s0004/, unpacked in data/tess_prf/<same folder name>/
nice -n 15 $A $R/scripts/star_images.py && nice -n 15 $A $R/scripts/prf_vs_stars.py
$A $R/scripts/prf_example.py $R/figures/prf_example.png
nice -n 15 $L $R/scripts/prf_package_check.py PATH_TO/PRF/prf.py      # source file of the TESS_PRF package
$A tools/run_notebook.py $R/notebook.ipynb --kernel ss_arm64
```

## Citations

Full entries are in `docs/BIBLIOGRAPHY.md`: `unpopular` (Hattori et al. 2022), TGLC (Han & Brandt 2023), `TESS_PRF` (Bell & Higgins 2022), astrocut/TESScut (Brasseur et al. 2019).
