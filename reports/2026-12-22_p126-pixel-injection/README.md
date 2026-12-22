# Reusable signal injection into TESS pixels (P126)

**Date:** 2026-12-22 · **Author:** pixel-injection session · **Branch:** `claude/awesome-bohr-ba2494` · **Status:** draft

## TL;DR

**We now have a tested module that puts any known signal into TESS pixels before a light curve is made, and it reproduces the pilot exactly.** For three stars, observed and with two
injected signals each, all 45 light curves from `unpopular` are bit-for-bit the same as the pilot's.

- **What it adds:** evolving-spot stars as well as sinusoids, one signal running on across sectors, several stars per cutout, a replaceable star image, a FITS writer for pipelines that
  read files, and a record of what was injected saved inside each output. `unpopular` has an adapter. For Robby's pipeline I only listed what an adapter needs.
- **The pilot's star image is too blurred in the middle.** In 43 star-sectors of uncrowded quiet stars, the central pixel's share of the 3x3 light is 22% higher than the 0.8-pixel Gaussian
  predicts (median). Star images that TGLC measured from our own cutouts match on average.
- **This hardly affects the pilot's 3x3 results.** On one star, a TGLC image changed the injected signal by about 12% in a 1-pixel aperture and 1% in 3x3. The fraction `unpopular` kept
  within sectors changed by less than 0.01 in every case.
- **The pilot's between-sector fraction is unreliable.** On plain aperture sums, where nothing is removed, it is off by 9% typically and 90% at worst. I added a version that is off by
  0.7% and 4%. The pilot's report does not quote this number, but its saved table contains it.

**You decide:** which star image to use by default. I recommend keeping 0.8 for 3x3 work and using a measured image, or a 0.65-pixel Gaussian, when 1-pixel amplitudes matter.

**Merging:** this branch contains the pilot's unmerged commits up to `ddc31e2`, so merge the pilot first.

## Question / goal

Task P126 in `docs/TASKS_PROPOSED.md`: turn the pilot's injection code (P112) into something reusable for the coming tests of `unpopular` and Robby's pipeline, and later for the training
set. No goal in `benchmarks/goals.json` is involved. No existing code changed, so there is no scorecard comparison.

## What I did

1. Wrote `claude_files/pixel_injection.py` (injection, records, FITS, measurements), `tools/injection/unpopular_adapter.py` and `tools/injection/example_unpopular.py`. Usage is in
   [tools/injection/README.md](../../tools/injection/README.md).
2. Took the spots from existing code: `spot_sim.synthetic_spots`, which draws them with `synthetic.spot_signal`. Calling `synthetic.spot_signal` once per sector would give a different star each time,
   because it rescales over whatever times it is given.
3. Reran three pilot star-sectors through the new module: a quiet star, a crowded rotator and a 10-minute-cadence star.
4. Compared the Gaussian with 15 star images that TGLC had already fitted (P109 and P112 runs), and with real stars.
5. Ran four sectors of TIC 308307384 through `unpopular` with both star images.

Only pilot stars were used, no validation or holdout stars. The cutouts were only read.

## Results

### Example: a spotted star in a quiet star's pixels

![Example](figures/example.png)

Compare the grey and orange points in the bottom panel: `unpopular` removes the scattered light, but keeps only 48% of this 20-d signal within sectors (57% with the polynomial term).
The signal is distorted too: at the end of the first orbit (day 1884) the light curve turns up while the injected signal is at its minimum. The rms distortion is 0.94 times the signal. The blue line is not adjusted for each sector's
level, so small offsets there are expected. The top right panel shows exactly what was added to one pixel.

### Same light curves as the pilot

45 of 45 light curves are identical, so there is no difference to plot. The table is `data/pilot_match.csv`.

### How realistic is the star image?

![Star images](figures/psf_images.png)

The TGLC images have a sharper core and wider, lopsided wings than the Gaussian (brightness shown on a square-root scale).

![Star images against real stars](figures/psf_vs_stars.png)

In the middle panel, the TGLC histogram is centred on 1 and the Gaussian one is not. The right panel shows the limit: the scatter from star to star is large (16th to 84th percentile 0.83 to 1.23
for TGLC), because I used one median of 15 images for all stars. A star image is really specific to its camera and position.

| star image | central pixel / 3x3, observed over predicted | 3x3 flux, observed over predicted |
|---|---|---|
| Gaussian 0.8 (default) | 1.22 | 1.06 |
| Gaussian 0.65 | 1.01 | 0.97 |
| TGLC, median of 15 | 1.00 | 1.11 |

The last column also contains any error in the assumed brightness of a magnitude-10 star (15,000 e-/s) and up to 5% neighbour light, so it can't rank the images.

**Which realistic image is practical?** TGLC's, because it is measured from the same pixels and `GridPSF.from_tglc` reads it. Its cost is a TGLC run for each field, which the pilot found
expensive. The official TESS response functions at MAST, used by the `TESS_PRF` package, would cover the whole sky, but need a download, so I did not try them.

### Does it change what we conclude about a correction?

![Effect on the fraction kept](figures/psf_kept.png)

Left: the 1-pixel points sit above the line, so the pilot injected too little there. Right: every point is on the line, because the fraction kept is measured against the plain aperture, which has
the same error. This is one crowded star. The between-sector fraction is less stable: at 30 d in one pixel it was 0.43 with one image and 0.63 with the other. With four sectors, and sector levels
that barely differ at this period, treat it as rough.

### The between-sector number

![Between sectors](figures/between.png)

Nothing is removed from these plain sums, so every point should lie on the dotted line. The pilot subtracts one sector median from another, and trends or steps inside a sector upset that. The new
number takes the median of the point-by-point difference. `transfer` still returns the pilot's number unchanged as `between`; the new one is `between_paired`, and `survival` uses it.

## What didn't work

- **Sector means instead of medians.** My first fix worked on plain sums, but failed a test in which each sector is divided by its median: it reported levels that had been erased.
- **Signals whose sectors all have the same average level** say nothing about levels between sectors. `survival` returns NaN there (as for the 20-d example) unless you lower its limit.

## Limits

- The added light stays put: spacecraft pointing jitter does not move it between pixels, and it brings no photon noise of its own. A real varying star does both.
- One star image is used for all stars in a cutout and all times in a sector.
- By default the signal is taken at mid-exposure, as in the pilot. For periods below about 0.5 d, pass `exposure_days`.
- The adapter was tested on 10- and 30-minute data. 200-s cutouts were not run.

## Open questions for Rae

1. **Default star image.** Keep the 0.8-pixel Gaussian (comparable with the pilot), or change it? I kept 0.8, as briefed. I recommend it for 3x3 only.
2. **Download the official TESS response functions?** Worth it only if 1-pixel amplitudes will matter, for example for a TARS-like training set. I have not checked the size.
3. **Move the pilot onto this module?** I recommend it once the `unpopular` tuning has finished. Its saved between-sector fractions should be recomputed then.

## Reproduce

```bash
A=~/micromamba/envs/ss_arm64/bin/python; L=~/micromamba/envs/ss_lcpipe/bin/python; R=reports/2026-12-22_p126-pixel-injection
C=/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p112/cutouts/198518002
$A -m pytest -q tests/test_pixel_injection.py
nice -n 15 $L -I tools/injection/example_unpopular.py $R/data/example $C/*.fits --ra 236.73569627904 --dec 61.5971652125049 --tmag 12.899 --period 20 --amp 0.015 --seed 1
for x in pilot psf pixels; do nice -n 15 $L -I $R/scripts/real_checks.py $x; done
nice -n 15 $A $R/scripts/psf_apertures.py
nice -n 15 $A $R/scripts/between_check.py
$A tools/run_notebook.py $R/notebook.ipynb --kernel ss_arm64
```

## Citations

Full entries are in `docs/BIBLIOGRAPHY.md`: `unpopular` (Hattori et al. 2022), TGLC (Han & Brandt 2023), `TESS_PRF` (Bell & Higgins 2022), astrocut/TESScut (Brasseur et al. 2019).
