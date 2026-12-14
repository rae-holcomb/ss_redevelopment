# P73: are the repeat wrong answers blended neighbours? A TESS pixel check

**Date:** 2026-12-14 · **Author:** coordinator session · **Branch:** main · **Status:** draft

## TL;DR
- **The 1.4 d hump (TIC 10001638867) is not a blended neighbour.** In sector 9 the SMARTS noise light curve oscillates at 1.38 d with a 6.7 ppt amplitude. The TESS pixels at that position recover none of it (expected 18.3 e/s, measured -0.1).
  - No star in a 16' field carries enough signal either: the largest matching pixel has 1.0 e/s.
  - So it most likely entered during the SMARTS noise light curve processing. I haven't shown how.
- **Two other repeat offenders are real sources on the sky at the target position:** 0.975 d (TIC 10001742265) and 1.409 d (TIC 10002408980). Their pixels recover 91-157% of the SMARTS amplitude, within about half a pixel (10") of the target. TESS cannot say which star inside that pixel it is.
- **0.95 d (TIC 10001514155): not recovered** in either sector.

## Question / goal
Rae, 2026-12-14: is the 1.37-1.41 d hump behind repeat wrong answers (P65) a blended neighbour? Task P73 in `docs/TASKS_PROPOSED.md`. I ran the other three repeat offenders too, since the two that work calibrate the method.

## What I did
- Took the noise stacks from the P65 report, which are SMARTS light curves with the injected spots averaged away.
- For each source, downloaded 15x15 px TESScut FFI cutouts for two sectors where the signal is strong, plus a 47x47 px one for the hump in sector 9. Neighbours come from Gaia DR3.
- Kept only the part of the stack near the period, and measured how much flux in each pixel moves with it. `expected` = SMARTS amplitude x target-aperture flux; `measured` = what the 3x3 px target aperture shows.
- T = 0 in SMARTS is BTJD 1325.36, from matching TIC 10001742265's stack to its pixels (sectors 11 and 12 agree independently).

## Results
| TIC | period | sector | expected (e/s) | measured (e/s) | correlation | offset |
|---|---|---|---|---|---|---|
| **10001638867** | **1.39 d** | 6 | 4.9 | **-1.7** | -0.11 | none found |
| | | 9 | 18.3 | **-0.1** | -0.06 | none found |
| 10002408980 | 1.41 d | 1 | 1.18 | 1.85 | 0.43 | 10" |
| | | 13 | 1.13 | 1.27 | 0.82 | 9" |
| 10001742265 | 0.975 d | 11 | 3.21 | 3.55 | 0.76 | 9" |
| | | 12 | 3.42 | 3.12 | 0.80 | 3" |
| 10001514155 | 0.95 d | 4 | 2.10 | -0.85 | -0.07 | none found |
| | | 11 | 1.78 | 0.16 | 0.31 | none found |

![hump](figures/fig_hump_and_ratio.png)
Left: the SMARTS light curve and the raw pixels at the same times. Right: the share of each signal the pixels account for (1 = all; blue = on-sky, red = the hump, grey = the 0.95 d source).

![maps](figures/fig_pixel_maps.png)
Right-hand map of each pair: a real source is a compact red blob, as in rows 2 and 3. Paired red/blue pixels on bright stars are pointing jitter.

**What this means for the ranker.** The repeat wrong answers have at least two causes. Some are real variable stars in or next to the target pixel, which real TESS targets will also have. At least one is in the SMARTS noise light curve but not in the sky, so a pixel-level check would reject it on real data.

**Limits.**
- Simple 3x3 aperture and background, not the aperture or detrending SMARTS used.
- Two sectors per source. TIC 10001638867 was tested only in 6 and 9, its strongest.
- It sits ~4' from the centre of 30 Doradus, where the background is bright and structured.
- The 0.95 d result is weaker evidence than the hump: the expected signal is 2 e/s, not 18, and sector 4's map is dominated by jitter and background.

## What didn't work
- Searching each pixel for its own strongest period near 1.4 d. It locked onto pointing jitter on bright stars; using the SMARTS light curve as the template fixed that.
- An FFI light curve of the same TIC (the original P73 plan) would show only whether the signal is on the sky, not where.

## Open questions for Rae
1. **Worth asking Zach?** How the noise light curves were detrended for TIC 10001638867 (sectors 6 and 9) would show whether a correction step can add a periodic signal. That would matter for other "quiet" sources.
2. The method is a working seed for the stand-alone source-check tool you described (P76).

## Reproduce
```bash
PY=/opt/anaconda3/envs/ss_openblas/bin/python; R=reports/2026-12-14_p73-pixel-check
$PY $R/pixel_check.py fetch <cutout-dir>     # ~100 MB from MAST; not committed
$PY $R/pixel_check.py analyse <cutout-dir>
$PY $R/pixel_check.py figures                # from data/ only
$PY tools/run_notebook.py $R/notebook.ipynb
```
