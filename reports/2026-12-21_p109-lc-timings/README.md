# `unpopular` and TGLC timed on three cutouts, and compared with published light curves

Status: draft. Task P109 (2026-12-21).

## TL;DR
On one star (Tmag 11.6, P = 10.06 d) in three sectors, `unpopular` costs 0.03-9 s of CPU per star-sector and TGLC 97 s to about 30 min per 50x50 field.
TGLC's cost is almost all in modelling the field, so it is shared: 18 stars took 100 s against 97 s for one (S24).

**Our one-pixel `unpopular` run reproduces the published TARS light curves**, to within 0.005 ppt at every cadence in all three sectors. So we can make
TARS-like light curves for stars TARS does not cover, and inject signals before the correction. A 3x3 aperture cuts the point-to-point noise by 30-43%
and keeps a similar shape.

TGLC keeps slow trends and jumps at orbit gaps (over 20 ppt in S57) that `unpopular` removes. One star cannot say which is closer to the truth: that is the
pilot's job (P112).

## What I did
- Cutouts: the three 50x50 TESScut files from P107 (S24 30 min, S40 10 min, S57 200 s). No image downloads; TGLC queried Gaia and the TIC.
- `unpopular` @ `5653498`: (a) 1 pixel, 100 predictors, regularisation 0.1, 100 segments, background from the 300 faintest pixels (the TARS settings);
  (b) the same with a 3x3 aperture and 256 predictors.
- `tglc` 0.8.1 on 50x50 (its default is 90x90), non-detrended `aperture_flux` and `psf_flux`.
- Threads pinned to 1. S24 TGLC ran alone; S40 and S57 fits ran together on 6 workers and are summed CPU.

## Results
### Light curves
![light curves](figures/light_curves.png)

Compare row 1 with row 5 (they coincide), and look at the orbit gap in the TGLC aperture row of S57. Numbers: `data/lc_quality.csv`.

### Cost
![cost](figures/cost.png)

`data/timings.csv`. TGLC took 79 ms per image alone and 180-187 ms with 6 workers, so parallel running roughly doubled the CPU cost here (cause not
measured). The dotted line is the lower estimate. Catalogue queries added 25-72 s per TGLC run. Peak memory: 1.7 GB (`unpopular`), 1.3 GB (TGLC), S57.

## What didn't work
- **First timings were wrong and are discarded.** `ss_lcpipe`'s OpenBLAS is an OpenMP build that ignores `OPENBLAS_NUM_THREADS`, so runs used up to 18 threads.
  Use `determinism.pin_blas_threads()`, then drop `claude_files` from the path (our `coverage.py` shadows the package numba imports).

## Limits
One star, three non-consecutive sectors: nothing here tests sector joins. TGLC at 90x90 is not timed.

## Reproduce
```bash
nice -n 15 ~/micromamba/envs/ss_lcpipe/bin/python reports/2026-12-21_p109-lc-timings/scripts/bench_unpopular.py data/p107/cutouts/s24/<file>.fits data/p109
nice -n 15 ~/micromamba/envs/ss_lcpipe/bin/python reports/2026-12-21_p109-lc-timings/scripts/bench_tglc.py data/p107/cutouts/s24/<file>.fits data/p109 1
nice -n 15 ~/micromamba/envs/ss_arm64/bin/python reports/2026-12-21_p109-lc-timings/scripts/analyse.py
```

## Citations
Hattori et al. 2022 (`unpopular`); Han & Brandt 2023 (TGLC); Boyle et al. 2026 (TARS). All in `docs/BIBLIOGRAPHY.md`.
