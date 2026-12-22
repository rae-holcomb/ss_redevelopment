# Injecting known signals into TESS pixels

Put a known signal into a star's pixels, extract the light curve with and without it, and measure what is left. The pixels, record and measurements are in
`claude_files/pixel_injection.py`. Each extraction pipeline has a thin adapter here.

## Example

```bash
nice -n 15 ~/micromamba/envs/ss_lcpipe/bin/python -I tools/injection/example_unpopular.py OUTDIR CUTOUTS/*.fits --ra 236.7357 --dec 61.5972 --tmag 12.899 --period 20 --amp 0.015
```

Or in your own script, after setting the thread variables as `example_unpopular.py` does:

```python
from unpopular_adapter import P, Unpopular           # P is pixel_injection

signal = P.EvolvingSpots(period=20, amplitude=0.015, seed=1, t_start=1869, duration=115)   # window covers every sector
# or P.Sinusoid(30, 0.02, phase=0.25), P.Tabulated(time, flux, "my model"), or any function of BTJD
pipe, before, after = Unpopular(), [], []
for path in cutouts:                                 # the same signal object each time: it runs on across the gaps
    cut = P.read_cutout(path, crop=50)
    row, col = cut.pixel_of(ra, dec)
    injected = P.with_injection(cut, [P.Star(signal, row, col, tmag)])     # several stars: list them all here
    before.append(pipe.extract(cut, row, col))
    after.append(pipe.extract(injected, row, col))
    after[-1].save(outdir / f"s{cut.sector:04d}.npz")                      # the injection record is saved inside

name, plain = "cpm3", (P.sectors_of(after, "raw3"), P.sectors_of(before, "raw3"))
P.survival(P.sectors_of(after, name), P.sectors_of(before, name), signal, plain)   # kept_within, kept_between, shape_residual, ...
```

`P.LightCurves.load(path).record` gives back what was injected, and `P.signal_from_record(record["stars"][0]["signal"])` rebuilds the signal (sinusoids and spots; a table or
bare function is stored only by name or hash).

**PRF (how the star's light is spread over pixels).** `with_injection` uses the official TESS PRF for the cutout's sector, camera and CCD (default since 2026-12-22, Rae). It reads MAST's files
from `data/tess_prf/` (184 MB, gitignored, in the main checkout) or `$TESS_PRF_ROOT`, and stops with an error if they are missing. In a worktree, link them first:

```bash
ln -s /Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/tess_prf data/tess_prf
```

On another machine, download `tess_prf_camera_1.tgz` to `_4.tgz` from `start_s0001/` and `start_s0004/` at https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/ and unpack them in
`data/tess_prf/start_s0001/` and `start_s0004/`.

**Brightness.** A magnitude-10 star is taken to give 16,300 e-/s (default since 2026-12-22, Rae; measured on 176 stars, good to about 3% per star, `reports/2026-12-22_p131-injected-brightness/`).
Every injection records the value used.

**To compare with the P112 pilot, pass both `psf=P.GaussianPSF()` and `zero_point=P.PILOT_TMAG10_E_PER_S`** (15,000; `--psf gaussian` in the example script does both). Its blurrier PRF and lower brightness cancel in 3x3
pixels, so changing only one gives wrong amplitudes. Other choices: `P.GridPSF.from_tglc(epsf_file)`, or any function `(shape, row, col) -> image`.
`P.inject`, which works on bare arrays, has no default: it can't know the CCD. The comparison of PRFs is in `reports/2026-12-22_p126-pixel-injection/`.

**Pipelines that read files.** `P.write_injected_fits(original, out_dir, injected)` writes a TESScut file with the same name and layout and only FLUX changed, plus the record in a last extension.
Read the cutout without `crop` for this. FLUX_BKG and RAW_CNTS stay as observed.

## Adding a pipeline (Robby's, for example)

Write a class with one method, `extract(cutout, row, col) -> LightCurves` (`pixel_injection.Extractor`):

1. It uses the pixels it is given and never fetches or caches its own by star or sector.
2. It chooses apertures, reference pixels and flags without being told whether a signal was injected.
3. It returns absolute flux. If the pipeline normalises each sector, say so in `settings`; levels between sectors can't be judged then.
4. It copies `cutout.record` to its output.

Nothing is written for Robby's pipeline yet, because we have no documentation. To write its adapter we need to know:

- Does it read TESScut files, full-frame images, or arrays? What cutout size and which HDUs or columns?
- Does it subtract the background itself, or use FLUX_BKG?
- Does it build anything from many stars or many sectors (reference stars, trend vectors, a PSF)? Then the injected star must be in there as it would be in real use.
- Does it query catalogues or MAST while running, and does it cache results by TIC or sector? A cache would hand back the light curve without the signal.
- What does it return: which apertures, absolute or normalised flux, and which cadences does it drop?
