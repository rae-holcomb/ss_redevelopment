# Light-curve pilot: how good are our own light curves? (P112)

**Date:** 2026-12-22 (run overnight from 2026-12-21) · **Author:** light-curve pilot session · **Branch:** `claude/p112-lc-pilot-prep-aeab4c` · **Status:** draft

## TL;DR

**We can make good light curves cheaply with `unpopular`, but no single setting works for all rotation periods.** I ran it on all 40 stars and injected 2% sinusoids into the pixels
first, to see what each setting removes.

- **Without the polynomial term** (3x3 pixels), our pipeline found the published period of all 10 cluster rotators (1.6-6.8 d) and an injected 15-d period in 26 of 30 tries. It found
  30 d in only 13 of 30, and erased about 86-92% of 60-120 d signals.
- **With the polynomial term**, 30-120 d signals survive (medians 97-99%) and 30 d was found in 27 of 30 tries. At 15 d it fails: 1 of 30, with 8 more at twice the true period.
- **Your pass limits** (keep at least 80%, jumps no larger than plain aperture photometry): with the polynomial, 32-33 of 40 stars pass at 30-120 d and none at 15 d. Without it, no star
  passes at any injected period, because it keeps only about 40% even at 15 d. That is still enough to find the period, but the amplitude would be wrong.
- **TGLC did not clearly beat `unpopular`** on the three crowded rotators. It was noisier on all three, found the period on two (`unpopular` 3x3: all three) and took about 290 times the CPU.
  It did keep more of the slow signal. By the rule we agreed, I recommend no more TGLC runs.
- **Cost:** 40.7 GB downloaded, 1.3 CPU hours for all `unpopular` runs, 5.9 for TGLC.

**One flaw in my star list:** three rotators have 5-12 times their own light in the aperture, from bright stars just outside the radius I checked. One was a TGLC star, so the TGLC test
had only two ordinary crowded stars.

**You decide:** whether to stop TGLC, whether to make both `unpopular` versions for every star, and whether I may tune a setting for 10-30 d (no new download).

**Not tested:** periods between 7 and 15 d, and signals weaker than 2%.

## Question / goal

Task P112 in `docs/TASKS_PROPOSED.md`: how good are light curves we make ourselves, above all across sectors, and what do they cost? The preparation, star choice and definitions are in
[the preparation report](../2026-12-21_p112-lc-pilot-prep/README.md). No goal in `benchmarks/goals.json` is involved and no pipeline code changed.

## What I did

1. Downloaded 174 TESScut cutouts (50x50 pixels; 90x90 for the three TGLC stars).
2. Ran `unpopular` on every star-sector three ways: 1 pixel (the TARS settings), 3x3 pixels, and 3x3 with the polynomial term. Each was run once as observed and eight times with an injected
   sinusoid (15, 30, 60, 120 d; two phases; 2% amplitude).
3. Ran TGLC on the three rotators with the most neighbour light in the star list, once as observed and once with a 30-d signal.
4. Measured these and the published light curves (TESS-SPOC, QLP, TARS, TGLC, CDIPS) the same way, with sector medians divided out and, where levels exist, kept.
5. **Added to the plan:** a search for the injected 15-d and 30-d periods on the 15 quiet stars, because the fraction kept does not say whether a period can still be found.

"Plain aperture" is the sum of the same 3x3 pixels after background subtraction, with no other correction.

## Results

### Each setting loses a different range of periods

![Signal kept](figures/signal_kept.png)

Look at the left end of the right panel: the polynomial term protects everything from 30 d up, but at 15 d it does no better than the other settings.

![Injected periods found](figures/injected_recovery.png)

The two lower bars swap places between 15 d and 30 d. With nothing injected, the same search returned no period for all 15 stars without the polynomial, and for 14 of 15 with it.

![Examples with a 15-day signal](figures/injected_examples.png)

Bottom left: with the polynomial, a 15-d signal turns into a false trend in one sector, and the pipeline reports 29.4 d. The typical distortion at 15 d is 1.2 times the size of the signal
itself. The star's own light curve is subtracted before measuring this, so the correction makes the trend, not the star. The right column is a star where no setting works.

### Jumps and noise

![Jumps](figures/jumps.png)

Points below the line improved. With the polynomial, the seven stars that miss the jump limit at 60-120 d are six long-period variables and one rotator (TIC 410451892). The variables really do change
between sectors once medians are divided out, so their "jumps" are partly real.

| quiet stars, median | noise at 30 min [ppt] | sector jump [%] |
|---|---|---|
| plain 3x3 aperture | 1.13 | 3.99 |
| `unpopular` 3x3 | 1.12 | 0.08 |
| `unpopular` 3x3 + polynomial | 1.10 | 0.25 |
| `unpopular` 1 pixel | 1.74 | 0.10 |
| TARS (7 stars) | 1.74 | 0.11 |
| QLP | 1.71 | 0.66 |
| TESS-SPOC PDCSAP (10 stars) | 1.08 | 0.09 |

A 3x3 aperture is clearly quieter than the single pixel TARS uses, at no real extra cost. TARS and SPOC cover only some of the stars, so compare those rows loosely.

### Known rotators

![Rotators](figures/rotators.png)

TARS and `unpopular` without the polynomial find all ten periods. The polynomial version misses two, both among the three heavily contaminated stars. All ten periods are 1.6-6.8 d, and the
stars were chosen because CDIPS light curves had already confirmed them, so this is an easy test.

### TGLC

![TGLC](figures/tglc.png)

TGLC is noisier than both `unpopular` settings on every star. Its advantage is on the right: it separates the star from its neighbours, so a signal keeps close to its true amplitude. The PSF version
does that even beside the very bright star, but with noise of 4.7 ppt, where neither TGLC version found the 3.5-d period. That matters for amplitudes in crowded fields, less for periods.
The coordinating session suggested waiting to compare Robby's pipeline on the same stars before spending more on TGLC, and I agree.

### Variations longer than a sector

![Long-period variables](figures/lpv_ground.png)

The slow variation follows ASAS-SN only when levels between sectors are kept (top rows; median correlation 0.91 with the polynomial and for the plain aperture). `unpopular` adds nothing there: it cannot
remove steps caused by the star landing on different pixels. On quiet stars those steps scatter by about 5%, against 1.8% for TESS-SPOC. So these light curves do not support periods well beyond a sector
for ordinary rotators. One variable, TIC 377294784, runs opposite to ASAS-SN in both versions; I have not found out why.

### Light from other stars

![Contamination](figures/contamination.png)

The three labelled stars are the problem. The star list counted neighbours within 42 arcsec, but a very bright star just outside spills into the aperture. For TIC 372913433 it is about three pixels away.
Quiet stars and variables all stay below 1.5 times the expected light, so the injection results on quiet stars are not affected.

### Cost

| | measured |
|---|---|
| download | 40.7 GB, 174 cutouts (42.6 GB estimated) |
| `unpopular`, all three settings | 3.1 CPU s per star-sector |
| TGLC, 90x90, one field | 880 CPU s per star-sector |

TGLC fits a whole field, so its cost per star falls when many targets share a field. Here each field held one target.

## What didn't work

- **Sector 30 of TIC 220398903** falls on two detectors, so TESScut returned two cutouts and my download script refused them. This held the overnight run up until the morning. The script now keeps the cutout
  with real pixels around the star.
- **Keeping sector levels when searching for periods.** With levels kept, the steps between sectors hide the injected signal: the pipeline found 15 d in at most 1 of 30 tries for any setting.
- **TGLC with and without an injected signal** flagged up to three cadences per sector differently, so I compared the cadences both kept.

## Open questions for Rae

**Rae's decisions, 2026-12-22 (passed on by the coordinating session):** (1) TGLC is paused until Robby's pipeline can be compared on the same stars. (2) Making both versions for every star waits. (3) Tune for
7-30 d, with a 1-d signal added to protect fast rotators: done, see [the tuning report](../2026-12-22_p122-unpopular-tuning/README.md). (4) Keep the cutouts. (5) Keep the three contaminated rotators as hard cases. The questions
as asked:

1. **Stop TGLC?** I recommend yes, at least until Robby's pipeline can be compared on the same stars. Nothing more is running.
2. **Make both `unpopular` versions for each star?** I recommend yes, with 3x3 pixels: the version without the polynomial for short periods and the one with it for about 30 d and longer. They cost seconds. How the
   pipeline should combine two answers still has to be designed.
3. **Tune a setting for 10-30 d?** I recommend this next (proposed as P122). It is where many slower rotators fall and where neither version is reliable for both period and amplitude. It should also test
   7-15 d and weaker signals.
4. **Keep the cutouts?** They take about 41 GB in `data/p112/cutouts` on the laptop. The tuning would reuse them, so I would keep them until it is done.
5. **Contaminated rotators:** replace the three, or keep them as hard cases? I kept them. Future star lists should also check for bright stars beyond 42 arcsec (P123).

## Reproduce

```bash
P=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python; L=/Users/raeholcomb/micromamba/envs/ss_lcpipe/bin/python; R=reports/2026-12-21_p112-lc-pilot-results
$P tools/lc_pilot/fetch_cutouts.py                       # 40.7 GB, resumable
nice -n 15 $L tools/lc_pilot/run_unpopular.py --n-workers 6
nice -n 15 $L tools/lc_pilot/run_tglc.py --n-workers 4
nice -n 15 $P tools/lc_pilot/evaluate.py $R/data
nice -n 15 $P tools/lc_pilot/recover_injected.py $R/data
$P $R/scripts/tables.py
$P tools/run_notebook.py $R/notebook.ipynb --kernel ss_arm64
```

## Citations

Full entries are in `docs/BIBLIOGRAPHY.md`: `unpopular` (Hattori et al. 2022), TGLC (Han & Brandt 2023), CDIPS (Bouma et al. 2019, 2021), rotators (Fritzewski et al. 2020), TARS, QLP, TESS-SPOC,
TESScut and ASAS-SN, as listed there under P112.
