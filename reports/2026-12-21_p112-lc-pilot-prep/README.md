# Light-curve pilot, preparation: 40 stars, measurements and download size (P112)

**Date:** 2026-12-21 · **Author:** Claude session "P112 preparation" · **Branch:** `claude/p112-lc-pilot-prep-aeab4c` · **Status:** draft

## TL;DR
The pilot is ready to run once you approve the download: **42.6 GB** for 40 stars and 174 star-sectors. As you decided on 2026-12-21, `unpopular` runs on all 40 stars and
**TGLC only on the three most crowded rotators**. On the one star tested so far (P109), TGLC was noisier than `unpopular` with a 3x3 aperture in two of three sectors and took
70-210 times the CPU. For the pilot stars I have downloaded only small published light curves.

- **Loader.** `load_tess_star(keep_levels=True)` divides a star by one constant instead of one per sector. The default output is unchanged. **Only TESS-SPOC keeps
  usable levels:** the published QLP, TARS, TGLC and CDIPS files do not. On eight quiet stars, corrected SPOC levels still scatter by 0.6-3.0% between sectors,
  so smaller steps mean nothing.
- **Small jumps alone prove nothing.** On one long-period variable, SPOC's PDCSAP divided by sector medians has jumps of only 3.9%, but the slow variation is gone
  (correlation with ground-based photometry -0.42). SAP with levels kept has 2.6% jumps and follows the star (0.95).
- **`unpopular` may erase what we want to test.** With the settings TARS uses, it kept 0-51% of slow signals (60-120 d) injected into the pixels of one star.
  With its polynomial term switched on it kept 95-104%, but signals of 15-30 d came out anywhere from 6% to 202%. I suggest running the pilot both ways.
- **Limits of the list.** No rotator has 200-s data, because CDIPS stops at sector 55. Only one variable has SPOC in every sector. The variables are about
  0.25 mag brighter than the other groups.

**Deviations from the brief:** I ran `unpopular` on one public cutout already on disk (not a pilot star) to test the injection code. The rotators have a looser
limit on neighbours' light. CPU costs come from the timing task (P109), measured on one star.

**You decide:** the download, the two `unpopular` settings, the pass limits and the star list (below).

## Question / goal
P112 in `docs/TASKS_PROPOSED.md`: how good are light curves we make ourselves, above all across sectors? This is preparation only: loader option, star list,
measurement code and price. No benchmark goal is affected and no scorecard was run, because the pipeline's default input is unchanged.

## What I did
1. Added `keep_levels` to `claude_files/tess_lc.py`, with tests, and compared the old and new loader on 12 real star/product combinations.
2. Drew the stars from catalogues and MAST records (`tools/lc_pilot/candidates.py`, `select_stars.py`) into `datasets/proposed/p112_pilot_stars.csv`.
3. Wrote the measurement code (`tools/lc_pilot/measure.py`, `readers.py`) and tried it on published light curves of 12 pilot stars (36 MB).
4. Injected known slow signals into a cutout of P107's public benchmark star and ran the real `unpopular` on it (`inject_unpopular.py`).
5. Priced the download from P107's measured figures (`price.py`).

## Results

### 1. The stars
![Tmag of the 40 stars](figures/tmag_groups.png)

Look at the black ticks (medians). All stars are Tmag 12.07-13.47, more than 5 mag fainter than where the central pixels saturate (about 6.8; Sullivan et al. 2015,
Sec. 6.4.3). Medians are 12.45 (variables), 12.76 (quiet) and 12.66 (rotators); the 10-min variables are the worst match, because only eight variables passed the checks there.

![Sectors of each star](figures/sector_coverage.png)

Each bar is one star's window; a black line marks a camera or CCD change, and pale bars lack SPOC in at least one sector. All but one star change CCD at least once.

| group | how chosen | stars per era (30 min / 10 min / 200 s) | full SPOC coverage |
|---|---|---|---|
| long-period variables | ASAS-SN catalogue, type SR or M, period 60-300 d; must vary slowly in ASAS-SN g **during its own TESS window** | 5 / 5 / 5 | 1 |
| quiet stars | P102 pool (`quiet` or `systematic_common_mode`, the two classes that pass) | 5 / 5 / 5 | 8 |
| rotators | NGC 2516, ground-based period confirmed within 10% by TESS (Fritzewski et al. 2020; Bouma et al. 2021), 1.6-6.8 d | 5 / 5 / 0 | 0 |

- No star is in `tess_validation_v1` (a test checks this). Every criterion has its own column in the table.
- **Neighbours' light** within 42 arcsec is at most 30% of the star's own for variables and quiet stars. NGC 2516 is crowded and only six rotators passed that, so
  their limit is 65%; five of the ten are above 30%.

![Slowness of the variables](figures/lpv_slowness.png)

Every variable is right of and above the dashed limits. This check mattered: of the 96 catalogue variables checked, 44 failed the slowness limit, because
many semiregular stars also vary within a sector.

### 2. Which light curves keep the level between sectors?

| product | levels? | what the files show |
|---|---|---|
| TESS-SPOC SAP | yes, after a correction | the aperture changes each sector; the header's CROWDSAP and FLFRCSAP undo that (done by default) |
| TESS-SPOC PDCSAP | yes | but slow changes inside a sector are removed (Section 3) |
| QLP, TARS | no | every sector is stored with a median of 1. The brief expected different units; in fact the level is lost |
| TGLC, published | no | every sector is shifted to the catalogue magnitude. Undoing the shift gives -800 to +30 e-/s offsets on a 1,542 e-/s rotator |
| CDIPS, published | no | sector medians of two rotators range over 4-8%, from a separate reference for each sector |
| `unpopular`, our own | yes | the corrected pixels keep their own medians |
| TGLC, our own (>= 0.8) | to be tested | raw columns are kept, but they may carry the same offsets as the published files. The three-star test may tell |

The loader raises an error for QLP and TARS, and warns if you ask for uncorrected SAP levels.

![SPOC level scatter](figures/spoc_levels.png)

Follow one line down. The aperture correction cuts the level scatter of the eight quiet stars from 1.4-14.8% to 0.6-3.0%, the same as PDCSAP. The variable's 43% is real.

![Example light curves](figures/example_lightcurves.png)

Left: today's loader. Right: levels kept. The variable (top) becomes one smooth curve. The quiet star (middle) shows the calibration steps that remain, several per cent at
its first join: **keeping levels is not free**, which is why it is an option and not the default.

### 3. Measurements that cannot be fooled by erasing the signal
Each pipeline is measured on:
1. **Jumps** at sector and orbit breaks, from straight lines fitted to 3 d on each side.
2. **Point-to-point noise** on a common 30-min grid.
3. **Agreement with ASAS-SN** for the variables: correlation, slope, and how far whole sectors sit off the relation.
4. **Period recovery** for the rotators, with Lomb-Scargle and our pipeline.
5. **Fraction of an injected slow signal kept**, relative to plain aperture photometry of the same pixels.

A correction passes only if the jumps shrink **and** it keeps the signal. If the jumps shrink but the signal is lost, the code labels it `false_pass`.

![Small jumps, lost signal](figures/false_pass.png)

The middle panel would pass a jump-only test, yet the star's variation is missing. That is the case the ASAS-SN and injection checks catch.

![Fraction kept by unpopular](figures/injection_unpopular.png)

Points are two phases of a 2% sinusoid; 1 means fully kept, and the dashed line is the proposed limit of 0.8. Blue (TARS settings) is far below it almost everywhere.
Orange (polynomial term on) is near 1 for 60 d and longer, but unreliable at 15 d, and at 30 d in the 200-s sector.

![Example of one injected signal](figures/injection_example.png)

The same thing for a 30-d signal: grey is what went in, blue is what TARS settings leave, orange follows grey. Noise is no worse with the polynomial term
(0.56-0.69 against 0.59-0.80 ppt). **This is one star, one sector per cadence.** It shows the risk is real, not how large it is in general.

On the two example rotators, our pipeline recovered the published period from TARS for both, and from TGLC aperture and CDIPS for one. It gave no period for QLP on
either. These are checks that the code runs, not a ranking of the products (`data/examples_metrics.csv`).

### 4. Price
![Download size and time](figures/price.png)

| part of the plan | stars | star-sectors | cutouts | download | time, one stream |
|---|---|---|---|---|---|
| `unpopular` only | 37 | 162 | 50x50 | 36.7 GB | 39 min |
| TGLC and `unpopular` | 3 | 12 | 90x90 (the centre serves `unpopular`) | 5.9 GB | up to 7 min |
| **total** | 40 | 174 | | **42.6 GB** | up to 46 min |

The orange part of the top bar is all that TGLC adds. Volumes and 50x50 times use P107's measured per-sector figures; the 90x90 time is scaled by area and not measured.
Cutouts can be deleted once processed.

**The TGLC test.** The three rotators have the most light from neighbours in the list, and separating neighbours is what TGLC is designed for:

| star | sectors | Tmag | neighbours' light / own | published period |
|---|---|---|---|---|
| TIC 358466920 | 34-37 (10 min) | 12.64 | 0.62 | 3.21 d |
| TIC 372913433 | 34-37 (10 min) | 12.43 | 0.48 | 3.50 d |
| TIC 308307384 | 7-10 (30 min) | 12.16 | 0.47 | 3.03 d |

If TGLC does not clearly beat `unpopular` on them (noise, jumps, recovery of the published period), it is dropped. At the 50x50 rate the test costs about 1.9 CPU hours; 90x90
will cost more, by an amount nobody has measured. It will not test 200-s data, stars fainter than Tmag 12.6, or slow signals.

![CPU time](figures/price_cpu.png)

Compare blue with orange. This is the cost **if each tool ran on all 40 stars**, and is why TGLC does not.

| tool (50x50 cutout) | CPU s per star-sector, 30 min / 10 min / 200 s | all 40 stars, CPU | spread over 6 workers |
|---|---|---|---|
| `unpopular`, 1 pixel (TARS settings) | 0.03 / 0.10 / 0.29 | 0.3 min | seconds |
| `unpopular`, 3x3 pixels | 1.4 / 3.8 / 9.1 | 12 min | about 2 min |
| TGLC, rate when run alone | 97 / 310 / 852 | 16.9 h | |
| TGLC, rate with 6 workers | 225 / 735 / 1,946 | 39.1 h | 6.5 h |

- From P109 (`reports/2026-12-21_p109-lc-timings/`), one star. Each image cost TGLC about twice as much CPU with six workers running. Only the 30-min alone rate and the
  10-min and 200-s six-worker rates were measured; the other three TGLC numbers assume the same cost per image.
- TGLC models the whole field, so its cost is shared by every star in it. I counted one field per star.
- **Not timed:** TGLC at 90x90, and `unpopular` with its polynomial term.
- P109 also found that our 1-pixel `unpopular` run matches the published TARS light curve to 0.005 ppt on that star. TARS is therefore only a check in the pilot, and it
  probably loses slow signals as our runs with its settings did.

## What didn't work
- **Too few variables near the poles.** Most catalogue variables within 25 deg of the ecliptic poles have short runs of sectors. I searched within 18 deg and moved the
  Large Magellanic Cloud cut from 8 to 5 deg; the neighbour limit handles the crowding.
- **Undoing TGLC's shift** in published files. My first reader did it; real files showed the levels are not stellar, so it now refuses.
- **Silent empty answers.** The CfA VizieR mirror sometimes returns a valid table with no rows. These are now retried and never cached. The quiet-star vetting
  used the same mirror, and its cache holds 24 empty tables worth repeating (P120).
- **Services:** CDS VizieR was down, and ASAS-SN Sky Patrol V2 was retired on 2026-12-01 (I used V3).

## Open questions for Rae
1. **Download: may I (or the coordinator) stream 42.6 GB** from MAST for the plan above?
2. **Run `unpopular` both with and without its polynomial term?** Recommended. It adds CPU time but no download.
3. **Pass limits.** I propose that a correction must keep at least 80% of the injected signal and must not have larger jumps than plain aperture photometry. Both numbers
   are my suggestions, not measured requirements.
4. **Is the star list acceptable** with no 200-s rotators, five rotators with 31-62% of neighbours' light, and variables 0.2-0.3 mag brighter than the rest? Rotators at
   200 s would mean giving up the CDIPS comparison for them.

Not pursued: whether keeping levels helps our pipeline find periods longer than a sector (P121).

## Reproduce
```bash
P=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python; R=reports/2026-12-21_p112-lc-pilot-prep
$P -m pytest -q tests/test_tess_lc.py tests/test_lc_pilot.py
$P tools/lc_pilot/candidates.py && $P tools/lc_pilot/select_stars.py    # network; cached in data/p112/ of the main checkout
$P tools/lc_pilot/price.py $R/data/price.csv
$P tools/lc_pilot/fetch_published.py 349788901,167164869,141609745,230379450,202354345,358467394,372913044
$P tools/lc_pilot/fetch_published.py 299833327,220398903,441714591,198212686,232604291 --provenances TESS-SPOC
$P $R/scripts/example_data.py
# injections: tools/lc_pilot/inject_unpopular.py in the ss_lcpipe env (see its docstring), then:
$P $R/scripts/injection_table.py
$P tools/run_notebook.py $R/notebook.ipynb --kernel ss_arm64
```

## Citations
Details and read depth are in `docs/BIBLIOGRAPHY.md`: Bouma et al. 2019, 2021; Boyle et al. 2026 (TARS); Caldwell et al. 2020 (TESS-SPOC); Fritzewski et al. 2020;
Han & Brandt 2023 (TGLC); Hattori et al. 2022 (`unpopular`); Huang et al. 2020 (QLP); Jayasinghe et al. 2018, 2019, 2021; Kochanek et al. 2017; Shappee et al. 2014
(ASAS-SN); Ricker et al. 2015; Sullivan et al. 2015.
