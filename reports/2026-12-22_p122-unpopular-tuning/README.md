# Tuning `unpopular` for 7-30 d periods (P122)

**Date:** 2026-12-22 · **Author:** light-curve pilot session · **Branch:** `claude/p112-lc-pilot-prep-aeab4c` · **Status:** draft

## TL;DR

**One setting is not enough; two versions together work better.** On 7 held-out quiet stars with injected sinusoids of 7-30 d, the pair I recommend (A + B below) found the right period in 218 of
252 tries (87%). The current version without the polynomial found 194 (77%), and the best single setting (A) 203 (81%). The pair reported 4 wrong periods, and none on the 7 stars with nothing injected.

- **Fast rotators are safe in this test.** Every option found all 42 injected 1-d signals and kept 101-104% of their amplitude. The pair missed one of the 10 cluster rotators that the current version finds: TIC
  372913433, the star with about 12 times its own light in the aperture.
- **How to combine:** run both versions, then take the period with the stronger autocorrelation contrast. This chooses once from both answers.
- **Where it still fails:** 30 d (69% found) and 20 d (79%).
- **Close alternatives:** both current versions plus one more (224 of 252, no wrong periods, one false period, all 10 rotators), and A with a different partner (230 of 252, but one false period in tuning and one in
  judging). My rule asks a third version to prove its gain, and it just missed: 13 more correct than the matching pair, 95% range 0 to 28.
- **False periods are the main worry.** With nothing injected, 29 of the 32 false periods across all settings lie at 13-14.4 d, the TESS orbit. Most come from one star. With only 15 quiet stars, the false rate is
  barely measured.

**I changed one rule after seeing the tuning results** and before the held-out stars were scored; both versions of the rule are reported below.

**You decide:** which options go on to the evolving-spot test. I suggest these three. Nothing is adopted here: the signals were steady sinusoids and the sample is small.

## Question / goal

P122 in `docs/TASKS_PROPOSED.md`. The [pilot](../2026-12-21_p112-lc-pilot-results/README.md) showed that `unpopular` without its polynomial term loses periods near 30 d, and with it loses 15 d. Can one setting, or a
combination, cover 7-30 d without harming fast rotators? No goal in `benchmarks/goals.json` is involved and no pipeline code changed.

## What I did

The star split, limits, combination rules and choice rule were committed before any result (`9a2e341`); see [PROTOCOL.md](PROTOCOL.md). The picks were committed before the held-out stars were scored (`ecba190`).

1. Split the 15 quiet pilot stars into 8 for tuning and 7 for judging, within cadence era.
2. Injected 1, 7, 10, 15, 20, 25 and 30 d sinusoids into the pixels (0.5, 1, 2%; two phases), and ran our pipeline on every corrected light curve. *Bad* means any reported period that is not the injected one, including
   half and double. *False* means any period reported with nothing injected.
3. Tried 77 settings on the tuning stars, then combinations of two or three with four rules.
4. Judged the picks once on the 7 held-out stars, then ran the 10 cluster rotators.

**A faster solver made this cheap.** `unpopular`'s correction is linear in the target's flux, so one solve per pixel gives all 43 versions of a light curve. It matches stored package runs to 0.6 ppm without
injection and 71 ppm with a 20,000 ppm signal. The tuning took under 5 minutes, not the 1-2 hours expected.

| name | predictors | regularisation | blocks | polynomial |
|---|---|---|---|---|
| current, no polynomial | 100 | 0.1 | 100 | none |
| current, with polynomial | 100 | 0.1 | 100 | 4 terms, 0.1 |
| **A** | 100 | 1 | 200 | none |
| **B** | 25 | 1 | 5 | 5 terms, 10 |
| **C** | 100 | 1 | 100 | none |
| **D** | 100 | 1 | 5 | 8 terms, 0.1 |

## Results

### Held-out stars

![Found by period](figures/found_by_period.png)

Read down the 20-30 d columns: single settings fade there, and the combinations recover most of it. The top row shows that the current polynomial version is nearly blind from 7 to 20 d.

![Overall](figures/overall.png)

Combining the two current versions already helps, but it brings 10 bad periods. The tuned pair finds more with fewer.

| comparison (held-out) | more correct, of 252 | 95% range |
|---|---|---|
| A − current, no polynomial | 9 | 4 to 15 |
| A + B − A | 15 | 6 to 25 |
| triple − both current | 15 | 8 to 21 |
| triple − its matching pair (current, no polynomial + B) | 13 | 0 to 28 |
| A + D − A | 27 | 20 to 34 |
| A + D − triple | 6 | -6 to 21 |

The ranges come from resampling only seven stars, so treat them as rough.

### The rule I changed

I had written that a setting may not keep *less* of a 1-d signal than the current version. That version keeps 103%, a slight overshoot, so the rule refused settings that keep 100-102%, which are closer to the truth. I changed it to
"not further from 100%". Results on the held-out stars:

| | original rule | amended rule |
|---|---|---|
| single | 50 predictors, otherwise current: 193 correct, 1 bad, 0 false | A: 203, 2, 0 |
| pair | current, no polynomial + B: 211, 4, 0 | A + B: 218, 4, 0 |
| triple | both current + C, vote: 224, 0, 1 | A + C + current with polynomial, vote: 222, 1, 1 |

The conclusion is the same either way: a pair beats a single setting, and a third version adds little that is certain.

### Which knobs matter

![Knobs](figures/knobs.png)

A stronger regularisation (about 1) helps the version without a polynomial, as do more, shorter blocks. The version with the polynomial wants more terms. The polynomial's own regularisation does nothing on its own. The best values for
blocks and terms are at the edge of what I tried, so a slightly better setting may exist.

### Amplitudes

![Signal kept](figures/signal_kept.png)

Setting D keeps a median of 89-100% of the signal at every period from 1 to 30 d, and at least 80% in 89% of the 7-30 d cases. Alone it finds too few periods (138 of 252), but it could supply amplitudes once another version has given the period. That
is an idea, not something I tested. B overshoots at 10 d (122%).

### False periods

![False periods](figures/false_periods.png)

The cluster is at the 13.7-d TESS orbit. Settings with a polynomial give 30 of the 32 false periods. One tuning star (TIC 198212686) gives 21 of them, so this is a warning about flexible settings, not a rate. Any setting with a polynomial needs a
larger quiet-star check around 13-14 d before use.

### Failures

![Failures](figures/failures.png)

Top: with the current polynomial, a quiet star gets false trends that look like a 29-d period. Middle: B follows a 30-d signal well until the gap, then drifts, and the pipeline reports 26.6 d. Bottom: both versions distort the signal
near the sector ends and no period is found.

### Cluster rotators (1.6-6.8 d)

The current version without the polynomial, both current versions combined, and the triple find 10 of 10. A, A + B and A + D find 9: they give no period for TIC 372913433. No option reported a wrong period.

## What didn't work

- **The `alias` and `strict` rules.** Taking the shorter of two answers when one is half the other, or reporting only when versions agree, scored below simply taking the strongest answer.
- **More predictor pixels** (200, 400) and very weak or very strong regularisation were worse everywhere.
- **No setting with a polynomial works alone.** At 7 d the best of them found 65% of the tuning signals, and at 15 d 73%. The current version without a polynomial finds all of them at 7 d.

## Open questions for Rae

1. **Which options go on to the evolving-spot test?** I suggest A + B, the triple (both current + C), and A + D.
2. **Check false periods on more quiet stars?** I recommend this before any catalog use. Fifteen stars cannot show whether the rate is 2% or 15%. It needs new cutouts, so I would give you the download size first.
3. **Is losing TIC 372913433 acceptable?** It is one of the hard cases you chose to keep. If not, the triple is the safer choice.

**Limits of this test:** steady sinusoids of at least 0.5%, 4-5 consecutive sectors, Tmag 12.2-13.5. The pilot had already shown the two current settings at 15 and 30 d (2%) on the held-out stars, so those are not fully new. The picks were the best of more than 1,000
combinations on 8 stars; the held-out scores are the ones to trust.

## Reproduce

```bash
P=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python; T=tools/lc_pilot/tune_unpopular.py; K=tools/lc_pilot/pick_unpopular.py; R=reports/2026-12-22_p122-unpopular-tuning
$P -W ignore $T --check
$P $K split; $P $K stage1; nice -n 15 $P -W ignore $T --set tune --configs $R/data/stage1.json --out stage1
$P $K stage2; nice -n 15 $P -W ignore $T --set tune --configs $R/data/stage2.json --out stage2; $P $K select; $P $K judge_configs
nice -n 15 $P -W ignore $T --set judge --configs $R/data/judge.json --out judge; nice -n 15 $P -W ignore $T --set rotator --configs $R/data/judge.json --out rotator
$P $K judge; $P $R/scripts/compare.py; $P $R/scripts/examples.py; $P tools/run_notebook.py $R/notebook.ipynb --kernel ss_arm64
```

## Citations

`unpopular`: Hattori et al. 2022 (AJ 163, 284). Rotators: Fritzewski et al. 2020; Bouma et al. 2021. Entries in `docs/BIBLIOGRAPHY.md`.
