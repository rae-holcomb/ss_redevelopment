# Protocol: tuning `unpopular` for 7-30 d periods (P122)

Written on 2026-12-22 and committed **before any tuning result existed**. Code: `tools/lc_pilot/{fast_unpopular,tune_unpopular,pick_unpopular}.py`. Plan agreed with Rae through the
coordinating session; Rae added the 1-d signal.

**What was already known.** The pilot (P112) ran the two current settings on all 15 quiet stars with 15-d and 30-d signals at 2%. So the held-out stars are new for every other setting, period and
amplitude, but not for those. The `alias` rule below was suggested by that run.

1. **Stars.** 15 quiet stars, split at random (seed 122) within cadence era: 8 to tune, 7 to judge (`data/split.csv`).
2. **Signals.** Sinusoids added to the pixels before the correction: 1, 7, 10, 15, 20, 25, 30 d; semi-amplitude 0.5, 1, 2%; phases 0 and 0.25; plus no injection.
3. **Settings.** Two baselines, 3x3 pixels: 100 predictor pixels, regularisation 0.1, 100 blocks, without a polynomial or with 4 terms (regularisation 0.1). Stage 1 changes one knob at a time from each
   baseline: predictors 25-400, regularisation 0.001-100, blocks 5-200, polynomial terms 2-8, polynomial regularisation 0.001-10. Stage 2 takes the two best values of every knob
   (most correct minus bad minus false) and runs all combinations.
4. **Scoring.** Sector medians divided out, then our pipeline as it is. *Correct* = within the pipeline's usual tolerance of the injected period. *Bad* = any other period reported, half and double
   included. *False* = any period reported with nothing injected. Then: signal kept relative to the plain aperture (measured at 2%), 30-min noise, sector jumps.
5. **Limits.** Over 7-30 d, no more bad periods than the better of the two baselines, and no more false ones. At 1 d, not fewer correct, not more bad and not less signal kept (median, to 1 percentage point)
   than the baseline without the polynomial. Single settings: noise at most 1.1 times that baseline's.
6. **Combinations** of two or three versions, from the two baselines plus the five best other settings with and the five best without a polynomial. All answers are pooled first and one is chosen, by one of four
   rules: *strongest* (highest half-lag contrast), *vote* (most versions agree within 15%), *alias* (the longest, unless another version answers half of it), *strict* (only if all that answer agree).
   Bad and false periods are counted for the combination as a whole. Same limits as above.
7. **Choice.** Among those within the limits, the most correct; within 1% of the trials, the fewest bad, then the most signal kept at 10-30 d. One single setting, one pair, one triple. If nothing is within the
   limits I say so. The option with the most correct minus bad minus false is shown as well, labelled if it is outside the limits.
8. **Judging, once,** on the 7 held-out stars: the picks, the baselines, and the two baselines combined with the picked pair's rule. Differences get a 95% range from resampling stars. A larger combination is
   recommended only if its gain over the smaller one excludes zero there. Then the 10 cluster rotators (1.6-6.8 d) as they are.
9. **Outcome:** a shortlist to test on evolving-spot signals, not an adopted setting.

## Amendment, 2026-12-22, after the tuning results and before any held-out result

The 1-d amplitude limit in point 5 is badly worded. The current version without the polynomial keeps 103% of a 1-d signal, so "not less signal kept" refuses settings that keep 100-102%, which are
closer to the truth. The amended limit is "not further from 100%". The picks by the original wording stay, and are judged too (`picks.json`: `single`, `pair`, `triple`; amended: `*_amended`; ignoring the limits:
`*_net`). Nothing else changes. The best values of some knobs lie at the edge of the grid (200 blocks; with the polynomial 5 blocks, 8 terms). I did not extend the grid.
