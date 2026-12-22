# Second look for eclipses on declined stars (P136): design, written before any result

Status 2026-12-22: an untuned prototype exists (`claude_files/eclipse_look.py`, off, called by nothing) and passes simulated-light-curve tests only. No real star has been run. Light curves of the new sample have not been downloaded.

## Where it sits
- New module `claude_files/eclipse_look.py`. It is called after `fit_rotation_period`, and only if that result has `success == False`. Off by default.
- It never touches the gates, the candidates or an existing answer. The worst it can do is turn a decline into a wrong period.
- Input: the pipeline's 30-min light curve and the declined result. Output: a period or nothing, plus measurements (depth, duration, number of
  eclipses, odd and even depth, S/N) that a later "EB-like" flag (T29) can reuse. The flag never changes a period.

## Steps
1. **Trial periods:** every fitted candidate, and its double and half, inside the searchable range. No new period search.
2. **Remove slow variation** with a running median much wider than the eclipse, so spots on an EB don't hide it.
3. **Fold and refine:** near each trial, find the period, phase and width at which a box-shaped dip is most significant.
4. **Tests, all required:**

| Test | Physical reason | What it keeps out |
|---|---|---|
| Depth against the scatter outside eclipse | an easy EB is visible eclipse by eclipse | noise |
| At least 3 separate eclipses, in at least 2 TESS orbits | a period needs repeats | single dips, single-sector artefacts |
| A dip is present in nearly every cycle that has data | eclipses don't skip | momentum dumps, scattered light, chance alignments |
| Same depth and width from cycle to cycle | orbital geometry is fixed | ramps, evolving spots |
| Eclipse is a small part of the cycle, flat outside | detached EBs only | spots, pulsators |
| Dips clearly stronger than the best upward box at the same period | eclipses only dim | flares, symmetric noise |
| Eclipses don't cluster at orbit or sector edges, or at the 13.7-d orbit phase | eclipse times ignore the spacecraft | gaps, ramps, scattered light |

5. **P or P/2:** compare odd and even eclipse depths. Different, or secondary not half-way: P. The same within errors: P/2 (proposed near-equal label).

Limits come from the meaning of each test where possible. At most two are tuned, on the tuning half only: the depth S/N and the cycle-to-cycle consistency.

## Limits fixed in advance
- **Dev sets:** total wrong answers must not rise in any of the four runs (`_v10`: 15, 20, 35 and 20 stars). One extra wrong star means "do not adopt".
- **Quiet stars:** at most 0.1% of the quiet stars checked may gain a period (2 of 2,700).
- **Quiet-star caveat:** those stars were screened with a box-dip search, so real eclipses, and some eclipse-like artefacts, are already gone. The test is therefore
  easier than a random field. Stars that this screen removed for dips will be looked at separately and reported, not counted in the limit.
- **Judging half:** run once, with everything frozen and committed first.

## Comparison asked for by Rae
On the same declined stars, accept candidates that fail only the four gates that reject EBs (`mean_height_snr`, `frac_positive_heights`, `half_lag_consistency`,
`frac_vertex_tol`), and count EBs gained against wrong answers added on the dev sets. Analysis only.

## Changes made while tuning (tuning half only, before any dev, quiet-star or judging run)
- Every accepted period is also tried at P/2 ... P/6. Two tuning stars had been given 3 and 5 times the right period.
- Periods are found on the fullest 400 d first, then refined on all data: speed only.
- Neither free limit changes any result on the tuning half over the grid tried, so both keep their starting values.
