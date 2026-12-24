# Neighbour check built on our own analysis: design and test plan (P180, first round)

Fixed on 2026-12-23, before any new measurement. Changes after seeing results go at the end, dated, as amendments.

**Not blind.** The stars, their causes, and two numbers (light shift above 7.8 arcsec, background share above 0.5) come from P164 and P174 and were known when this was written.
The dev/judge split only protects the *new* limits and the *new* geometry test from being tuned on the stars that judge them.

## 1. The question
A period has been found in a star's light curve. Is the signal that star's own, or light of a neighbour? The check never changes a period. It adds a remark.

**Rules (Rae):** nothing here reads a list of variable stars; the pipeline runs without it; distances follow from the instrument and the signal; it flags, it does not withhold.

## 2. Three separable parts
| Part | Needs | Function | Output |
|---|---|---|---|
| **A. Cheap flags** | the star's light-curve files | `cheap_flags(sectors, period, source)` | light shift (pixels, error), background share (error), one of: `off the star` / `background light` / `no sign` / `not checked` |
| **B. One-star helper** | A, plus positions and brightnesses of stars nearby (Gaia, TIC, or the user's own table) | `could_produce(sectors, period, stars, source, mission)` and `verdict(...)` | per nearby star: change it would need, how well its place explains what is seen; one outcome for the star |
| **C. Comparison of stars after a full run** | light curves of the star and of its neighbours | `compare_stars(target, neighbours, period)` | strength in flux at P, P/2 and 2P in each, sign and phase, likely source |

B can take its list from a catalogue, from the user, or later from sources found in pixels. C can use light curves of a full run or ones the user supplies. Neither is called by the pipeline.

### Outcomes (B and C)
| Outcome | Meaning |
|---|---|
| `not checked` | a column, a setting or enough data is missing. The reason is given. |
| `another star's light` | the light is measured off the star, and one or more listed stars fit. They are named, best first. |
| `another star's light, no source found` | off the star, but no listed star fits, or no list was given |
| `undecided` | not measurably off the star, but a listed star could produce the signal |
| `no listed star is bright enough` | the catalogue reaches faint enough, and nobody in it could produce the signal. Says nothing about stars closer than the catalogue resolves, or beyond the reach of the light-spread model |

There is no outcome called "clean". `not checked` and `no source found` stay separate from everything else in every table.

## 3. Which neighbours matter: a calculation, not a radius
For star *j* with brightness F_j (relative to the target), light spread R_j (share of its light in each pixel), aperture A of n pixels, and background pixels B:

- light it puts in the aperture: `a_j = sum over A of R_j`
- light it puts in the background estimate, scaled to the aperture: `b_j = n * mean over B of R_j`
- light that ends up in the light curve: `g_j = a_j - b_j`. **Negative means upside down.**
- change it needs to make the observed wave w (relative to all the light in the aperture, L): `need_j = w * L / (F_j * |g_j|)`, with `L = sum of F_k * g_k` over all listed stars.

A star *could* produce the signal if `need_j <= 1.5`. A star cannot lose more than all its light; the factor 1.5 allows for errors in the light-spread model and in turning Gaia into TESS brightness (P174 had one real case at 1.06).
It is fixed here, not tuned. The catalogue must therefore reach `w * L / 1.5` in brightness; how deep it reaches is part of the output.

**Where it should show up.** Per unit of change seen in SAP, star *j* also predicts, in every sector:
- the change in the subtracted background (`SAP_BKG`): `b_j / g_j`
- the movement of the centre of light (`MOM_CENTR1/2`): `sum over A of (x - C) * (R_j - b_j / n) / g_j`, C being the centre of light, x in pixels.

This is better than comparing the shift with the neighbour's position, because only the part of its light inside the aperture moves the centre. All three numbers depend only on geometry, and the aperture changes from sector to sector,
so several sectors tell neighbours apart. `misfit_j` = sum over sectors of ((seen - predicted) / error)^2. The error includes the light-spread model: 0.1 pixel in place, and 0.05 + 10% in the background term (fixed now, checked on right dev answers).
If even the best star misfits by more than 1 per number, all misfits are divided by that value.

- **Off-star score** `D = misfit(target) - min over able neighbours of misfit`. Large: a neighbour explains the data better than the star does.
- **Named sources:** all able neighbours within 9 of the best misfit (about 3 sigma for one parameter), best first, ties broken by the smaller needed change.

Known limits: the official TESS PRF covers 13 x 13 pixels, so light more than 6 pixels from a star is not modelled (stated in the output); SPOC takes a trimmed mean of dim background pixels, here a plain mean; saturated stars bleed.

## 4. The signal
P164's measurement (`sp_measure.py`): SAP, 30-min bins, quality 0, slow variation removed, wave with two harmonics at P, errors from fits at other nearby periods. Two changes so that it works above 1 d:
- slow variation is removed on time scales longer than `max(2 d, 2P)`; a sector needs at least 2 cycles, otherwise it is not used (none left: `not checked`);
- the errors come from frequencies 1.2 to 4.2 resolution elements (1/sector length) away, so that they are not the signal itself.
The light shift is given in pixels.

**Part C** measures the complex strength at P, P/2 and 2P in **electrons per second**, not relative flux. The source is the star with the largest change in flux, because its own aperture catches most of its light. Per shared sector it also gives the phase difference:
near 0 for direct light, near half a cycle for light through the background. Reported periods are not used, because the pipeline may decline the source (most are eclipsing binaries).
Result: `source is a neighbour` if a neighbour's change exceeds the target's by 1.5 times and the phases agree or are opposite within 0.1 cycle; `the target itself` if the target's exceeds all by 1.5; otherwise `undecided`. No neighbour with a light curve: `not checked`.

## 5. Settings (`claude_files/neighbour_settings.py`), read by this check only
- **Mission:** pixel size (arcsec), light spread (a model name or a width), with a source and `provisional`.
- **Light-curve source:** column names for time, flux, background, centre of light and pointing; aperture kind; how to find the background pixels; whether the background column is already scaled to the aperture.
- Filled in: TESS with TESS-SPOC (tested here); TESS with QLP (columns known, aperture rings read from the file; background scaling not documented well enough, so left empty); Roman (pixel size and PSF width only, provisional).
- **A missing entry gives `not checked`.** No entry falls back on TESS.

## 6. Stars
| Group | Development | Judging |
|---|---|---|
| Neighbour cases below 1 d (P164; 19) | 10 | 9 |
| Matched second signals (P174; 20) | 9 are the same star and signal as in the line above, 1 more | **10 Kepler stars of P140,** counted once like the judging half, listed apart ("second-signal check") |
| Right periods below 1 d (28) | 15 | 13 |
| Right periods of 1 d and longer | 99 | 102 |
| Wrong periods of 1 d and longer, and half or double ones | 5 | 10 |
| Main signals of the 20 second-signal stars, as a control on the same apertures | those in dev | the 10 above |
| Other wrong periods below 1 d (3 cluster stars, 2 unknown) | - | 5, listed one by one, not counted as catches or false alarms |

So there are 30 separate neighbour cases: 11 for setting limits, 19 for counting.
Not used: validation set, holdouts, fake or injected signals. Tests of the code use small made-up arrays.

**Answer key** (never read by the check, opened only after the outcomes are saved): the matches of P164 and P174. For wrong periods of 1 d and longer, for which no key exists: the same Gaia, VSX, ZTF and Kepler lookups, same tolerance (0.2%), after both halves are scored, with the chance rate.

**Catalogue input:** Gaia DR3 position, G and colour only, down to the brightness the signal needs (at most G = 20.5), within 4 arcmin; turned into TESS magnitude with Stassun et al. 2019. The query does not ask for any variability column.

## 7. Limits and counts
Three limits, each set on dev only, by P164's rule: the middle (in log) of the gap if wrong and right separate, otherwise the value that catches the most with at most one right answer caught. "Right" here means all right dev answers, short and long.
1. light shift, in **pixels** (and at least 3 sigma);
2. background share, a pure ratio (and at least 3 sigma);
3. off-star score D.
Limits 1 and 2 are applied together as "cheap flags"; limit 3 is the geometry test. The limits are committed before the judging half is measured. Then one count.

**Reported, dev and judging apart, with 95% ranges:** caught and missed neighbour cases; right answers flagged; share `not checked`; how often the named source is the true one (first place, any place); number of able neighbours per star; how often `undecided` for right answers;
all of it by the neighbour's distance and brightness. For Part C: for how many cases it is possible at all, then the results.

**Without a catalogue:** cheap flags only, so sources are never named. Counted separately.

**What would count as success for this round:** the geometry test catches more judging cases than the cheap flags, without flagging more than 2 of the 115 right judging answers. If it does not, the recommendation is to go to pixels directly.

## 8. What the samples can't show
Right short periods are all in clusters, and nearly all neighbour cases in the crowded Kepler field. A test may look good because crowding differs. The 57 right answers of 1 d and longer in the Kepler field and the main signals of the second-signal stars are the only controls in the same field.
The report proposes a sample of real fast rotators in crowded fields outside clusters, counted from tables on disk.

## 9. Pricing pixels
Missed and undecided cases x sectors x cutout size, from the measured rates in `tools/lc_pilot/price.py`, after checking `docs/DATA_LOG.md`. Nothing is downloaded.

## Amendment 1 (2026-12-23, AFTER the development half was measured, BEFORE the judging half was)
- **Background share gets an upper end.** If the background correction made the wave, the share is near 1. Two right development answers with periods of 6-9 d have 5 and 23: the background there drifts far more than the star varies, which says nothing about the source. A share above 2 now counts as "says nothing".
- **Its lower limit is 0.5, taken from P164 and not set here.** With the upper end in place no right development answer has a share measurable at 3 sigma, so there is no gap to take the middle of.
- **Consequence:** the background flag is the least tested of the three. Only 2 development cases pass it.
- **Two counting slips in section 6:** 11 (not 10) judging answers of 1 d and longer are wrong, half or double. The main signals of the second-signal stars are 10 on the development side and 10 on the other, on top of the right answers in the table.
- Nothing else changed. The geometry test ran as planned the first time.

## Amendment 2 (2026-12-23, AFTER the judging half was counted; no limit and no count of caught or flagged stars changes)
- **Stress test added** (`stress.py`): contaminated signals are small, so many neighbours are able to make them, while right answers have few able neighbours. To see whether that alone helps the test, every Gaia neighbour of the right answers competes, able or not.
- **Part C, wording:** "the target itself" became "no compared star is stronger". In two known neighbour cases a harmless neighbour had a light curve and the true source had none, and the old wording read as clean.
- **Answer key, matching:** where two Gaia stars lie within 4 arcsec of the published place, the one closest in brightness is now taken. This changes the "true source" of TIC 164828465 only.
