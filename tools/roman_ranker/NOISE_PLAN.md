# Roman ranker on less ideal noise: plan (P158)

Written 2026-12-22 and committed before any light curve with this noise was scored by the pipeline or a ranker. Later changes go under "Changes" with the reason.
"Frozen ranker" is `runs/roman_ranker_v0` with its main limit (0.694), trained on white noise. Definitions of right, bad answer, no visible signal, searchable and false short period are those of `PLAN.md`.

## 1. Noise types
**No published model exists for any of these on Roman** (P49, `reports/2026-11-19_roman-noise-survey`), so shapes and levels are ours. All sizes are in units of the star's own white noise per 12.1-min point, sigma
(about 1.6 / 2.9 / 10 mmag at F146 = 17 / 19 / 21). Reason: errors that scale with the star's flux are constant in mmag, errors from the sky or neighbours grow as 1/flux, and sigma lies between the two. It also makes sizes directly
comparable with "amplitude / noise", where the ranker works down to about 0.2.

| type | what is added | low / mid / high | why plausible |
|---|---|---|---|
| `trend` | random smooth curve: half-cosines with 1, 2 and 3 half-waves per season, normal weights falling as 1/k | 5-95% range 0.3 / 1 / 3 sigma | slow sky, thermal and zero-point drift; P49 found nobody models it. K2 bulge trends were larger than the signals (Poleski+2019). Size: **guess** |
| `jumps` | 1 + Poisson(2) lasting steps at random times | step sd 0.3 / 1 / 3 sigma | snapshot passes and calibration interrupt each season (ROTAC 2025); a star may return to other pixels. Number and size: **guess** |
| `red` | damped random walk, correlation time log-uniform 0.1-3 d per star | 5-95% range 0.3 / 1 / 3 sigma | Wilson+2023 aim for under 0.5 ppt on up to 12 h, which is about the mid level at F146 = 17. K2 had a 6.5 h pointing cycle (Poleski+2019). Correlated noise usually dominates real transit surveys (Pont+2006). Longer times: **guess** |
| `outliers` | single points, either sign, 5-50 sigma (log-uniform) | 0.1 / 0.5 / 2% of points | cosmic rays, persistence, asteroids that survive the flags. Share and size: **guess** |
| `gaps` | blocks of 0.25-5 d (log-uniform) set to missing until the share is reached | 3 / 10 / 30% of the season | calibration and station-keeping interruptions exist but their lengths are unpublished (P49). 30% stands for a badly interrupted season: **guess** |

- White noise is always present and identical to `white_v0`. A star keeps the same trend shape, jump times, etc. at all three levels, so levels compare the same light curve.
- **Combined:** all five at once: `combined_low`, `combined_mid`, `combined_high`. With white, 19 conditions.
- Not covered: a period shared by many stars (for example from the dither pattern), noise shared between neighbours, noise that depends on the pixel.

## 2. Frozen ranker on the validation stars (1,000 stars, 3,000 light curves per condition)
Against the hand-set checks on the same light curves. Reported per condition: right, wrong, declined by magnitude and period; bad answers; false short periods; false periods beyond 24.8 d; and
**periods given to stars with no visible signal** (amplitude / white noise below 0.1), the most important count, because these stars show what noise alone produces. Also the share of light curves whose candidate list holds a right period.

**Fine** for a condition means all of:
1. periods for no-signal light curves: at most **1%** of them (white: 2 of about 870);
2. bad answers: at most **45** of 3,000 (white: 36; the same +25% allowance as `PLAN.md`);
3. false short periods: at most 0.5% overall and 1.0% in each period range (`PLAN.md` section 6);
4. false periods beyond 24.8 d: at most 2.7%;
5. no fewer right periods than the hand-set checks.

Losing right periods by declining is reported but is not a failure: declining when the noise is worse is what the ranker is for.
- **Retrain:** the frozen ranker is not fine and the retrained one is.
- **Needs a pipeline fix:** the retrained ranker is not fine either; **or** the share of searchable, visible light curves with a right period in the candidate list falls by more than **5 points** from white, since no ranker can win those back.
- A failure only at the high level is reported as a limit of validity, not as a reason to change anything now.

## 3. Retrained ranker
- Same 2,000 training stars, settings, label rule (`as_now`) and 5 seeds. One light curve per star and magnitude, as before; only the noise differs.
- **Mixed noise (`mixed_v0`):** one third of light curves white only. In the rest each of the five types is present with probability 1/2, its level drawn log-uniformly between low and high.
- **Decline limit, same rule:** the lowest that gives no more bad answers than the hand-set checks on the validation stars with `mixed_v0` noise.
- **Known weakness of that rule:** if the hand-set checks do badly on this noise, the limit becomes loose. So a second, **strict limit** is fixed too: at most 36 bad answers in the same 3,000 light curves. The first is the main result, the second is shown beside it.
- Compared on all 19 conditions. **Cost of robustness:** right periods on white noise, retrained minus frozen, for the average and for each seed.

## 4. Judging, once
On `romrot_v2a_m17/19/21` and `romrot_beyond_v2a_m17/19/21` (9,000 light curves) with **`combined_mid`**. Chosen now because it holds every type at a level where each still matters and none is extreme. Models and limits are committed first. Never the holdout.

**Replace the frozen ranker** if the retrained one (with either limit; the main one is considered first) meets all of:
1. fewer bad answers than the frozen ranker on these stars, or no more bad answers and at least 2 points more right periods (searchable stars, mean of three magnitudes);
2. no more periods for no-signal stars, and the false-short-period rule not exceeded;
3. on white validation noise it loses at most **2 points** of right periods, with at most 45 bad answers.

Otherwise keep the frozen one. Seeds are reported for scatter.

## 5. Star types it has never seen (small, descriptive, no pass mark)
Fast rotators from the same recipe with periods 0.03-0.1 d (new seeds), pulsators and eclipsing binaries. White noise, frozen and retrained rankers. The ranker may report any trustworthy period, for binaries the orbital one.
Source for pulsators and binaries: the WG6 set if its files may be read (they are only on Data_Vault, which this task excludes; asked), otherwise simple simulated shapes, stated as such. Nothing is changed on the result.

## Changes
- 2026-12-22, before any star of section 5 was scored: the coordinating session allowed about 300 WG6 files to be read from Data_Vault (read-only). So section 5 uses WG6 development stars, improved noise, season 1, catalogue period up to
  24.8 d, a seeded random pick of at most 50 ECL, 50 ELL, 50 RRLYR, 50 DSCT, 50 T2CEP, 19 CEP and 30 HB. The simulated shapes stay in the script as the fallback.
