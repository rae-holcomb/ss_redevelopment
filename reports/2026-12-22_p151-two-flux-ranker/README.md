# One ranking from SAP and PDCSAP together, and how far to trust each flag

**Date:** 2026-12-22 · **Author:** two-flux session · **Branch:** `claude/interesting-mirzakhani-9c583c` · **Status:** draft, for Rae's review

**Decision (Rae, 2026-12-22):** the simple rule and its four flags are adopted as the working TESS method; the new ranker is not.

## Key Question/Problem
TESS gives two versions of each light curve, SAP (little cleaning) and PDCSAP (strong cleaning), and each finds rotators the other misses. Is it better to train one ranker on both, or is a simple rule on our two existing rankers enough? And how reliable is a period found in only one of them?

## TL;DR
**Using both light curves clearly beats either one. A simple rule does it about as well as a newly trained ranker, so I recommend the simple rule.** I compared them on 285 fresh real rotators, scored once, with every choice committed beforehand. Every method had the same allowance: 21 of 1,493 quiet stars may get a (false) period.

| 285 judging stars | Right | Wrong |
|---|---|---|
| SAP alone | 103 | 26 |
| PDCSAP alone | 101 | 23 |
| **Simple rule** | **115** | **25** |
| New two-flux ranker | 118 | 24 |

- **The simple rule** reports a period when both light curves agree on it, even with modest confidence, or when one of them is very confident.
- **The new ranker** is better than either flux alone, but its lead over the rule is too small to be sure of: right minus wrong is 4 higher, with a 95% range of -8 to +15.
- **False periods stay at the planned rate on new quiet stars:** of 770 never used in training, the simple rule gives 9 a period and the new ranker 15, where 11 were expected.
- **Agreement is the flag to trust:** 172 of 196 agreed periods are right (all 570 fresh stars). SAP only: 43 of 69. PDCSAP only: 19 of 26.
- **Agreed but wrong periods are mostly below 1 d.** From 1 d up, 144 of 149 agreed periods are right. Below 1 d, all 16 on Kepler stars are wrong. Those I folded are real signals in the light curve, just not the known rotation.
- **Half periods are now rare in PDCSAP:** 4 of 241 reported periods. The planned flag from 7 d caught 1 of the 4, so I would not use it as a half-period warning.

**You need to decide** whether the simple rule becomes the working TESS method, and which flags to use. Nothing was adopted.

## Task and goals
P151 with P144's flags (`docs/TASKS_PROPOSED.md`). No goal in `goals.json` covers real TESS rotators. No pipeline default, goal, baseline, dataset list or existing test changed, so there is no scorecard to compare.

## What I did
1. **Plan first** (`tools/own_ranker/PROTOCOL_TWO_FLUX.md`, 86d44e9): methods, limit, flags, and what counts as better.
2. **Checked the fakes:** all 6,155 light curves (1,493 quiet stars, 4,662 fake signals) carry the same signals in SAP and PDCSAP.
3. **Measured every candidate period in both light curves,** and trained two designs: a full one (178 inputs) and a compact one (40).
4. **Chose on 285 development stars,** then committed the choices (ab8bcc3): the full design, the simple rule "agree or strong", and a half-period flag from 7 d.
5. **Judged once** on the other 285 stars.

**How the simple rule works.** Each confidence is replaced by its rank among the quiet stars, so SAP and PDCSAP can be compared. Half of the 21 allowed quiet stars go to "both agree", the rest to "one is very confident". It uses the two saved rankers unchanged.

## Results
### Which method is best?
![counts](figures/fig_counts.png)
Blue is right, red is wrong. Pale red: wrong, but the first choice of both light curves, so the known period may be wrong or not the only signal.

| Right minus wrong, judging stars | Difference (95% range) | More wrong stars | Verdict by the plan |
|---|---|---|---|
| New ranker against PDCSAP | +16 (5 to 27) | +1 | better |
| New ranker against SAP | +17 (3 to 32) | -2 | better |
| New ranker against the simple rule | +4 (-8 to 15) | -1 | **no clear difference** |
| Simple rule against PDCSAP | +12 (1 to 23) | +2 | better |
| Simple rule against SAP | +13 (0 to 26) | -1 | just short of "better" |

- **The plan's rule for the recommendation:** the new ranker only if it beats the simple rule; otherwise the simple rule if it beats the best single flux (PDCSAP here). That gives the simple rule.
- **Training seeds alone** give the same order, as mean right minus wrong: new ranker 93, simple rule 89, PDCSAP 79, SAP 76.
- **"Either one"** (the more confident flux) is as good as the chosen rule: 114 / 22.
- **For reference,** the SMARTS-trained ranker gives 111 / 31 in PDCSAP and 87 / 21 in SAP.

![curves](figures/fig_limit_curves.png)
Dots mark the main limit. The new ranker's curve stays slightly above the simple rule in most places, on both sets. That suggests a small real gain, which 285 stars can't prove.

### Does it hold for false periods?
Yes. When the limit for each part of the sky comes from the other parts only, the new ranker gives 23 quiet stars a period and the simple rule 24, close to the planned 21. PDCSAP gives 23, SAP 22.

**It also holds on 770 quiet stars that no ranker has seen** (scored once, limits frozen, added after the judging):

![quiet](figures/fig_quiet_new.png)
- **All methods agree with the expected 11** within the 95% ranges, also at the stricter and looser limits (`data/quiet_set_aside.csv`).
- **The new ranker has the highest count,** 15 against 9 for the simple rule. That is too few stars to call a difference, but it gives no reason to prefer the new ranker.
- **No quiet star gets the "both agree" flag** (0 of 770). SAP only: 32, PDCSAP only: 10.

### Where is the gain?
![period](figures/fig_by_period.png)
Numbers on the bars are stars.
- **Against PDCSAP,** the gain is at 5-20 d; against SAP, mostly at 1-5 d.
- **Weak signals stay out of reach:** below 0.3% in Kepler, at most 3 of 102 stars are right with any of these methods. The gain is all in stronger signals.
- **Beyond 20 d** nearly nothing is found. No ranking can fix that; it needs a longer search range.

![changes](figures/fig_changes.png)
**The new ranker loses none of PDCSAP's right answers and adds 17.** Against the simple rule it gains 10 stars and loses 7.

![gained](figures/fig_ex_gained.png)
**Gained over PDCSAP.** Top: PDCSAP reports twice the period and SAP is spoiled by jumps, but together they give the right one. Bars show the length of each period.

![lost](figures/fig_ex_lost.png)
**Right with the simple rule, declined by the new ranker.** Clear waves in SAP that change shape. Be careful with the middle star: its 13.7 d is also the spacecraft's orbit, and SAP mostly shows orbit ramps, so this "right" answer may be luck.

![newwrong](figures/fig_ex_new_wrong.png)
**Wrong with the new ranker.** Top: double period, taken over from PDCSAP. Middle: 12% off. Bottom: a half period that neither flux reported alone.

### How reliable is each flag?
![flags](figures/fig_flags.png)
Both sets agree within the uncertainties. Flags use the two saved rankers at their own limits.

| Flag, all 570 fresh stars | Right | Quiet stars with this flag (of 1,493) |
|---|---|---|
| **Both agree** | 172 of 196 (88%) | 1 |
| SAP only | 43 of 69 (62%) | 58 |
| PDCSAP only | 19 of 26 (73%) | 20 |
| Disagree (the more confident one is given) | 13 of 19 (68%) | 0 |

- **SAP only and PDCSAP only can't be ranked:** their ranges overlap.
- **In a real catalog these shares will be lower** for one-flux periods, because most stars are not known rotators and one-flux periods are where quiet stars slip in.
- **The simple rule picks the better one-flux periods.** On the judging stars 26 of its 34 are right.
- **Reporting every one-flux period, flagged,** gives 122 / 33 on the judging stars and 79 quiet stars. Compared with the simple rule that is 7 more right, 8 more wrong and 58 more quiet stars.

### Where should the half-period flag start?
![half](figures/fig_half.png)
Left: red triangles are half periods. Only 4 of 241 reported PDCSAP periods are.

- **The 7 d start comes from the fakes,** because the development stars had only 3 half periods. On the fakes it catches 82% of half periods and marks 11% of right ones.
- **On real stars it does not work as a half-period warning.** It catches 1 of the 4, and two others sit just below 7 d.
- **What changed since the flag was suggested:** that was the SMARTS-trained ranker, which still gives 12 half periods in PDCSAP on the judging stars. Our own ranker declines most of these.
- **A better use of 7 d** (seen after the fact):

| PDCSAP period of 7 d or longer | Right | Half | Double |
|---|---|---|---|
| SAP agrees | 35 of 37 | 1 | 0 |
| SAP does not agree | 9 of 15 | 0 | 5 |

So from 7 d a PDCSAP period that SAP does not confirm may be off by a factor of 2, and more often too long than too short. For 8-10 d and 10 d or more: 20 of 23 and 12 of 17 are right.

### What are the periods that are wrong in both?
![short](figures/fig_ex_short_both.png)
Four judging stars, folded on the reported period. The same small wave (0.01-0.07%) is in both light curves, so these are real signals.

- **22 of the 30 are below 1 d,** on stars with a much longer known period.
- **Likely causes:** pulsation, a close companion, or a neighbour's light. I did not test which.
- **Clusters behave differently:** below 1 d, 28 of 31 agreed periods of cluster stars are right. The Kepler stars were chosen with periods of about 3 d or more, so a short answer there is wrong by construction, and "0 of 16" overstates the problem for TESS as a whole.
- **TARS,** which uses the same TESS data, gives our period for 6 of the 30, the known one for 8, another for 3, and does not list 13 (`data/wrong_in_both.csv`).

## What didn't work, and caveats
- **The compact design** did no better than the simple rule (110 / 21).
- **"Both agree" alone** throws away too much: 100 right, no better than one flux.
- **Two fixes after I had seen development results,** both before the judging stars were opened. (1) The rank left out stars just at the limit, which put the simple rules at a slight disadvantage. Without the fix the plan would have picked "either one". (2) The half-period table counted declined stars.
- **"Better" is not a large margin.** The simple rule's lead over PDCSAP has a lower limit of +1.
- **The test stars are not a sample of the sky.** The mix of periods was chosen, and all Kepler stars lie in one field.
- **Both sets are now used up for this comparison.** The judging stars may be reused for later trials, but only knowing that these results have been seen.

## Open questions for Rae
1. **Should the simple rule become the working TESS method?** *Recommend yes.* It needs no new model, is easy to explain in a paper, and clearly beats PDCSAP alone. The new ranker is saved (`runs/two_flux_v0/A`) and is the natural base for the next step, features for changing spots (P152).
2. **Which flags?** *Recommend three:* "both agree", "one flux only" (naming the flux), and "may be off by a factor of 2" for PDCSAP periods of 7 d or longer that SAP does not confirm. The third is an after-the-fact idea based on 15 stars.
3. **A flag for periods below 1 d?** *Recommend yes,* as "short period: may be pulsation, a companion or a neighbour", and a look for a second, longer period in those stars (P153, P164).

## Reproduce
```bash
PY=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python; T=tools/own_ranker; R=reports/2026-12-22_p151-two-flux-ranker
$PY $T/two_flux_measure.py train            # 8 min, 6 workers
$PY $T/two_flux_measure.py tables dev && $PY $T/two_flux_measure.py dev
$PY $T/two_flux.py train                    # 3 min
$PY $T/two_flux.py score dev && $PY $T/two_flux_compare.py dev
$PY $T/two_flux_measure.py tables judge && $PY $T/two_flux_measure.py judge && $PY $T/two_flux.py score judge  # once
for w in dev judge; do $PY $R/analyze.py $w; done; $PY $R/extras.py; $PY $R/headline.py; $PY $R/make_figures.py
```
The new quiet stars: `two_flux_quiet.py read` (needs Data_Vault, 9 min), `build` (3 min), `score <csv>`.

Per-star results: `data/per_star_dev.csv.gz`, `data/per_star_judge.csv.gz` (fresh stars only; no validation star). `headline.py` recomputes the counts above from them. Data_Vault was only read, for the 770 new quiet stars. Nothing was downloaded.

## Citations
McQuillan et al. 2014 and Santos et al. 2019, 2021 (Kepler periods and amplitudes); Rebull et al. 2016, Godoy-Rivera et al. 2021, Douglas et al. 2017, 2019, Gillen et al. 2020 (cluster periods); Boyle et al. 2026 (TARS); Caldwell et al. 2020 (TESS-SPOC); Chen & Guestrin 2016 (XGBoost); Wilson 1927 (intervals). All in `docs/BIBLIOGRAPHY.md`.
