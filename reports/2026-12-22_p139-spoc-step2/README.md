# Does training on 1,493 real SPOC light curves beat the current ranker? No

**Date:** 2026-12-22 · **Author:** SPOC training-set session · **Branch:** `claude/p99-spoc-training-design-7285f5` · **Status:** draft, for Rae's review

> **Update 2026-12-22 (Rae), after this report:** the SPOC training set is **not** closed. We leave the pre-computed SMARTS light curves behind. They have too many known problems, even though the ranker trained on them scores slightly better today. Our own training light curves (our spot signals in real quiet TESS stars) are the starting point, with their flaws, and we improve from there. The SMARTS-trained ranker is a comparison, **not a bar our own ranker has to clear**. The measurements below stand; only the "stop" and "keep the current ranker" conclusions are replaced.

## Key Question/Problem
The current ranker was trained on simulated SMARTS light curves. Would one trained on fake rotation signals in real, quiet TESS-SPOC stars do better on real rotators? If so, the full training set is worth building.

## TL;DR
**No. By the rules fixed beforehand, neither SAP nor PDCSAP justifies the full build.**

| 130 real rotators, right / wrong | SAP | PDCSAP |
|---|---|---|
| Hand rules | 44 / 4 | 59 / 19 |
| Current ranker, its own limit | 44 / 9 | 64 / 15 |
| **Current ranker, quiet-star limit** | 47 / 14 | **67 / 16** |
| **New ranker, quiet-star limit** (mean of 3) | 58 / 18 | 63 / 21 |

"Wrong" includes half and double periods. The bold rows use the same rule for declining, so compare those.

- **PDCSAP: the new ranker is worse,** by 4 right and 5 wrong. Five times more training stars did not help.
- **SAP: the new ranker is better, but fails stop rule 1:** 11 more right and 4 more wrong than the current ranker at the same limit, but 9 more wrong than at the current ranker's own limit (the rule allowed 5). The net gain, +7, is within
  the noise (95% interval -3 to +16).
- **The best result overall is the current ranker on PDCSAP.** The improved SAP ranker does not reach it.
- **The verdicts are the same with the eclipsing binary TIC 233738966** included.

**What it means for a catalog:** PDCSAP gives periods to fewer than half as many quiet stars as SAP (14 against 31 of 1,493), and none near 13.7 d. Among real rotators, its answers are not more reliable than SAP's, there are just more of them.

**You need to decide** the flux, and whether this training set gets one more test with weakened signals (below). I recommend PDCSAP with the current ranker, and no full build now.

> **Update, same day:** 195 Kepler rotators show that PDCSAP often reports slow rotators at half their period, below 10 d (`reports/2026-12-22_p139-last-tests/`). That weakens the case for PDCSAP alone (question 1), and the test in question 3 failed.

## Task and goals
Step 2 of P139 in `docs/TASKS_PROPOSED.md`. Rules, star list and scoring code were committed before scoring (`tools/spoc_training/PROTOCOL_STEP2.md`). No pipeline code changed, and no development list was used.

## What I did
- **Training:** 1,493 quiet stars with 4,662 fake spot signals, plus each star once without a signal, separately for SAP and PDCSAP. Three seeds.
- **Decline limit:** no more quiet stars given a period than with the hand rules, for both rankers.
- **Test:** the same 130 real rotators as in the pilot, none of them used for training.

## Results
### The new ranker against the current one
![main](figures/fig_main.png)
Left: right answers go up, wrong ones down. Compare blue and red. Right: more training stars slowly help SAP; PDCSAP gets no better.

| New minus current, same limit (95% interval) | Right | Wrong | Right minus wrong |
|---|---|---|---|
| SAP | +10.7 (5 to 17) | +4.0 (-2 to 11) | +6.7 (-3 to 16) |
| PDCSAP | -4.3 (-9 to -1) | +4.7 (0 to 10) | -9.0 (-18 to -1) |

**Stop rules:** rule 1 fires for both (SAP: 9.0 more wrong than the current ranker at its own limit; PDCSAP: 5.7; limit 5). Rule 2 fires for neither (quiet stars given a period: SAP 59 against 59 by hand rules, PDCSAP 24 against 21).

### If only confident periods are published
![tradeoff](figures/fig_tradeoff.png)
Read from left to right as the confidence limit is relaxed. The dotted line is 90% right.

| Current ranker, most confident stars | 30 stars | 40 | 50 | 60 | 80 |
|---|---|---|---|---|---|
| SAP, share right | 97% | 92% | 86% | 78% | 64% |
| PDCSAP, share right | 93% | 88% | 88% | 85% | 82% |

- **To be 90% right,** either flux yields only about 35-45 of the 130 rotators. SAP is no worse here; a few stars decide it.
- **PDCSAP wins once more stars are answered:** at about 80% right it answers about 85 stars, SAP about 57.
- **Quiet stars favour PDCSAP,** and they outnumber detectable rotators in a real catalog. At the current ranker's own limit, 0.9% of them get a period in PDCSAP and 2.1% in SAP, about half of those near 13.7 d.

### Failures
![failures](figures/fig_failures.png)
Top: points off the solid line are wrong. Bottom: periods given to quiet stars.

- **PDCSAP:** the new ranker's extra wrong answers are mostly at known periods above 5 d: 9 of 62 stars, against 5 for the current ranker. Below 5 d the two are nearly equal (49 against 51 right).
- **SAP, 13.7 d:** the new ranker learned to distrust the TESS orbit. It gives 7-9 quiet stars a period near 13.7 d; the current ranker gives 23 at the same limit.
- **SAP, below 1 d:** it gives 14-22 quiet stars a short period instead, against 4.

![short](figures/fig_quiet_short.png)
Eight of the nine SAP quiet stars that all three seeds give a period below 1 d, folded on it. A few show the same shape in SAP and PDCSAP, so they may be weak real variables. Others show nothing. I did not test which.

### Why didn't it help PDCSAP?
**The fake signals are not like real ones.** On fake PDCSAP signals beyond 13 d the new ranker is wrong half as often or less (4% against 8-11%), yet on real stars it is worse. I see two likely reasons; neither is tested:
1. **PDCSAP weakens real slow signals, but the fake ones were injected at full strength.** Real PDCSAP keeps only about a quarter of the signal at 12-24 d (`reports/2026-12-22_p140-pdc-loss/`), so **injected results above about 10 d are too good**, and
   the ranker learned from slow signals that are too easy. This can explain the losses above 5-10 d, not the tie below 5 d.
2. **The spot model and the mix of periods and strengths** may differ from the real rotators'.

## What didn't work, and caveats
- **130 rotators is a small sample,** and only 9 of them are at 5-10 d. This is also the second test on the same stars; further tuning against them would make the results look better than they are.
- **The confidence table uses the test stars themselves,** so it shows the trade-off, not a limit to adopt.
- **The new ranker trained without eclipsing binaries or pulsators.** Those were planned for a later stage.

## Open questions for Rae
1. **SAP or PDCSAP?** *Recommend PDCSAP, with the current ranker.* It gives the most right periods and the fewest false ones in quiet stars, as you leaned. Two conditions: use a stricter confidence limit, and treat periods above about 10 d with caution
   (7 right, 4 wrong). Alternative: SAP is as reliable for the most confident stars, but finds far fewer rotators.
2. **Build the full training set?** *Recommend no, not now.* The rules say no, and more stars did not help PDCSAP.
3. **One more small test, with weakened PDCSAP signals?** *Recommend yes, once.* This test used full-strength signals, so it did not test the design you approved since. It needs no download and well under an hour, with rules committed first.
   Expect at most a small gain: it can help above about 5 d, where few of the rotators are. If it fails too, I would stop this line of work.

## Reproduce
```bash
PY=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python; R=reports/2026-12-22_p139-spoc-step2
$PY tools/spoc_training/step2.py build --n-workers 5
$PY tools/spoc_training/judge2.py $R/data
$PY $R/diagnose.py
$PY $R/make_figures.py
```
Data: `data/per_star_*.csv.gz` (every star; real rotators without identifiers), `rules_*.json`, `curve_*.csv`, `tradeoff_*.csv`, `checks.json`, `strict.csv`; with the eclipsing binary in `data/with_233738966/`.

## Citations
Caldwell et al. 2020 (TESS-SPOC light curves), in `docs/BIBLIOGRAPHY.md`. No new sources.
