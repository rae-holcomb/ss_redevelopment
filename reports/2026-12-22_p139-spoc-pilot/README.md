# Pilot of the SPOC training set: 300 quiet stars

**Date:** 2026-12-22 · **Author:** SPOC training-set session · **Branch:** `claude/p99-spoc-training-design-7285f5` · **Status:** draft, for Rae's review

## Key Question/Problem
We want to train the ranker on fake rotation signals added to real, quiet TESS-SPOC stars instead of on SMARTS simulations. Before building the full set (about 2,860 stars), does a small version show
that the idea is wrong?

## TL;DR
**One of the three stop rules fired, so the work stops here for your decision. I don't think it shows the idea is wrong.**

- **What fired:** in PDCSAP, the small ranker gives 24 wrong periods on the 130 real rotators, against 15 for the current ranker (the rule allowed 5 more). It also gets slightly more right (68 against 64).
- **Why:** it answers too often. It picks the right candidate as often as the current ranker (73-74 of 130 against 74). When both answer the same number of stars it is only slightly behind: 63-64 right and
  15-16 wrong, against 65 and 14. The limit for declining was set on injected stars, where wrong answers are rarer than on real ones.
- **"Wrong" includes half and double periods here.** The current ranker's 15 in PDCSAP are 8 wrong and 7 half or double; earlier reports quoted 64 right and 8 wrong without them.
- **The other two rules did not fire.** False periods near 13.7 d exist in SAP: 4 of the 100 stars that can be searched that far, for both the hand rules and the current ranker. In PDCSAP there are none.
  The injected signals are not too easy; they are harder than similar real rotators.
- **A warning for SAP:** the small ranker gave no false 13.7-d periods, but mostly because it stopped answering there. It got 0-2 of the 53 real rotators beyond 10 d right, against 7 for the current ranker.
- **No gain is shown yet.** With the same decline limit for both, the small ranker is about 6 right behind in PDCSAP, and in SAP about 5 right ahead with 3 more wrong.

**You need to decide** whether to go on. I recommend one more step before the full build: about 1,500 stars, with the decline limit set from quiet stars and written down first.

## Task and goals
P139 in `docs/TASKS_PROPOSED.md`, from the [design](../2026-12-22_p99-spoc-training-design/README.md). Protocol and stop rules: `tools/spoc_training/PROTOCOL.md`, committed before scoring (0de1b64; extra
reporting added in 25a3c4c, also before scoring). No goal in `goals.json` applies. No pipeline code changed.

## What I did
- **Stars:** 300 quiet stars from the training part of the sky, 100 of them searchable to 13.7 d. **All 300 also pass in the final quiet-star list** (2,825 stars), so no second version of the results is needed.
- **Signals:** 2 per star plus the star without a signal, in SAP and PDCSAP: 1,800 light curves, no errors. Loaded light curves match the standard loader exactly on the two stars tested.
- **Compared:** hand rules, the current ranker (trained on SMARTS) and a pilot ranker (3 seeds). Real rotators are the 130 SPOC stars of the unlocked validation set, rebuilt with today's code.

## Results

### The three stop rules
| Rule | Stops if | SAP | PDCSAP | Fired? |
|---|---|---|---|---|
| 1. Little to fix | at most 2 quiet stars with a false period near 13.7 d, both methods, both flux types | hand 4, current 4 | 0, 0 | **no** |
| 2. Injections too easy | hand success on injections more than 20 points above similar real rotators | 21 points *below* (95%: 10 to 30 below) | 14 points *below* (5 to 24 below) | **no** |
| 3. Clearly worse on real rotators | more than 8 fewer right, or more than 5 more wrong, than the current ranker | 0 fewer right, 3 more wrong | 4 more right, **9 more wrong** (95%: 4 to 15) | **yes, PDCSAP** |

### Rule 3: the small ranker answers too often
![real rotators](figures/fig_real_rotators.png)
Look at the two right panels. Each curve shows what happens as a ranker answers more stars, most confident first; dots are where each one actually stops. In PDCSAP the orange and blue curves nearly overlap,
but the orange dots sit further to the right. In SAP the orange curves are higher once more than about 10 wrong answers are allowed.

![by period](figures/fig_by_period.png)
Hatched bars below zero are wrong answers. The extra ones in PDCSAP are among real rotators slower than 10 d (bottom left), many of which our light curves are too short to show. Injected signals (right) give far fewer
wrong answers than real stars, which is why a limit tuned on them is too loose.

**A possible fix, tried after seeing the result, so only a hint:** set the decline limit so that no more quiet stars get a period than with the hand rules. This uses only quiet stars, no real rotators.

| Right / wrong on 130 real rotators | SAP | PDCSAP |
|---|---|---|
| Current ranker, its own limit | 44 / 9 | 64 / 15 |
| **Current ranker, quiet-star limit** | 44 / 8 | 68 / 16 |
| **Pilot ranker, quiet-star limit** (3 seeds) | 48-51 / 10-12 | 58-65 / 15 |

The fair comparison is between the two bold rows. The limit repairs the pilot ranker's wrong answers, but it also helps the current ranker, which stays about 6 right ahead in PDCSAP. In SAP the pilot ranker finds about
5 more, with about 3 more wrong. *(Corrected 2026-12-22: this paragraph first compared the pilot ranker with the current ranker at its own limit and called PDCSAP level.)*

### Rule 1: false periods on quiet stars
![false periods](figures/fig_false_periods.png)
Yellow marks 13.7 d. In SAP the hand rules and the current ranker both fail there. In the pilot ranker those are gone, but it gives more false periods below 3 d: 12-14 quiet stars in SAP and 18-20 in PDCSAP, against 5-7 for the others.

| False periods near 13.7 d | of all 300 | of the 100 searchable |
|---|---|---|
| SAP: hand rules, current ranker | 1.3% each | 4% each |
| SAP: pilot ranker | 0 | 0 |
| PDCSAP: all three | 0 | 0 |

**What this means for SAP or PDCSAP:** if you choose PDCSAP, the 13.7-d problem seems largely gone already, and the new set has to earn its place elsewhere. With 100 stars, zero found still allows a true rate up to about 4%.

### Rule 2: injections are harder, not easier
| Hand-rule success, injected against real | below 5 d | above 5 d |
|---|---|---|
| SAP | 30% against 47% | 6% against 27% (33 real stars) |
| PDCSAP | 59% against 69% | 11% against 34% (32 real stars) |

- The split was added at the coordinating session's suggestion. PDCSAP injections skip SPOC's correction, so slow ones could have looked too easy. They don't.
- **Likely reasons:** real rotators are in the set because someone already measured their period, so they are the clear cases. The match also uses the total flux range, which in SAP is often systematics, not signal.
- So this comparison rules out injections that are far too easy, but it can't show that they are realistic. That rests on the parameter ranges.

### Failures
![failures](figures/fig_failures.png)
Left: quiet stars where the hand rules report about 13.7 d in SAP; the dips sit at the ends of orbits. Right: real rotators that the pilot ranker gets wrong with every seed and the current ranker declines. In the
top one, 13.0 d is reported for 11.7 d, just outside our 10% limit. The other two are slower than their light curves can show.

## What didn't work, and caveats
- **The slow end is thin.** Only 8 injected signals are searchable within 10% of 13.7 d. The pilot cannot say whether a ranker can find true 13.7-d rotators; the full set's extra signals on many-sector stars are meant for that.
- **Size and training data are mixed up in this test.** The current ranker had several times more training stars. A tie at 300 is encouraging but does not prove that more stars will win.
- **The 130 real rotators have now been looked at again,** including for the after-the-fact fix. Any new limit must be fixed before they are used once more.
- PDCSAP signals are not weakened here, as the protocol says. The Kepler-star test will show how much that matters.

## Open questions for Rae
1. **Go on after rule 3 fired?** *Recommend yes, with one more step:* about 1,500 training-side stars (already on the drive, no download, about 1.5 h including reading). It would use the choices you have since made: 6 signals on
   many-sector stars, and visible-spot labels. Alternative: go straight to the full set, which costs more before we know the decline limit works.
2. **Set the decline limit from quiet stars?** *Recommend yes:* no more false periods than the hand rules, written down before scoring. Alternative: keep the current method, which was too loose here.
3. **Add a limit against avoiding slow periods?** *Recommend yes for SAP.* Limit D already checks this near 13.7 d on injected stars; I would also require that no fewer real rotators beyond 10 d are found than with the current ranker.

## Reproduce
```bash
PY=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python
$PY tools/spoc_training/pilot.py read      # Data_Vault, about 10 min
$PY tools/spoc_training/pilot.py build     # 2 workers, about 9 min with the next line
$PY tools/build_feature_tables.py --manifest tessval_v1_sap --data-root data/tess_validation --no-flags --outdir runs/p139_seta_sap   # and pdcsap
$PY tools/spoc_training/judge.py reports/2026-12-22_p139-spoc-pilot/data
$PY reports/2026-12-22_p139-spoc-pilot/diagnose.py
```
Tables are in `runs/p139_*` and light curves in `data/p139/lc` in the main checkout, both outside git. Real rotators carry no identifiers in `data/per_star.csv.gz`.

## Citations
No new sources. TESS-SPOC light curves: Caldwell et al. 2020 (in `docs/BIBLIOGRAPHY.md`).
