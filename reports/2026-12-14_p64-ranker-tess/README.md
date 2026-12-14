# The ranker on real TESS stars

**Date:** 2026-12-14 · **Author:** coordinator #4 · **Branch:** `claude/p64-ranker-tess` · **Status:** reviewed, merged

## TL;DR
- **On SAP flux the ranker's gains don't carry over to real stars.** It gets 48 of 190 rotators right against 47 for hand arbitration, and 28 wrong against 18.
- **On PDCSAP flux they seem to:** 64 right / 8 wrong against 58 / 11 on 130 stars (not significant on its own, p = 0.07).
- **Most bad SAP answers are TESS's orbit, not the star.** Of the ranker's 39 answers on QLP-only stars that aren't right, 28 sit at 12.5-16.5 d. Their light curves ramp and reset once per ~13.7 d orbit.
- **The ranker never learned this.** In the same period range on the SMARTS dev sets, 2 of 45 answers are wrong.
- Nothing was trained or tuned here, and the locked 30% was not touched.
- **For Rae:** what to do about orbit systematics, and whether PDCSAP should be the default for SPOC stars.

## Question / goal
P64 (`docs/TASKS_PROPOSED.md`), step 1 of the 2026-12-14 order in `docs/TASKS.md`: does the ranker beat hand arbitration on real TESS data, and should the next ranker work target systematics or ranking? No `goals.json` goal covers this.

## What I did
1. Let `tools/build_feature_tables.py` accept the scorecard's `tessval_v1_*` dataset strings, which select only the unlocked 70%.
2. Built tables for `tessval_v1_{sap,pdcsap,sap_neg,sap_eb,sap_eu}`. SAP uses SPOC where available, otherwise QLP. PDCSAP exists for the 130 SPOC rotators only.
3. Scored the frozen model (`runs/ranker_p62/base`, per-bin 0.85) with `score.py`. Check: hand's periods match the existing `runs/tessval_v1_l0x_*` runs for all 466 star-runs.

## Results
![Outcomes](figures/outcomes.png)

Left: compare hand and ranker within each pair of bars. Red grows on SAP and shrinks on PDCSAP. Right: on QLP-only dwarfs with no detected rotation, the ranker reports a period for 13 of 27, against 10 for hand.

| Rotators, right / wrong | n | Hand | Ranker |
|---|---|---|---|
| SAP, all | 190 | 47 / 18 | 48 / 28 |
| SAP, SPOC | 130 | 44 / 3 | 44 / 8 |
| SAP, QLP only | 60 | 3 / 15 | 4 / 20 |
| PDCSAP, SPOC | 130 | 58 / 11 | 64 / 8 |

P/2 and 2P answers are counted separately (see the figure). Star by star on SAP, 13 stars are wrong only with the ranker and 3 only with hand (exact p = 0.021).

![Periods](figures/periods.png)

The bottom panel is the main result: QLP answers pile up in the grey band. I chose the band (12.5-16.5 d) after seeing the answers, so it describes the problem and is not a proposed cut.

![Examples](figures/examples.png)

Four false answers. Look for ramps that restart at the orange gaps. In the SPOC star (bottom) the peak in the ACF at ~13 d is a narrow spike, with no repeat at 26 d.

![Scores](figures/scores.png)

Each point is a star's top pick; those above the black line are answered. For QLP at 10-30 d the decline model gives high scores to picks that are nearly all not right. Most SPOC picks in that bin score low and are declined.

**Other groups**
- **Eclipsing binaries (33):** both methods lock onto the orbit or half of it for 11 stars. The ranker picks half more often (10 against 7).
- **Expected-undetectable stars (28):** 4 answers from each; all of the ranker's are QLP stars at 13-15 d.
- **Short-period wrong answers** (a few at 0.2-1 d, several near 0.94 d) remain and were not studied.

**Caveats**
- QLP-only and SPOC stars are different samples (QLP here is mostly Kepler-field and NGC 6811), so this doesn't show that QLP processing is the cause.
- "Non-rotating" dwarfs are stars where Kepler found no period. Some could rotate.
- Counts are small in every subgroup.

## What didn't work
![Shared signal](figures/shared.png)

I tested whether unrelated stars in the Kepler field vary together, as they would if every star carried the same systematic. They don't: the median correlation is 0.04 for pairs that both got a 12.5-16.5 d answer, and 0.02 for pairs where neither did. The ramps differ in shape and sign from star to star, so subtracting one common trend is unlikely to fix them.

## Open questions for Rae
1. **How to handle orbit systematics (P90). Answered: as recommended** (Rae, 2026-12-14), after `romrot_v0`: teach the ranker, using real quiet TESS stars from both SPOC and QLP as non-rotators and as noise for injected signals. That moves step 5 of the agreed order (our own injections) ahead of the general ranking work. Also worth testing: a feature for "period tied to the orbit", and QLP's systematics-removed column (`SYS_RM_FLUX`), which the files already contain. A blanket ban on 13-15 d would also remove real rotators.
2. **PDCSAP as the default for SPOC stars?** On the same 130 stars, the ranker gets 64 right with PDCSAP and 44 with SAP, with 8 wrong in both. The whole gain is below 10 d (57 against 37); from 10 to 20 d both get 7 of 27. PDCSAP can suppress slow rotation, and neither flux recovers periods above 20 d here.
3. **Don't wire the ranker into the main pipeline for TESS SAP data yet.**

Any fix should be developed on other stars. These 336 have now been looked at, so the locked 30% is the clean test.

## Reproduce
```bash
PY=/opt/anaconda3/envs/ss_openblas/bin/python
for s in sap_neg sap_eu sap_eb pdcsap sap; do
  nice -n 15 $PY tools/build_feature_tables.py --manifest tessval_v1_$s --data-root data/tess_validation --no-flags \
    --resume --n-workers 3 --outdir <main>/runs/p64_tessval_$s
done
nice -n 15 $PY reports/2026-12-14_p64-ranker-tess/score.py
nice -n 15 $PY reports/2026-12-14_p64-ranker-tess/figures.py --collect
```
The four example light curves are kept in `<main>/runs/p64_examples/`, not in the repo.
