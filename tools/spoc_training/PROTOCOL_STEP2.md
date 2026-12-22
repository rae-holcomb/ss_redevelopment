# Step 2 of the SPOC training-set pilot: 1,500 stars. Protocol, committed before any new star is scored

Rae said to go on on 2026-12-22, after stop rule 3 fired in the 300-star pilot (`reports/2026-12-22_p139-spoc-pilot/`), with the decline limit set from quiet stars.

## Changed from the pilot
- **Stars:** 1,500 from the train side of the same frozen sky split, from the final quiet-star list (2,825 stars): the 300 pilot stars, then a random draw (seed 1392) up to 420 with an ideal searchable limit of 13.7 d or more, and 1,080 others.
  None within 1 deg of a validation star. Tune and judge stars stay unread.
- **Signals:** 6 per many-sector star, 2 on the rest (Rae, 2026-12-22), plus each star once without a signal. Pilot signals are kept. PDCSAP still has no simulated loss: the trend vectors are not downloaded.
- **Decline limit:** one confidence limit per ranker, the lowest at which no more quiet stars get a period than with the hand rules on the same stars. It uses out-of-fold confidences of quiet stars only: no injected and no real rotators.
- **Decline-model weights:** the quiet stars together weigh as much as the injected signals together, as in the design. Ranker settings, log-flat weights, folds by sky block and seeds 0-2 are as in the pilot.

## Stop rules, for SAP and PDCSAP separately
1. **Clearly worse on real rotators** (same numbers as the pilot): on the mean of 3 seeds, more than 8 fewer right or more than 5 more wrong than the current ranker on the 130 real rotators.
2. **Too many false periods:** on quiet stars whose own sky blocks set neither the model nor the limit (limit from the other four folds), more than 1.5 times as many false periods as the hand rules, mean of 3 seeds.

**I recommend the full build for a flux type only if** neither rule fires and right minus wrong on the real rotators is at least the current ranker's. Otherwise I say that no gain is shown. Rae decides.

## Reported, not decisive
- **Learning curve:** the same training on 300, 750 and 1,500 nested stars; right answers when each ranker answers as many real rotators as the current ranker does.
- **Avoiding slow periods:** real rotators beyond 10 d found, against the current ranker (proposed to Rae as a limit, not decided); injected signals within 10% of 13.7 d and in the neighbouring bins (8-12.3 and 15.1-20 d), searchable ones only.
- False periods near 13.7 d among all and among searchable quiet stars. The current ranker with the same quiet-star limit.
- The 130 real rotators are used here for the third time, so a small gain on them would not be proof.
