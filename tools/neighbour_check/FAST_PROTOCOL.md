# Real fast rotators in the crowded Kepler field: test plan (P181)

Fixed on 2026-12-23, before any light curve of these stars was downloaded. Changes after seeing results go at the end, dated, as amendments.

## 1. The question
The neighbour check flagged none of 125 right signals, but nearly all of those were strong. **Does it wrongly blame a neighbour when a weak, fast signal in a crowded field really is the star's own?**
The limits are the frozen ones (`limits.json`), and the code of the check does not change. Nothing is tuned here.

## 2. Stars
- Kepler stars with a period of 0.1-1 d in Santos et al. 2019 or 2021. Kepler's pixels are five times smaller than TESS's, so its period is taken as the star's own.
- Two or more TESS-SPOC sectors; never used in this project before; no validation star. No cut on crowding.
- **Dropped before downloading:** the cut at Kp < 14 proposed in the P180 report. With it only 33 stars have two or more sectors, not the 50 that the report assumed; without it, 77.
- **Choice:** the 50 with the smallest variation in Kepler (`Sph`). All their sectors, or fewer, spread evenly, if needed to stay at 0.13 GB.
- Noted per star, not used for the choice: whether McQuillan et al. 2014 find the same period (`confirmed`), and the flag of Santos et al. for a possible close binary (`flag1`; the signal is still the star's own).

## 3. The signal
Santos et al. give two decimals, too coarse to follow a wave over a sector. So the period is refined in TESS:
- slow variation removed as in the check; power of a wave with two harmonics, added over sectors; the highest peak within 5% of Kepler's period is the period tested.
- **It counts as seen in TESS** if that peak is higher than the highest peak in at least 38 of 40 windows of the same width at other frequencies, between half and twice the frequency.
- Stars whose signal is not seen are listed and not counted: the check only ever runs on a period that was found.

This uses Kepler's period to pick the signal, never to judge it. The period was not found blindly by the pipeline.

## 4. What is counted, once
**Main number: signals flagged** (outcome `another star's light`, with or without a named source) **out of all seen in TESS and checked,** with its 95% range. Cheap flags and geometry test also apart.

| Flagged | Conclusion |
|---|---|
| 0 or 1 | passes: goes on as an optional remark |
| 2 or 3 | unclear: list the stars, Rae decides |
| 4 or more | fails: limits have to be rethought on new development stars |

A flagged star stays in the main number even if a closer look shows that TESS really sees a neighbour. Such cases are looked up afterwards (Gaia, VSX, ZTF, Kepler, as in P180) and given as a second number.

**Also given:**
- the same for waves below 0.5% (nearly all neighbour cases of P180 are below that) and for `confirmed` stars;
- the stress test of P180: every Gaia neighbour competes, able or not, with all sectors and with each sector alone.

## 5. The possible outcome "the star itself fits best" (score below -9)
Counted: how many of the signals that read `undecided` would get it. It is **useful** if at least half do.
This sample cannot show that it is **safe**, because it holds no neighbour cases. For that there are only the 30 cases of P180, where the rule was noticed.

## 6. What this can't show
Kepler can also pick up a neighbour, mostly within a few arcsec. The neighbour cases and these stars still differ in brightness and temperature. About 50 stars can exclude a false-alarm rate above roughly 7%, not above 1%.

## Amendment 1 (2026-12-23, AFTER the first count; no limit or rule changes)
- **The count was made on an incomplete download.** It stopped at the approved 0.13 GB because files of late sectors are larger than estimated: 209 of 297 files, 36 stars complete, 1 partly, 13 without files. The check was started before this was noticed. Result: 2 of 30 flagged, "unclear".
- If the rest is downloaded, the same rules are applied to all stars, and both counts are reported.
- The first output listed the 13 stars without files as "not seen"; they now have their own line.
- The split at Tmag 13.5 (faintest star of P180) was added after the count.
- Gaia's variable tables are missing from the answer key: the archive did not answer.

## Amendment 2 (2026-12-23, AFTER the partial count; no limit, rule or count changes)
- The partial count (37 stars with data) was seen before the sample was complete. It stays in the report next to the full one.
- The flagged stars were examined for the cause (`fast_places.csv`, one figure each). This is explanation only: they stay flagged.

## Final count (2026-12-23, all 297 files, same rules)
50 stars with data, 40 seen in TESS, 2 flagged: "unclear". The partial count of amendment 1 (2 of 30) was seen first; `fast_outcomes_partial.csv` and `fast_summary_partial.json` keep it.
