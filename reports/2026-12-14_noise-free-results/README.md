# Noise-free experiment: results of the full run

**Date:** 2026-12-14 · **Author:** noise-free experiment session (P77) · **Branch:** `claude/p77-noise-free-build` · **Status:** draft

## TL;DR
- **Without noise, the pipeline is almost never wrong but often declines.** Of 7,780 runs, 1.7% gave a wrong period (P/2, P/3 or other), excluding the hand-placed patterns built to fool it. 32% were declined.
- **The method finds the right period but the checks reject it.** In 99% of declines a method proposed the true period. All declines fail the half-lag check, and 93% also fail the peak-position check.
- **Spot lifetime in rotations matters most.** Recovery rises from 2% (half a rotation) to 95% (10 rotations); the error's spread falls from about 5% to 2% at 15–40 d.
- **40 d stars:** 50% succeed; removing a cubic trend lifts that to 73%, but wrong answers rise from 12 to 19 of 380.
- **Gaps cause declines, not orbit aliases.** A finer Lomb-Scargle grid doesn't help.
- **Your calls:** whether to test checks that tolerate evolving spots, and long-period detrending, on the dev sets.

## Question / goal
P77 in `docs/TASKS_PROPOSED.md`: what can the method recover when there is no noise? The plan
(`reports/2026-12-14_noise-free-experiment-plan/`) asked six questions; the build and rehearsal are in
`reports/2026-12-14_noise-free-build/`. Diagnosis only: nothing here tunes or trains anything, and no `benchmarks/goals.json`
goal is graded (no pipeline code changed).

## What I did
- Ran the full design on the laptop (Rae's go-ahead, 2026-12-14):
  `nice -n 15 python tools/run_noise_free.py --outdir runs/p77_full --n-workers 3`.
  - 3,525 simulated stars and 7,780 runs, in 50 minutes, with 0 errors.
  - Stages: 0 (limb darkening), A (one knob at a time), B (hand-placed patterns), C (TESS sector patterns and gap-free
    stretches), D (everything random), E (white noise), F (cubic trend removed), G (M-dwarf-like).
- Every run goes through the pipeline exactly as the scorecard does: Stage-1 candidates, comb fit and hand arbitration.
- Every run is scored against the **visible-spot period**, with its 90% range, as the plan proposed. Against the
  equatorial period, stage A's success rate is identical (81.1%).
- "Success" means correct, or correct within the spread of spot periods (`diffrot`).
- `analysis.py` writes `data/per_run_slim.csv.gz` (every run, the columns used here) and re-simulates the example stars into
  `data/examples.npz`. Then it draws every figure. The notebook redraws them from those two files.

## Results

### Overview
![outcomes](figures/fig_outcomes.png)
Grey (declined) is almost the only failure; orange (wrong) and yellow (P/2) are thin everywhere except stage B, whose
patterns were chosen to produce them.

| stage | correct | diffrot | half | double | wrong | declined |
|---|---|---|---|---|---|---|
| 0 | 18 | 0 | 0 | 0 | 0 | 2 |
| A | 1526 | 14 | 10 | 0 | 9 | 341 |
| B | 136 | 6 | 25 | 0 | 41 | 42 |
| C | 1361 | 50 | 29 | 0 | 37 | 1323 |
| D | 555 | 41 | 1 | 0 | 17 | 386 |
| E | 531 | 0 | 4 | 0 | 2 | 138 |
| F | 552 | 9 | 7 | 1 | 14 | 177 |
| G | 315 | 0 | 0 | 0 | 0 | 60 |

Stage A success by period: 100% at 0.3 d, 94% at 1 d, 83% at 5 d, 78% at 15 d and 50% at 40 d (all knobs pooled).
The full per-setting table is `data/stageA_success.csv`.

### Why stars are declined
**How the pipeline decides.** Each candidate period from Stage 1 starts a fit of a comb (evenly spaced peaks) to the ACF.
A fitted period is accepted only if it passes every check below; if no candidate passes, the star is declined.

| check | what it requires | what it guards against |
|---|---|---|
| half-lag check | for k = 1 to 6, the ACF at k P is higher than at (k − ½) P (or, failing that, higher by 0.1 on average) | P being twice the true period; a comb fitted to random ACF wiggles |
| peak-position check | at least 60% of the ACF peaks lie within 5% × √n of P from where the fitted comb puts peak n | a comb whose teeth don't sit on real peaks |
| mean peak height / noise | mean fitted peak height ≥ 1.02 × the standard deviation of the whole ACF | weak, noise-like peaks |
| fraction of positive peaks | enough of the fitted peaks have positive height | combs on mostly empty lags |
| number of peaks / few-peaks height | enough peaks in the ACF; with very few, the ACF at P must reach 0.4 | periods too long for the data |

**Two ways of asking which checks failed** (left panel of the figure):
- **(a) Orange, what the pipeline did.** On a decline, the pipeline records the checks failed by its three best-fitting
  candidate periods (those whose combs fit the ACF best, whatever their period). A check is counted if any of the three
  failed it.
- **(b) Blue, a test fit at the true period.** After the pipeline ran, I fitted the comb once more, starting from the true
  (visible-spot) period as the only candidate, and recorded the checks that this one fit failed. It asks whether the
  true period itself could have passed.

![declines](figures/fig_declines.png)
Left: % of declined runs in which each check failed, (a) for the pipeline's candidates and (b) for the test fit at the true
period. A run usually fails several checks, so bars add up to more than 100%. Right: stage A stars at 5, 15 and 40 d
with only the spot lifetime changed; the share recovered and declined at each lifetime (60 runs per point).

- **The true period was available.** In 99% of the 787 declined runs (stages A, D and G), at least one Stage-1 method
  proposed a period within 10% of the true one.
- **The true period itself fails the checks.** The test fit at the true period passed every check in only 5% of declined
  runs. So these stars are not lost because the pipeline picked the wrong candidate.
- **Which checks.** The pipeline's candidates fail the half-lag check in 100% of declines and the peak-position check
  in 93%. Fitted at the true period, the commonest failures are mean peak height / noise (70%), the half-lag check (60%)
  and the fraction of positive peaks (55%). Both point to the same cause: the ACF has weak, irregular peaks after the
  first few, because spots change faster than the ACF can repeat (next section).
- **Right panel:** in stage A, recovery rises from 2% to 95% as spots live from half a rotation to 10 rotations. Every
  declined run in this panel failed both the half-lag and the peak-position checks.
- **Are these declines a good thing?** The answer the pipeline would have given is right, so here they cost completeness.
  On real noisy stars the same checks keep wrong answers out. Whether they can tolerate evolving spots without letting
  in wrong answers can only be decided on the dev sets (open question 1).

### Question 1: what makes ACF peaks drift?
If a light curve repeated exactly every P, its ACF would have peaks at lags of exactly P, 2P, 3P and so on. When spots
grow, decay or sit at latitudes rotating at different rates, the light curve one rotation later is not an exact copy, and
ACF peak n moves away from n × P. **Drift** is that distance: |lag of peak n − n × P|, as a percentage of P. A drift of
10% at peak 4 means the fourth peak arrives a tenth of a rotation early or late.

![drift](figures/fig_drift.png)
Median drift of ACF peak n over the stage A stars at 5, 15 and 40 d (60 stars per line, P = visible-spot period). Left:
spot lifetime changed, shear fixed at 0.1. Right: shear changed, lifetime fixed at 5 rotations. Dashed: the
peak-position check's tolerance, 5% × √n. Dotted, about 22%: what the median would be if there were no peak at all, since
each peak is searched for within ±45% of n × P.

- **How to read it.** A line below the dashed curve means a typical star's peak n is within the tolerance. A line near the
  dotted level means peak n is no longer there.
- **Spot lifetime drives the drift, even with little shear.** With spots that decay in 10 rotations, the median drift is
  0.6% at peak 1 and 9% at peak 8, all under the tolerance. With 1 rotation, it is 5% at peak 1 and 15–30% after, at the
  no-peak level from peak 2 or 3.
- **Shear adds to it.** At shear 0.6 the drift at peak 2 is about four times that at shear 0 (5.7% against 1.4%), and
  peaks vanish by peak 4.
- **The number of spots barely matters:** recovery at 2, 20, 60 or 200 spots at once differs by a few points at every
  period (stage A table).
- **Note:** drift here is measured from an exact comb at the visible-spot period. The peak-position check instead measures
  from the comb the pipeline fitted, whose spacing can adjust a little. So the dashed line is a guide, not the exact test.

### Period accuracy and precision
The **period error** of a run is answer / true period − 1, in %, where the true period is the visible-spot period. Only
recovered runs (within 10%) are included, so these numbers describe the answers the pipeline gives, not the declined
stars.

![errors](figures/fig_errors_by_knob.png)
Each panel changes one knob of the standard star; the standard star is on the right of every panel. For each setting
and period (colour):
- **dot:** median period error;
- **coloured bar:** the middle 68% of runs (16th to 84th percentile), the equivalent of ±1σ;
- **open grey diamond:** median error against the equatorial period instead;
- **grey box:** the median 90% range of the spots' own rotation periods, i.e. the answers that differential rotation alone
  could justify;
- **blue band:** ±10%, the window counted as correct.

Look at the shear panel: with strong shear the grey boxes widen and the answers sit low, near the fastest spots. Look also
at the inclination and latitude panels: there the equatorial error (diamonds) is offset by 1–7% while the visible-spot
error is centred near zero.

- **Accuracy (the median error) is close to zero.** For every setting except shear 0.6, the median error is within ±3%,
  and within ±1% for most. The one exception is 40 d stars whose spots decay in 3 rotations: −5.7%, from 7 recovered runs.
- **Strong shear (+0.6) biases the answer low:** median errors from −0.5% (40 d) to −8.5% (0.3 d). The answer follows
  the fastest (lowest-latitude) spots, as the pilot found.
- **The equatorial period is a biased truth.** With the standard shear of 0.1, spots at 10–40° rotate 0.3–4% slower than
  the equator, so the median equatorial error is +1 to +2% (+4 to +7% for spots at 40–70°).

![precision](figures/fig_precision.png)
The **spread** of the period error, σ_MAD = 1.4826 × the median absolute deviation of the errors from their median. For
normally distributed errors this equals the standard deviation, but a few outliers don't inflate it. It is the typical
precision of a single measurement. Stage A stars with only the spot lifetime changed; one point per period and lifetime,
from 20 runs each (points with fewer than 5 recovered runs are left out). (a) Spread against the spot decay time in
rotations. (b) The same points against the number of rotations in the year of data, joined by lifetime.

- **At each period, the spread decreases as spots live longer** (panel a). From decay in 2 rotations to 10:
  - 1 d: 3.1% to 0.6%;
  - 5 d: 4.7% to 1.2%;
  - 15 d: 4.3% to 2.1%;
  - 40 d: 5.3% to 2.1%.
  - At 0.3 d, where spots live 7 to 170 rotations, it is 0.14–0.38%.
- **Lifetime in rotations is not the only variable** (panel b). At a fixed lifetime of 10 rotations the spread is
  - 0.27% at 0.3 d;
  - 0.6% at 1 d;
  - 1.2% at 5 d;
  - 2.1% at 15 and 40 d.

  Fewer rotations fit in the year at long periods (1,187 at 0.3 d against 9 at 40 d), so the ACF averages over fewer
  repeats.
- **So the pilot's statement needs refining.** It said the error depends on how many rotations a spot lasts. It also
  depends on how many rotations are observed.
- **Caveat:** each point comes from 20 runs, fewer when stars were declined (as few as 6 at 40 d). The bootstrap intervals
  are wide.

### Question 2: which methods do better for which stars?
![methods](figures/fig_methods.png)
Left: how often each method proposes the visible-spot period, per stage A setting. Right: stages A + D by period,
with the final answer in the last column. Compare each method's column with the final answer: the gap is what the checks
decline.

- **All the main methods propose the truth almost always.** `acf_fft`, `acf_fft_highpass` and `lombscargle` are at
  95–100% up to 25 d. `lombscargle` (91%) and `wavelet` (97%) stay high at 25–90 d.
- **The short-window methods** (`acf_fft_short`, `lombscargle_short`) drop to 0 beyond 25 d, as designed.
- **`pairwise_histogram`** misses almost every star below 0.7 d.
- **No method is missing a type of star the others find.** The gap between "proposed" (at least 97% for the best method in
  every period bin) and the final answer (45% at 25–90 d) is all in the checks.

### Question 3: what does differential rotation do?
- **The visible-spot truth works.** With shear 0.3 or -0.3 the errors from the visible-spot period are centred near zero
  (stage A medians from -2.8% to +1.4%), while equatorial errors are off by the latitude of the spots.
- **Strong shear (0.6) costs both accuracy and completeness.** Answers move toward the fastest spots, and at 15 and 40 d,
  30% and 55% of stars are declined (against 0% and 30% for the standard shear of 0.1).
- **Two spots at different latitudes with shear 0.3** (stage B): 15 correct, 6 `diffrot` and 4 declined, out of 25.

### Question 4: which spot patterns can't be detected?
![gallery](figures/fig_gallery_B.png)
Each hand-placed pattern at P = 5 d: light curve, ACF (blue lines at multiples of the visible-spot period, orange the
answer) and Lomb-Scargle. The rows to look at are two_opposite, three_even and six_even, where the light curve really
repeats at P/2, P/3 and P/6, and one_dying.

- **Evenly spaced spots give P/n,** as expected and unavoidably:
  - two opposite spots gave P/2 in 25 of 25;
  - three even spots gave P/3 in 17 runs (and P/6 in 3);
  - six even spots gave P/6 in 20.
  - Without noise these light curves really do repeat at P/n, so no method could do better.
- **A spot that lives one rotation** is always declined (25 of 25). There are too few cycles.
- **Pole-on stars can't be measured.** At 10° inclination only 5–25% succeed beyond 1 d, against 90–100% at 30° and above
  (up to 15 d).
  - 75–95% of them are declined for half-lag consistency. The light curve is dominated by slow changes in area, not rotation.
  - At 0.3 d they all succeed, because spots last 17 rotations.
  - This is a completeness limit that noise can only make worse.
  - Stage A tested only 10°, 30°, 50°, 70° and 90°. In stages D and G, whose inclinations are random, recovery beyond 1 d
    is 0% at 10° or below (13 runs), 0–29% at 10–20°, and 25–67% at 20–30°: a gradual decline, not a sharp limit.
- **The hand-placed polar spot (80°)** and the 1-long-many-short pattern are recovered.

![failures](figures/fig_failures.png)
One example of each common failure, the first such star by name (not hand-picked):
- short-lived spots;
- a 40 d standard star;
- 10° inclination;
- strong shear;
- three even spots;
- a 40 d M-dwarf-like star.

In the 40 d rows, the Lomb-Scargle peak sits right on the true period while the ACF peaks wander. In the 10° row a slow
trend dominates the light curve.

### Questions 5 and 6: gaps, baseline and period
![coverage](figures/fig_coverage.png)
Stage A stars whose spots live at least 5 rotations, seen through real TESS sector patterns. Almost every answer is on the
1:1 line; the numbers at the bottom are the percentage declined.

- **Gaps cause declines, not aliases** (question 5).
  - Only 66 of 2,800 stage C runs (2.4%) gave a wrong period, half or double. They are scattered at about 0.5, 0.85 and 1.2 × P.
  - Four fall within 1 d of the 13.7 d orbit, all from 15 d stars whose answer came out 10–15% short.
  - The plan expected aliases tied to the orbit or to gaps between sector groups. They don't appear without noise.
  - So the orbit-locked answers seen on real TESS stars (P90) come from systematics, not from the window.
- **At 15 and 40 d, short or gapped coverage means declines.**
  - One sector, two gapped sectors, and the gapped 3–5 patterns decline 95–100% at 15 d.
  - 6–12 sectors decline 5–25%.

![reach](figures/fig_reach_lifetime.png)
Success by how many rotations the ACF can see and how many rotations spots live (stages A and C, P ≥ 5 d). Look at the
left column (never succeeds) and at the diagonal: both axes matter.

- **Both ratios matter, separately** (question 6), as the plan expected.
  - When the ACF sees under 1.5 rotations, nothing succeeds (0 of 450 runs).
  - With 2.5–5 rotations visible and spots living 4–7.5 rotations, success is 67–69%.
  - With over 15 rotations visible, it is 89–94%.
  - At any reach, longer-lived spots do better.
- **Gap-free stretches** of stars whose spots live at least 5 rotations:
  - 1 or 2 rotations: always declined;
  - 3: 39%;
  - 4: 86%;
  - 6: 77%;
  - 10: 81%.

### 40 d stars, trends, noise and limb darkening
![detrend, noise, limb darkening](figures/fig_detrend_noise_ld.png)
Left: the same stars as is and with a cubic removed. Middle: white noise added to the same stars. Right: limb darkening
on and off.

- **Removing a cubic trend at 40 d lifts success from 49.7% to 73.4%** (380 runs).
  - Wrong answers rise from 12 to 19.
  - At 15 d it costs a little: 77.9% to 74.2%, with wrong answers 5 to 3.
  - The eight-star lead from the build (P80) is confirmed at scale. A long-period-only detrend is worth testing on real
    data (open question 2).
- **White noise barely matters here.**
  - Noise up to half the signal's peak-to-peak per 30-min point lowers success by at most 11 points (15 d at the
    highest noise), and by 0–2 points at 0.01 and 0.1 except at 15 d (4–7 points).
  - Most of the 40 d failures are already there without noise.
  - So at long periods the limit is spot evolution, not white noise.
- **Limb darkening doesn't change answers:** 20 of 20 agree within 5%.

### M-dwarf-like stars (stage G)
![M dwarf](figures/fig_mdwarf.png)
Left: success against period for the three patterns, with the standard star for comparison. Right: amplitude against
inclination, coloured by outcome.

| pattern | 0.3 d | 1 d | 5 d | 15 d | 40 d |
|---|---|---|---|---|---|
| giant polar spot | 100 | 100 | 100 | 96 | 80 |
| high-latitude band | 100 | 100 | 84 | 52 | 36 |
| many small spots (25% covered) | 100 | 100 | 96 | 80 | 36 |

- **Every M-dwarf-like star either succeeds or is declined. None gave a wrong answer.**
- **Long-lived, near-solid-body spots make short periods easy.**
- **Beyond 5 d, inclination decides.**
  - Below 30°, 42% are declined; above 60°, 9%.
  - The high-latitude band suffers most, because its spots barely rotate in and out of view.
- **Heavy coverage costs little at short periods:** the 25%-covered star matches the standard star up to 5 d (96–100%),
  but drops to 80% at 15 d (standard: 100%).
- **The giant polar spot is the easiest case** despite amplitudes below 1 ppt for some orientations. Without noise,
  amplitude is irrelevant. With noise, these would be the first lost.

### Lomb-Scargle grid
![LS grid](figures/fig_ls_grid.png)
Left: the true period among Lomb-Scargle's 10 candidates; middle: the highest peak; right: how much peak power the fine
grid recovers.

- **A 5× finer grid doesn't help.**
  - The true period is in the top 10 for 96.4% (current grid) against 97.1% (fine).
  - It is the highest peak for 47.8% against 44.7%: slightly worse, since nearby peaks gain too.
  - The fine grid raises the peak power at P by a median of 16%, but that doesn't change the ranking.
- **For P78** (rerun Lomb-Scargle on a finer grid for long periods), this is a null result without noise.

## What didn't work
- **The plan expected orbit and gap aliases** (question 5). They don't appear without noise: the window alone doesn't
  create them.
- **The finer Lomb-Scargle grid** ranks the truth no higher (above).
- **"Rank of the true period" in the Lomb-Scargle grid test** isn't comparable between grids, because the fine grid has 5× as many
  points, so nearby points of a strong peak push the rank number up. I used top-10 and highest-peak rates instead.

## Open questions for Rae
**Rae's answers (2026-12-14):** 1. yes, P83 is worth doing. 2. P80 on hold, not implemented: in real data (TESS especially) long-term trends are probably set more by sector-to-sector offsets. 3. P78 deprioritized; revisit if we keep missing slow rotators we ought to get. 4. yes, P84 is worth a task. 5. not yet answered.

1. **Checks that tolerate evolving spots.** The comb checks (`half_lag_consistency`, `frac_vertex_tol`) decline 99% of
   stars whose true period was proposed. A follow-up could test, on the dev sets with the two-set rule, whether
   looser peak-position tolerance for later peaks keeps the wrong rate in both coverage modes. Proposed as P83.
   Worth doing?
2. **Long-period detrending (P80).** A cubic removed only when the candidate is long (≥ ~25 d?) gained 24 points at 40 d,
   cost 4 points at 15 d, and added wrong answers. Test this on the dev sets?
3. **P78 (finer Lomb-Scargle grid):** no gain without noise. Lower its priority, or keep it for the noisy case?
4. **An uncertainty from spot lifetime.** The spread of the period error (σ_MAD) decreases as spots live longer and as
   more rotations are observed: from about 5% to 2% at 15–40 d, and to 0.3% at 0.3 d. If lifetime can be estimated
   from how fast the ACF peaks decay, a reported uncertainty could follow. Worth a task?
5. **Completeness limits to quote.** Without noise:
   - nearly pole-on stars (beyond 1 d): none recovered at 10° or below; recovery rises gradually between 10° and 30°, with
     no sharp cut-off (stage A tested only 10° and 30°; stages D and G, with random inclinations, fill in between);
   - spots living a rotation or less;
   - under ~2.5 rotations in the ACF;
   - evenly spaced spots (P/n).
   These are hard limits, before noise.

## Reproduce
```bash
P=/opt/anaconda3/envs/ss_openblas/bin/python
nice -n 15 $P tools/run_noise_free.py --outdir runs/p77_full --n-workers 3          # ~50 min, Rae's local job
nice -n 15 $P reports/2026-12-14_noise-free-results/analysis.py runs/p77_full      # ~1 min: slim table, examples, figures
$P tools/run_notebook.py reports/2026-12-14_noise-free-results/notebook.ipynb     # redraws figures from data/
```
