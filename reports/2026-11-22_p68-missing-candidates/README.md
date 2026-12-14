# P68: why no method proposes the true period (missing-candidate pool)

**Date:** 2026-11-22 · **Author:** p68-missing-candidates session (method-improver, diagnosis only) · **Branch:** `claude/p68-missing-candidates-1dd386` · **Status:** reviewed by Rae 2026-12-14

## TL;DR
- **The top cause is a signal below the noise, not a method failure: 343 of 430 star-tables (80%).** No spectrum shows more contrast at P than the star's own null at random off-target periods. Mean percentile at P: pool 0.42, pure noise 0.5, answered-right controls 0.94.
- **A comb fit seeded at the exact true P passes its gates for 0 of 430** (controls: 55%). The pool is the low-amplitude tail: amplitude proxy median 0.16 against 2.08.
- The other classes (harmonic-only 48, near-miss 20, peak at P 9) sit at chance rates. Beyond comb reach: 10.
- 149 < 1 d cases remain after P31/P32.
- No method task recovers the 343. I propose P74, a detectability label (your call: it touches `evaluation.py`), and P75, a low-priority method task (≤ ~10 star-tables).

## Question / goal
P68 in `docs/TASKS_PROPOSED.md`: the ranker v1 loss audit (`reports/2026-11-21_ranker-v1/loss_categories.py`) found 430 star-tables
in category `no_correct_cand_searchable`. These are searchable rotators whose candidate table has no relevance ≥ 1 (correct or diffrot) candidate. The task is to find why the methods miss them and hand the top cause to a method task. No goal in `benchmarks/goals.json` is targeted directly. The pool feeds the completeness goals.

**One correction to the brief.** The category does *not* mean "no correct or alias candidate". 319 of the 430 have a half or double candidate. The category tests `max_relevance == 0`, and aliases have relevance 0. Most of those alias candidates are chance hits (see Results).

## What I did
Data: the four P31 l0x tables `runs/p31_l0x_dev_medium{,_b}_{fullyear,assigned}` (main checkout). They were built from
`datasets/dev_medium_clean.csv` / `datasets/dev_medium_b_clean.csv` with `--data-root data/smarts_dev`, under comb variant `local_tol_trim_l0x`,
and they include the P31/P32 sub-day candidates. Light curves are from `data/smarts_dev` (symlinked; no drive). No pipeline code changed.

1. `build_pool.py`: the 430 pool rows from `loss_categories.csv`, joined to the tables' Stage-1 outcomes and candidate outcomes.
   A visual-pass sample (125: 15 per < 1 d cell, 12 per other mode × bin cell, seed 68) and a **control** of 200 `answered_success` star-tables (20 per cell).
2. `rerun_sample.py` on **all 430** plus the 200 controls (≈1 s per star at 2 workers, `nice -n 15`). It reloads each light curve exactly as
   `tools/build_feature_tables.py` does and runs every `guess_*` method through `two_view_guesses`, keeping their spectra.
   It then runs an **oracle comb fit** with one guess at P0 = P_eq under the default variant. The cache (spectra and LC pickles) is in the session scratchpad, not the repo.
3. `spectral_metrics.py`: for each star and spectrum family (LS, ACF-FFT, ACF-FFT high-pass, wavelet), it takes the strongest local maximum in the success
   window W = [min(P_lo, 0.9P), max(P_hi, 1.1P)]. Its contrast is the peak over the median power in [P/2.5, 2.5P] outside W. It does the same at P/2, at 2P,
   and in a near-miss annulus [0.75P, 1.33P] outside W. **Nulls:** the same measurement at 20 random periods per star, log-uniform around the target
   and clear of P/2, P and 2P. Each of P, P/2, 2P and the annulus gets its own null, because contrast drifts with period.
4. `classify.py`: a detection is a contrast above the 95th percentile of the pool's null in that period bin. Primary cause, in priority order:
   `beyond_reach` (the oracle fit puts P beyond the searchable range) → `detected_at_P` → `near_miss` → `harmonic_only` → `below_noise`.
   The categories in the brief map onto these: amplitude = `below_noise`, harmonic structure = `harmonic_only`, search range / reach = `beyond_reach`.
   Filtering and detrending don't apply: no pooled method filters the light curve, and SMARTS multiplies the signal into the already-detrended noise source.
   Gaps are covered by the coverage-mode split and by `near_miss` (resolution).
5. A visual pass: per-cell contact sheets (`contact_sheets.py`) and 6-panel figures of single stars (`star_figures.py`).

## Results

### 1. < 1 d cases after P31/P32
The loss audit already used the P31 l0x tables, so the brief's 149 is the current number: **149 < 1 d star-tables remain** (77 full-year, 72 assigned).
P31/P32 rescued the sub-day stars with a detectable signal. The rest have none: < 1 d is the most `below_noise`-dominated bin (125 of 149).

### 2. Cause by bin
![causes by bin](figures/causes_by_bin.png)

The blue stack (`below_noise`) dominates every bin in both modes, at 60–91%. The only visible exceptions are `harmonic_only` at 1–3 d and 3–10 d full-year, `near_miss` at > 30 d full-year, and `beyond_reach` at 10–30 d assigned (2-sector coverage).

| cause | star-tables | share | read as |
|---|---|---|---|
| below_noise | 343 | 80% | no detectable signal at P, P/2, 2P or near P |
| harmonic_only | 48 | 11% | chance: two windows at 5% each give ≈ 41 expected |
| near_miss | 20 | 5% | chance overall (≈ 21 expected), but 7 of 58 at > 30 d full-year, all at 0.78–0.87 P |
| beyond_reach | 10 | 2% | real: comb reach cap (mostly 10–30 d on 2-sector assigned coverage) |
| detected_at_P | 9 | 2% | below chance (≈ 21 expected); selection removes stars with a candidate near P |

### 3. The evidence that it is the signal, not the methods
![detection evidence](figures/detection_evidence.png)

In (a), each star's contrast percentile at P within its own 20 nulls is roughly flat for the pool (blue, at the 0.1 dotted line: pure noise). For the controls (orange) it piles up at the top.
Mean percentile at P: pool 0.39–0.50 per bin, controls 0.86–0.98. 5.6% of the pool sits at ≥ 0.95, which is chance level; 76% of the controls do.
In (b), the comb fit seeded at the exact true period passes all gates for **0%** of the pool in every bin, against 50–65% of the controls.
That is an independent check that uses the ACF, not the spectra. The pool's oracle fits fail `half_lag_consistency` (85%), `mean_height_snr` (74%),
`frac_vertex_tol` (67%) and `frac_positive_heights` (56%): the ACF has no teeth at P.
The fitted period itself stays in the window for 83% of the pool, so the comb is not pulled away; it simply finds nothing there.

![amplitude](figures/amplitude.png)

(a) The pool is the low-amplitude tail of the amplitude proxy (ACTIVITY × sin i × cos(band latitude), from the catalog): median 0.16 against 2.08 for the controls and the all-rotator distribution in grey.
By tier: 271 low, 134 mid, 25 high. (b) In every period bin, the share of searchable rotators that end up in the pool falls from 20–49% in the lowest amplitude octile to ≤ 5% above a proxy of ~1.
< 1 d is the steepest. The noise also differs a little: the median point-to-point scatter is 1146 ppm in the pool and 909 ppm in the controls. That is a 1.3× effect, against 13× in amplitude.

### 4. Per-cause examples
Panels: (a) light curve with running median; (b) zoom on the first ~6 P; (c) ACF with true-P teeth and the gates the oracle fit failed; (d) LS long and short grids;
(e) ACF-FFT short and long views plus the best high-pass window; (f) wavelet GWPS. Green line and shading = P and the success window; grey dotted = P/2 and 2P; triangles = the star's candidates in the table (orange = alias).

- ![below noise <1d](figures/examples/1_below_noise_lt1d.png)
  **Below noise, < 1 d (P = 0.126 d, full-year).** The zoom shows no 3-hour modulation, and the LS short grid is flat at P. All candidates come from the 5–30 d systematics.
- ![below noise >30d](figures/examples/2_below_noise_gt30d.png)
  **Below noise, > 30 d (P = 42.9 d, low amplitude).** The light curve is systematics. The wavelet's broad peak at ~48 d lies outside the window, and the ACF has no teeth.
- ![harmonic only](figures/examples/3_harmonic_only.png)
  **"Harmonic only" (P = 2.07 d).** It was flagged by an ACF-FFT high-pass spike near P/2, but the light curve shows nothing. This is typical of the class: its rate matches chance.
- ![near miss](figures/examples/4_near_miss.png)
  **Near miss, > 30 d (P = 112 d, full-year).** LS, ACF-FFT (long view) and wavelet all peak at ~89–95 d, just short of the window. On a 356 d baseline, the LS grid with `samples_per_peak=1` steps from 119 d to 89 d, so there is no grid point near 112 d. The light curve shows no visible modulation, so the ~89 d peak (≈ baseline/4) may be red noise.
- ![detected at P](figures/examples/5_detected_at_P.png)
  **Peak at P (P = 6.68 d, high amplitude, gapped full-year).** One of the 9: a weak bump at P in the high-pass spectrum. A candidate was proposed near P, but its fit left the window.
- ![beyond reach](figures/examples/6_beyond_reach.png)
  **Beyond reach (P = 29.9 d, 2 sectors).** A strong ~25 d ACF peak sits inside the diffrot band, but a 56 d baseline puts the comb's p_max at ~20 d. This is the T16c / P51 reach limit, not a proposal miss.
- ![resolution near miss](figures/examples/7_resolution_near_miss_labelled_below_noise.png)
  **A real signal the classifier labels below noise (P = 8.8 d, 2 sectors, high amplitude).** LS, ACF-FFT and wavelet peak at ~7.3 and ~10 d, on both sides of the window. With B ≈ 52 d, the frequency resolution P/B ≈ 17% is coarser than the 10% tolerance. My threshold is conservative, so a few such stars hide in `below_noise`; the 25 high-amplitude pool stars bound how many.

### 5. Visual pass
The contact sheets for all ten mode × bin cells of the 125-star sample are in `figures/sheets/`. Each star shows its light curve over the first ~8 P and its spectra over 0.2–5 P.
I reviewed four cells by eye (full-year < 1 d, 1–3 d and > 30 d, and assigned 3–10 d: 51 stars). I saw a periodic modulation at P in none of them, and a possible weak feature at P in 2–3 (`015518` 1–3 d, `260642` > 30 d, `048347` 3–10 d).
The other six sheets were classified automatically only.

### 6. Side findings
- **Fit drift is minor.** Across all four tables, 7% of fitted candidates whose P0 is in the window end up outside it. The drift is symmetric except at > 30 d (6.2% short vs 3.0% long) and 10–30 d (5.2% vs 3.8%).
  In the pool, 61 star-tables have a candidate P0 in the window but none after the fit; 47 of them are `below_noise`.
- **Unpooled Stage-1 methods would not help.** `wavelet`, `acf_fft_highpass` and the `*_short` methods "find" P in the pool at rates explained by chance. With ~70 guesses per star across methods, a ±10% window catches some guess by luck quite often.

## What didn't work
- My first classifier used fixed contrast thresholds and the same null for P, P/2 and 2P. It reported elevated P/2 power in the pool, but the controls showed the same P/2-vs-2P asymmetry: contrast rises toward shorter periods probably because short-period spectra hold more peaks per log interval. Nulls centred on each target window fixed this.
- The fixed-width (±10%) success window hides near misses, which looked like "below noise" in the high-amplitude spot checks. Adding the 0.75–1.33 P annulus caught 20, but the 95% null is still conservative for 2-sector, P/B > 10% stars (example 7).

## Open questions for Rae
**Rae's answers (2026-12-14):** 1. Flag these stars but keep them in the denominators. The scorecard already does this (v6 `detectable`, T26), which this report missed;
only `dev_medium_b` still needs values (P74). 2. Agreed: P75 waits for P66 and P67.

1. **Should "searchable" also require a detectable signal (P74)?** About 80% of this pool has no recoverable signal: 343 star-tables, 11% of the 3,025 searchable dev star-tables. Counting them as losses deflates completeness by the same constant in every method comparison. A truth-side `detectable` flag is one option: the per-star null test here, or a calibrated amplitude-proxy / noise-rms cut. It would change `evaluation.py` and the scorecard denominators, so it is your decision. I made no change.
2. **Is it worth scheduling P75 (near-miss / long-period resolution)?** Expected yield is ≤ ~10 star-tables of the 3,748 dev star-tables. That is mostly the 7 > 30 d full-year near misses, and some may be red-noise peaks. I would not schedule it before P66/P67, which address 818 and 580 star-tables.
3. **The 10% tolerance versus frequency resolution.** On 2-sector coverage at 5–10 d, P/B is 10–20%, so a correctly detected signal can't be measured to 10% (example 7). This is a metric question, not a method one, and I flag it only.
4. **The alias candidates in this pool (319 stars) are mostly chance.** Only 52 of them have a detectable P/2 or 2P peak. This matters for P66: treating "has a half/double candidate" as evidence of signal would mislead the ranker analysis.
5. The data tables (`data/causes.csv`, `data/spectral_*.csv`, ~3 MB) are committed so the figures regenerate without the cache. Tell me if you'd rather keep only the slim `causes.csv`.

## Reproduce
```bash
PY=/opt/anaconda3/envs/ss_openblas/bin/python
D=reports/2026-11-22_p68-missing-candidates
ln -s /Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/smarts_dev data/smarts_dev   # in a worktree
$PY $D/build_pool.py                                                     # pool.csv, sample.csv, control_sample.csv
CACHE=<scratch>/p68_cache; CTRL=<scratch>/p68_ctrl                       # outside the repo, ~1 GB
nice -n 15 $PY $D/rerun_sample.py --sample $D/data/pool.csv --cache $CACHE --out $D/data/rerun_pool.csv --n-workers 2            # ~2.5 min
nice -n 15 $PY $D/rerun_sample.py --sample $D/data/control_sample.csv --cache $CTRL --out $D/data/rerun_control.csv --n-workers 2
nice -n 15 $PY $D/spectral_metrics.py --cache $CACHE --out $D/data/spectral_pool.csv
nice -n 15 $PY $D/spectral_metrics.py --cache $CTRL --out $D/data/spectral_control.csv
$PY $D/classify.py                                                       # causes.csv, control_flags.csv + tables
$PY $D/figures.py                                                        # summary figures
$PY $D/contact_sheets.py --cache $CACHE --outdir $D/figures/sheets
# examples: data/examples.csv merged with causes.csv (cause column) -> star_figures.py --sample <that csv> --cache $CACHE --outdir <dir>
$PY tools/run_notebook.py $D/notebook.ipynb
```
