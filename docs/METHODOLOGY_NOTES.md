# Methodology Notes: Rotation-Period Detection Algorithm

**Purpose**: notes-to-self capturing the current state of the algorithm in
enough mathematical and procedural detail to write a methods section from,
once the procedure has stabilized. This is **not** paper prose and should
not be copied into a manuscript directly — it's a technical reference,
written to be precise rather than polished, so nothing has to be
reconstructed from code later. Sections are organized the way a methods
section likely would be, so migrating content later should be
mostly-mechanical.

**Status flag used throughout**:
- 🟢 STABLE — unlikely to change before publication; safe to start
  drafting prose from.
- 🟡 LIKELY TO EVOLVE — current approach, but actively being iterated on
  (e.g. short-period recovery). Capture the current version, but expect
  to revisit.
- 🔴 UNVALIDATED AT SCALE — implemented and tested on small hand-picked
  samples only; not yet run against anything close to the full ~1M-star
  corpus. Treat any specific numbers below as illustrative, not final.

*Period limits (Sections 3, 4), the fit (5.2) and the checks (6.3) were brought up to date with the code on 2026-12-22 (`_v10` pipeline,
comb variant `local_evo_l0x`).*

---

## 1. Overview

The algorithm identifies stellar rotation periods from an autocorrelation
function (ACF) by jointly fitting a comb of evenly-spaced, downward-
opening parabolae to its repeated peaks. It generalizes the original
SpinSpotter (Holcomb et al. 2022) single-parabola approach, which required
a reasonably accurate a priori period estimate to select the correct ACF
region to fit. The redesign removes that requirement by (1) generating a
pool of candidate periods from several independent, cheap, method-native
heuristics, and (2) fitting the *same* joint comb model to every
candidate and using fit quality itself — plus several physically-motivated
reliability checks — to arbitrate between them. 🟢

This two-stage separation (propose candidates cheaply; evaluate them
properly and uniformly) is itself a methodological choice worth stating
explicitly in the eventual methods section: an earlier design had each
candidate-generation method cross-validate its own proposals against the
ACF, which turned out to be exploitable (see Section 6.1) and made each
method's behavior harder to characterize in isolation.

---

## 2. Light curve preparation 🟡

### 2.1 Source data

Development and testing use SMARTS-simulated light curves: real TESS
photometric backgrounds with synthetic starspot-modulation signals of
known period injected on top, at 30-minute cadence. Because the intended
downstream application is real TESS data, and because training a
selection model on periods *measured* from real TESS data by an existing
pipeline would be circular (the model would partly learn to reproduce that
pipeline's own biases), all training labels come from the known injected
period rather than any measured value. This is the reasoning that
justifies using SMARTS at all, and is worth stating explicitly in a Data
section.

### 2.2 Gap re-identification and orbit segmentation

The distributed SMARTS light curves have their per-orbit data gaps
already linearly interpolated over, which makes them look artificially
more complete than real TESS data. Since realistic gap structure (data
downlink losses, momentum-dump cuts, missing sectors) materially affects
ACF/periodogram behavior (see Section 6.4), gaps are algorithmically
re-identified rather than left interpolated:

1. A rolling standard deviation of the flux is computed (window ~9
   points). Linearly-interpolated stretches are locally flat, so this
   statistic drops sharply and briefly wherever a gap was filled in.
2. That rolling std is compared against a much more slowly-varying local
   baseline (a rolling median of the rolling std over ~10 days), so a
   genuinely low-scatter orbit isn't mistaken for a gap and a
   high-scatter orbit's real gaps aren't missed. A point is flagged as
   "inside a gap" if its rolling std falls below a fixed fraction
   (default 0.2) of this local baseline, for at least a minimum run
   length (default 10 points) to reject momentary noise dips.
3. The light curve is split into individual-orbit segments at these
   identified gap centers (falling back to a nominal evenly-spaced
   boundary, flagged low-confidence, if no convincing gap is found near
   an expected boundary — e.g. because a flare masks the interpolation
   signature there).
4. Each orbit's flux scatter (gap points excluded) and median rolling std
   (gap points included) are compared across all orbits; orbits with
   anomalously high or low scatter, or anomalously low median rolling std
   (indicating a mostly-interpolated segment the gap search itself
   missed), are flagged and can be dropped.
5. Orbits are recombined into one timeseries, optionally restricted to a
   hand-picked subset of sectors — used to deliberately degrade a long,
   mostly-complete SMARTS baseline down to a sparser, more realistic
   TESS-like observing pattern for testing.
6. The result is regridded onto a fixed-cadence (1800 s) grid, with
   missing cadences represented as NaN (not dropped, not interpolated) —
   see Section 3 for why this representation matters.

Real TESS light curves do not need gap recovery: `tess_lc.py` normalizes each sector and places it on an even grid, with gaps kept as NaN.

This gap-recovery step is itself somewhat delicate (thresholds for what
counts as a "gap" vs. genuine low-scatter data) and has been visually
validated (gap detections overlaid on real light curves) but not
systematically characterized (e.g. false-positive/negative gap-detection
rate across a large sample). Worth a validation figure in the paper if
this preprocessing step is described in any detail.

---

## 3. Autocorrelation function computation 🟢

Real TESS-like light curves are evenly cadenced but gappy (NaN at missing
timestamps). A standard FFT-based autocorrelation
(`ifft(fft(x) * conj(fft(x)))`) is undefined in the presence of NaNs (a
single one propagates through the whole transform), and the two common
workarounds both have real drawbacks for this application: linear
interpolation across gaps injects a fabricated trend that can bias the
ACF, particularly for the multi-week dropouts common in real TESS data;
restricting to the single longest gap-free segment is often shorter than
even one stellar rotation for realistically gappy targets, especially
short-period ones.

**Masked-FFT autocorrelation.** Let $f_i$ be the flux at cadence $i$,
valid (finite) or not, and let $\bar{f}$ be the mean of the valid points
only. Define

$$x_i = \begin{cases} f_i - \bar{f} & \text{if } f_i \text{ valid} \\ 0 & \text{otherwise} \end{cases}, \qquad m_i = \begin{cases} 1 & \text{if } f_i \text{ valid} \\ 0 & \text{otherwise} \end{cases}$$

Zeroing (rather than dropping) invalid points means any pair $(i, i+k)$
where either point is invalid contributes exactly zero to a raw
autocorrelation sum, rather than `NaN`. Compute, via FFT (zero-padded to
avoid circular wraparound):

$$\text{raw\_ACF}(k) = \sum_i x_i \, x_{i+k}, \qquad N_\text{valid}(k) = \sum_i m_i \, m_{i+k}$$

$N_\text{valid}(k)$ — obtained by autocorrelating the validity mask
itself, the same way — counts exactly how many valid $(i, i+k)$ pairs
contributed to the raw sum at each lag. The gap-corrected ACF is then

$$\text{ACF}(k) = \frac{\text{raw\_ACF}(k)}{N_\text{valid}(k)}$$

normalized so that $\text{ACF}(0) = 1$. Both sums are computed via FFT in
$O(N \log N)$; the whole procedure adds no meaningful cost over the naive
(gap-incapable) version.

**Truncation.** The returned ACF is truncated at whichever comes first:
(a) a fixed fraction of the full baseline (default 0.7), or (b) the first
lag at which $N_\text{valid}(k)$ falls below a fraction (default 0.3) of
$N_\text{valid}(0)$ and does not recover — beyond that point the ACF value
is an average over too few surviving pairs to trust, which matters far
more for gappy data than for a contiguous light curve. The lag where this
happens is the ACF's **reach**, $R$. (The guessing methods look first at a
shorter view, 1/3 of the baseline, and add longer periods from the full one.)

**Period limits.** Both depend only on the time sampling, never on the flux (`coverage.searchable_range`).
- *Longest:* $P_\text{max} = R/2$ (D4, 2026-10-22). For contiguous data $R \approx 0.7$ of the baseline, so $P_\text{max} \approx 0.35$ of it:
  about 9 d for one TESS sector, 25 d for a 71-d Roman season and 120 d for an unbroken year. Longer candidates are recorded but not
  fitted; success beyond the limit was zero in every test.
- *Shortest:* $P_\text{min} = \max(6 \times \text{cadence}, 1\ \text{hour})$ (Rae, 2026-12-22): 0.125 d at 30 min, 0.050 d at Roman's 12.1 min,
  1 hour at 10 min or faster. It applies to the candidates and to the fitted period.

---

## 4. Candidate period generation 🟡

Seven methods, each proposing a short ranked list of candidate periods
from a different lens on the data. Three run by default (Sections 4.1-4.3); the others are opt-in. In 4.2 and 4.3,
half of each method's slots go to the strongest peaks and half to the peaks that stand out most from their local surroundings, so
slow noise cannot fill the list and hide a short period (T5, 2026-11-11). **None of them checks a candidate
against the ACF's actual shape, and none does any curve fitting** — that
distinction (candidate proposal vs. evaluation) is central to the design;
see Section 1 and Section 6.1.

### 4.1 Pairwise ACF-peak-spacing histogram 🟢

Local maxima of the ACF are found (`scipy.signal.find_peaks`), excluding
a small buffer around lag zero (always a trivial peak) and using an
adaptive prominence threshold ($5\times$ the standard deviation of the
ACF's second difference — see Section 6.2 for why this needed to be
adaptive rather than fixed). For $m$ found peaks at lags $x_1 < \dots <
x_m$, every pairwise positive difference $x_j - x_i$ ($j>i$) is computed
and histogrammed. Each local maximum ("bump") in that histogram is a
candidate period, ranked by histogram count.

This ranking is structurally resistant to harmonic ambiguity: if the
peaks are (approximately) evenly spaced at the true period $P$, spacing
$P$ is supported by up to $m-1$ pairs (every adjacent pair), spacing $2P$
by only $m-2$ pairs, spacing $kP$ by $m-k$ pairs — support strictly
decreases with harmonic order, so simple count-ranking favors the
fundamental without needing any further cross-validation. This replaced
an earlier, more complex candidate-scoring scheme (see Section 6.1) and
is one of the more defensible individual design choices to describe in
detail in a methods section, since the resistance-to-harmonics property
follows directly and provably from the counting argument rather than
being empirically tuned.

### 4.2 Lomb-Scargle periodogram 🟢

Standard Lomb-Scargle periodogram of the light curve itself (`astropy`,
standard normalization), independent of the ACF entirely. Local maxima
ranked by power. Deliberately coarse frequency sampling
(`samples_per_peak=1`, down from `astropy`'s usual finer default) since
this stage only needs to localize a candidate to be refined later by the
joint fit — see Section 6.3 for the empirical justification.

### 4.3 FFT of the ACF 🟢

The ACF's own quasi-periodicity is treated as a signal: the ACF is
Hann-windowed, zero-padded (`oversample=4` by default, purely to
interpolate the power spectrum onto a finer grid for more precise peak
localization — it adds no new information), and Fourier-transformed.
Local maxima of the resulting power spectrum, in period space, are ranked
by power.

### 4.4 Global Wavelet Power Spectrum (opt-in) 🟡

Not run by default (requires gap-free flux; more expensive than the three
methods above). The light curve is cross-correlated with a complex Morlet
wavelet across a log-spaced grid of trial periods, producing a
time-resolved period-power surface; time-averaging that surface gives the
Global Wavelet Power Spectrum (GWPS). Distinct candidate peaks are
extracted by iteratively fitting a single Gaussian (in log-period space)
to the tallest remaining GWPS feature and subtracting it, following the
approach used in the wavelet stage of the Santos/ROOSTER pipeline
(Breton et al. 2021; see also García et al. 2014). Unlike the other
methods, this one retains time information (candidates whose periodicity
is present only during part of the baseline could in principle be
distinguished from persistent ones via the full 2D surface), though this
capability is not yet used downstream — only the time-averaged GWPS feeds
candidate generation currently.

### 4.5 Short-period-focused variants (opt-in) 🟡

*Since T5's slot sharing (above), these are not needed in the default pipeline.*

Added specifically to address weak recovery of periods below ~10 days
(Section 6.5). Three variants:

- **`guess_lombscargle_short` / `guess_acf_fft_short`**: the same two
  methods above, restricted to a short-period search band (default
  $\leq 15$–50 days, evolving) *before* ranking, so a genuine short-period
  peak only has to out-compete other short-period candidates rather than
  every longer-period feature in the full spectrum.
- **`guess_acf_fft_highpass`**: the flux is high-pass filtered (a
  centered rolling-mean trend is computed at a given window scale and
  subtracted) *before* the ACF and its FFT are computed, at several
  window scales in parallel (current defaults span 2–40 days). Removing
  slow variability keeps a weak short-period signal from being dominated
  by a stronger longer-timescale trend in either the ACF or its
  spectrum. Shorter windows filter more aggressively and can measurably
  attenuate real signal at periods comparable to or longer than the
  window itself — accepted deliberately, since this method's output is
  only ever one contributor to a larger candidate pool evaluated
  independently by several other methods (see Section 1); a period this
  method smooths away is exactly the kind of signal a method that never
  touches the light curve's trend is left to supply.

Empirically (small test batch, 🔴 not yet validated at scale): neither
addition flips a hard case from a clean miss to a clean hit at a strict
tolerance, but both measurably improve *how close* candidates land to the
true period, and `guess_acf_fft_highpass` is currently the strongest
single contributor among the four short-period-focused/optional methods.
One tested case (period comparable to ~5-6 cadence samples) appears
unrecoverable by any periodogram-based method regardless of range
restriction or filtering — a fundamental sampling-resolution limit, not a
search-strategy problem.

---

## 5. Joint comb-of-parabolae fit 🟢

This is the core methodological contribution and the part most worth
describing carefully and precisely in the eventual paper.

### 5.1 Model

For a candidate period $P$ and phase $t_0$ (the lag of the first, $n{=}0$,
expected peak), a window is built around each expected peak location
$t_0 + nP$ for harmonic index $n = 0, 1, \dots, N_\text{peaks}-1$, each
spanning $\pm(\text{window\_frac}) \times P$ (default window\_frac $=
0.25$, i.e. a half-width of one quarter-period) around its center, clipped
to the ACF's available lag range. **These windows — which points are
included in the fit — are frozen before optimization begins** and are not
re-derived as $P$/$t_0$ are refined during the fit; only the parabola
parameters and the shared $P$/$t_0$ vary.

Within window $n$, the model is a downward-opening parabola:

$$\text{ACF}(\ell) \approx h_n - A_n (\ell - c_n)^2, \qquad A_n \geq 0$$

where $\ell$ is lag, $h_n$ and $A_n$ are that window's free height and
curvature parameters, and the center $c_n$ is **not independently free**
— it is algebraically tied to the shared $P$ and $t_0$:

$$c_n = t_0 + nP + \delta_n, \qquad |\delta_n| \leq (\text{jitter\_frac}) \times P \ \ (n>0)$$

$P$ and $t_0$ are single parameters shared across every window in the
fit; this tying is what makes "evenly spaced" a hard structural
constraint on the model rather than a property checked after an
unconstrained fit. $A_n \geq 0$ is a hard bound enforcing "opens
downward" (a genuine ACF peak, not a trough) independently for every
window. The small per-window jitter term $\delta_n$ (default bound
5% of $P$, $n>0$ only — the $n{=}0$ window's center is $t_0$ exactly)
tolerates gentle real period drift (differential rotation, spot
evolution) without abandoning the tied structure.

### 5.2 Optimization

The default solver works in closed form (since 2026-11-15; variant `local_evo_l0x` since 2026-12-22):

1. Each window gets its own weighted quadratic fit. If it opens downward with its vertex inside the window, the vertex is a local peak position.
2. $P$ and $t_0$ come from a robust line fit $c_n = t_0 + nP$ through those positions (iteratively reweighted, soft-L1).
3. Each tooth is centred on the comb, plus its own offset clipped to the jitter bound.
4. With the centres fixed, $h_n$ and $A_n \geq 0$ follow from a linear least-squares fit in each window.

Residuals are weighted by the number of valid pairs at each lag. The tooth at lag 0 is left out of the outlier rejection and of the
mean-height check, because ACF(0) = 1 says nothing about $P$. A trailing run of teeth with no peak (the signal has decayed) is dropped.
The original solver, a joint `lmfit` `least_squares` fit with a `soft_l1` loss, is kept as variant `lsq`; the closed-form solver
is about three times faster at equal or slightly better success.

$P$ is bounded to $P_0 (1 \pm 0.3)$ around the candidate's initial value, so the fit can refine a candidate by up to 30%. That is also
the tolerance for calling a raw candidate "close enough" to be recovered downstream (see Section 4.5).

### 5.3 Iterative peak rejection

After each fit, every window's residual RMS is computed. If the worst
window's RMS exceeds the median RMS across all currently-included windows
by more than a robust-scaled threshold (default $4\times$ the
MAD-based $\hat\sigma = 1.4826 \times \text{MAD}$), and dropping it would
not reduce the window count below a required minimum, that window is
removed and the fit is redone. This repeats up to a fixed number of
iterations (default 3). This is a simple RANSAC-style cleanup: a single
cycle disrupted by a flare, a data gap, or genuinely anomalous starspot
behavior can otherwise degrade the shared $P$/$t_0$ fit for every other,
otherwise-good window.

---

## 6. Candidate arbitration and reliability assessment 🟢

### 6.1 Why fit *every* candidate rather than pick one upfront

Early in development, each candidate-generation method attempted to
self-validate by scoring its own candidates against the ACF (a cheap
weighted-average "comb score"). This was found to be gameable: a coarse
comb touching only a handful of the tallest ACF points could score
deceptively well, favoring harmonics of the true period over the
fundamental. The current design instead treats every candidate from every
method identically: none are pre-filtered by a cheap heuristic, all are
fit with the full joint model above, and comparison happens only on that
equal footing.

### 6.2 Adaptive vs. fixed thresholds

More generally, several thresholds in this pipeline were found to need
adaptive (data-scale-relative) rather than fixed definitions to
generalize across the very different noise/amplitude regimes real
targets span — the ACF peak-finding prominence (Section 4.1) is the
clearest example, but the general principle (do not hard-code a threshold
in the ACF's or periodogram's native units; scale it to that specific
light curve's own noise level) is a recurring theme worth stating once,
generally, in a methods section rather than case-by-case.

### 6.3 Reliability gates

A fitted candidate must pass **all** of these to be eligible (`fit_rotation_period`; thresholds of the default variant):

1. **Enough peaks.** At least 4 teeth survive the fit, or as many as fit in the ACF's range if that is fewer (never below 2).
2. **Mostly real bumps.** At least 80% of the fitted heights $h_n$ are positive. A comb can otherwise reach a small reduced $\chi^2$ by
   following the ACF's smooth decay through zero. Found empirically.
3. **Tall enough.** The mean of $h_n / \sigma_\text{ACF}$, without the lag-0 tooth, is at least 1.02.
4. **In the right place.** For at least 60% of the teeth (lag-0 tooth excluded), the local peak lies within $0.05\,P\sqrt{n}$ of the comb.
   The tolerance grows with $n$ because spots drift.
5. **Half-lag check.** The ACF must be higher near every $kP$ than near $(k - \tfrac12)P$, for $k = 1$ to 6 in range, or higher by at least
   0.1 on average. True periods have troughs at half-lags; red noise does not. (T18, 2026-10-14.)
6. **Few-peak guard.** If gate 1 was relaxed, the ACF near $P$ must also reach 0.4.

**Evolving-spot route** (P83; default since 2026-12-22). When spots live only a few rotations, later ACF peaks fade and drift, and gates 4 and 5
fail for correct periods. A candidate that fails either one still passes both if its first 2 half-lag differences exceed 0.04 and at least 60% of
its first 4 teeth are in place. The other gates still apply. It added 54 successes over the four dev runs, with 3 and 1 more wrong answers
on set B (full-year and assigned) (`reports/2026-12-15_p83-evolving-spots/`, `reports/2026-12-22_v10-refresh/`).

Among candidates that pass, the lowest reduced $\chi^2$ wins. If another passing candidate lies near twice or half that period, a separate guard decides
between them from the heights of the shorter comb's in-between teeth, because reduced $\chi^2$ favours $P/2$ (Section 6.4).
**If no candidate passes, no period is returned** (`success = False`), with the reasons recorded. This is a deliberate
stance for an automated, large-scale pipeline: a silently wrong period costs more downstream than a flagged non-detection, and the
"least bad" of a set that all failed basic checks is not meaningfully more likely to be right.

### 6.4 Model-independent cross-checks (optional diagnostics)

Two further diagnostics are available (not part of the gating logic
above; computed on request, e.g. as ML features or for manual inspection)
specifically because they evaluate a candidate through a different lens
than the joint fit's own $\chi^2$ and can catch failure modes redchi
cannot.

**Phase Dispersion Minimization** (Stellingwerf 1978). For a candidate
period $P$, the light curve is folded (phase $= (t \bmod P)/P$) and
binned into $M$ phase bins. The statistic

$$\theta = \frac{\sum_j (n_j - 1) s_j^2}{(N - M)\, \sigma_\text{total}^2}$$

(where $s_j^2$ is the variance within bin $j$, $n_j$ its point count, $N$
the total point count, $\sigma_\text{total}^2$ the full light curve's
variance) approaches 0 for a correctly-folded, genuinely periodic signal
and approaches 1 for an uninformative period. Critically, this statistic
is evaluated **directly on the light curve**, with no ACF or parabola
model involved at all — a genuinely independent check.

A practical subtlety, discovered empirically: $\theta$ is far less
forgiving of period imprecision than the joint fit's own $P$ is, because
folding accumulates a period error over every cycle in the baseline
(order $1/N_\text{cycles}$ precision is needed just to avoid smearing the
fold into incoherence for a baseline of $N_\text{cycles}$ rotations),
whereas the comb fit only ever evaluates a handful of narrow local
windows and barely notices a comparable error. $P$ must therefore be
locally refined (a fine grid search around the joint fit's own $P$,
minimizing $\theta$) before this diagnostic is meaningful.

**Case study demonstrating why this diagnostic matters** (synthetic test,
not yet observed in real data, but constructed from a real, documented
astrophysical failure mode — the "double-dipping" problem, e.g. Basri &
Nguyen 2018): two unequal starspot groups 180° apart in longitude produce
a light curve that is exactly periodic at both the true period $P$ and at
$P/2$. When the two spot groups have sufficiently different depths (test
case: one 55% the depth of the other), *every* candidate-generation
method's top pick, and the joint comb fit's own reduced $\chi^2$, favor
the wrong ($P/2$) period — by roughly 50$\times$ in $\chi^2$ in the tested
case. This has a structural explanation, not just a numerical
coincidence: at half the true period, the comb-fit windows are also half
as wide, so a comb finds it structurally easier to fit tightly regardless
of whether $P/2$ is the physically correct period. $\theta$, computed on
the full folded light curve, is *not* fooled the same way: it is lower
(better) for the true $P$ than for the $P/2$ alias, because folding on
$P/2$ forces the two unequal-depth dips to overlap into the same phase
bin, which a variance-based statistic penalizes directly. This is a clear
example of a case where the joint fit's own goodness-of-fit is
structurally biased in a way an independent, model-different diagnostic
is not — worth a figure in the eventual paper.

**Composite-spectrum peak prominence** (G$_\text{ACF}$/H$_\text{ACF}$,
following the Santos/ROOSTER convention, e.g. Ceillier et al. 2017): read
directly off the raw ACF (not the fitted parabola) at the true local
maximum nearest a candidate's fitted peak location. $G$ is that maximum's
height; $H$ is its prominence relative to the mean of its two flanking
local minima. This is deliberately independent of the joint fit's own
fitted height (which comes from a parabola constrained by the tied
comb structure and can, in principle, be pulled slightly away from the
ACF's actual local peak) — comparing the two is itself a useful
diagnostic for whether the tied structure is distorting an otherwise
genuine peak.

### 6.5 Documented weak points

For completeness/honesty in an eventual limitations section: the main ones as of 2026-12-22 are spots that live only a rotation or so,
slow rotation in real TESS data (nothing beyond 20 d was recovered on the unlocked validation stars) and trends tied to TESS's 13.7-d orbit; very
weak-signal targets (rotation amplitude small relative to noise) are
correctly *not* recovered by the gating logic in Section 6.3 rather than
being force-fit, but that means the pipeline's honest non-detection rate
on such targets has not been separately characterized from its
true failure rate — worth distinguishing carefully in any eventual
completeness/recovery-rate analysis, since "gates correctly triggered on
an undetectable signal" and "pipeline failed on a detectable signal" are
very different claims about the method's performance.

### 6.6 Checks for second periodic signals (for the paper) 🟡

**Decision (Rae, 2026-12-23): second periods stay out of the training stars for now.** This section records the checks behind that, so the paper can
describe them. Everything was done on real light curves; no signals were injected.

- **Definition.** A repeatable signal that remains after the main period, its harmonics and slow variation are removed, differs from the main period
  by a factor of 1.3 or more, and is not a harmonic, alias or instrument period. "Clear" means a peak at least 3 times its surroundings.
- **Literature.** Published rates run from 2% to 77% of periodic stars, mostly because definitions differ; 2-17% when the periods must be well apart.
  No study found gives the share caused by neighbours for ordinary TESS rotators.
- **Our rate.** 30 of 477 known rotators (6.3%, 95% range 4.4-8.8%) show a clear second signal in PDCSAP between 0.1 and 12.3 d. False alarms: 1 of 557
  quiet stars not used to set the limit.
- **Where the 30 come from.** 19 traced to a neighbour with the same period; 5 gone in Kepler with no source identified; 3 not among the periods K2 found
  for the star; 1 unclear in Kepler; 2 not tested. None is confirmed as the star's own.
- **Kepler check.** Of the 25 clear cases in the Kepler field, 24 are gone in Kepler's 4-arcsec pixels and 1 is unclear. Main periods are about as strong in
  both missions (median ratio 1.13), which serves as the control.
- **Neighbour check** (20 matched neighbours: the 19 and one found in SAP only). The period is in Gaia's measurements of the neighbour in 20 of 20 and in its
  own Kepler light curve in 8 of 8 usable; the timing agrees over 1-5 years in 16 of 19; the neighbour is bright enough in 19 of 20.
- **Can the search find real ones?** It recovers the known second period in 9 of 12 K2 stars like our rotators, and in 30 of 67 overall (most are fainter).

**State these limits with the result:**
- The 6.3% is not blind. The first rules gave 18.7%; a rule against leftovers of a changing main signal (10.3%) and the "clear" grade (6.3%) came after
  seeing results. The Kepler, K2 and neighbour rules were fixed before their light curves were opened, apart from the additions the report names.
- The rotators are preselected: the Kepler list leaves out most flagged close binaries and pulsators. "None confirmed" holds for these stars, not for TESS
  stars in general.
- Periods closer than a factor of 1.3, and long second periods, are poorly tested.

**Before citing:** several sources were read only in part; `docs/BIBLIOGRAPHY.md` gives the depth for each ("Stars with more than one period").
**Reports:** `reports/2026-12-22_p174-two-signal-literature/` and `reports/2026-12-22_p174-two-signal-real-stars/` (branch
`claude/focused-easley-3859af` until merged).

---

## 7. Not yet covered in this document

*Refreshed 2026-11-11 (P30). The items below now exist in code and reports but don't yet have a methods-style
write-up here.*

- **The candidate ranker** 🟡. XGBoost learning-to-rank (`rank:ndcg`; `claude_files/ranking_model.py`, `tools/train_ranker.py`), one query per
  star, every candidate as a document (gate-failed ones included, with the gates as features), graded labels (2 correct, 1 diffrot,
  0 other), folds grouped by noise source. A second, star-level model decides whether to answer. Adopted version: P62, trained on SMARTS (2026-12-14).
  On clean dev stars it beats the hand gates; on real TESS SAP light curves it does not (48 right and 28 wrong of 190, against 47 and 18), so it is
  not part of the default pipeline (`reports/2026-12-14_p64-ranker-tess/`). The next one is meant to train on injected spots in real quiet
  stars (P99, P139). `FEATURE_DOCUMENTATION.txt` remains the feature reference.
- **Recovery statistics on representative samples** 🟡. Dev sets A and B (`dev_medium_clean_v3`, 851 stars; `dev_medium_b_clean_v2`, 996) and
  `benchmarks/scorecard.py` give recovery per period bin, coverage class, noise class and detectability; the 3,000-star holdout is still unscored.
  A validation set of 480 real TESS stars exists since 2026-11-19 (P27), 30% of it locked. No corpus-scale (~1M) statistics exist.
- **Completeness / reliability characterization** 🟡. Partly done: T26 defines a per-star detectability
  D_band·√N_cyc (injected-signal strength against the noise on rotation timescales) and shows outcome against it,
  and scorecard v4 has a completeness map in period and coverage. A paper-ready completeness/reliability figure
  (recovery vs period, amplitude, noise and coverage, plus false-positive rate at a stated non-rotator prevalence)
  hasn't been made; the "headline card" proposal (P28) would fix its definitions.
- **The ranker and the population period prior** 🟡 (design agreed with Rae 2026-12-15; P91, D6; not yet implemented).
  A supervised ranker absorbs a period prior only if (a) its training periods are unevenly spread in some coordinate and (b) its features expose
  that coordinate. Both hold today: `log_period` (and the redundant `period`) are features, and the training sample is stratified in period bins
  that are 1 dex wide at the short end and 0.18 dex at the long end, with unit weights. (SMARTS itself is uniform in linear P, which in log P is
  steeply weighted to long periods.) The prior shows up in the decision that matters most, P vs P/2 vs 2P, as a lean toward the longer or the shorter
  candidate, and it differs between surveys, so a general tool should not carry it.
  - *Period's two roles.* As context, period changes how other features should be read (fast and slow rotators can look different); trees learn
    this as interactions. As a prior, its main effect says which periods are common. Removing the feature removes both; reweighting the training
    stars to a flat distribution leaves the main effect nothing to learn while the interactions survive.
  - *Why log-flat.* Harmonic confusions are multiplicative, so they are fixed offsets in log P. If true periods are log-uniform, a candidate pair
    (x, 2x) is equally likely to be (true, double) or (half, true), so training cannot teach a preference for either. Other distributions break this
    symmetry. It still breaks near the edges of the training range (near 0.1 d, 2x is likely and x/2 is not), so the weighted range should extend
    past the range we score. No prior is truly uninformative; the point is a stated, defensible choice.
  - *Prior versus physics.* How often stars have period P is the population prior and differs by survey. What a star with period P looks like
    (spot evolution, amplitude) is physics in days, which the ranker should learn, but in SMARTS it is a modelling assumption: spot lifetimes are set
    in units of P (1-10 P) and spot counts grow with P (P81), so period interactions learned from SMARTS need not hold for real stars.
  - *Test.* Per-bin success and alias rates should not change when the test set is reweighted to a different period distribution; only the overall
    average should. A survey prior, if wanted for a catalog, is applied afterwards as an explicit step on calibrated scores.
