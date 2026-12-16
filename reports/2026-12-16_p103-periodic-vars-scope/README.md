# P103: can the pipeline find all periodic variables?

**Date:** 2026-12-16 · **Author:** P103 scoping session (data-auditor role) · **Branch:** `claude/p103-periodic-vars-scope-493134` · **Status:** draft

## TL;DR
- **Detached EBs are declined, not missed.** On 33 TESS EBs the right period is proposed for 28 but passes the comb gates for 8. 21 are declined, 19 of them with P_orb > 3 d: narrow eclipse ACF spikes fail the parabola-tooth gates. No clipping; eclipses survive (median depth kept 0.82).
- **Probe, 30 stars:** 14/19 pulsators correct; 8/8 contact, ellipsoidal and near-equal EBs at P_orb/2 (the label rule); 0/3 detached-unequal EBs.
- **Short-period floor ≈ 6 × cadence:** 0.125 d on TESS's 30-min grid, 0.05 d on Roman's. Recommend a cadence-dependent floor now and a 10-min pass later.
- **EB mix (TESS):** 56% detached-unequal, 21% contact/ellipsoidal, 13% near-equal.
- **P99:** EBs and pulsators are positives (`is_nonrotator` makes them negatives today); class-aware `label_period`; train on gate-failing candidates; real Prša EBs plus a two-Gaussian injector.
- **Your calls:** gates vs ranker for EBs; the near-equal label; the floor.

## Question / goal
Task P103 (`docs/TASKS_PROPOSED.md`): before P99's training-set design is fixed, find what in the pipeline assumes rotation and what breaks for EBs and in-scope pulsators. Rae's decisions of 2026-12-16 set the scope and labels:
- detached EBs with unequal eclipses are labelled P_orb, and contact/ellipsoidal EBs P_orb/2;
- Tier-1 pulsators are in scope;
- variables out of range are labelled "decline, out of range".

No goal in `benchmarks/goals.json` is involved. No method change was made, and no protected file was touched.

## What I did
1. **Audit.** Read `claude_files/` (loaders, `guesses.py`, `comb_fit.py`, `acf_utils.py`, `coverage.py`, `ml_features.py`, `ranking_model.py`, `evaluation.py`) and `benchmarks/scorecard.py`, `tools/build_feature_tables.py`. The result is the table under "Audit".
2. **Existing evidence, no new compute.** The scorecard run `tessval_v1_sap_eb` (main `runs/tessval_v1_l0x_sap_eb/`, current comb variant) covers the 33 Prša+2022 EBs in the unlocked 70% of `tess_validation_v1`.
   - `tools/audit/p103_tessval_eb.py` turns it into per-stage outcomes and measures eclipse depth on native cadence vs the 30-min grid, from the SAP files.
   - Only aggregates are committed (`data/tessval_eb_summary.csv`, `_gates.csv`, `_depth.csv`). The per-star table stays in the main checkout's gitignored `data/p103/`, as do the per-star catalog tables written by `p103_eb_share.py`.
3. **EB share.** `tools/audit/p103_eb_share.py` uses two catalogs:
   - OGLE bulge `ecl.dat`/`ell.dat`/`ident.dat` (Soszyński+2016): 444k stars at 0.1–100 d, with subtype and both eclipse depths;
   - Prša+2022 TESS EBs: 4,572 stars, with `Morph` and polyfit depths.
4. **Probe: round 1, 5 stars; round 2, 25 stars (Rae's OK via the coordinator).** The unchanged pipeline, run exactly as `score_one_star` calls it (`tools/audit/p103_probe.py`).
   - TESS stars from Gaia DR3 variability tables, matched to TIC with Tmag ≤ 11 and contratio < 0.2, none in `tess_validation_v1` (`tools/audit/p103_select_probe.py`). Round 1 downloaded 6 TESS-SPOC files (1.9 MB) and round 2 downloaded 59 (49.7 MB, twice my ~25 MB estimate because the two CVZ giants needed a year of sectors): ≤ 4 sectors per star, 13 for the giants. All are in main `data/p103/tess/`.
   - Round 2 added 3 Prša+2022 EBs outside the validation set: contact, `Morph` > 0.9, and detached with unequal eclipses. WG6 objects got their label rule from the OGLE depth ratios.
   - WG6 Roman objects (improved noise, F146, season 1, dev split) were read in place from the drive.
5. **Figures.** `notebook.ipynb`, written by `build_notebook.py`.

## Results

### Audit: every rotation assumption
| # | Where | What it assumes | Breaks EBs? | Breaks in-scope pulsators? | Likely fix |
|---|---|---|---|---|---|
| A1 | `tess_lc.py:70-114` (quality mask), whole repo grep | **No sigma clipping anywhere.** Only SPOC quality bits and non-finite cadences are removed. | No: eclipses survive (Fig. 3) | No | Leave alone. Any clipping added later (P99 injection, quiet-star screen) must be upper-side only or skip known EBs. |
| A2 | `tess_lc.py:117-130` `_regrid_mean`, `:132` `timestep=1800` | 30-min bin average (10-min and 200-s sectors are binned down) | Mildly: median depth kept 0.82, and lower for short eclipses (Fig. 2, col. 1) | Delta Sct amplitude: sinc loss ~3% at 0.12 d | Leave for EBs. For delta Sct see A6. |
| A3 | `preprocessing.py:228,318` `split_lightcurve(flag_n_mad=5)` | Flags SMARTS orbits whose scatter is an outlier | Could flag orbits that contain deep eclipses | Not likely | SMARTS path only; P99 uses `tess_lc`. Check only if SMARTS loaders are reused for EB injections. |
| A4 | `guesses.py:341` (min_lag 3 dt), `:509-512`, `:636-639` (min P = 4 dt, max = B/2); `coverage.py:503-510` (`PMIN_CADENCES=4`, `REACH_PERIOD_FRAC=0.5`) | Shortest searched period 2 h on the 30-min grid; longest R/2 | No | Search: no (every short star was proposed). But the recorded `p_min` = 4 dt (0.083 d) **understates the real floor**, which is ~6 dt (A6). Miras are beyond R/2 and are declined, which matches "decline, out of range". | **Check:** make `p_min` 6 dt so the out-of-range label is honest (see A6). |
| A5 | `comb_fit.py:2663` sanity filter `P0 > 2 dt`, ≥ 2 teeth | — | No | No | Leave alone. |
| **A6** | **`comb_fit.py:576-628` `_build_windows`**: window ±0.25 P, skipped if < 4 points | ACF peaks are resolved by several cadences | No | **Yes: delta Sct P < ~0.125 d on the 30-min grid gives no windows, so no fit** (probe TIC116095806, P = 0.118 d: "none of the 5 candidates could even be fit"; Fig. 6) **Round 2 confirms it is cadence, not class:** TESS 0.106 d declined, TESS 0.173 d correct, WG6 0.115 d (12.1 min) correct. | **Must change (recommended in two steps):** (1) now, a cadence-dependent floor `p_min = 6 × grid cadence`, recorded per star, with stars below it labelled "decline, out of range" in P99; (2) later, a 10-min pass for short candidates where 10-min/200-s sectors exist (S27+). See "Short-period floor". |
| **A7** | **`comb_fit.py` gates**: `mean_height_snr` (`:94`, `:269`), `frac_positive_heights` (`:104`), `half_lag_consistency` (`:2416`, `alias_metrics.py:169`), `few_peaks_height` 0.4 (`:2419`), `frac_vertex_tol` (variants `:106-220`) | **ACF teeth are broad, smooth, parabola-shaped bumps** (quasi-sinusoidal spots) | **Yes: detached EBs.** Eclipse ACF peaks are a few % of P wide, and the windows see mostly flat ACF (Fig. 5). 21/33 declined; 19 of the 21 have P_orb > 3 d. The gates that fail on the label-period candidate are `mean_height_snr` (22/26), `frac_positive_heights` (18), `half_lag` (17) and `frac_vertex_tol` (14). | No (pulsator ACFs are sinusoid-like) | **Must change.** Either an EB-aware tooth check (narrow-peak window, peak height relative to the local ACF baseline), or let the ranker score gate-failing candidates and stop hard-declining on the gates. The table already carries them; P99 must label them. Size: medium (a new gate variant, a scorecard run, the ranker features). |
| A8 | `comb_fit.py:2274-2390` factor-2 guard (`alias_ratio_threshold=0.7`) | The odd-tooth height ratio separates double-dip spots from a true P/2 | Mostly *with* the label rule: equal eclipses and contact → P/2. But the WG6 detached EB at 4.54 d with depth ratio 0.49 went to P/2, so the guard's cut is looser than the rule's 0.8 | No: every in-reach pulsator chose P, not P/2 | **Check:** the guard's 0.7 against the label rule's depth-ratio cut (0.8 used here). Rae decides the cut (Open question 2). |
| A9 | `comb_fit.py:319` `default_comb_weight = 1/(n+1)` | Spot evolution weakens later teeth | No (it only down-weights) | No | Leave alone. |
| A10 | `comb_fit.py:399` `cap_short_period_candidates(n=3)` | Short-period-family candidates are a minority | No | No sign of trouble: 3/3 gamma Dor and the above-floor delta Sct were correct | Leave alone (watch multiperiodic stars in P99). |
| A11 | `ml_features.py:820-821` (skew, kurtosis), `:56` `height_snr_slope`, `alias_metrics.py` T9 features | Spot shapes (mild skew), ACF height decaying with lag, double-dip spot aliases | Out of distribution: EBs are strongly skewed, with no decay | Strictly periodic, no decay | **Check** in P99: these become informative once EBs and pulsators are in training. No code change. |
| **A12** | **`ranking_model.py:476` `is_nonrotator = ~is_rotator`**; `:488`, `:509-565` (negative weights, per-bin thresholds); `build_feature_tables.py:255-257`, `:362` | Every non-rotator is a **negative** | **Yes**: an EB or pulsator in a table would train "decline" | **Yes** | **Must change:** negatives = stars with no truth period (quiet, noise, systematics, out of range). Add `var_class` and `label_period` columns. Size: small–medium. |
| **A13** | **`build_feature_tables.py:156`, `:230`**: relevance from `classify_period(fitted_P, true_period)`, with `RELEVANCE` including `diffrot` | One truth period, spot latitude range | **Yes**: needs the label period (P_orb or P_orb/2 by the rule), not the catalog P_orb | Multiperiodic: dominant mode only | **Must change** (P99 build): pass `label_period`; keep `p_orb` as a column. Small. |
| A14 | `evaluation.py:136` `classify_period` (single truth, `DIFFROT`), `:375` `PULSATION_WINDOWS`, `:389` `eb_outcome` lock = correct ∪ half ∪ double | Rotation truth; EBs "lock" at any factor of 2 | Too lenient under the label rule | Pulsation windows assume pulsators are negatives (P27 design) | **Propose (protected):** class-aware truth (Results, Scorecard). |
| A15 | `scorecard.py:515` (final outcome vs `true_period`), `:646` WG6 `p_score = P_phot_expected` | WG6 ECL scored at P_orb/2 **for every ECL, including detached** | Contradicts the label rule for detached ECL | — | **Propose:** `p_score` by the label rule (P_orb for NC with unequal depths). |
| A16 | `ranking_model.py:163` `log_flat_weights(lo=0.1, hi=180)` | Training range | No | No | Leave alone. |

### EB mix: how far the label rule reaches
![EB share](figures/eb_share.png)

TESS EBs (Prša+2022, 0.1–100 d, depth-ratio cut 0.8):
- 56% detached with unequal eclipses (label P_orb);
- 21% contact or ellipsoidal (`Morph` > 0.7; label P_orb/2);
- 13% detached with near-equal eclipses (they repeat at P_orb/2);
- 10% have no polyfit depths.

OGLE bulge (444k): 69%, 24% and 7%. The near-equal share drops to 8% (TESS) and 1% (OGLE) at a 0.9 cut. Short periods are dominated by contact systems, and above 10 d almost every EB is detached. Look at how the near-equal (yellow) group, which the rule doesn't name yet, changes with period.

### Stage by stage
`P` = the label-rule period (EBs: P_orb, or P_orb/2 for contact, ellipsoidal and near-equal; pulsators: P_true); `x2` = the other factor of 2 only.

**TESS EBs from the validation split (aggregates only).** Per-star validation values stay out of the repo; the per-star table is in the main checkout's gitignored `data/p103/`.

![TESS EB stages](figures/tessval_eb_stages.png)

Compare the left and middle panels: the label-rule period is proposed for 28/33 EBs, but **passes the gates for only 8**. Every star with no gate-passing truth candidate is declined (21) or wrong (1). Final answers at the label-rule period: 7/33; at the other factor of 2: 4. Above 3 d the gate column is almost all grey.

**Probe stars** (not validation stars):

![Probe stages](figures/stage_outcomes.png)

**Probe, 30 stars** (`data/probe_results.csv`; label-rule period = P_true for pulsators, P_orb or P_orb/2 by the rule for EBs):

| Group | n | At label period | Other factor of 2 | Wrong | Declined |
|---|---|---|---|---|---|
| Pulsators (RRab, RRc, gamma Dor, delta Sct, DCEP, T2CEP, CEP, red-giant SR) | 19 | 14 | 0 | 0 | 5 |
| EBs that the rule labels P_orb/2 (contact, ellipsoidal, near-equal) | 8 | 8 | 0 | 0 | 0 |
| Detached EBs with unequal eclipses (rule: P_orb) | 3 | 0 | 1 (WG6 4.54 d) | 1 (TESS 3.75 d) | 1 (WG6 9.43 d) |

The 5 declined pulsators are explained by three things, none of them pulsation physics:
- **Short-period floor (A6):** TESS delta Sct at 0.106 d and 0.118 d.
- **Reach:** the TESS T2CEP is 9.71 d on one sector, where R/2 = 9.4 d. It would be declined as a rotator too.
- **The two red-giant semi-regulars (36 d, 56 d), in the CVZ with 13 sectors:** the ACF reaches 114 d, so they are in range. But P_true is not proposed for the 36 d star, and fails the gates for the 56 d one. These are quasi-periodic, and per-sector median normalisation of SAP flux damps signals longer than a sector. This is the same long-period weakness as long rotators (D3/P79 territory), plus quasi-periodicity. Two stars can't separate the two.

### Eclipses survive preprocessing
![before/after](figures/eb_before_after.png)

The three probe TESS EBs: grey is native SAP and blue the 30-min pipeline grid. No points are removed and the eclipse is only smoothed. Over the 33 validation EBs (`data/tessval_eb_depth.csv`) the median depth kept is 0.82 and 27/33 keep ≥ 0.5. The low values come from fold smearing on multi-year baselines (a slightly-off catalog period) and from one saturated bright star, not from lost eclipses.

### Why detached EBs are declined
![ACF failure](figures/eb_acf_failure.png)

The two detached probe EBs.
- **Right, WG6 9.43 d, declined.** The ACF has tall spikes at P_orb and smaller ones from the secondary eclipse, only a few % of P wide, inside ±0.25 P parabola windows (shaded). The ACF carries the period; the tooth *model* does not fit it (`mean_height_snr` fails). The validation EBs fail the same way. On the label-period candidate of the declined ones, the failing gates are:
  - `mean_height_snr` 22/26;
  - `frac_positive_heights` 18;
  - `half_lag` 17;
  - `frac_vertex_tol` 14.
- **Left, TESS 3.75 d, "wrong".** The light curve is dominated by a ~0.67 d oscillation, with the eclipses as small dips; the pipeline reported that oscillation (0.18 P_orb). It is a real second signal (a pulsating component or a blend), not noise. The type flag (T29) will need to handle EBs with a second periodic signal.

### Reported vs true
![reported vs true](figures/reported_vs_true.png)

Probe stars only. Answers lie on P or P/2, except the TESS EB with a second signal (above). Among the 33 validation EBs, too, only one answer is off both P and P/2 (`data/tessval_eb_summary.csv`). The failure is declining, not wrong answers. That matters for the trust story: a fix that lets EBs through should not raise the wrong rate.

### The short-period floor
![floor](figures/short_period_floor.png)

On the 30-min grid a comb window has < 4 points below P ≈ 0.125 d, so half of the in-scope delta Sct range (0.1–0.2 d) is unreachable however strong the signal. A 10-min grid moves the floor to ~0.04 d, and Roman's 12.1 min already reaches it.

### Short-period floor: cadence-dependent, or fix the comb fit?
The coordinator asked this against the agreed 0.1 d scope. What the probe shows:
- **Every short star is proposed** by 5–6 methods, so Stage 1 and the period-search floor (4 dt = 0.083 d) are fine.
- **The fit fails only because ±0.25 P windows hold < 4 ACF points**, i.e. P < ~6 × cadence. The same comb fit is correct at 0.115 d on Roman's 12.1-min grid and at 0.173 d on TESS. The fit is not broken for short periods; it runs out of samples.
- Shrinking the 4-point minimum to 3 would make the parabola exactly determined: no residual, and `mean_height_snr` would mean nothing. Widening the window above 0.25 P would let neighbouring teeth bleed in. Neither is a real fix.
- **Recommendation:**
  1. Now, for P99: make the floor **cadence-dependent and explicit**. Set `p_min = 6 × grid cadence` (0.125 d at 30 min, 0.05 d at 12.1 min), record it per star (`coverage.searchable_range` already returns `p_min`; it uses 4 dt today), and label signals below it "decline, out of range", as Rae's rule already does for delta Sct below 0.1 d. No method change.
  2. Later, if 0.1–0.125 d matters: a short-period pass on a **10-min grid** for stars with 10-min or 200-s sectors (TESS S27+), run only when a Stage-1 candidate falls below the 30-min floor. That moves the floor to 0.04 d and costs ~3× ACF time only for those stars. Sectors 1–26 (30-min FFIs) stay at 0.125 d whatever we do.
- **What it costs the scope:** the agreed band is 0.1–0.2 d, and 0.1–0.125 d is a quarter of it in log period. On S1–26-only stars it is unreachable in principle.

### Ranked change list
| Rank | Change | Kind | Size |
|---|---|---|---|
| 1 | P99 tables: positives = any star with a label period; negatives = no truth period or out of range (`ranking_model.is_nonrotator`, `build_feature_tables` context) | must change | small–medium, P99 build |
| 2 | Class-aware truth columns `var_class`, `label_period`, `p_orb`, and relevance computed against `label_period` (`build_feature_tables.py:156,230`) | must change | small |
| 3 | Detached-EB recovery: an EB-aware comb gate variant (narrow tooth window from the ACF peak width; height vs local baseline), **or** rely on the ranker to rank gate-failing candidates and drop the hard gate decline | must change (approach is Rae's call, Open question 1) | medium: a method task with a scorecard before/after, which must not raise rotator wrong rates (tuning rule) |
| 4 | Cadence-dependent short-period floor `p_min = 6 × cadence`, recorded per star, with "decline, out of range" below it (A4, A6) | must change | small (a constant plus a P99 label rule) |
| 4b | Optional 10-min short-period pass for stars with 10-min/200-s sectors (P106) | later, if 0.1–0.125 d matters | small code, ~3× ACF cost for those stars only |
| 5 | Scorecard: class-aware outcome and an EB outcome (below) | propose (protected) | small |
| 6 | WG6 `p_score` by the label rule for detached ECL (`scorecard.py:646`) | propose (protected) | tiny |
| 7 | Factor-2 guard threshold vs the label rule's depth-ratio cut (A8) | check | needs the ≥30-star probe and a decision on the cut |
| 8 | Spot-shaped features under EB training (A11) | check | P99 feature importance |
| 8b | Long quasi-periodic giants (36–56 d) declined on 13-sector SAP | check, with the long-period rotator work | needs more than 2 stars |
| 9 | Clipping (none), period floor 4 dt, R/2 reach, comb weights, SMARTS orbit flags | leave alone | — |

### What this means for P99
- **Positives and negatives.** EBs and pulsators enter as positives with `label_period`; quiet stars, noise, systematics and out-of-range variables (Miras, delta Sct < 0.1 d) are negatives with no truth. `is_nonrotator` (A12) must not be used as written.
- **Candidates.** Train on all fitted candidates, including gate-failing ones (`build_feature_tables` already writes them). Otherwise the ranker cannot learn EB periods, because the gates throw them away.
- **Training EBs: recommended source.** Mostly real catalog stars, plus simple synthetic eclipses.
  - **Real:** Prša+2022 TESS EBs. 4,584 stars, with `Morph` and depth ratios that implement the label rule directly; exclude `tess_validation_v1`. They bring real morphology, spots on EB components and real systematics, at no new dependency. Gaia DR3 EBs (Mowlavi+2023, 2.2M candidates) can top up the long periods (> 10 d), where Prša is thin.
  - **Simulated:** inject a two-Gaussian eclipse model (the same family as Prša's `2g` and Mowlavi's model) into quiet stars. It is ~50 lines of numpy, has no new package, and gives controlled period, depth ratio and duration.
  - **Physical models:** `ellc` (Maxted 2016) needs a Fortran build, and PHOEBE 2 (Prša+2016) takes seconds per light curve and is a heavy install. Neither is needed for an ACF/periodogram method. Ask before installing either.
- **Pulsators.** Use real stars with catalog periods (truth catalogs below). Check each catalog period against the TESS periodogram before using it as a label: Gaia's sparse sampling gives aliases. Flag multiperiodic stars.
- **Size.** EBs are ~1–2% of TESS targets and pulsators (mostly gamma Dor/delta Sct among A–F stars) are similar. Give each class enough stars per period bin for the learning curve (P99 already plans it), e.g. ≥ 200 EBs split by label class.

### What this means for the scorecard (proposal; protected files untouched)
- A manifest column `var_class` (rotator / EB-detached / EB-contact-ell / pulsator / negative) and `label_period`, with `p_orb` kept beside it.
- `classify_period` against `label_period`. `DIFFROT` applies only to rotators.
- An **EB outcome**: `correct` at the label period, `x2` (P_orb vs P_orb/2, the other one), `other`, `decline`. It replaces today's permissive `lock` (correct ∪ half ∪ double) for P99-era runs. Keep `lock` for continuity.
- Pulsators scored as positives with their dominant period. The P27 `pulsation` outcome (pulsators as negatives) becomes a legacy outcome.

### Truth catalogs per in-scope class
| Class | TESS (P99) | Roman / bulge (WG6) |
|---|---|---|
| EB (detached, contact) | Prša+2022 (`J/ApJS/258/16`, P_orb, `Morph`, depths); Gaia DR3 EBs (Mowlavi+2023) | OGLE OCVS `ecl` (Soszyński+2016, subtype + both depths; on the drive) |
| Ellipsoidal | Prša+2022 `Morph` > 0.7 | OCVS `ecl/ell.dat` |
| gamma Dor | Gaia DR3 class `DSCT\|GDOR\|SXPHE` + `vari_ms_oscillator` `Freq1` (De Ridder+2023), checked against TESS LS | none in WG6 |
| delta Sct (≥ 0.1 d) and hybrids | Gootkin+2024 (100k TESS A–F stars, 5–24 c/d); Barac+2022 (bright delta Sct, TESS periods); Gaia DR3 ms-oscillators | OCVS `dsct` (Pietrukowicz+2020); most are < 0.1 d |
| RR Lyrae | Gaia DR3 `vari_rrlyrae` (Clementini+2023) | OCVS `rrlyr` |
| Cepheids (classical, type II) | Gaia DR3 `vari_cepheid` (Ripepi+2023) | OCVS `cep`, `t2cep` |
| Red-giant SR / OSARG < 100 d | Gaia DR3 LPV (Lebzelter+2023; VizieR `I/358/vlpv` gives `Freq`) | OGLE-III bulge `OSARGs.dat` / `SRVs.dat` (Soszyński+2013) |

**OSARG/SRV for WG6:** `tools/fetch_ogle_truth.py` reads only OGLE-IV `blg/lpv` (Miras). The OSARG and SRV lists live in the **OGLE-III** collection (`ogle3/OIII-CVS/blg/lpv/`). That is 3 files, 40 MB (`OSARGs.dat` 16.0 MB, `SRVs.dat` 2.8 MB, `ident.dat` 21.4 MB), with `OGLE-BLG-LPV-NNNNNN` IDs, so a second `BASE` and a coordinate join to anything OGLE-IV. But **WG6 ships no OSARG/SRV light curves**: its LPV set is Miras only. The list would serve only as truth for future Roman light curves or the raw OGLE-III photometry (`phot.tar.gz`, not sized).

## What didn't work
- **Gaia archive TAP joins timed out** (HTTP 408), and CDS VizieR was down. The VizieR copies of Gaia DR3 tables on the CfA mirror (`I/358/*`) worked.
- **Eclipse "amplitude" as a folded 5–95% range** misses narrow eclipses (they occupy < 5% of phase). I switched to binned folded depth (10-min native vs 30-min grid). It is still noisy where the catalog period smears a multi-year fold.

## Open questions for Rae
1. **Detached-EB recovery (P105): fix the gates, or let the ranker decide?** The ACF holds the period, but the parabola-tooth gates reject it. Option (a) is an EB-aware gate variant (a method task, judged on dev_medium so rotators don't regress). Option (b) trains the ranker on all candidates and treats the gates as features, never as a hard decline. Option (b) fits P99 directly; (a) also helps the hand pipeline.
2. **Detached EBs with near-equal eclipses** (8–13% of TESS EBs): label them P_orb/2, as their light curves repeat at it, or P_orb? And what depth-ratio cut defines "near-equal" (0.8 or 0.9)? The factor-2 guard's 0.7 already behaves like a cut.
3. **Short-period floor:** OK to make it cadence-dependent (`p_min = 6 × cadence`, so 0.125 d on TESS's 30-min grid) and label signals below it "decline, out of range" in P99? Or is the 10-min pass for S27+ stars (P106) wanted now?
4. **Red-giant semi-regulars < 100 d:** both probe giants (36 d, 56 d) were declined on a year of CVZ SAP. Keep them Tier 1, or treat them like long-period rotators until the long-period work lands?

## Reproduce
```bash
PY=/opt/anaconda3/envs/ss_openblas/bin/python
$PY tools/audit/p103_eb_share.py                      # needs the Data_Vault drive (OGLE truth) + VizieR (cached in main data/p103)
$PY tools/audit/p103_tessval_eb.py                    # reads main runs/tessval_v1_l0x_sap_eb + data/tess_validation
$PY tools/audit/p103_select_probe.py --round 1        # VizieR (Gaia DR3 I/358) + MAST TIC; cached
$PY tools/audit/p103_select_probe.py --round 2        # adds Gaia RRc / delta Sct / LPV pools and 3 Prsa EBs
for k in 1 2; do $PY tools/audit/p103_probe.py --round $k --download; done   # 65 files, 51.6 MB, into main data/p103/tess
for k in 1 2; do nice -n 15 $PY tools/audit/p103_probe.py --round $k; done   # ~10 s + ~30 s; WG6 zips read from the drive
$PY reports/2026-12-16_p103-periodic-vars-scope/build_notebook.py
$PY tools/run_notebook.py reports/2026-12-16_p103-periodic-vars-scope/notebook.ipynb
```
