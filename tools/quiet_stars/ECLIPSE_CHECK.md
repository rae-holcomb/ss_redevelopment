# Eclipse recheck of the quiet-star pool (P138): rules fixed before any calibration number was seen (2026-12-22)

**Question:** which of the 2,807 passing stars of `p113_spoc_quiet_stars.csv.gz` show eclipses that the old box search missed?
The check is `claude_files/eclipse_screen.py`. It is separate: no class, list or pipeline default changes. It only produces a list of suspects to look at.

**Stars used to set and test the limits**

| Set | Tuning half | Judging half |
|---|---|---|
| Known EBs with TESS-SPOC files (P135 split; 79 / 80) | `tune` | `judge` |
| Quiet stars: 600 of the 1,493 pool stars in `data/p139/lc`, seed 138, alternate halves | 300 | 300 |
| Dips put into those quiet stars, one version per star, same dips in SAP and PDCSAP | 300 | 300 |

Injected dips: trapezoids averaged over the exposure; depth 0.05-10% (log-uniform); period 0.5-60 d (log-uniform); duration 0.12 d x (P / 3 d)^(1/3) x 0.5-1.3; half of them with a
secondary of 0.1-1 times the depth at phase 0.5. They miss what PDC does to real eclipses; the known EBs cover that.

**Choosing the limits (tuning half only)**
1. Among all grid points of `eclipse_calibrate.py`, keep those flagging at most 3% of the 300 quiet stars (about 85 suspects in the full pool, few enough to look at one by one).
2. Take the one that finds the most tuning stars: share of known EBs without contact systems plus share of injected dips that have at least two eclipses in the data.
   Ties: the higher `pair_snr`, then `fold_snr`, then `single_snr`.
3. The star removed by hand, TIC 233738966, must be flagged. If not, stop and rethink.
4. Commit the limits, then run the judging half once. It measures; it does not change the limits.

**Reading the numbers.** The quiet stars come from the pool, so some may be real binaries: the flagged share is an upper limit on false flags. The same check on the light curve turned upside
down gives a second estimate that no eclipse can touch.

**Full run.** All 2,807 passing stars plus TIC 233738966 as a control; the 600 calibration stars are run again like the others. Suspects are then judged by eye: clear eclipses, doubtful, or
artefact. Dips that other pool stars on the same camera and CCD show at the same time are marked. Nothing is removed from the pool.

## Changes after the first tuning run (2026-12-22, tuning half only, before judging and before the full run)

- **First try: no grid point flagged fewer than 3% of the quiet stars** (lowest: about 10%). Cause: scattered light puts dips into the SAP flux of many stars at the same times. PDCSAP blanks those cadences.
- **Change:** both fluxes now drop every cadence with one of SPOC's `hard` quality flags, scattered light included. The flags do not depend on the star's own flux, so they do not remove eclipses as such.
  The calibration quiet stars were read again from Data_Vault with this mask. The 3% rule and the grid did not change.
- **Limits by the rule** (now the defaults of `eclipse_screen.Limits`): pair S/N 10, fold S/N 10, fold ratio 1.25, single S/N 25, SAP limits 3 times higher. The pair and single ratios made no difference (exact ties),
  so they keep their starting values, 1.5 and 2. The rule for ties had not covered them.
- Tuning half at these limits: 3.0% of 300 quiet stars, 98% of 62 EBs without contact systems, 69% of 265 injected stars with at least two eclipses.
