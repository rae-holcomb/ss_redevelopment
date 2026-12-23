# Proposed (unfrozen) manifests

Drafts for Rae to review. They are **not** frozen and nothing scores against them yet.

| File | What | Built by |
|---|---|---|
| `p102_noise_candidates.csv.gz` | P102 quiet-star candidates: 18,978 TIC stars (Tmag 8–15) with catalogue class and reasons | `tools/quiet_stars/`; see `reports/2026-12-16_p102-quiet-stars/` |
| `p102_noise_pool_v3.csv.gz` | P102 noise pool: 14,147 drawn stars with pipeline, sectors, light-curve class and reasons (summary statistics only); pass = `quiet` + `systematic_common_mode` (9,445); `in_pool` = after the common-mode cap (4,257), weights `pool_weight` | `tools/quiet_stars/bulk_checks.py --all` |
| `p102_noise_pool_v3_1.csv.gz` | P102 noise pool v3.1 (2026-12-20): v3 with the 14 cones whose cached catalogue queries had failed re-vetted (`revetted`, `nb_leak_pending`); pool 4,256 | `tools/quiet_stars/revet_pool.py` |
| `p113_spoc_quiet_stars.csv.gz` | P113: 3,785 stars with TESS-SPOC full-frame light curves (3,263 from P102, 522 from the multi-sector top-up), checked on their SPOC sectors only; 2,801 `passed` (six stars with dips dropped after P138, Rae, 2026-12-22). Also `source`, `drop_reason`, `qlp_test`, `sky_weight`, `pool_weight`, and the class in pool v3.1 | `tools/quiet_stars/bulk_checks.py --all --pipeline spoc --persist-min-frac 0.3 --topup`, then `spoc_list.py qlptest` and `tools/quiet_stars/spoc_list.py list`; see `reports/2026-12-21_p113-spoc-quiet-stars/` |
| `p113_spoc_topup_candidates.csv` | P113: 522 catalogue-checked stars with 4 or more SPOC sectors, as chosen for the top-up (downloaded and checked 2026-12-22; results are in the list above) | `tools/quiet_stars/spoc_list.py topup` |
| `p110_robby_tic_list.csv`, `p110_robby_tics.txt` | P110: 999 quiet TICs for Robby's pipeline, even in Tmag (8–16) and Teff, with Teff, radius and expected neighbour light (redrawn 2026-12-21) | `tools/quiet_stars/robby_list.py` |
| `p112_pilot_stars.csv` | P112: 40 stars for the light-curve pilot (15 long-period variables, 15 quiet stars, 10 cluster rotators), 4-5 consecutive sectors each, one column per selection criterion | `tools/lc_pilot/candidates.py`, then `select_stars.py`; see `reports/2026-12-21_p112-lc-pilot-prep/` |
| `p135_periodic_vars.csv` | P135: eclipsing binaries and pulsators with published periods, for testing non-rotating periodic variables; `split` = tune / judge (judge: score once, everything frozen), `label_period` by the P103 rule, `label_period_alt` = P_orb for near-equal eclipses; no `tess_validation_v1` or P103 probe stars. Counts per stratum in `p135_build_summary.json` | `tools/eb_second_look/build_sample.py` (seed 20261222; `--check`) |
| `p142_training_vars.csv` | P142 draft: real eclipsing binaries and pulsators for **training** the TESS ranker, `role` = main or spare, every period confirmed by a second source (`P_cat`, `P2`, `source2`), `label_period` by the P103 rule with `p_orb` beside it. All 606 downloaded 2026-12-22 (`data/p142/lc`) | `tools/periodic_training/build_list.py`; see `reports/2026-12-22_p142-variables-list/` |
| `p142_label_check.csv` | P171: the P142 labels checked in the light curves; `final` verdict, and `role_checked` = main / spare / dropped / hold after the proposed swaps | `tools/periodic_training/check_labels.py`, `apply_check.py` |
| `p142_training_vars_final.csv` | P142: the working training list (Rae, 2026-12-22): 300 binaries, 184 pulsators, 81 spares, after 19 swaps and without the 21 red giants; `skip_sectors` = files to leave out | `tools/periodic_training/final_list.py` |
| `p142_files_plan.csv.gz` | P142: the exact files to download, with archive sizes | `tools/periodic_training/plan.py` |
| `p142_ambiguous.csv` | P142: stars set aside, with the reason (a sample of each kind, not all) | `tools/periodic_training/build_list.py` |
| `p27_validation_draft.csv` | P27 real-TESS validation set draft: 480 TIC IDs (rotators with literature periods + method/data-set provenance, Kepler-quiet negatives, candidate negatives, Prša+2022 EBs) with FFI sectors and HLSP availability per star | `tools/validation_set/build_manifest.py` (seed 27); see `reports/2026-11-12_validation-set-scoping/` |

Rows are keyed by TIC ID, not file paths. The light curves don't exist locally yet (download plan in the report).

P27 v1 inputs (committed so `tools/build_tess_validation.py` reproduces `datasets/tess_validation_v1.csv` offline):
`p27_v1_replacements.csv` (79 replacement stars, with the removed TIC in `replaces`; `tools/validation_set/draw_replacements.py`) and
`p27_v1_gaia_classes.csv` (Gaia DR3 variability class per TIC; `tools/validation_set/gaia_classes.py`).
