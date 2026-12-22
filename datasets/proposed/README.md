# Proposed (unfrozen) manifests

Drafts for Rae to review. They are **not** frozen and nothing scores against them yet.

| File | What | Built by |
|---|---|---|
| `p102_noise_candidates.csv.gz` | P102 quiet-star candidates: 18,978 TIC stars (Tmag 8–15) with catalogue class and reasons | `tools/quiet_stars/`; see `reports/2026-12-16_p102-quiet-stars/` |
| `p102_noise_pool_v3.csv.gz` | P102 noise pool: 14,147 drawn stars with pipeline, sectors, light-curve class and reasons (summary statistics only); pass = `quiet` + `systematic_common_mode` (9,445); `in_pool` = after the common-mode cap (4,257), weights `pool_weight` | `tools/quiet_stars/bulk_checks.py --all` |
| `p102_noise_pool_v3_1.csv.gz` | P102 noise pool v3.1 (2026-12-20): v3 with the 14 cones whose cached catalogue queries had failed re-vetted (`revetted`, `nb_leak_pending`); pool 4,256 | `tools/quiet_stars/revet_pool.py` |
| `p113_spoc_quiet_stars.csv.gz` | P113: the 3,263 downloaded P102 stars with TESS-SPOC full-frame light curves, rechecked on their SPOC sectors only (`passed`, `in_pool`, `pool_weight`, class and pipeline in pool v3.1) | `tools/quiet_stars/bulk_checks.py --all --pipeline spoc`, then `tools/quiet_stars/spoc_list.py list`; see `reports/2026-12-21_p113-spoc-quiet-stars/` |
| `p113_spoc_topup_candidates.csv` | P113: 522 catalogue-checked stars with 4 or more SPOC sectors, not downloaded and not light-curve checked; a proposed top-up | `tools/quiet_stars/spoc_list.py topup` |
| `p110_robby_tic_list.csv`, `p110_robby_tics.txt` | P110: 999 quiet TICs for Robby's pipeline, even in Tmag (8–16) and Teff, with Teff, radius and expected neighbour light (redrawn 2026-12-21) | `tools/quiet_stars/robby_list.py` |
| `p27_validation_draft.csv` | P27 real-TESS validation set draft: 480 TIC IDs (rotators with literature periods + method/data-set provenance, Kepler-quiet negatives, candidate negatives, Prša+2022 EBs) with FFI sectors and HLSP availability per star | `tools/validation_set/build_manifest.py` (seed 27); see `reports/2026-11-12_validation-set-scoping/` |

Rows are keyed by TIC ID, not file paths. The light curves don't exist locally yet (download plan in the report).

P27 v1 inputs (committed so `tools/build_tess_validation.py` reproduces `datasets/tess_validation_v1.csv` offline):
`p27_v1_replacements.csv` (79 replacement stars, with the removed TIC in `replaces`; `tools/validation_set/draw_replacements.py`) and
`p27_v1_gaia_classes.csv` (Gaia DR3 variability class per TIC; `tools/validation_set/gaia_classes.py`).
