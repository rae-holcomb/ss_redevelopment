# Data log: what we have downloaded, where it is, and when it can go

Started 2026-12-22 (Rae). Two uses: **see whether we already have the data before downloading it again**, and keep big downloads from piling up
on the laptop. Simulations (SMARTS) and hardware are in `LOCAL_SETUP.md`; the Roman sets are in `WG6_REFERENCE.md`.

## Rules

1. **Search this log before downloading** (commands below). Reuse what fits, and say in the report what was reused.
2. **Rae approves every light-curve or pixel download first.** Give the size, time and destination.
3. **Large downloads run one at a time,** the one holding up other work first. Under about 2 GB may run beside another.
4. **Add a row here in the same commit as the work** for anything over about 100 MB: contents, stars, sectors, cadence, format, size, index file, who uses it, and
   what has to happen before it can be moved or deleted.
5. **Review when a task ends.** Propose keep, move to Data_Vault, or delete. Moving or deleting needs Rae's OK. To move: copy, compare every file's checksum, only then remove
   the laptop copy, leave a symlink at the old path if code still reads it, and update the row.
6. Over about 10 GB should not stay on the laptop once its task is done. Never delete the only copy of something that can't be downloaded or regenerated.

Data stays out of git. **TESS validation star IDs must never appear in this file,** in a report or in a commit.

## Do we already have it?

Light-curve sets have a `files_index.csv` (columns `tic`, `product`, `sector`, `relpath`, `size_bytes`); cutouts have a `log.jsonl` (`tic`, `sector`, `size`, `era`, `mb`).
For a list of stars, from the main checkout with Data_Vault plugged in:

```bash
~/micromamba/envs/ss_arm64/bin/python - 141609745 198212686 <<'PY'
import sys, glob, pandas as pd
want = {int(t) for t in sys.argv[1:]}
for p in sorted(glob.glob("/Volumes/Data_Vault/*/files_index.csv") + glob.glob("data/*/files_index.csv") + glob.glob("data/*/cutouts/log.jsonl")):
    d = pd.read_json(p, lines=True) if p.endswith("jsonl") else pd.read_csv(p)
    d = d[d.tic.isin(want)]
    if len(d): print(p, d.groupby("tic").sector.apply(lambda s: sorted(set(s))).to_dict())
PY
```

Sets marked "no index" are not searched by this; look in the folder (one subfolder per star).

## TESS light curves (made by others)

| Where | What | Stars / files | Size | Index | Used by | Plan |
|---|---|---|---|---|---|---|
| `/Volumes/Data_Vault/p102_quiet_noise` | QLP (76,988) and TESS-SPOC (11,507) light curves, every sector available in Dec 2026 (S1-104), stars drawn for the quiet-star pool | 14,147 / 88,495 | 39.8 GB | yes | quiet stars, noise pool, P124 checks | keep on the drive |
| `/Volumes/Data_Vault/p113_spoc_topup` | TESS-SPOC full-frame light curves for extra quiet-star candidates, S1-86 | 522 / 11,037 | 6.5 GB | yes | P113 recheck | keep on the drive |
| `/Volumes/Data_Vault/p102_quiet_pilot` | QLP and TESS-SPOC, quiet-star pilot | 200 / 547 | 0.25 GB | yes | P102 | keep on the drive |
| `/Volumes/Data_Vault/tess_validation` and a second copy in `data/tess_validation` | QLP and TESS-SPOC of the validation set. **Never tune on it; IDs never in the repo** | 480 / 4,078 | 2.1 GB each | yes | validation | keep both: the laptop copy works unplugged |
| `data/p114` | TESS-SPOC (1,541) and QLP (579) of known EBs and pulsators, all sectors | 295 / 2,120 | 1.3 GB | `files_plan.csv` | P135-P136 | downloaded 2026-12-22, EB work merged; can move to Data_Vault or go (Rae) |
| `data/p140` | TESS-SPOC full-frame light curves (SAP and PDCSAP) of Kepler rotators with known periods, 1-40 d; S14-S83 where available (2 or more sectors each). Downloaded 2026-12-22 | 195 / 1,087 | 0.49 GB, plus a 0.1 GB cache | yes | P140b PDC-loss test | keep on the laptop: test set of real rotators with known periods (Rae, 2026-12-22: our own training light curves are the way forward) |
| `data/p142` | TESS-SPOC full-frame light curves (SAP and PDCSAP) of real eclipsing binaries (300) and pulsators (200) for **training**, plus 106 spares; 2-13 sectors each; list in `datasets/proposed/p142_training_vars.csv`. Downloaded and checked 2026-12-22 (Rae's OK) | 606 / 2,707 | 1.62 GB, plus a 0.2 GB cache | yes | P142, P171, TESS ranker training | keep on the laptop until the TESS ranker is trained on them |
| `data/p147` | TESS-SPOC full-frame light curves (SAP and PDCSAP) of fresh real rotators with Kepler, K2 or ground-based periods, 0-40 d, 2 or more sectors each. Development and judging sets of 285 stars each, both complete; list and split in `tools/own_ranker/fresh_stars.csv`. **Never tune on `judge`.** Downloaded 2026-12-22 | 570 / 2,967 | 1.54 GB | yes | P154: trials P151-P153 | keep on the laptop until trials P151-P153 are judged; then it can move to Data_Vault or go (Rae); can be downloaded again from `files_plan.csv` |
| `data/p138` | copies from Data_Vault, not downloaded: SAP and PDCSAP of 600 quiet stars (`quiet_lc`) and 99 looked-at stars (`lc`), plus results of the eclipse recheck | 699 / 699 pickles | 0.73 GB | no index | P138 | `quiet_lc` and `lc` can go once Rae has accepted the P138 report; keep `stars`, `cal` and the tables |
| `data/p181` | TESS-SPOC full-frame light curves of weak, fast Kepler rotators (0.1-1 d), test sample of the neighbour check; list in `tools/neighbour_check/fast_stars.csv`. **Judging set: never tune on it.** Downloaded 2026-12-23, incomplete: stopped at the approved size, 88 files (about 0.05 GB) wait for Rae | 37 of 50 / 209 of 297 | 0.13 GB | yes (missing files have size 0) | P181 | can go once Rae has accepted the P181 result; `tools/neighbour_check/fast_fetch.py go` gets it again |
| `data/p174/kepler` | Kepler long-cadence light curves (SAP and PDCSAP, all quarters) of the Kepler stars with a second signal in TESS. Downloaded 2026-12-22 | 33 / 573 | 0.24 GB | yes (`sector` is -1: Kepler has quarters) | P174 Kepler check | can go once Rae has accepted the P174 report; `tools/two_signals/kepler_fetch.py go` gets it again |
| `data/p174/k2` | TESS-SPOC light curves (first 14 sectors) of K2 cluster stars with two published periods. Downloaded 2026-12-22 | 67 / 237 | 0.14 GB | yes | P174 K2 recovery test | can go once Rae has accepted the P174 report; `tools/two_signals/k2_fetch.py go` gets it again |
| `data/p174/neighbours` | Kepler Bonus light curves and Gaia DR3 epoch photometry of the neighbours that cause second signals. Downloaded 2026-12-22 | 20 / 10 + 20 | 0.05 GB | yes (`tic` is the main star, `source_id` the neighbour) | P174 neighbour test | small; as above |
| `data/p107/lc` | QLP, TESS-SPOC and similar for a few pipeline-comparison stars | 558 files | 0.2 GB | no index | P107 | small; keep |
| `data/p112/lc` | QLP and similar for the 40 pilot stars | 382 files | 0.1 GB | no index | P112 | small; goes with the pilot cutouts |
| `data/p103/tess` | TESS-SPOC / QLP of a few EBs | 65 files | 0.05 GB | no index | P103 | small; keep |

## TESS pixels (TESScut cutouts, for making our own light curves)

| Where | What | Stars / files | Size | Index | Used by | Plan |
|---|---|---|---|---|---|---|
| `data/p112/cutouts` | FITS cutouts, 50x50 px (some 90x90), S4-90: 70 at 30 min, 64 at 10 min, 40 at 200 s. 15 quiet stars, plus rotators and other pilot stars | 40 / 174 | 40.7 GB | `log.jsonl` | P112, P122, P124, P131 | **stays on the laptop for now (Rae, 2026-12-22): plenty of space. CLEAN UP LATER:** move with `tools/copy_to_drive.py` (verified copy), then delete with Rae's OK, once half periods (P127) and Robby's pipeline no longer need it |
| `data/p124/cutouts` | FITS cutouts, 50x50 px, quiet stars, 4 consecutive sectors each (S1-55), 50 stars at 30 min and 50 at 10 min | 100 / 400 | 47.3 GB | `log.jsonl` | P124 false periods | **stays on the laptop for now (Rae, 2026-12-22): plenty of space. CLEAN UP LATER:** move with `tools/copy_to_drive.py` (verified copy), then delete with Rae's OK, once P128 and Robby's pipeline no longer need it |
| `data/p107/cutouts` | three single-sector cutouts and reduced versions, S24, S40, S57 | 3 / 8 | 0.8 GB | no index | P107, P109 timings | keep until P109 closes, then move |

## Tables and models

| Where | What | Size | Plan |
|---|---|---|---|
| `runs/own_ranker_v0` | our own TESS rankers, one per flux (P141), with limits and table checksums; made here by `tools/own_ranker/train.py` | 0.02 GB | keep; rebuilt in ~80 s as long as `runs/p139b_sap` and `runs/p139c_pdcsap` exist |
| `runs/two_flux_v0` and `runs/p151*` | two-flux ranker (P151; design A is the main one, plus single-seed models), the measurements of all training candidates in both fluxes, candidate tables of the 570 fresh stars; made here by `tools/own_ranker/two_flux*.py` | 0.14 GB | keep until Rae decides on P151; rebuilt in ~15 min |
| `data/p139/lc_set_aside`, `runs/p151_quiet_*` | SAP and PDCSAP light curves of the 770 quiet stars on the tune and judge sides of the P139 sky split, copied from Data_Vault by `tools/own_ranker/two_flux_quiet.py`, and their candidate tables. **Never train on these.** | 0.54 GB | keep until Rae decides on P151; rebuilt in ~12 min with the drive |
| `data/p147/lc` | the 570 fresh stars' light curves in one file per star, made from `data/p147/spoc` by `two_flux_measure.py` | 0.4 GB | goes together with `data/p147`; rebuilt by the same script |
| `data/tess_prf` | official TESS PRF models (MAST), read by `pixel_injection.TessPRF` | 0.34 GB | keep on the laptop: the default PRF needs them |
| `data/p102_cache` and `data/p107/tars_table_2.csv.zip` | catalogue cache; TARS Table 2 is in both (identical, 0.13 GB) | 0.23 GB | keep; the second TARS copy could go once no script reads it |
| `data/p102`, `data/p103`, `data/p112/cat`, `data/p113`, `data/p114/*_cache` | star lists, catalogue answers and check results | about 0.3 GB | keep; slow to rebuild |
| `data/p142/vizier_cache`, `cone_cache`, `crossmatch` | P142: VSX, ASAS-SN and Gaia eclipsing-binary tables brighter than 15 mag (0.13 GB, downloaded 2026-12-22), and star lookups | 0.2 GB | light curves are in; only a rebuild of the list needs these, so they can go once the list is final (Rae) |
| `data/p112/asassn` | ASAS-SN light curves of pilot stars (48 files) | 0.04 GB | keep |

## Made here, not downloaded

`data/p112/pilot` (0.46 GB, `unpopular`/TGLC light curves with and without injections) and `data/p109` (0.07 GB) can be regenerated from the cutouts. `runs/` and the
`runs/` folders inside old worktrees are scorecard outputs, also regenerable.

## Moved or deleted

Nothing yet.
