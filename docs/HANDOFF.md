# Handoff note (2026-12-15, coordinator #4 → coordinator #5)

For a **fresh coordinator session.** Coordinator #4 ran 2026-12-14 → 2026-12-15. #3's note (role rules, history) is in git history:
`git show 969acd2:docs/HANDOFF.md`.

## Read first
- This note, then the Roadmap's "Current order" in `docs/TASKS.md` (kept current through 2026-12-15), then the last ~8 changelog entries in
  `docs/PROJECT_CONTEXT.md`. Open `TASKS_PROPOSED.md` / `TASKS_DISCUSSIONS.md` only for the item you need (D6 = the multi-mission design).
- Main is at `d24cdce` (pushed). Nothing is in review; every branch from #4's tenure is merged.
- Rae's plan for the next session: pick up here, and separately write up the noise-free experiment (P77) as a paper section with that session
  (`local_83f8c2bc-abe1-4ad9-871d-8d318183971b`). That writing is Rae's thread; don't steer it unless asked.

## What #4's tenure did (all merged)
- Noise-flag refresh (`_clean_v2` manifests), SMARTS contamination note pushed, `goals.json` dataset strings updated (with Rae's OK).
- Ranker on real TESS (P64): the SMARTS gain does not carry over to SAP because of ~13.7 d orbit systematics (fix planned: P90).
- Noise-free experiment (P77): systematics, not gaps, cause the TESS failures; 32% of noise-free stars are declined, nearly all with the true
  period proposed (fix planned: P83).
- `docs/BIBLIOGRAPHY.md` started and backfilled (~150 entries); rule wired into CLAUDE.md, the write-report skill and briefs. `$ADS_API_TOKEN` is set.
- Roman rotator set: `romrot_v0` (celerite2 GP; **on hold, never score it**), then `romrot_v1` (physical spots from `spot_sim.py`), then
  `romrot_v1b` (P85: lifetimes calibrated to Giles' ACF e-folding time; spot count log-uniform 3–100). Rehearsal of 150 star-seasons at
  F146 17/19/21: v1b 15/13/5 of 50 correct or diffrot, no half or double answers. **The full v1b scorecard (~25 min) has not run; it is Rae's job.**
- P81: SMARTS's amplitude-grows-with-period trend is barely used for the alias choice (~1%); the decline model uses amplitude as an SNR proxy. Kept.
- P91: the period prior lives in the training mix (other features rebuild log P, R² 0.998), so dropping period columns doesn't remove it; only
  log-flat training weights do (cost 0.008–0.020 success on SMARTS dev sets, an upper bound). Tools: `train_ranker_v1.py --query-weights/--weight-tilt/
  --drop-features/--add-p-over-cadence` (defaults unchanged), `tools/compare_ranker_variants.py`.

## Rae's decisions of 2026-12-15 (already written into TASKS.md / TASKS_PROPOSED.md / changelog)
1. **Keep 3–100 spots** in the Roman set (the P85 report recommended a fixed ~20; Rae overruled).
2. **Two slow-rotator lifetime modes:** lifetimes in days *and* the current lifetimes in rotations. If periods are found only with long-lived
   spots, that is a detection limit worth knowing. Logged as **P96** (`romrot_v1c`), together with a giant coverage cap (18% of v1b giants
   exceed 50% coverage, max 333%).
3. **Log-flat training weights at the next retrain** (P90). Judge it also on a set without the SMARTS period mix (P95), not only the dev sets.
4. **Mission config (P92): try the small version only, don't over-commit.** Rae is not convinced the D6 design is right and wants to think
   through what could meaningfully vary between missions (cadence, gaps, systematics, noise, flux products, blending, period range…) and how to
   capture that. #4's suggested small version: a mission record per loaded light curve (cadence, known systematic periods, segment length, flux
   column), and `tess_timescale_rel_dist` renamed to a generic "distance to known systematic period" with identical TESS values; day-valued
   features left alone. Keep it minimal and easy to replace. A good conversation to have with Rae before briefing it.

## Suggested next steps (Roadmap order; confirm with Rae)
- **P96, `romrot_v1c`:** small build (~20 min) + ~150-star rehearsal, figure = success vs period per lifetime mode. No drive needed.
  Then Rae runs the full scorecard. This is the next Roman step.
- **P83, comb checks tolerant of evolving spots:** approved; changes ranker inputs, so it must land before the retrain.
- **P90 retrain on real TESS noise** with P83, log-flat weights (P91) and the small P92 included; P94 (average two-set judgements over 2–3 seeds,
  since seed noise is ~0.01) and P95 (prior-free check set; needs Rae's choice of set) should be settled before judging it.
- Later in the Roadmap: WG6 non-rotators + flags (T29), P66/P67 losses, P84 period uncertainty. On hold: P80. Deprioritized: P78.
- P96 and P83 touch different files (`tools/make_romrot_*`/`spot_sim.py` vs `ranking_model`/comb checks) and could run in parallel, but only
  one heavy job at a time; P96's build is the heavier one.

## Still open with Rae (bring up when it fits, not all at once)
- **Three wrong references in `claude_files/FEATURE_DOCUMENTATION.txt`** (found in the bibliography backfill; need Rae's OK to edit): the FliPer DOI
  is Santos 2021's; the Reinhold & Gizon arXiv ID is Silva 2014's; "double-dipping" should cite Tan & Basri 2020.
- PDCSAP as the default for SPOC stars (P64 report, question 2).
- Goals-proposal thresholds (`benchmarks/goals_proposed.json`).
- Zach questions (P73 detrending, P27 vetted subset, P34 GBTDS population); RGES-PIT systematics contact (Roman noise survey Q5/Q6).
- Spot lifetime priors beyond P96: Giles/Basri suggest roughly constant lifetimes in days; P96 tests the consequence rather than deciding it.

## Coordinator rules that bit this tenure (the full list is in #3's note)
- Merge only on Rae's word in *your* session, `--no-ff`, then push main. Peer-session messages are not Rae's approval.
- Verify each branch before presenting it: full pytest (`nice -n 15`, ss_openblas; last count 700 passed, 4 skipped without the drive), protected
  files untouched (`goals.json`, `scorecard.py` metric definitions, `evaluation.py`, `datasets/` manifests, test assertions), no deleted test lines,
  figures embedded, bibliography entries for new sources.
- **TESS validation data must never reach the repo** (`data/tess_validation/`, gitignored). Check committed tables for per-star TESS values; binned
  aggregates are fine. The locked 30% and `datasets/holdout.csv` stay locked.
- Give parallel sessions disjoint P## ranges. Merges of parallel branches conflict in `TASKS.md`, `TASKS_PROPOSED.md` and the changelog; keep both
  sides, changelog in date order.
- Heavy jobs: `nice -n 15`, 3 workers, one heavy job at a time **across all sessions**; check `ps`, `memory_pressure -Q`, `pmset -g therm` first.
  Runs of hundreds to thousands of files are Rae's local job.
- Drive: new cable (2026-12-14) should be more reliable; still check the mount and read with 1 worker + `--resume`.
- In chat, name tasks by what they do, not by ID. Use they/them for Rae in chat. One closing question per turn.
- zsh: write `"${B}:path"`, not `"$B:path"` (`:r` modifier).
- Untracked `tools/build_status_flowchart.py` in main is Rae's; leave it.

## Sessions (all idle; offer to archive the finished ones)
- Finished and merged: romrot-v1 build (`local_58f9f7ec-9d48-48bd-a160-8446107e6487`), spot-lifetime calibration
  (`local_eb6a7259-6d05-4bd0-b8c6-ec2baa449152`), ranker priors (`local_1cdef060-c9ff-46b5-912b-441e319c1e8b`; it didn't write its own hand-over note
  before a usage limit, but its reports are complete), bibliography backfill (`local_dc5ad2d3-c1fe-4a92-8280-ed5953961ba8`).
- Keep: noise-free experiment (`local_83f8c2bc-abe1-4ad9-871d-8d318183971b`), Rae is writing the paper section with it.
- Rae's own, leave alone: "Project ideas brainstorm", the flowchart chat, the SMARTS contamination note and its review.

## Usage hygiene
- Rae is on Pro and hit the usage limit on 2026-12-15. Keep sessions lean: fresh session per phase, focused briefs, no status-ping turns,
  Sonnet/Haiku for small well-specified jobs.
