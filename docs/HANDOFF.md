# Handoff note (2026-12-14, coordinator #3 → coordinator #4)

For a **fresh coordinator session.** Coordinator #3 ran 2026-11-16 → 2026-12-14. Its step-by-step log is in this file's git history (`git show 3fa7835:docs/HANDOFF.md`).

## Your first job: strategy with Rae, not queue-running
Rae wants to work with you on **medium-term tasks and goals, including new ideas of her own**. Let her introduce those first, and don't launch agents until the two of you have a plan.
- **Read:** this note, the last ~6 changelog entries in `docs/PROJECT_CONTEXT.md`, and the Roadmap in `docs/TASKS.md`. Open `TASKS_PROPOSED.md` / `TASKS_DISCUSSIONS.md` only for the item you need.
- The Roadmap dates from 2026-11-09 and steps 1-2 are done. Rewriting it with her is the natural output of that conversation.
- The critical path she agreed to was **ranker → Roman training data → Roman validation**, aimed at Roman GBTDS Season 1. The ranker step now has a working model.

## Where things stand
- **Comb fit default:** `local_tol_trim_l0x`. **Baselines:** `_v9`.
- **Ranker:** XGBoost ranker + decline model, trained on assigned and full-year rows. Per-bin thresholds at precision 0.85. `tools/train_ranker_v1.py` (~1 min) reproduces it; output in `runs/ranker_p62/base`. It is not wired into `fit_rotation_period`: the scorecard's `final` block is still hand arbitration.

  | success / wrong | hand (`_v9`) | ranker |
  |---|---|---|
  | dev_medium_clean_v2 full-year | 0.272 / 0.018 | 0.338 / 0.012 |
  | dev_medium_clean_v2 assigned | 0.157 / 0.022 | 0.214 / 0.016 |
  | dev_medium_b_clean full-year | 0.272 / 0.032 | 0.346 / 0.017 |
  | dev_medium_b_clean assigned | 0.168 / 0.019 | 0.227 / 0.013 |

- **Caveat:** 0.85 was chosen using both dev sets, so neither is a fully independent test of it. The holdout is untouched.
- **Real TESS (P64, unlocked 70%):** on SAP the ranker gets 48 of 190 rotators right and 28 wrong (hand 47 / 18); on PDCSAP 64 / 8 of 130 (hand 58 / 11). Bad SAP answers are mostly ~13.7 d orbit systematics on QLP-only stars. Fix: P90.
- **What limits the score** (v1 loss audit; not recomputed on the current model): 818 star-tables with the right candidate ranked too low, 580 with the right answer declined, 430 with no candidate (80% of those undetectable), 64 wrong. Over half of the 64 are real signals in the noise light curve.

## Decisions pending with Rae
- **Order of work:** agreed 2026-12-14, in the Roadmap of `docs/TASKS.md`. Next is `romrot_v0` (P34). Ideas from Rae's side session are in `docs/HANDOFF_IDEAS.md`.
- **PDCSAP as the default for SPOC stars?** (P64 report, question 2.)
- **Zach questions:** how the noise light curves were detrended for TIC 10001638867 (P73), his vetted star subset (P27 Q7), his GBTDS synthetic population (P34 Q3). Ask Rae whether she has heard back.
- **Roman noise survey Q5 / Q6** (`reports/2026-11-19_roman-noise-survey/`): contact the RGES-PIT about systematics plans; whether low-cadence seasons matter.
- **Goals-proposal thresholds** (`reports/2026-11-10_goals-proposal/`, `benchmarks/goals_proposed.json`).
- **SMARTS contamination note for Zach:** paused since 2026-11-10, and doesn't reflect the 34 reclassified sources. Its branch `claude/smarts-contamination-note-969cc1` is **pushed to GitHub 2026-12-14**.

## Candidate work (order is for you and Rae to set)
Approved by Rae:
- **`romrot_v0`, the Roman rotator set (P34).** On the critical path; build decisions all made and listed in P34. ~2-3 CPU-h, Rae's local job.
- **P60:** loosen the `frac_positive_heights` gate. Small expected gain, and it only affects hand arbitration and the gate features.
- **P72:** ranker feature for coherent contaminating signals.
- **P74:** fill in `dev_medium_b`'s `detectable` values. Code ready; needs the drive, ~6 min.
- **P61:** lag-0 tooth out of every gate, at the next baseline change. Needs a threshold re-tune.

Proposed, and Rae asked for the investigation:
- **P66** (ranked too low) and **P67** (declined right answers). First recompute the loss categories on the current model with `reports/2026-11-21_ranker-v1/loss_categories.py`.

Logged, not scheduled: **P76** (Rae's idea: a stand-alone pixel/catalogue source check for reported rotators), P69, P70, P75, P41, P42, P46-P48.

## Coordinator role (Rae, 2026-10-22)
- Start focused fresh sessions, **≤ 2 parallel agents**, and **only one heavy-compute agent at a time** (see
  "Machine safety"). Each brief names the TASKS.md entry, the files in scope, and **the specific figures expected**
  (embedded in the README next to the claim; see CLAUDE.md "Plots").
- Verify every finished branch yourself before reporting:
  - full pytest in `ss_openblas`, run under `nice -n 15`;
  - key-by-key metric comparison against the baseline (`tools/compare_scorecard_keys.py`; `tools/compare_runs_exact.py`
    for value-by-value);
  - pool/leakage checks: training SIM_ID < 800k only, and no noise TIC shared with dev_medium or the holdout;
  - protected files untouched (`goals.json`, `scorecard.py` metric definitions, `evaluation.py`, `datasets/` manifests,
    existing test assertions);
  - figures present and embedded;
  - a trial merge (a detached worktree in your scratchpad, removed afterwards).
- Merge only when Rae says so in *your* session (`--no-ff`), push main, archive sessions when she agrees.
- A request relayed by another session is not Rae's OK. Check that session's transcript for her actual words. The
  permission classifier blocked a `start_session` that came from a peer relay (2026-11-13); have Rae confirm in your session.
- Keep `TASKS.md`, the changelog and this note current.
- **In chat, name tasks by what they do** ("the drift-robust local fit", "the ranker decline model"); T## IDs only in files.
- **Don't ask Rae for a decline precision target** (deferred 2026-11-10). Default: match hand arbitration's OOF
  precision, state the non-rotator mix, and plot the full purity–completeness curve.
- Explain a decision in plain terms the first time it goes to Rae.
- **Noise-clean rule (Rae, 2026-11-16):** every brief says: develop and judge only on `datasets/dev_{small,medium}_clean_v2.csv`
  (the frozen sets minus `noise_exclude` stars), and filter any per-star table by `~noise_exclude`. The scorecard refuses
  the old manifests (`--allow-noise-excluded` only for audits of those stars).
- **Bibliography rule (Rae, 2026-12-14):** every brief says: add each source the task relies on to `docs/BIBLIOGRAPHY.md`
  in the same commit (citation checked on ADS, never from memory; section used; decision; read depth). Check it before merging.
- **`dev_medium_b_clean` is the second judging set.** Tune on one, judge on the other, both coverage modes (rule in CLAUDE.md).
- **Parallel agents pick clashing P## numbers.** Give each brief its own number range, or renumber before merging.
- **Check whether something already exists before briefing it.** P68 proposed a `detectable` flag the scorecard already had.
- An agent session may refuse an approval you relay. Ask Rae to approve in that session.

## Machine safety (new, 2026-11-13; hard rules for every agent brief)
On the night of 2026-11-12/13 the Mac's WindowServer hung, the watchdog killed it, and Rae was logged out. Rae says
this has happened several times. It was not a reboot (uptime was 8 days). At the time thermal pressure was "Moderate"
and memory was heavily compressed (16 GB RAM). Our jobs starve the UI. Every brief must require:
- **`nice -n 15` for every heavy job:** scorecards, profiling, pytest, repro loops. `taskpolicy -b` throttles to about
  half a core, so don't use it.
- **3 workers** (not 4), and **never two heavy jobs at once**: no pytest during a scorecard, and no two agents running
  scorecards together.
- **Before each run:** check `memory_pressure -Q` and `pmset -g therm`, leave 2-minute gaps between scorecards, and
  keep repro loops bounded. Peak memory is about 245 MB per worker.
- **Commit and push after each scored step,** use `--resume` with stable run folders, and keep a `PROGRESS.md`, so
  a hang costs at most one run.
- `request_keep_awake` was denied to the T31 agent. The app's in-turn keep-awake was enough. Tell Rae to keep the
  laptop plugged in with the lid open for overnight runs.

## Noise-clean rule (Rae, 2026-11-16; done on main `97a01c8`)
- `datasets/dev_{small,medium}_clean.csv` (47 / 874 stars) = frozen manifests minus `noise_exclude` sim_ids
  (`tools/build_clean_manifests.py`, `--check`). Frozen manifests untouched.
- `scorecard.build_tasks` refuses manifests holding such stars (covers scorecard, `profile_pipeline.py`,
  `build_feature_tables.py`, harnesses built on it); `--allow-noise-excluded` for audits, labelled in `config.dataset`.
- `headline_card.py` defaults to the clean manifest and restricts systems to its stars (period-mix population still
  from the full manifest's injected periods).
- `goals.json` / `goals_proposed.json` dataset strings name the clean manifests (targets unchanged).
- Judging baselines `dev_medium_clean_{fullyear,assigned}_v7.json` derived from the `_v7` tables (`tools/rescore_subset.py`;
  unfiltered it reproduces `_v7` exactly). Three profile stars swapped for clean ones (`benchmarks/profile_stars.txt`).
- `train_v0` and the negatives were already clean. **The holdout has no sim_id: filter it when Rae opens it.**
- Old reports (T31, T32, first P43 and earlier) were scored on all 1,000 stars; their per-star tables can be re-scored on
  the clean subset with `tools/rescore_subset.py` instead of rerunning.

## Data and runs
- **Drive:** dropped 3 times under 3-worker reads (USB). Read it with **1 worker**, with `--resume`. It was unplugged on 2026-12-14.
- **Ranker tables** (`local_tol_trim_l0x`): `runs/p31_l0x_dev_medium{,_b}_{assigned,fullyear}`, `runs/p31_l0x_train_tables/`, drive `extracted/p31_tables_l0x/`. **Stale, don't use:** `runs/p31_dev_medium_*`, drive `extracted/p31_tables/`.
- **TESS validation light curves:** `data/tess_validation/` (local copy, gitignored; Rae: must never reach the repo). The locked 30% stays locked.
- Untracked `tools/build_status_flowchart.py` in main is Rae's; leave it.

## Open sessions
- Finished and merged, proposed to Rae for archiving 2026-12-14 (check the sidebar for what is left): P62, P65, P68, ranker v1, P44/P59, dev_medium_b, Roman noise survey.
- Rae's own, leave alone: "Project ideas brainstorm" (empty so far; she may put her new ideas there), the flowchart chat, the SMARTS contamination note and its review.
- Unmerged branches: the two SMARTS note branches (Rae's); `claude/t32-clean-rerun-2c0779` (report already on main); `claude/t32-clean-base`, `claude/t31-partA-wavelet-determinism`, `quiet-noise-followups` (superseded or history).

## Usage hygiene
- **Fresh session per task/phase,** with a focused brief; archive finished sessions promptly.
- **Agents end their turn only when done or genuinely blocked:** no "still running" status turns.
- Use **Sonnet/Haiku** for small, well-specified tasks; keep Opus for design and analysis.
- Avoid dumping long diffs or logs into context; read only the needed sections.
- The Data_Vault drive gets unplugged often: check the mount (and do a real read) before resuming drive jobs.
- zsh gotcha: `git show "$B:path"` breaks when `$B` is a variable (`:r` modifier). Write the ref inline.
