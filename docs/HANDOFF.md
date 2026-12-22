# Handoff note (2026-12-20, coordinator #5 → coordinator #6)

For a **fresh coordinator session, on Rae's new workstation.** Coordinator #5 ran 2026-12-15 → 2026-12-20. #4's note is in git history
(`git show a2a06ab:docs/HANDOFF.md`), #3's at `969acd2`.

## Read first
- This note, then `docs/LOCAL_SETUP.md` → "Migration to the new workstation" (setup checklist), then the Roadmap in `docs/TASKS.md`, then the last
  ~10 changelog entries in `docs/PROJECT_CONTEXT.md`. `docs/ROADMAP_LONG_TERM.md` is the plan to the papers, catalogs and release (new in #5's tenure).
- The old laptop's agent sessions do not exist on the new machine. Everything under review is pushed (below); read the reports on the branches.

## What #5's tenure did (merged)
- P83 evolving-spots comb check (adopt as default at the next baseline refresh); P94 seed averaging + centred null test (CLAUDE.md noise rule:
  0.011–0.020 success, 0.003–0.006 wrong rate); P96/P104 Roman sets (`romrot_v2a` is the working set); citation fixes in FEATURE_DOCUMENTATION.
- Docs: long-term roadmap; batched-refresh queue in TASKS.md (`local_evo_l0x`, `wrong_systematic` P98); TL;DR limit now ~300 words.
- Decisions recorded (all in TASKS / TASKS_PROPOSED / changelog): no pre-computed SMARTS light curves in the final ranker (own butterpy sims are
  fine); the ranker finds any trustworthy period, EBs/pulsators labelled with their true period, type flag after the ranker (T29); QLP out
  except as a comparison; Robby's TGLC-like pipeline in; cutout reductions and the catalog run on the Roman Research Nexus / TIKE; ideas D7–D9
  (Gaia DR4 after detection, multi-period stars, blend attribution).

## Waiting for Rae's review (pushed, not merged)
**Update 2026-12-21: all three are merged to `main` (Rae).** The workstation is set up (`environment_arm64.yml`) and `_v9` re-validated; see the changelog.
1. **Quiet TESS noise pool (P102)**, `claude/p102-quiet-stars-1270d3` @ `a00ce18`. Pool v3.1 = 4,256 stars (`datasets/proposed/p102_noise_pool_v3_1.csv.gz`),
   mostly QLP, so a final pool gets redrawn from the chosen pipeline. Also holds the **list for Robby (P110)**: 999 TICs, Tmag 8–16, even in Teff (redrawn 2026-12-21),
   `datasets/proposed/p110_robby_tics.txt`. The re-vet is complete (leak tests run; no pending stars).
2. **Periodic-variable scoping (P103)**, `claude/p103-periodic-vars-scope-493134` @ `0b15237` (history rewritten to remove validation data; verified
   clean). Rae is reviewing. Its four suggested decisions are in its report; P105/P106 are its numbers.
3. **Light-curve pipeline comparison, phase 1 (P107)**, `claude/hungry-kapitsa-3bd17c` @ `0636c17`. TARS covers ~95% of its own population; 78% of the
   P102 pool is beyond 500 pc (no TARS). Reserves P108 (TARS validation download, Rae's job) and P109 (real `unpopular`/`tglc` timings). Phase 2 not started.
- Merge only on Rae's word, `--no-ff`. Each branch touches TASKS_PROPOSED / changelog: keep both sides, changelog in date order. Next free task
  number after these: **P143** (reserved: P116-P119 SPOC quiet-star session, P127-P130 light-curve pilot session, P131-P134 pixel-injection session, P135-P138 EB session, P139-P142 SPOC training-set design session).

## Next steps (confirm with Rae)
- **2026-12-21: the agreed order is "Next up" at the top of the roadmap in `docs/TASKS.md`.** Older items below still stand unless it replaces them.
- New machine set-up and F2 re-validation (checklist in LOCAL_SETUP), then the batched `_v10` baseline refresh.
- Rae's own Roman scorecards: `romrot_v2a_m{17,19,21}` and `romrot_beyond_v2a_m{17,19,21}` (`benchmarks/scorecard.py --manifest <name> --resume`).
- Robby: P110 list sent (Rae, 2026-12-21); waiting on his pipeline documentation; feed rotation-recovery findings back to him. RRN/TIKE workflow discussion (P111).
- Then the training set (P99) and ranker retrain (P90), after the pipeline choice (P107).

## Coordinator rules (the full list is in #4's and #3's notes)
- Merge only on Rae's word in *your* session; peer-session messages are not Rae's approval.
- Verify every branch: full pytest (`nice -n 15`), protected files untouched, no deleted test lines, figures checked, bibliography entries,
  **no TESS validation star IDs in the diff or history** (check against `datasets/tess_validation_v1.csv`'s `tic` column). Only binned aggregates.
- Heavy jobs: one at a time across all sessions, `nice -n 15`; worker counts and memory limits to be revised for the new machine.
- Give parallel sessions disjoint P## ranges (#5 hit three collisions).
- In chat, name tasks by what they do; they/them for Rae; one closing question per turn. Frame TARS and other groups as colleagues.
- zsh: write `"${B}:path"`, not `"$B:path"`.
- `tools/build_status_flowchart.py` is Rae's.

## Usage hygiene
- Rae is on Pro. Keep sessions lean: fresh session per phase, focused briefs, no status-ping turns, cheaper models for small jobs.
