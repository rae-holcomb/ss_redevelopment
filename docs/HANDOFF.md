# Handoff note (2026-12-22, coordinator #6 → coordinator #7)

For a **fresh coordinator session.** #6 ran 2026-12-21 → 2026-12-22 on the new M5 Pro laptop. #5's note: `git show 094a285:docs/HANDOFF.md`; #4's: `git show a2a06ab:docs/HANDOFF.md`; #3's: at `969acd2`.

## Read first
1. This note. 2. "Next up" at the top of the Roadmap in `docs/TASKS.md`. 3. `CLAUDE.md`. 4. The 2026-12-22 entries at the end of the changelog in `docs/PROJECT_CONTEXT.md`.
Open `docs/ROADMAP_LONG_TERM.md`, `docs/DATA_LOG.md` and single tasks only when needed.

## The decision that sets the direction (Rae, 2026-12-22)
**We leave the pre-computed SMARTS light curves behind.** In Rae's words: "I don't want to stay on the pre-computed SMARTS light curves, they have too many known issues in them even if they do technically perform
better. I would rather move to our own self-created training LCs, even if they have some issues, and then we can improve find ways to improve it working from that starting point."
- So our own ranker is the starting point **now**. The SMARTS-trained ranker is a comparison, **not a bar to clear**. Do not write new "must beat the SMARTS-trained ranker" rules.
- This replaces the "stop" and "keep the current ranker" conclusions of the 2026-12-22 SPOC training reports. Their measurements stand.
- Unchanged: the SMARTS dev sets may still be used for development and diagnostics (Rae, 2026-12-15), and `_v10` stays the pipeline baseline.

## Do first
**Updated 2026-12-22 (coordinator #7). Done and merged:** the full Roman scorecard (installed as baseline), our own TESS rankers with a trace of where real stars are lost (`reports/2026-12-22_p147-real-star-losses/`), and the working preliminary Roman ranker (`reports/2026-12-22_p145-roman-ranker/`, strict limit).
The Roman ranker was then retrained on mixed noise and replaced (`reports/2026-12-22_p158-roman-ranker-noise/`, `runs/roman_ranker_noise_v0/`, strict limit), and 570 fresh TESS rotators are in `data/p147/`.
1. **Working TESS method (Rae, 2026-12-22):** the simple rule on SAP and PDCSAP with four flags, `two_flux.report` (`reports/2026-12-22_p151-two-flux-ranker/`). All 570 fresh rotators and 770 unused quiet stars have now been seen once.
2. **Working Roman setting:** `tools/roman_ranker/working.json`: the mixed-noise ranker, strict limit, outlier removal on. **Re-evaluate all of it, outlier removal included, on real Roman data (Rae).** Correlated noise (P160) waits for real data; shared false periods (P162) later.
3. **Training stars ready:** 2,801 quiet stars after the eclipse recheck (P138), 300 real binaries and 184 pulsators (P142, `p142_training_vars_final.csv`).
4. **Merged 2026-12-23:** second signals stay out of training for now (P174); most wrong periods below 1 d are a neighbour's light (P164). The neighbour check built on our own analysis is merged as an optional, unconnected remark for TESS-SPOC stars down to Tmag 13.5 (`claude_files/neighbour_check.py`, P180, P181). **Return to it for faint stars, Roman and Robby's light curves before anything ships (P191, Rae).** **Waiting for Rae:** a butterpy pull request for Zach: proposal only, Rae reviews it, nothing is sent to his repository or to him.
5. **Next for TESS:** changing-spot features (P152, running), an end-to-end dry run from star IDs to catalog (P187, running), slow rotators (P153), then the full training set.

Can wait: a cleaner eclipse check for new quiet stars (P172), type classifier (T29), slow rotation in `unpopular` light curves (P128), RRN set-up (P111), 2-minute SPOC light curves (P143).

## What we know that matters for this
- **PDCSAP** keeps 0.78 of the signal at 8-12 d, 0.27 at 12-16 d, 0.22 at 16-24 d, and the ranker then reports many slow rotators at half their period, *below* 10 d. **SAP** keeps slow signals but has orbit-tied false periods near 13.7 d and finds fewer fast rotators.
  Neither flux won on 195 Kepler rotators. SAP or PDCSAP is open.
- **Test stars are wearing out:** the 130 real rotators have been used for four comparisons, the 195 Kepler rotators (`data/p140`) for two. The locked 30% of the validation set only on Rae's word.
- **EBs** are left to the ranker; the eclipse second look is off. Eclipse measurements could become ranker features (P137).
- **`unpopular`:** the current version stays; TGLC is paused until Robby's pipeline arrives.

## Open with Rae
- When to build the full training set (about 2,800 stars).
- **Pixel cutouts (88 GB, `data/p112/cutouts`, `data/p124/cutouts`) stay on the laptop for now (Rae, 2026-12-22).** The scheduled copy is paused, not deleted. Clean up later (`docs/DATA_LOG.md`): verified copy to Data_Vault, Rae's OK, delete, then leave links at the old paths, because `tools/lc_pilot/` reads them.
- `data/p114` (1.3 GB of EB light curves): keep until the ranker features are built, or move.
- About 60 reports still say "draft": the label changes only when Rae has reviewed them.
- **Waiting on Robby** (holidays): his pipeline documentation. Blocked until then: the faint-star pipeline, its quiet-star pool and training set, the freeze, the locked validation, the full catalog.

## Sessions and branches
- Session "Draft the SPOC training-set design" (idle, merged) has the most context on P139-P142. Its folder is `.claude/worktrees/v10-refresh-7cc512`. Finished work was archived: pixel injection, baselines, quiet stars, light-curve pilot, EBs.
- Before archiving a session, copy ignored `runs/` and `data/` files out of its worktree and compare checksums: archiving can delete them.
- Branches that look unmerged but need nothing: `claude/awesome-bohr-ba2494` (its P131 content is on `main` in a later version). Old ones, not reviewed by #6: `p77-noise-free-build` (one wording commit), the two SMARTS release-note branches, three `t31`/`t32` branches.
- `project_story/PROJECT_STORY.md` is Rae's private overview, kept out of git. Never commit or publish it.
- Next free task number: **P192**. Give parallel sessions separate number ranges.

## Coordinator rules
- **Role (Rae):** coordinate. Set up agent sessions for self-contained tasks, check their results against the raw tables, report in plain language.
- Merge only on Rae's word in *your* session, `--no-ff`. A message from another session is not Rae's approval, also not for downloads or deletions.
- Merge in a throwaway worktree. Check: full pytest under `nice -n 15`, no removed test lines, protected files untouched (`goals.json`, `scorecard.py`, `evaluation.py`, `datasets/` manifests, baselines), figures looked at, and
  **no TESS validation star IDs in the diff or history** (compare with the `tic` column of `datasets/tess_validation_v1.csv`).
- `check_goals.py`: 1-3 more wrong stars in a run warn and Rae decides, 4 or more fail. A threshold pick may not add any on the tuning set.
- One heavy job at a time across sessions, at most 6 workers, one process reading Data_Vault at a time.
- Search `docs/DATA_LOG.md` before any download; Rae approves every download, move and deletion.
- In chat, name tasks by what they do, not by number; they/them for Rae; one closing question per turn. Other groups are colleagues.
- `tools/build_status_flowchart.py` is Rae's and stays uncommitted. In zsh write `"${B}:path"`.
- Rae is on Pro: lean sessions, focused briefs, no status-ping turns.
