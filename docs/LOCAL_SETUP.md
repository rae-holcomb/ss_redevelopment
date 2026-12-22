# Local setup: hardware, SMARTS drive, debug set

Moved verbatim from `CLAUDE.md` on 2026-11-13 to shrink the file every session auto-loads. `CLAUDE.md` keeps the rules; this file has the detail and the reasons. Read it when a task touches timing/parallelism, the Data_Vault drive, or the debug set.

## Hardware

**Current main workstation (since 2026-12-20): Apple M5 Pro MacBook, 18 cores (6 fast, 12 secondary), 24 GB memory, arm64,
about 1.5 TB free.** Use the native env `ss_arm64` (`environment_arm64.yml`). `ss_openblas` is an Intel build that runs under Rosetta; keep it
only as a fallback.

Measured 2026-12-21 with 3 workers in `ss_arm64`:

| Job | Full year | Assigned |
|---|---|---|
| dev_medium_clean_v2 (852 stars), whole scorecard | 60-67 s | 35-39 s |
| same, median per star | 0.205 s (old laptop 0.930 s) | 0.106 s (old laptop 0.479 s) |
| dev_medium_b_clean (1,000 stars), whole scorecard | 72-79 s | 45-48 s |

On 48 synthetic stars the native env took about 25% less time per star than `ss_openblas` under Rosetta. The full pytest suite takes about 25 s
split into three parallel processes.

**Workers: at most 6 (Rae, 2026-12-21)**, which is also what `determinism.default_n_workers()` returns here (the fast cores). Timed on dev_medium_clean_v2
full year, `nice -n 15`, on battery, one run at a time:

| Workers | Wall time | Speed-up vs 3 | Median per star |
|---|---|---|---|
| 3 | 60.9 s | 1.0x | 0.205 s |
| 6 | 40.5 s, repeat 40.7 s | 1.5x | 0.263 s |
| 9 | 30.3 s | 2.0x | 0.282 s |
| 12 | 25.6 s | 2.4x | 0.307 s |

Every star's result was identical at all counts (timing fields aside). Free memory never fell below 69% (a worker peaks at ~0.33 GB), there was no thermal warning, and a
normal-priority task was never held up by more than ~6 ms. These runs last under a minute, so they say nothing about hours of load: watch the first long
job at 6, and only then consider 9 or 12. `benchmarks/pb_scan.py` still hardcodes 10. Pin BLAS threads to 1 per worker, or OpenBLAS x many workers can
run ~50x slower. Use `ProcessPoolExecutor` for batch scripts when reasonable, with a `--n-workers` override (`1` for debugging). Batch jobs at real
scale (hundreds to thousands of files) are run locally by Rae, not inside a Claude Code session.

**Results across machines:** floats can differ in the last digits between chips (tests accept 1e-12). A larger difference came from tied histogram
candidates and is fixed (`reports/2026-12-21_histogram-tie-order/`).

**Old workstation (2026-10-14 to 2026-12-20):** Intel Core i5-1038NG7 MacBook, 4 cores / 8 threads. Timings in reports up to 2026-12-20 were measured
there (those dated 2026-10-13, e.g. "1.16 s/star", "322 CPU-hours per 1M stars", with 10 workers). On it, 6-8 workers added no throughput over 4 (T12, T14).

**Machine safety (2026-11-13):** heavy jobs have starved the macOS UI and Rae has been logged out
(WindowServer watchdog) several times. In Claude sessions run every heavy job (scorecards, profiling,
pytest, repro loops) under `nice -n 15` (not `taskpolicy -b`, which throttles to ~half a core), use at most 6 workers (3 on the old laptop),
never run two heavy jobs at once, check `memory_pressure -Q` / `pmset -g therm` before long runs, and
commit/checkpoint after each scored step.

## Migration to the new workstation (Rae, 2026-12-20)

**Status 2026-12-21: done.** All data folders, `runs/`, the ADS token, project memory and the old worktrees arrived.
`ss_arm64` replaces `ss_openblas`; the determinism tests and full suite pass; the `_v9` baselines were rescored on both dev sets and match except for one
star (125098, assigned). The `_v10` refresh is still to do. The checklist below is kept for the next move.

Rae is moving the project to a new, more powerful machine. Git holds the code and docs; everything below does not travel through git.

**Copy directly (gitignored, never commit):**
- `data/tess_validation/` (1.9 GB; TESS validation data, must never reach the repo), `data/p107/` (1.1 GB), `data/smarts_dev/` (304 MB, the dev
  light curves), `data/p102_cache/`, `data/p102/`, `data/p103/` (~400 MB together), `data/smarts_sample/` (7 MB),
  `data/tess_prf/` (339 MB with the archives: official TESS PRF models from MAST, used by `pixel_injection.TessPRF`; can be downloaded again).
- `runs/` (1.1 GB) only if old scorecard outputs are wanted; it is regenerable.
- Rae's untracked `tools/build_status_flowchart.py`.
- Claude's project memory: `~/.claude/projects/<repo path with / -> ->/memory/` (40 KB). The folder name follows the repo's path, so copy it into
  the folder name the new path produces.
- The Data_Vault drive moves physically (`/Volumes/Data_Vault/...`; `SMARTS_DATA_ROOT`, `TESS_VALIDATION_ROOT` default to it).

**Set up again:**
- `ADS_API_TOKEN` in the shell profile (was in `~/.zshrc`).
- The `ss_arm64` env from `environment_arm64.yml` (Apple Silicon) or `ss_openblas` from `environment.yml` (Intel); register its Jupyter
  kernel. Ask before adding packages.
- Run the full pytest suite. `tests/test_determinism.py` must pass, not XFAIL (an XFAIL means numpy/scipy are not on OpenBLAS).

**Then (re-validation, task F2):**
- Results may change in the last digits on a new chip. Rescore the `_v9` baselines once to see whether anything moves, then do the batched
  `_v10` refresh already queued in `docs/TASKS.md` (`local_evo_l0x` default, `wrong_systematic` outcome) on the new machine.
- Re-time the pipeline; update the Hardware section above, `determinism.default_n_workers()` if needed, and the worker / machine-safety rules in
  `CLAUDE.md` for the new core count and memory.

**Not migrated:** Claude agent sessions and their worktrees stay on the old laptop. Every branch under review was pushed on 2026-12-20
(`claude/p102-quiet-stars-1270d3` @ `a00ce18`, `claude/p103-periodic-vars-scope-493134`, `claude/hungry-kapitsa-3bd17c`); the old unmerged
`quiet-noise-followups` is archived as `archive/quiet-noise-followups-2026-11-10`.

## Working conventions

- **Docstrings**: every function delivered needs a docstring.
- **Plots (Rae, re-emphasized 2026-11-10):** back up results and decisions
  with plots wherever a plot makes sense. Rae relies on them to understand
  what was done and whether to trust it.
  - Every headline number and every decision put to Rae should have a figure
    behind it: before/after comparisons, distributions with the threshold
    marked, outcome vs period/coverage, and example light curves of failure
    modes (light curve + ACF/periodogram with the candidate periods marked).
  - Save PNGs under the report's `figures/` and **embed them in the README**
    next to the claim they support, not only in the notebook.
  - A report with no figures needs a stated reason.
- **Calculations**: never do arithmetic by hand — always compute in
  Python and return the result, even for something that looks simple.
- **CLI/shell requests**: when Rae asks for a command-line action or
  script, give a single-line zsh command if the task is simple enough.
  If it's more complex, write it as a zsh shell script in a file instead
  of a long one-liner.
- **Introspection over hardcoded lists**: scripts auto-discover
  `guess_*` functions via introspection rather than hardcoded method
  lists — keep this pattern for any similar auto-discovery need.
- **Resumability**: batch runners should be built resumable to support
  long local jobs. The established pattern is a module-level (picklable)
  per-file worker function plus a `--resume` flag that skips files
  already present in the output — see `benchmarks/scorecard.py`
  (`score_one_star`, append-only `rows.jsonl` resume log) and
  `tools/build_feature_tables.py` (`build_one_star`, one atomically written shard per star).
  `ProcessPoolExecutor` cannot pickle closures, so bind extra arguments
  with `functools.partial` around a module-level function rather than
  defining the worker inline.
- **Convention constants**: `REL_TOL=0.10` (changed from 0.15 on
  2026-10-13), defined once in `claude_files/evaluation.py`. Import it
  rather than hardcoding. Measurements within REL_TOL of P/2 or 2P are a
  separate **alias** outcome (`half`/`double`), not lumped with `wrong`.
  A period inside the star's active-latitude-band range (differential
  rotation; truth from SMARTS `DIFFROT`/`MINLAT`/`MAXLAT`) is the `diffrot`
  outcome and counts as **success** (= correct + diffrot); goals target
  success.
  Score periods only via `evaluation.classify_period`/`best_outcome`.
  `n_guesses=10` for most methods (5 for `acf_fft_highpass`).

## SMARTS data location (external drive, often unplugged)

The full SMARTS-TESS DR1 corpus is on an **external drive** at
`/Volumes/Data_Vault/smarts_data/tess_retry/`: 180 period bundles
`hlsp_smarts_tess_ffi_NNN_tess_v1.0_sim.tar.gz` (bundle NNN = periods
NNN−1 to NNN d, ~0.5 GB each, 89 GB total) plus the input-parameter catalog
`hlsp_smarts_tess_ffi_all_tess_v1.0_cat.tar.gz`. **Rae moves the laptop daily,
so the drive is regularly unplugged between work sessions, and possibly
mid-session.** Consequences:

- **Check before use:** test that `/Volumes/Data_Vault` is mounted, and if it
  isn't, stop with a clear message ("plug in the Data_Vault drive"); don't fail
  deep inside a loop. Never assume the mount point is fixed (macOS may mount it
  as `Data_Vault 1`); take the root from a `SMARTS_DATA_ROOT` env var or CLI
  option, defaulting to the path above.
- **Never write extracted data to the laptop's disk in bulk** (the rule dates from the old
  laptop's ~120 GB free). Extract to the external drive. The exception is a small,
  deliberately chosen **local working set** (e.g. dev_small, a few hundred MB at
  most) kept on the laptop, so development and tests still work when the drive
  is unplugged.
- **Everything that reads the drive must be resumable** (`--resume`, per-file
  outputs or append-only logs), and must write outputs **atomically** (write to
  a temp file, then rename), so an unplug mid-run leaves no corrupt partial files.
- **Manifests store paths relative to `SMARTS_DATA_ROOT`,** never absolute
  `/Volumes/...` paths.
- **Don't start long jobs that need the drive** without telling Rae roughly how
  long they'll take, so she doesn't unplug mid-run.
- Tests must never require the drive. Skip cleanly when it's absent.
- **The local working set lives only in the main checkout's `data/`**
  (`data/smarts_dev/`: dev_small + dev_medium, 1,050 files, 156 MB;
  `data/smarts_sample/`). `data/` is gitignored, so **agent worktrees don't
  get it.** At the start of a task in a worktree, symlink it:
  `ln -s /Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/smarts_dev data/smarts_dev`
  (and the same for `smarts_sample`). Never write new local data inside a worktree:
  it's deleted with the worktree (T2's dev files nearly were, 2026-10-21).

Everything downloaded from MAST and other archives, with sizes, coverage and what may be moved or deleted, is in `DATA_LOG.md`.

## Debug workflow

A curated 29-file debug set (periods 0.224–37.4 days, skewed toward short
periods) is the standard testing ground: `smarts-tess-v1.0-????00.fits`.
One file (`smarts-tess-v1.0-000700.fits`, P=0.224d) contains a blended
second periodic signal — keep that in mind if it behaves oddly.
**These files are not currently in the repo working tree** (`data/` is
gitignored and empty locally) — ask Rae where they live before running
anything against them. To run the full pipeline on them, use `benchmarks/scorecard.py
--manifest <csv with a path column>` (the old `run_debug_baseline*.py` runners
were retired 2026-11-11).

- **Quick checks (~5 files): run without asking.**
- **Full 29-file set or larger: ask Rae for confirmation first.** These
  runs take a while and interrupt her flow — this applies doubly in an
  agentic environment like this one where a shell command can just be
  run without a visible prompt each time.
- Anything at real batch scale (hundreds–thousands of files) is run
  locally by Rae, not autonomously in a session.
