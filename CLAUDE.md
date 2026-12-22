# CLAUDE.md — `ss_redevelopment`

This file is read automatically by Claude Code at the start of every
session in this repo. It covers standing conventions and working
preferences. **For project history, architecture, design decisions, and
open issues, read `docs/PROJECT_CONTEXT.md` first — it is the
authoritative, continuously-maintained source of truth for the project
itself.** This file is about *how to work*, not *what the project is*.

For how SMARTS simulations were generated (parameter distributions, FITS
header keys, differential-rotation sign convention, noise model), read
`docs/SMARTS_REFERENCE.md`. Don't re-derive it from the papers.

Also read `docs/METHODOLOGY_NOTES.md` if you need the scientific (rather
than software-engineering) motivation for a design choice, and
`claude_files/FEATURE_DOCUMENTATION.txt` for the ML feature set
reference.

## About Rae

Astrophysicist rewriting SpinSpotter (Holcomb et al. 2022) to recover
stellar rotation periods from SMARTS/TESS light curves at ~1M-star scale,
ultimately feeding a supervised ranking model. Codes primarily in Python.

## Repo layout

- `claude_files/` — the flat pipeline package (all `.py` modules plus
  `FEATURE_DOCUMENTATION.txt`). Superseded versions live only in git history.
- `docs/`: `PROJECT_CONTEXT.md` (+ `CHANGELOG_ARCHIVE.md`), `METHODOLOGY_NOTES.md`,
  `ROADMAP_LONG_TERM.md` (phases to the papers, catalogs and release), `SMARTS_REFERENCE.md`, `LOCAL_SETUP.md` (hardware, drive, debug set), `DATA_LOG.md` (every large download: what, where, until when), `AGENT_WORKFLOW.md`,
  `FEATURE_TABLE_SCHEMA.md`, `HANDOFF.md`, `BIBLIOGRAPHY.md` (annotated sources for the paper), `PUBLIC_PACKAGE_PLAN.md` (public package, API and user docs; read only
  when building those or changing something a user would see). Task board: `TASKS.md` (roadmap + active),
  `TASKS_PROPOSED.md` (P##), `TASKS_DISCUSSIONS.md` (D##), `TASKS_DONE.md`.
  **Read only the section you need** (e.g. your own task); open the archives
  (`TASKS_DONE.md`, `CHANGELOG_ARCHIVE.md`) and old `reports/` only for history or ambiguity.
- `tests/`: pytest suite (`python -m pytest -q`, ~1 min, no data needed;
  `-m "not slow"` skips end-to-end tests). Must pass before any commit.
- `benchmarks/`: `scorecard.py` (standard benchmark → `metrics.json` +
  figures; also the batch runner for any manifest, with per-method Stage-1
  results in `per_method.csv`), `check_goals.py` (grades against `goals.json`
  and a baseline), `baselines/` (committed reference metrics; use `dev_medium_clean_v3_*_v10` and `dev_medium_b_clean_v2_*_v10`).
- `datasets/`: frozen dev/holdout manifests (`dev_small`, `dev_medium`, `holdout`; see
  `datasets/README.md`). **Develop and judge only on the noise-clean copies `dev_small_clean_v3.csv` /
  `dev_medium_clean_v3.csv`** (Rae, 2026-11-16; `_v3` since 2026-12-22, when noise source TIC 10002408980 was flagged; `_v1` and `_v2` are history): they drop stars whose real-TESS noise source is flagged
  `noise_exclude` (contaminated before injection). The scorecard refuses a manifest holding such stars
  (`--allow-noise-excluded` only to audit them); ad-hoc scripts must read the `_clean_v3` files too. Dev files are local in `data/smarts_dev/`; score them with
  `--data-root data/smarts_dev` (`--ignore-manifest-sectors` for full-year).
  `datasets/coverage/`: real-star TESS sector-pattern libraries (see its README).
- `reports/`: one folder per agent task (README + figures + notebook).
- `runs/`: scorecard outputs (gitignored, regenerable).
- `tools/`: helper scripts (`build_feature_tables.py` and `train_ranker.py` for the
  ranker, dataset/side-table builders `build_*.py`, `audit/` for data audits,
  `new_report.py`, `run_notebook.py`, `compare_runs.py`).
- `.claude/agents/`, `.claude/skills/`: agent role definitions and the
  `write-report` procedure.
- `results_products/` — old batch outputs and `run_full_analysis.py`, which reads
  the `summary.csv` of the retired `batch_test_guesses.py` (existing outputs still
  work; new ones can't be made). Result CSVs are gitignored and untracked (2026-11-13).
- `data/` — light curve inputs; **gitignored.** The SMARTS corpus is on an
  external drive; see "Hardware, data drive, debug set" below.
- Root-level notebooks (`ss_claude_sandbox.ipynb`, `smarts_sandbox.ipynb`,
  `analyze_batch_processing.ipynb`) are Rae's working scratch space.

## Environment

Use `/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python` (env `ss_arm64`, native Apple Silicon since 2026-12-21;
Python 3.12, numpy 1.26.4 + scipy 1.16.0 **linked against OpenBLAS**; recipe and pins in `environment_arm64.yml`).
The Jupyter kernel is "Python (ss_arm64)" (kernel name `ss_arm64`). Ask Rae before installing packages.

Some scripts, skills and older docs still name `/opt/anaconda3/envs/ss_openblas/bin/python`: use the `ss_arm64` path
instead, and pass `--kernel ss_arm64` to `tools/run_notebook.py` (its default is still the old kernel).

Why OpenBLAS (T14): with Apple Accelerate, `np.dot`/`np.linalg.norm` results
depend on memory alignment, so the comb fit wasn't bit-reproducible. Scripts
pin BLAS to 1 thread per process via `claude_files/determinism.py`; new
entry-point scripts must call `determinism.pin_blas_threads()` *before*
importing numpy and pass `initializer=determinism.init_worker` to
`ProcessPoolExecutor`. `tests/test_determinism.py` XFAILs (rather than
passes) in a non-OpenBLAS env; if you see that XFAIL, you're in the wrong env.

Other envs: `ss_openblas` (`environment.yml`, Intel build) still runs under Rosetta as a fallback, but it is slower and two
`test_t32_local_drift.py` tests fail there on this machine (a rounding tie). `ss_lcpipe` holds `unpopular` and `tglc` only
(they need an older astropy; P109). Don't use `ss_local` (Accelerate, not bit-reproducible) or base anaconda (Python 3.8, no lmfit).

## Hardware, data drive, debug set (rules; detail in `docs/LOCAL_SETUP.md`)

- **Machine:** M5 Pro MacBook, 6 fast + 12 secondary cores, 24 GB (since 2026-12-20). `determinism.default_n_workers()`
  returns 6 here, which is also the limit (next rule); pin BLAS to 1 thread per worker. Batch runners
  use `ProcessPoolExecutor` with a `--n-workers` override (`1` for debugging).
- **Machine safety (2026-11-13):** heavy jobs have logged Rae out by starving the UI.
  Run every heavy job (scorecards, profiling, pytest, repro loops) under `nice -n 15`
  (not `taskpolicy -b`), use at most 6 workers (timed 2026-12-21; was 3 on the old laptop), never two heavy jobs at once, check
  `memory_pressure -Q` / `pmset -g therm` before long runs, checkpoint after each scored step.
- **SMARTS corpus** is on an often-unplugged external drive
  (`/Volumes/Data_Vault/smarts_data/tess_retry/`, 89 GB; root from `SMARTS_DATA_ROOT`).
  Check the mount first and stop with "plug in the Data_Vault drive"; never extract in bulk
  to the laptop; anything reading the drive is resumable and writes atomically;
  manifests store paths relative to `SMARTS_DATA_ROOT`; tests never require the drive; tell Rae
  how long a drive job will take before starting it.
- **Local working set** (`data/smarts_dev/`, `data/smarts_sample/`) lives only in the main
  checkout and is gitignored. In a worktree, symlink it:
  `ln -s /Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/smarts_dev data/smarts_dev`
  (same for `smarts_sample`). Never write new local data inside a worktree.
- **Downloads (Rae, 2026-12-22):** search `docs/DATA_LOG.md` before downloading anything, in case we already have it. Ask Rae first with size, time and
  destination; run large downloads one at a time. Log anything over ~100 MB there in the same commit, with when it can go. When the task ends, propose moving it to
  Data_Vault or deleting it (Rae's OK for either).
- **Run sizes:** ~5 files, run freely. The 29-file debug set or larger: ask Rae first.
  Hundreds to thousands of files: Rae runs them locally, not a session.

## Agent sessions

Rae runs several agent sessions in parallel, each on its own worktree
branch, and reviews their work through reports. If you're working on a
task from `docs/TASKS.md`:

- Read your role file in `.claude/agents/` if you were given one.
- **Legibility is the point.** End every task with the `write-report`
  skill. Make plots of failure modes, not just aggregate numbers (see
  "Plots" above: figures are expected, not optional). Put
  decisions that belong to Rae under "Open questions for Rae" instead of
  making them silently.
- **Don't move the goalposts.** Never edit `benchmarks/goals.json`,
  `benchmarks/scorecard.py`'s metric definitions, `claude_files/evaluation.py`,
  `datasets/` manifests, or existing test assertions as part of a method
  task. Propose changes in the report. Never evaluate on
  `datasets/holdout.csv` unless Rae says so.
- **Threshold tuning rule (Rae, 2026-11-21):** tune on one of `dev_medium_clean_v3` / `dev_medium_b_clean_v2`, judge on the
  other; the pick must keep the wrong rate at or below the tuning set's baseline in **both** coverage modes (full-year
  and assigned), and a change is adopted only if it does not regress on either set.
  **Wrong answers when adopting (Rae, 2026-12-22):** per run, 1-3 more wrong stars than the baseline is a warning: list those stars and
  what was gained in the report, and Rae decides. 4 or more fails (`check_goals.py`). This never loosens the tuning step above: a
  threshold pick still may not add a single wrong star on the tuning set.
  **Noise tolerance for ranker judgements (Rae, 2026-12-16):** ranker retrains are judged on the mean of >= 3 seeds
  (`tools/compare_ranker_variants.py`, P94), and "regress" / "rise" means a change larger than the measured seed noise: the 95%
  range of the default model against itself in the same set and mode (P94 null test, centred: 0.011-0.020 success and 0.003-0.006 wrong rate as of 2026-12-16),
  applied to success and to the wrong rate. Deterministic pipeline scorecards have no such tolerance; the star counts above apply.
- Any claim of improvement needs a before/after `check_goals.py --baseline`
  on the same dataset string.
- Synthetic scorecards (≤ ~200 stars) and `dev_small_clean_v3` are "quick checks".
  **dev_medium_clean_v3 full-year (851 stars) is the default judging set for method changes**
  (`--manifest datasets/dev_medium_clean_v3.csv --data-root data/smarts_dev --ignore-manifest-sectors`,
  ~40 s full-year at 6 workers on the M5 Pro, assigned is shorter; Rae's standing OK, 2026-10-21; baseline
  `benchmarks/baselines/dev_medium_clean_v3_fullyear_v10.json`; `dev_medium_clean_v3_assigned_v10` for assigned). Use assigned coverage (no
  `--ignore-manifest-sectors`) for coverage-robustness work. Never run the holdout
  without Rae; anything larger than dev_medium is Rae's local job.
- New follow-up ideas go at the end of `docs/TASKS_PROPOSED.md`.
- **Bibliography (Rae, 2026-12-14):** every paper, dataset or software package behind a decision, a quoted number
  or a comparison gets an entry in `docs/BIBLIOGRAPHY.md`, in the same commit as the work. Follow the rules at the top
  of that file: citation checked against ADS, arXiv or Crossref, never from memory (`$ADS_API_TOKEN` is set for the
  ADS API); what was used and from which section, table or equation; which task and decision; how much was read.

## Performance changes

Before optimizing, profile. Any performance change should be benchmarked
before/after; if a reversion happens (e.g. batched per-scale FFT in
`_cwt_morlet` was tried and found slower than single `fft(data)`),
document the measured rationale in code comments so it isn't re-tried
blind later.

## Version control

GitHub repo `rae-holcomb/ss_redevelopment`. Commit and push notable
changes; keep `docs/PROJECT_CONTEXT.md`'s changelog updated per its own
"How to maintain this document" instructions when you make a notable
decision, resolve an open issue, or discover something future sessions
should know.
