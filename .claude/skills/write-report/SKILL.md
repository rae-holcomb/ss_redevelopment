---
name: write-report
description: Write up any investigation, experiment, data audit, or code change for Rae using the project's report contract (README + figures + executed notebook + metrics). Use at the end of every agent task in this repo, and whenever results need to be shown to Rae.
---

# Writing a report for Rae

Rae supervises several agents at once. She judges your work by reading the
report first, checking it against the notebook, then reading the diff, so
the report has to stand on its own and has to be honest.

## 1. Scaffold

```bash
/opt/anaconda3/envs/ss_openblas/bin/python tools/new_report.py <kebab-slug> --title "<Title>"
```

This creates `reports/YYYY-MM-DD_<slug>/` with `README.md`, `notebook.ipynb`,
`figures/`, `data/`. Never hand-roll a different layout.

## 2. Fill the README (every section, in order)

- **Key Question/Problem** (Rae, 2026-12-22): the first section, above the TL;DR. One to three plain sentences
  saying which question this work set out to answer, or which problem it set out to solve, and why it matters. Rae
  reads it weeks later to remember what the session was for, so write it for someone who has forgotten the task:
  no task IDs on their own, no results, no method. If the question changed along the way, say so here.
- **TL;DR**: the answer first, with the headline number. "acf_fft_highpass
  recall below 1 d went 0.62 → 0.81 on synthetic n=200 seed 0; no
  regressions." Not "I investigated...". **About 300 words at most** (Rae,
  2026-12-16, loosened from 150 because summaries were getting too compressed
  to follow): the answer, the headline numbers, enough context to understand
  them, and what Rae needs to decide. **Clarity beats brevity:** write full
  sentences, say what each number measures, and name tasks by what they do,
  not only by ID. Everything else (per-bin tables, caveats, secondary
  findings, method detail) goes under Results, which can be as long as it needs.
- **Task and goals**: name the task in `docs/TASKS.md` and the goal IDs from
  `benchmarks/goals.json`, plus any scope or limits you were given. Don't repeat the Key Question/Problem.
- **What I did**: datasets by their exact scorecard dataset string, and the
  commands you ran.
- **Results**:
  - For any code change: paste the output of
    `benchmarks/check_goals.py <new>/metrics.json --baseline <old>/metrics.json`.
  - **Figures are required, not optional** (Rae, re-emphasized 2026-11-10).
    Back every headline number and every decision under "Open questions for
    Rae" with a figure: before/after or method-vs-baseline comparisons,
    distributions with thresholds marked, outcomes vs period bin / coverage
    class, and so on. Most reports need at least 3–5. If something truly
    can't be plotted, say why in one line.
  - For every figure: embed it in the README next to the claim it supports,
    then add one sentence telling Rae what to look at.
  - Show failure modes, not just aggregates: pick 3–6 representative stars
    that still fail and plot them (light curve, ACF with candidate periods
    marked, method spectra). `claude_files/plotting.py` has helpers.
- **What didn't work**: dead ends, with the measured reason.
- **Open questions for Rae**: anything that's her decision (thresholds,
  goals, scientific judgment calls), anything that looked suspicious, and
  ideas you didn't pursue.
- **Reproduce**: exact commands from the repo root.

## 3. Notebook

- The notebook must regenerate every README figure from saved data
  (`data/` for small tables, or a named `runs/` directory). Keep heavy
  computation in scripts, not the notebook.
- Execute it so Rae sees outputs without running anything:
  ```bash
  /opt/anaconda3/envs/ss_openblas/bin/python tools/run_notebook.py reports/<folder>/notebook.ipynb
  ```
- Put markdown cells between figures explaining what each one shows.

## 4. Honesty rules

- Report negative and null results plainly. A clear "this didn't help, here's
  why" is a successful report.
- Never claim an improvement without a before/after scorecard on the same
  dataset string and seed.
- Quote numbers from computed output. Never do arithmetic by hand.
- If you deviated from the task brief, say so in the TL;DR.
- Mark the README `Status:` as `draft` until Rae has reviewed it.

## 5. Finish

- Add a terse dated changelog entry to `docs/PROJECT_CONTEXT.md` pointing at
  the report folder. Update its Section 4 if you resolved or found an open
  issue.
- Update the task's status line (in `docs/TASKS.md`, or `docs/TASKS_PROPOSED.md` for a P##).
- New follow-up ideas go at the end of `docs/TASKS_PROPOSED.md`, a few lines each; detail stays in your report.
- Add every source your task relied on to `docs/BIBLIOGRAPHY.md` (rules at the top of that file; check each
  citation on ADS with `$ADS_API_TOKEN`, never from memory), or add a "Used for" line to an existing entry. List
  them in a short **Citations** section at the end of the README too.
- Commit the report together with the code it describes, on your task branch.
