# Row-filling brief for lane dstarts helpers (design round d089)

You fill one row per PATH of the start, restart and escape inventory of the
R package frmtmb at commit bb39de74. The tree is
`C:/Users/adf44/source/r/frmtmb-wt-dstarts` (core `R/`, extensions under
`extensions/<pkg>/R/`, tests under `tests/testthat/` and
`extensions/<pkg>/tests/testthat/`). The list of every path and its
helpers is `dev/dstarts-out/pathlist.txt` (columns: group, role, key,
file:line range, parent). The groups are:

- G1 cold start from the data; G2 warm start through a change of scale;
  G3 recovery after the optimizer fails; G4 same-point restart, second
  descent, Newton polish; G5 directional escape from a stationary point or
  boundary; G6 dispersed multi-start; G7 family-specific global search;
  G8 integration-rule re-anchoring; G9 stop acceptance; G10 fit-end probe
  that reports and does not move the fit.

The orchestrator is `fit_assembled()` (R/fit.R:1392-2269); `frm()`
(R/fit.R:1002-1206) calls it, and for a model with a nonlinear body calls
`nl_fit_probed()` with a `run()` closure that calls it. The optimizer
entry is `optimize_obj()` (R/fit.R:4332), which calls `run_optimizer()`.

## Rules (binding)

- READ ONLY. Do not edit any file except the ONE output file named in
  your task. No git writes. Read-only git (`git log`, `git show`,
  `git blame`, `git log -S`) only, always with `GIT_OPTIONAL_LOCKS=0`
  set in the same command. Never run `git diff`.
- Do not run R. This is a static reading. Every claim is a reading of the
  code and must cite file:line.
- Bash: use absolute paths. Write the output file with the Write tool.
- US English. No em dashes. No emojis.

## Output

A tab-separated file, UTF-8, with this header line exactly, one row per
path in your task, no tab or newline inside a field (use "; " to
separate items):

```
key	trigger_code	trigger_words	searches	concludes	reports	model_classes	origin	assumes	undoes	tests	open_residues	notes
```

- `key`: as in pathlist.txt (e.g. `frmtmb::make_start`).
- `trigger_code`: the condition(s) under which it runs, as code with
  file:line, including the guard at its call site in fit_assembled() or
  frm() and the early returns inside it (e.g. `is.null(bw) &&
  announce_start && cold_start` at R/fit.R:1903). Short but exact.
- `trigger_words`: the same in one plain sentence.
- `searches`: what it tries: which starts (how built, how many, which
  parameters move, by how much), which directions, scales or grids, which
  family-specific search; the maximum number of optimizer runs or
  objective evaluations it can add, where the code bounds it (control
  options and constants with their default values and file:line).
- `concludes`: the acceptance rule: what it keeps and when (gain
  threshold with its value, tie rule, what it returns when nothing wins).
- `reports`: what the user sees: convergence code changes, fields set on
  `fit$opt` (e.g. `opt$stationary_escape`), every `frmtmb_*` condition
  class it or its helpers raise with its kind (warning, message, error),
  verbose lines; or "silent".
- `model_classes`: which models reach it (families, terms such as
  `mo()`, `gp()`, `s()`, nonlinear bodies, random effects, priors,
  REML, quadrature, importance, extensions), from the trigger.
- `origin`: the commit that added the function: run
  `GIT_OPTIONAL_LOCKS=0 git log -S'<name> <- function' --reverse
  --format='%h %ad %s' --date=short -- R/ extensions/ | head -1`, then
  `git show --stat --format=%B <hash> | head -60` and quote the defect
  it fixed with its numbers in a few words, and any backlog item it
  says it closed. If the function moved files, the first commit is the
  add; say so if you see a move.
- `assumes`: what must have run before it, and what state it reads
  (e.g. "reads opt from optimize_obj(); runs after escape_stationary()").
- `undoes`: which earlier path's result it can replace, revert, or
  overrule, and which later path can replace or revert its own result.
- `tests`: the test files that pin it: grep `tests/testthat` and
  `extensions/*/tests/testthat` for the function's name, its helpers'
  names, its condition classes and a distinctive phrase of its message.
  Name the files (basename) and, for the strongest, the `test_that()`
  title. Say "none found by grep" if so.
- `open_residues`: open items in `dev/test-backlog.md` that name the
  path, a helper, or its behavior and are not marked CLOSED, FIXED,
  WITHDRAWN or superseded: give the backlog line number, severity and a
  five-word gist. Grep by name and by distinctive phrases.
- `notes`: anything the row needs: a helper that does a different job
  from its parent, a second trigger, a constant that looks tuned to one
  case, two paths that do the same thing for different model classes,
  a dead branch you can show dead by construction (say "by reading").

Be exact and terse. A reviewer will sample rows and check every
file:line, class and number against the code. Prefer "not settled by
reading" to a guess.

When done, report: the output path, the number of rows, and in a few
lines anything surprising (paths that duplicate each other, paths that
undo each other, a guard that can never be true, a missing path that is
not in pathlist.txt but should be: give its name and file:line).
