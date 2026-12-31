# Handing a round to a new session

Written 2026-09-24 at the 0.63.0 release, rewritten 2026-09-28 at the
0.64.0 brms-parity release, 2026-09-29 at the 0.65.0 and 0.66.0
releases, 2026-09-30 at the 0.67.0 release, 2026-10-06 at the
0.68.0 release, 2026-10-07 at the 0.69.0 release, 2026-10-13 at the
0.70.0 release, 2026-10-14 at the 0.71.0 release, 2026-10-20 at the
0.72.0 release, 2026-10-21 at the 0.73.0 release, 2026-10-23 at the
0.74.0 release, 2026-10-24 at the 0.75.0 release, 2026-10-27 at the
0.76.0 release, 2026-10-28 at the 0.77.0 release, 2026-10-29 at the
0.78.0 release, 2026-11-04 at the 0.79.0 release, 2026-11-07 at the
0.80.0 release, 2026-11-10 at the 0.81.0 release, 2026-11-12 at the
0.82.0 release, 2026-11-14 at the 0.83.0 release, 2026-11-18 at the
0.84.0 release, 2026-12-01 at the 0.85.0 release, 2026-12-01 at
the 0.86.0 release, 2026-12-05 at the 0.87.0 release, 2026-12-07 at the 0.88.0 release,
2026-12-11 at the 0.89.0 release, 2026-12-16 at the 0.90.0 release and
2026-12-31 at the 0.91.0 release. Read this, then
`dev/extension-gaps-plan.md`, then `dev/organizer-rules.md` and
`dev/lane-rules.md`. Read `dev/machine-library.md` BEFORE you run
anything: the library has been lost TEN times, the tenth on
2026-12-10 at a Windows Update restart, with no known cause; the file
records each loss and its restore.

## The 0.91.0 release: the backlog workers, consolidated 2026-12-31

`dev/round-2026-12-31.md` is the record. This was not a round of lanes: 52
commits went straight to main after 0.90.0, each with its own tests, first
the pruning and MEDIUM items and then two sets of backlog workers. The
commit messages carry the reasons.

Versions: frmtmb **0.91.0**; frmtmb.eam 0.16.1 (`frmtmb (>= 0.88.0)`),
frmtmb.sample 0.33.0 (`frmtmb (>= 0.91.0)`), frmtmb.survival 0.6.2
(`frmtmb (>= 0.90.0)`); the rest unchanged. The library is
`C:/Users/adf44/source/r/rellib-r33`; `rellib-r32` keeps 0.90.0. The corpus
baseline is `dev/fitcorpus/data/baseline-091.tsv`.

### What to know next time

- An update of rstan can change a verdict of the survey with no change in
  frmtmb. Measure the pair on the previous release's library first: if it
  reads the same there, the cause is upstream or in the script.
- Read `<outdir>/logs/nl-sweep.log` after the survey. The sweep had failed
  since `ordbeta` was added, and only its log said so. `dev/equiv-run.sh`
  prints a failure now.
- `dev/rel091-constants.R` compares the top-level constants (step 10);
  `dev/rel080-installed.R` and its copies compare functions only.
- The machine has 24 cores. The checks ran in parallel, about 20 R processes
  at a time, with no failure that load explains. The limit of three processes
  in `dev/release/checklist.md` was for the old machine.
- Many `git` calls in a shell loop take seconds each under that load. Take
  one diff and read it with a script.

## The 0.90.0 release: round R2, consolidated 2026-12-15 to 2026-12-16

`dev/round-2026-12-15.md` is the record, and `dev/rel090-log.md` the
consolidator's running log. Six lanes on a7d3a6d2 (0.89.1): base3 (the
0.89.1 corpus baseline on RTMB 3.0), r2cases (55 corpus cases), olre,
runoff (a run-off coefficient or cutpoint is an edge without an SE),
certlow (an SE lost on a flat direction is undetermined, lost_flat), and
startchk (the start check on T3 fits; tiers from declarations). Main
merged them; one release commit on `r90-merge`.

At the release, main decided with the user's approval to take nl_limit
off the start check's no-maximum list: on test-fit-restart.R's
Michaelis-Menten ridge the body has an interior maximum 8.31 above the
ridge, which the check reaches on 20 of 20 draws (7 of 20 while it was
skipped); no [JOIN] fit carries nl_limit, and one suite test's verdict
changes (pinned with `starts = 0`).

[JOIN] on startchk's 199 cases: right 78, at the maximum 100, silent 16,
controls 151 of 151 quiet, 0 worse than 0.89.1, as startchk's join-m8. All
254 cases: silent 61 -> 26, controls 192 of 194 quiet (191 on 0.89.1); 1
draw "worse", n-nl-body-asym (NOREPRO; its reference is known wrong).
The ported suite and the survey's compat frames: 0 changes. The survey:
172 pairs, 0 verdicts changed, headline 89.3 [84.8, 93.9] as at 0.89.0;
translator audit 0 BLIND after a harness fix (below).

Versions: frmtmb **0.90.0**; frmtmb.spatial 0.6.0 (`frmtmb (>= 0.89.0)`),
frmtmb.survival 0.6.1 (`frmtmb (>= 0.90.0)`); the rest unchanged. The
library is `C:/Users/adf44/source/r/rellib-r32`; `rellib-r31` keeps 0.89.1.

### What to know next time

- A fresh worktree lacks the gitignored `dev/brms-suite/` and
  `dev/brmsport-bin2-log/`; copy or create them before the port phase.
- A job file that R reads must hold `C:/...` paths: Git Bash converts
  `/c/...` only in arguments, so `test_file()` found no file.
- Reinstalling core while runs read the library risks them; install a
  change into a scratch library ahead of the release one, and reinstall
  the release library while only runs on another library are going.
- A test's expectation count in a file several lanes changed is the
  sum of each lane's change over the base; run the base and each lane's
  file on its own build (the lane's worktree and review library ahead
  of the base library) to read it.
- R CMD check of core takes about 3.5 h beside two session processes
  (tests 124 min, vignettes 37 min); plain sessions take about 4 h and
  gated sessions about 12.7 h (test-fuzz.R alone runs for hours).
- The start check runs after any optimizer frm() is given. A harness
  that hands frm() an optimizer returning a chosen point (the survey's
  L1 refits) must pass `starts = 0`, or a T3 fit comes back at a
  maximum. The translator audit caught it (13 BLIND blocks); the survey
  verdicts did not. Read the audit's BLIND count against 0 every release.

## The 0.89.0 release: design round d089 and round R1, consolidated 2026-12-10 to 2026-12-11

`dev/round-20261209.md` is the record, and `dev/rel089-log.md` the
consolidator's running log. Design round d089 (five dev-only commits:
dcorpus, dstarts, dcert, dcond, dsynth) wrote the fit corpus
`dev/fitcorpus/` and the design `dev/design-certification.md`; round R1
(flat, hmmst, nestq, cert, sedrop) implemented its first round: the
certificate `fit$cert`, the `frmtmb_cert_<level>` classes (27 renames, 1
removal), the flat test, per-parameter SE drops, separation under a proper
prior (`separation_held`), nested-quadrature escapes, and hmm_starts()'s
refit conditions. The flat test failed 87 expectations on the merged build;
a follow-up fix on the merged tree ("one direction, one verdict") is in the
release commit, its why in a marked section of the message.

R1's silent-draw targets are NOT met: 160 of 197 (limit 120), 8 of 41 cases
(6), 40 on [JOIN] (30). The user shipped 0.89.0 below them on 2026-12-11.
Controls 0 of 3020 warned. Cost, frm() on the 151 [JOIN] controls
against 0.88.0's (interleaved rounds, minimum of 5), final build:
summed 1.289, median 1.186, largest 1.88. On 2026-12-10, on the same
151 models: 1.312, 1.204 and 1.91, the flat test alone 1.311. The
survey's headline stays 89.3 with 0 verdict changes; the ported
suite's ledgers flip 0 rows.

Versions: frmtmb **0.89.0**; frmtmb.latent 0.9.0, frmtmb.sample 0.32.1,
frmtmb.spatial 0.5.3, frmtmb.survival 0.6.0, each needing frmtmb 0.89.0. The
library is `C:/Users/adf44/source/r/rellib-r30`; `rellib-r29` keeps bb39de74.

### What to know next time

- Scan the whole suite on the FINAL build of any follow-up fix. The flat
  fix's last change was checked on 25 focus files; the release tiers then
  found three more files whose flat warnings escape, and OpenBLAS
  failures in test-cert.R and test-se-reparam.R.
- The machine restarts for Windows Update without warning, and the restart
  hollows the user library (the tenth loss, `dev/machine-library.md`). A
  driver that dies at a restart must be restarted by phase; a restore takes
  CRAN's current binaries, so brms 2.24.0 comes from
  `dev/brms-suite/brms_2.24.0.tar.gz`. Two test results moved with the
  restored library alone (test-stan-control.R, test-quadrature-defects.R);
  run the old build beside the new one to tell such a move from the
  release.
- Corpus baselines depend on the library build. The CRAN RTMB 2.0 binary
  that the restore of 2026-12-11 installed (built against TMB 1.9.27's
  headers) moved 11 ulp draws in four correlated-slope cases against
  `baseline-088.tsv`, which an RTMB built against TMB 1.9.25's headers
  gave; 0.88.0 moves the same 11 (`dev/rel089-log.md`, 'Corpus: "worse:
  11" is the library'). Record the RTMB and TMB builds (version, the TMB
  headers, the build date) with each corpus run, and rerun the baseline
  after a library change before reading "worse".
- A survey run straight after a library restore pays about 36 s of first-run
  cost on 82 pairs; time one pair again before reading the cost.
- A new help topic needs a line in `_pkgdown.yml`; check_pkgdown() catches
  it, and the docs phase fails without it.
- The corpus scores an edge raised as a message as silent.


## The 0.88.0 round, opened 2026-12-05, consolidated 2026-12-06 to 2026-12-07

`dev/round-20261205.md` is this round's record, and `dev/rel088-log.md` the
consolidator's running log. Ten lanes on 259949fc (port224, compoisk, parity4,
aldglobal2, gpjoint, slopes2, nlpole2, gpdraw, silent3, seremeas), each with
`dev/<lane>-findings.md` and `dev/reviews/2026-12-06-<lane>.md` (FIX, fix rounds
done). Merged by `dev/rel088-merge.sh` with one conflict (`fit_assembled()`'s
signature, gpjoint and slopes2); silent3's later refusal decision re-merged by
`dev/rel088-remerge.sh`. One merge defect fixed here: a centered fit's sparse
joint covariance lacked silent3's alias null (`jcs_alias_add()`). The ported
suite: bins 1 and 2 732 of 1084, 732 of 825 transferable (88.7%). The survey's
headline stays 89.3, Wald [84.8, 93.9], with 0 verdict changes.

Lane routeb (route (b) at the boundary) ran on a plain copy of the tree
after the ten-lane build and was merged after it: 5778 fixed for 2 x 2 us()
correlations, 5732 14 to 7, the rest filed. Its commit follows the release
commit (`dev/rel088-commit.sh`; the release commit holds its eight files as
it found them, `dev/rel088-preroutb.sh`). Its record, review and the 37
scripts they cite are in its commit (`dev/routeb-findings.md`,
`dev/reviews/2026-12-07-routeb.md`). NEWS and the help state costs measured on the merged
build, one fit at a time (main, 2026-12-08).
The commit script reads `dev/rel088-log/preroutb-rel/` (gitignored) for the
release commit's copies of routeb's files: keep it until the commit is made.
The routeb commit also corrects slopes2's "256 of 256" to 251 of 256 in NEWS
and a comment (`dev/rel088-log/preroutb-extra/`, also needed at commit
time); the release commit keeps 256 of 256, true there.
After the release review (FIX, then SHIP): routeb's record, review and 37
scripts committed with it; quantile costs and gp() multipliers from the merged
build; NEWS sentences at 25 words or fewer; dry run exit 0, 854 paths.
Then every cost figure in NEWS and the help was remeasured on the merged build
(`dev/rel088-kt/cost2/`); the 2000-position gp() draw figure is removed
(frm() refuses an exact gp() above 500 positions); dry run exit 0, 875 paths.
After routeb's merge: survey 0 verdict changes, headline 89.3; frmtmb
R CMD check 1 NOTE (V8); 3795 functions, 0 differ; dry run exit 0.

Versions: frmtmb **0.88.0**; frmtmb.eam 0.16.0 and frmtmb.learn 0.8.0 (each
needs frmtmb 0.88.0); frmtmb.sample 0.32.0 (floor 0.87.0, its suite passes on
0.87.1). The library is `C:/Users/adf44/source/r/rellib-r28`; `rellib-r27` keeps
0.87.1; brms 2.24.0 and mice 3.20.0 are in the user library (no uplib).

### What to know next time

- A lane can change files after its merge (a user decision, a rewritten commit
  message, a diagnosis script): list every lane again against its merge stamp
  before the tiers, and rebuild a shared path from the base with every lane's
  current file (`dev/rel088-remerge.sh`) rather than patching it.
- Git Bash `sed -i` and `sed` with output redirected can drop CR bytes of a
  CRLF file; check `tr -cd '\r' | wc -c` against `wc -l` after any edit, and
  use perl with `:raw` for line moves.
- A gitignored log folder the port tooling writes into
  (`dev/brmsport-bin2-log/`) does not exist in a fresh worktree: create it
  before `dev/brmsport-bin2-all.sh`.
- The port generator copies a verdict's reason into the generated tests:
  a dev/ path in a hand-written verdict reaches a shipped file. Grep the
  generated tests after a regeneration.
- `dev/release/*-files/` and `*-sessions/` are not gitignored: the commit
  script excludes them.
- test-xbeta-zibb-hurdle-cum.R:454 warns under this machine's OpenBLAS copies
  on 0.87.1 too (filed LOW); ubuntu CI was green at 259949fc.

## The 0.87.0 round (brms 2.24.0), opened 2026-12-03, consolidated 2026-12-04 to 2026-12-05

`dev/round-20261203.md` is this round's record, and `dev/rel087-log.md` the
consolidator's running log. brms 2.24.0 reached CRAN on 2026-12-01 and turned
0.86.0's CI red; eight lanes (trunc, compois, ordinal, ordbeta, misc, cox, gpby,
ppout) on 51f65ffe matched it. Each has `dev/<lane>-findings.md` and its reviews
`dev/reviews/2026-12-03-<lane>*.md`, all ending SHIP. Merged by
`dev/rel087-merge.sh` with one conflict (two "row 16h" blocks in
test-brms-likelihood.R; ordbeta's are 16n and 16o now). The CI pin is gone.
`set_prior()` refuses argument lengths other than 1 or the common one, as brms
2.24.0 does. The ported brms suite was regenerated against brms 2.24.0: bin 1
414 of 521, bins 1 and 2 654 of 1084 (654 of 831 transferable). The survey's
headline stays 89.3, Wald [84.8, 93.9], with 0 verdict changes.

Versions: frmtmb **0.87.0**; frmtmb.eam 0.15.0, latent 0.8.0, sample 0.31.0,
survival 0.5.0 (each needs frmtmb 0.87.0), spatial 0.5.2 (help only). The
library is `C:/Users/adf44/source/r/rellib-r26`; `rellib-r25` keeps 0.86.0;
brms 2.24.0 and mice 3.20.0 are only in `uplib-r87` (the user library still has
brms 2.23.0 and mice 3.19.0): start a run with
`FRMTMB_RELLIB=C:/Users/adf44/source/r/uplib-r87`.

### What to know next time

- `git merge-file --union` keeps one copy of a suffix that two inserts share:
  two upstream entries lost their "- Status: not reported." line. Check a union
  merge block by block (`dev/rel087-unioncheck.sh`).
- A subagent that edits files can change their line endings while saying it
  did not. Check `git ls-files --eol` against a lane checkout after any
  delegated edit.
- The ported suite's ids are brms test lines, so a brms release moves them:
  re-key through a line map (`dev/rel087-linemap.py`), verify the text at both
  lines, and check repeated lines (`expect_true(length(res) == n)`), which a
  sequence matcher can pair wrongly.
- `read.dcf()[1L, 1L]` keeps the field name; `identical()` against an unnamed
  string is then FALSE.
- A key-table item that fails tests by design leaves `testthat-problems.rds` in
  the package's tests; R CMD check's stray-file guard then refuses to build.
  Delete it before a check.
- The survey's logs print frmtmb's library only; brms comes from the library
  order.

## The 0.86.0 round, opened 2026-11-30, consolidated 2026-12-01

`dev/round-20261130.md` is this round's record, and `dev/rel086-log.md` the
consolidator's running log. Four lanes (smallsilent, ordmix, drawlaw, gp) started
on `00c68f48` while 0.85.0 was consolidated, and main moved them onto `cdef52b7` on
2026-12-01 by a fast-forward plus a 3-way merge of overlapping files. Each has
`dev/<lane>-findings.md` and its reviews in `dev/reviews/` (2026-11-30 and
2026-12-01, all ending SHIP; gp after a third fix round). The release tree is
`f4dddeef` (0.85.0 plus the mitml test fix) with the four merged
(`dev/rel086-merge.sh`, `-backlog.pl`, `-release-fix.sh`): 0 conflicts, the five
shared files in separate functions. The consolidation fixed the 0.85.0 short
checks' L3 and N1 in `re_centered_exact()`, and its new test found that
`cen$K` partly matched `cen$Ki` when `K` was absent. The survey's headline stays
89.3, Wald [84.8, 93.9], with 0 verdict changes; the ported suite moves no row.

Versions: frmtmb **0.86.0**; no extension changed or bumped. The library is
`C:/Users/adf44/source/r/rellib-r25`; `rellib-r24` keeps 0.85.0.

### What to know next time

- A lane moved onto a new base can have an index that lags its HEAD. List its
  paths against HEAD's tree (`dev/rel086-list.sh`), and stage from the working
  tree; the commit script's take_list does both.
- `$` on a list matches a prefix: `cen$K` returns `cen$Ki` when `K` is absent. Read
  a list element whose name is a prefix of another with `[[ ]]`. A test that
  removes the element is what found it.
- CHOLMOD warns ("not positive definite") before `Matrix::Cholesky()` fails; a
  `tryCatch(error = )` lets the warning escape into a test.
- Roxygen of `frmtmb-draws-deprecated.Rd` depends on what the session loaded
  first (alone: gratia's `posterior_samples()` signature; after core's roxygen:
  the tracked text). Filed LOW; until then, put the file back to HEAD's after an
  install's roxygen.
- A lane's key-table numbers can come from an earlier build of the lane than the
  one that shipped (ordmix's llobj 38 of 422, drawlaw's fires `said` field).
  Read expected.md's build column before calling a row moved.
- A cost ratio measured beside two other R processes moves by up to 0.24 against
  the lane's (gp n 40: 1.82 against 2.06) while every row is identical with the
  wall masked: timing on a loaded machine is not a code result.

## The 0.85.0 round, opened 2026-11-22, consolidated 2026-11-30 to 2026-12-01

`dev/round-20261122.md` is this round's record, and `dev/rel085-log.md` the
consolidator's running log. Eight lanes off `00c68f48` (0.84.0 plus the covr test
fixes and the pkgcheck CI change), each with `dev/<lane>-findings.md` and its reviews
in `dev/reviews/` (dated 2026-11-24 to 2026-11-30, all ending SHIP), merged in the
order gratia, cumse, slopecenter, parity3, smoothsd, aldglobal, nlpole, quadanchor
(`dev/rel085-merge.sh`, `-news.R`, `-backlog.R`, `-release-fix.sh`). Four conflicts
(`R/se-reparam.R` and `R/methods-fit.R` twice: cumse x slopecenter on the joint
covariance, parity3 x slopecenter on the removed condVar block; `R/se-check.R`:
slopecenter x smoothsd after `se_sd_scale()`), and five readers that read `sdr_of()`
where a centered fit needs `sdr_joint_of()`. The centered sparse branch of
`re_cov_ctx()` was unreachable on a default fit at first (every centered fit carries
`cov_fixed_root`, so ranef() and coef() took the dense route: 32.6 s and 1.2 GB at
3000 groups, NA above 8000 joint parameters); the release review (F1) opened it, and
it is now the default for a centered fit with nothing repaired
(`test-ranef-centered.R`). The route alone did not cut the time: `joint_precision()`
runs a once-per-fit reader check (`joint_reader_check()`, a dense probe, 31.6 s at
3000 groups), which the sparse route now skips; ranef() there takes 3.30 s, all of it
`sdr_joint_of()`. emmeans() and in-sample fitted() still pay the check once per fit
(filed MEDIUM). The record's first "above the limit" measurement set
`joint_root_max`, which does not choose that route; the measurement above the limit
is the review's. The survey's headline stays 89.3, Wald [84.8, 93.9], with 0 verdict
changes; the ported suite flips brmsfit-methods:811 and :814 to pass.

Versions: frmtmb **0.85.0**; frmtmb.spatial **0.5.1**, frmtmb.sample **0.30.1**,
frmtmb.ode **0.7.5** and frmtmb.survival **0.4.1**, all needing 0.85.0 (the new
`ranef()` shape; spatial's `car()` drops its `condsd` slot). eam, latent, learn,
coupling keep theirs. The library is `C:/Users/adf44/source/r/rellib-r24`;
`rellib-r23` keeps 0.84.0.

### What to know next time

- A route measured by forcing its condition shows the route is right, not that a
  default fit reaches it. The consolidation measured the centered sparse branch with
  `cov_fixed_root` removed by hand and wrote it up as in place; no default fit took
  it. Assert the route a default fit takes, in a test.
- Time a fix that is about cost on the design that measured the cost. The first F1
  fix took the route and kept the time (35.7 s): a once-per-fit check one call
  earlier held it, and only a profile (`dev/rel085-ranef-prof.R`) found it.
- A lane that deletes a row of a generated file loses the edit at regeneration: parity3
  deleted three rows of `dev/brmsport-bin2-verdicts-manual.tsv`, which
  `dev/brmsport-bin2-verdicts-2t.R` writes, and bin 2 stopped at the consolidation.
  Edit the generator; check a lane's edits to `dev/brmsport-*` against what writes
  them.
- A fit whose joint covariance is filled at its first reader (`sdr_joint_of()`) makes
  every reader that reads `sdr_of()` call-order dependent. Grep every reader of
  `jointPrecision`, `joint_root`, `diag.cov.random` after any lane that touches the
  joint covariance, and test a route with the reads in both orders.
- A lane's text naming an API another lane removes (`ranef(condVar = TRUE)`) merges
  cleanly and breaks: grep each removed name across every lane's tree.
- The install's first roxygen of an extension runs before the other extensions are in
  the library, so a cross-package link can resolve otherwise; the docs check's second
  roxygen moved one frmtmb.sample Rd back. Roxygenise the extensions once more after
  all are installed, before the tiers.
- Rscript with `-e`, or a second Rscript in one shell command, segfaults at launch on
  this machine: every R call is a script file (`dev/lane-rules.md`).
- The key tables went to a subagent that only prepared copies (`dev/rel085-kt/`) and
  a queue; the consolidator ran it as one detached driver beside the chain's two R
  processes. That split kept the 3-process limit and the evidence in one place.
- The library was lost a ninth time on 2026-11-29 and restored from current CRAN
  binaries (82 packages differ from the manifest); gratia 0.12.1 broke one test.

## The 0.84.0 round, opened 2026-11-16, consolidated 2026-11-17 to 2026-11-18

`dev/round-20261116.md` is this round's record, and `dev/rel084-log.md` the
consolidator's running log. Eleven lanes off `b255350e` (0.83.0 plus the pkgcheck CI
fix), each with `dev/<lane>-findings.md` and `dev/reviews/2026-11-17-<lane>.md` (and
`<lane>-short.md` where one was written), and three measurement lanes (samplers,
codesize, cran; `dev/` records only), merged in the order sparsese, gpselimit,
slopetrig, alapse, nlband, quadesc, nbrobust, squant, drawdir, ordstarts, cdfname
(`dev/rel084-merge.sh`, `-news.R`, `-release-fix.sh`), then cdfname's
`dev/cdfname-rename.R` over the merged tree (0 lines: no other lane named `lcdf`).
Three files conflicted (`R/se-check.R`, `R/par-template.R`, `R/compat.R`), each the
union the brief named. The survey's headline stays 89.3, Wald [84.8, 93.9], with 0
verdict changes; the ported suite moves no row.

Versions: frmtmb **0.84.0**; frmtmb.eam **0.14.0** and frmtmb.survival **0.4.0**, both
needing 0.84.0 (the renamed `cdf` slot); frmtmb.coupling 0.6.2 (compat text). sample,
latent, ode, learn, spatial keep theirs. The library is
`C:/Users/adf44/source/r/rellib-r23`; `rellib-r22` keeps 0.83.0.

### What to know next time

- Seven of eleven lanes ended on FIX answered by a fix round with no short-check file
  on disk; the brief called them SHIP. Read every lane's last verdict and the files'
  mtimes first, and say which are unreviewed.
- A subagent's Write of a report file can be refused ("Subagents should return
  findings as text"); ask it to hand the summary back instead.
- A subagent's background job outlives its hand-back: the key-table agent left its
  ordstarts driver running; `dev/rel084-kt/run-queue.sh` waited on that driver's done
  file before taking the slot.
- Key tables across lanes interact: ordstarts' C0 (no default jittered starts) moved
  drawdir's mix40 verdict counts. The default fit now reaches the degenerate
  step-function suprema that 0.83.0's jittered starts declined; each warns at fit time,
  the Hessian is singular there, and predict() draws at the estimates. The
  consolidation first credited the swapped start; the release review's run, with the
  case builder's `suppressWarnings()` removed, showed no `frmtmb_mixture_swap`.
  Attribute a moved table by running the same script on the base library, and read the
  fit's own conditions, not only predict()'s.
- Never `tail -f` a log the chain appends to, even inside a Monitor: poll with
  `grep` in a loop.
- The survey's expected movers can be absent from the sampled pairs (no fixed-effect
  asym_laplace pair, slope columns with a ratio near 1): check which pairs a lane's
  change can reach before expecting a move.

## The 0.83.0 round, opened 2026-11-13, consolidated 2026-11-14

`dev/round-20261113.md` is this round's record, and `dev/rel083-log.md` the
consolidator's running log. Fourteen lanes off `ec8178d3` (0.82.0), each with
`dev/<lane>-findings.md` and `dev/reviews/2026-11-13-<lane>.md` and `-short.md`, merged
onto `8159568e` (0.82.1, lane ci082's CI fix) in the order selimit2, quadseam2,
slopescale, nlstop2, priors2, famend, silent2, arspat2, refits, parity2, wcheck2,
gpfield, predraw2, hygiene (`dev/rel083-merge.sh`, `-fix-*.R`, `-news.R`,
`-release-fix.sh`, `-nl-starts.R`). Three files conflicted, each resolved by a script.
The survey's headline is 89.3, Wald [84.8, 93.9]: p072 (asym_laplace x gr_cov) is a
decided refusal. The ported suite moves no row.

Versions: frmtmb **0.83.0**; frmtmb.sample **0.30.0** and frmtmb.spatial **0.5.0**, both
needing 0.83.0; frmtmb.latent 0.7.5 (tests only, floor 0.83.0). ode, eam, learn,
coupling and survival keep theirs. The library is `C:/Users/adf44/source/r/rellib-r22`;
`rellib-r21` keeps 0.82.0.

### What to know next time

- Eight of fourteen lanes ended on FIX answered by a fix round no written short check
  read. Read every lane's last verdict and the files' mtimes first; the coordinator then
  verified them by named checks (`dev/round-20261113.md`, "Lanes").
- Two lanes' merge notes for one conflict can disagree (famend and priors2 on the `at0`
  block); the later, reviewed note is the one to apply, and say so.
- A survey pair can be pinned by an old row of `dev/equiv-data/adjudication.tsv`: p072's
  measured verdict moved to a refusal but its 0.80.0 adjudication kept it "equivalent".
  Read `verdict_measured` against the adjudicated verdict for every changed pair, and
  rerun `dev/equiv-summary.R <outdir> --record` after an adjudication edit.
- famend's start move (inside every fit with a prior) moved other lanes' tables (priors2
  at 1e-12, a wcheck2 row that now fits); attribute by the lane library over the base.
- No `git status` or `git diff` in any tree: list a tree's paths with `git ls-files`
  plus `git hash-object --stdin-paths` against `git ls-files -s`
  (`dev/rel083-list.sh`), and use `git diff-tree` between commits.
- hygiene's `run-session.R` prints extension session state as LEAK lines tagged
  `[extension session state]`; the 0.82.0 summary script counts them as untagged.
- The selimit2 SE comparison is keyed by test (`dev/rel083-se-traced.R` writes a TEST
  line per `test_that()`; `dev/rel083-se-cmp.R`): a file whose new tests add fits shifts
  no record of another test.

## The 0.82.0 round, opened 2026-11-11, consolidated 2026-11-11 to 2026-11-12

`dev/round-20261111.md` is this round's record, and `dev/rel082-log.md` the
consolidator's running log. Twelve lanes off `e8abed0a` (0.81.0, pushed), each with
`dev/<lane>-findings.md` and `dev/reviews/2026-11-11-<lane>.md`, merged onto it in the
order boundfam, quadseam, ppdraw, wcheck, priortab, nlstop, gpstop, ordstart, silent,
arspat, names, sampfront (`dev/rel082-merge.sh`, `-news.R`, `-backlog.R`,
`-release-fix.sh`). 0 conflicts. The survey's headline stays 89.7, Wald [85.2, 94.2], with
0 verdict changes; the ported suite moves no row.

Versions: frmtmb **0.82.0**; frmtmb.sample **0.29.0** and frmtmb.spatial **0.4.0**, both
needing 0.82.0; frmtmb.survival 0.3.0 (floor 0.75.0); frmtmb.latent 0.7.4 (floor
0.80.0); frmtmb.eam 0.13.2 and frmtmb.ode 0.7.4 (tests only, floor 0.82.0, since the
release review). learn and coupling keep theirs. The release review
(`dev/reviews/2026-11-12-rel082.md`, FIX) and lane boundfam's consolidation fixes are
applied, boundfam's OpenBLAS fix (`jc_nan_lost()`) included. The
library is
`C:/Users/adf44/source/r/rellib-r21`; `rellib-r20` keeps 0.81.0.

### What to know next time

- Twelve lanes off one commit merge cleanly by hunk, but their tests meet only on the
  merged build: three conflicts surfaced only in its tiers (a gated Stan helper reading
  `ranef()` by block index; boundfam's limit rule against ppdraw's test; ordstart's
  default starts against ppdraw's ordinal-mixture test). Run the gated tier before the
  survey.
- A lane's change that runs inside every fit (here boundfam's limit rule) moves other
  lanes' tables: gpstop's sweep moved on boundfam's build alone. Attribute a moved row by
  fitting it on each lane's library over the base (`dev/rel082-keytables.sh
  gpstop-attrib`).
- Three spellings of "the user's cold start" (nlstop, gpstop, ordstart) became one,
  `cold_start` in `fit_assembled()`; a new search that should run only on the user's own
  fit reads it, and `autoscale_choose()` replays only the kept fit's messages.
- `strsplit()` of `""` is empty: an edit script that splits its lines drops every blank
  line (`dev/rel082-backlog.R`'s first run). Keep a blank line as it is.
- Two reviews ended in FIX and four lanes changed code after their review: read the last
  section's verdict and the files' mtimes against the review's, not the brief's summary.
- A subagent can rerun the key tables at one R process beside the tiers at two; the
  scripts that hard-code a lane library run as sed copies in a gitignored folder.
- A record a later step drops (the restart's `prior_escape`) is lost to every step that
  returns a fresh optimizer result; take it where it is made and put it back on the
  returned optimum, rather than trusting each later step to carry it.
- A lane can move after the merge. `dev/rel082-commit.sh`'s drift guard stops when a
  lane's path count differs from the merge's, when a single-lane path differs from the
  release tree, or when a lane's copy of a shared path does not merge into the release
  copy unchanged. `git status` can list a file whose time alone moved; porcelain
  `git diff` would tell, but it writes the index (stat refresh) whatever
  `GIT_OPTIONAL_LOCKS` says. Compare `git hash-object --stdin-paths` with
  `git ls-files -s` instead, and prove a dry run read-only by touching a tracked file
  in each tree and running it twice.
- Re-merging a lane's late fix into a file other lanes touched: rebuild the file from
  the base and every lane (`dev/rel082-remerge-one.sh`); a three-way merge into the
  release copy conflicts where the lane rewrote its own earlier hunks.
- A new test's absent case must accept both sides of a rounding-decided branch; run the
  lanes' new tests under OpenBLAS at consolidation (boundfam's `test-se-limit.R:200`).

## The 0.81.0 round, opened 2026-11-09, consolidated 2026-11-10

`dev/round-20261109.md` is this round's record, and `dev/rel081-log.md` the
consolidators' running log. Five lanes off `e0cce906` (0.80.0, pushed), each with
`dev/<lane>-findings.md` and `dev/reviews/2026-11-10-<lane>.md` (translator:
`2026-11-09-translator.md`), merged onto it in the order translator, compat, code8,
hollow, support (`dev/rel081-merge.sh`, `-release-fix.R`, `-release-fix2.R`, `-news.R`,
`-backlog.R`). 0 conflicts. The survey's headline moved from 89.0 to 89.7, Wald [85.2,
94.2]; the ported suite from 634 to 636 of 823.

Versions: frmtmb **0.81.0**; frmtmb.sample **0.28.0**, needing 0.81.0
(`row_lpdf(exact = )`); frmtmb.survival 0.2.3 (floor 0.75.0 unchanged). The other six
extensions keep theirs. The library is `C:/Users/adf44/source/r/rellib-r20`;
`rellib-r19` keeps 0.80.0.

### What to know next time

- `dev/brmsport-bin2-all.sh` needs `dev/brmsport-bin2-log/` before it starts, and a
  fresh worktree lacks it (gitignored): make it first. `dev/rel081-bin2.sh` does.
- The bin-2 pipeline rewrites `dev/brmsport-bin2-verdicts-manual.tsv` from
  `dev/brmsport-bin2-verdicts-2t.R` (and the 2P files from `-2p.R`). A lane that edits
  the tsv by hand loses the edit on regeneration. Put a lane's bin-2 rows into a moves
  file the generator sources (`dev/rel081-bin2-moves.R`, `dev/support-bin2-moves.R`),
  and diff the regenerated hand files against the merged tree's before reading flips.
- Git Bash's `grep` drops the CR, so a CRLF test with `grep` reads none; test with
  `tr -cd '\r' | wc -c`.
- `dev/upstream-bugs.md` numbers collide across lanes; check the merged file before
  taking a lane's number.
- Each survey pair starts a live-row child (2 R processes per pair): run
  `equiv-run.sh` with 1 job under the limit of three.
- loo's `validate_ll()` accepts `-Inf` in a log-likelihood and refuses `+Inf`, which is
  what `-Inf` becomes in the importance ratios, so `waic.matrix()` took a `-Inf` cell and
  gave NaN. Since the release review frmtmb.sample stops first, in all three functions,
  with `frmtmb_loglik_not_finite` (`loo_check_finite()` in `loo_matrix()`).
- A consolidation can be handed from one agent to another mid-chain. Write each chain
  so that its phases print start and end lines, and keep the running log current.
- The release review (SHIP, five minors) is applied by `dev/rel081-release-fix3.R`
  and its short check (FIX, one minor) by `dev/rel081-release-fix4.R`, both
  rerunnable. A review point that changes an extension's code needs that package's
  tiers, sessions and check again; `dev/rel081-fix4-verify.sh` is the form.
- A guard meant for every caller of a quantity goes where the quantity is built, and
  every other place that builds it needs the guard too: `pp_check()`'s `loo_*` types
  built their own `log_lik()` matrix and missed `loo_check_finite()` until the short
  check. Grep for every call of the reader, not only the helper.
- A rerunnable edit script must tell an insertion (old text inside the new) from a
  deletion (new text inside the old), or it reads a deletion as done.
- `pkgdown::check_pkgdown()` needs pandoc on PATH (and `RSTUDIO_PANDOC`), or it reads
  "Pandoc not available" for every package.

## The 0.80.0 round, opened 2026-11-06, consolidated 2026-11-06 to 2026-11-07

`dev/round-20261106.md` is this round's record, and `dev/rel080-log.md` the
consolidator's running log. Twelve lanes off `3cd2a0c8` (0.79.1 plus the `gp()` docs,
pushed), each with `dev/<lane>-findings.md` and `dev/reviews/2026-11-06-<lane>.md`,
merged onto it in the order ci, latperf, mfxse, loglik, osa, nestquad, arstep, fitedge,
bigx, nlstart, readers, superassign (`dev/rel080-merge.sh`, `-resolve.R`,
`-release-fix.R`, `-release-fix2.R`, `-news.R`, `-backlog.R`).

Versions: frmtmb **0.80.0**; frmtmb.sample **0.27.0** and frmtmb.latent **0.7.3**, needing
0.80.0; frmtmb.ode 0.7.3 and frmtmb.survival 0.2.2 (no `<<-`, floors unchanged). The
library is `C:/Users/adf44/source/r/rellib-r19`; `rellib-r18` keeps 0.79.1.

### What to know next time

- Read each lane's findings past its review's last section. Four lanes (fitedge,
  bigx, readers, nestquad) changed code after their review, and two of those
  changes met another lane on the merged build: fitedge's classed stop warnings
  broke a nestquad test that read `class(w)[1]`, and bigx's body basis stopped
  nlstart's sign probe from winning (3 fresh rows 1.6 to 43.7 low) until the probe
  ran without it. A lane's own key table on the merged build is what finds these.
- `dev/rel080-rerun.R` runs any lane or review script on the release build: it
  rewrites lane libraries and lane-tree paths in the script and in what it sources.
  Copy the lane's output folder into the release tree first if a summary reads
  its before arm.
- The 0.77.0 survey frame (rellib-r15) is gone; the survey reads 0.79.0's frame
  (rellib-r17). Keep rellib-r17 until a new frame is decided.
- `Rscript -e` with a long program under Git Bash segfaults here; write the R to a
  file. A bash `while read` loop over `uniq -c` output trims trailing blanks.
- A `git merge-file --union` of a file with no final newline, written back with
  `sed 's/$/\r/'`, leaves a lone CR, and git then reads the file as binary
  (`w/-text`), so autocrlf would not normalize it on commit.
- The ledger needs `dev/brms-suite/` (gitignored); copy it from the main checkout and keep
  it for the whole consolidation. A release review found two more merge interactions
  (bigx x nlstart on the probe refit, bigx's rank test on `0 + f`); both are in
  `dev/rel080-release-fix3.R`.

## The 0.79.0 round, opened 2026-10-29, consolidated 2026-11-04

`dev/round-20261104.md` is this round's record. Each lane has its findings and its
review (`dev/reviews/2026-11-02-<lane>.md`, `2026-11-03-ncgp.md`). Seven lanes off
`d5d0056d` (0.78.0, pushed), merged onto it in the order ncgp, gpgap, refuse, impsamp,
latres, nlfix, predread. The survey's headline moved from 83.6 to 89.0, Wald [84.5,
93.6], and 0 pairs read defect.

Versions: frmtmb **0.79.0**; frmtmb.sample **0.26.0**, frmtmb.learn **0.7.4** and frmtmb.latent **0.7.2**, needing
0.79.0; frmtmb.eam 0.13.1, frmtmb.survival 0.2.1. Spatial 0.3.0, coupling 0.6.1
and ode 0.7.2 keep theirs. The library is `C:/Users/adf44/source/r/rellib-r17`; `rellib-r16`
keeps 0.78.0.

### What to know next time

- `Matrix::Cholesky(env$spHess(...))` returns a stale factor: TMB refills one template and Matrix
  caches the factor in its slot. Clear `@factors` first. A green review ran this as an in-process
  script and did not compare it with the dense solve its table rested on.
- A heredoc in this shell halves backslashes, and an R `writeLines()` to a text file on Windows
  writes CRLF. Write R with the Write tool.
- A `timeout` around `dev/rel079-merge.sh` kills it between removing the copied lane files and
  writing their list. The next run reads every copy as a clash and keeps stale files. Clear
  `git ls-files --others` first, by hand, if that happens.
- The recorded survey and ledger run after the last merge; a merge rerun undoes them.
- `rel079-resolve.R` restores each tracked file no lane changed from its HEAD blob, so an edit there
  applies once on any rerun.
- A runner that copies a script at each job's start needs a copy per job. A job read a shared copy while the
  next job wrote it, and 3 of 84 jobs ran on a lane's library. A `lib:` line from another process cannot show that.
- Read the column before naming a cause. "Past 3000 rows" went into a report with no read of `n`.
- A path past about 260 characters segfaults Rscript here, and a `-e` with `>` under Git Bash writes a file named after what follows.
- First of the next round: `marginaleffects`' standard errors on group-level terms
  (`dev/test-backlog.md`, "Filed at the 0.79.0 release").

## The 0.78.0 round, 2026-10-28 to 2026-10-29

`dev/round-20261029.md` is this round's record. Each lane has its
findings (`dev/equiv-findings.md`, `dev/meme-findings.md`,
`dev/rescorpp-findings.md`) and its review with the fix-round checks
(`dev/reviews/2026-10-28-<lane>.md`). Three lanes off `ac4906bd` (0.77.0
plus one test fix, pushed), merged onto `ac4906bd` in the order equiv,
meme, rescorpp:

- `equiv`: a measured equivalence survey, dev/ only. 172 frm_compat()
  pairs of the 7,387 core pairs, drawn by stratum, weighted by reach,
  each fitted by brms 2.23.0 and frmtmb and compared at four levels:
  83.6 percent reach-weighted agreement, Wald [78.2, 89.0], and 80.5
  with the weak-evidence verdicts out. Defects D1 to D8 and 53
  compat-row proposals (`dev/equiv-data/compat-proposals.tsv`), none
  applied.
- `meme`: brms's `me()` prior classes `meanme`, `sdme` and `corme` on
  both routes (BREAKING); sampling-route group rows print brms's
  `(flat)`, so an edited class row reaches the group (BREAKING);
  frm_sample() refuses `coef` with a bound for the brms classes.
- `rescorpp`: frmtmb.sample's joint `posterior_predict()` of
  `set_rescor(TRUE)` draws through core's new export
  `predict_rescor_draw()`, brms's draws x observations x responses
  layout, and `log_lik(resp =)` as brms (BREAKING).

Versions: frmtmb **0.78.0** (minor, breaking); frmtmb.sample
**0.25.0** (minor, breaking), needing frmtmb 0.78.0, measured by
`dev/rel078-floor.sh`; spatial 0.3.0, survival 0.2.0, latent 0.7.1,
eam 0.13.0, coupling 0.6.1, ode 0.7.2 and learn 0.7.3 unchanged. The
release library is `C:/Users/adf44/source/r/rellib-r16`; `rellib-r15`
keeps 0.77.0.

### Decisions made at the consolidation, for the coordinator

- **R1, the two spellings of a nonlinear intercept.** frm_sample() now
  merges `set_prior(class = "Intercept", nlpar = "a")` and brms's class
  row on `a ~ 1` by specificity, as frm() resolves the pair (measured,
  `dev/rel078-r1-frm.R`): the `Intercept` spelling's density, else the
  class row's; per side, its bound, else the class row's. The fit's own
  prior and the call's `prior =` combine the same way, so a call's class
  row does not displace a fit's more specific row, as in brms's
  `update(prior =)`.
- **Rtools last on PATH** in the per-file and one-session runners
  (`dev/ciharden-scan.sh`, `dev/release/run-sessions.sh`), as the brief
  asks after 0.77.0's bin-2 segfault; bin 1 of the ledger ran through
  `dev/rel078-record.sh`, `dev/defects-record.sh`'s loop with that PATH.
- **The equiv reviewer's scripts.** The brief left out
  `dev/review-equiv-scratch/`; the release review (finding 1) showed
  the equiv review cites its 26 scripts there, so they are copied and
  committed, as the meme and rescorpp reviewers' scripts are. Only
  `dev/review-equiv-out2/` (rerun results) stays untracked in the lane
  tree.

### What the 0.78.0 round is evidence for

**A measurement lane needs a rerun plan, not a merge.** equiv changed no
tracked file, so the merge could not show whether the other lanes moved
its verdicts; its section 6 named the pairs they reach, and the
consolidation remeasured them on the merged build into a scratch outdir
(release fix R4). Give every measurement lane such a list.

**A merge rerun into a copy shows the tested tree is the scripted one.**
The merge script takes its root and its git directory as variables;
rerun into a scratch copy, with roxygen there, and compared file by file
with the tree the tiers read, it showed 0 differences outside `dev/`.
So the release library did not have to be rebuilt after the runs, and
no run had to be repeated.

**A rule that "the later one stands" is an order dependence.** meme's
fix round 2 kept the later of two specifications that name one slot;
the reviewer's short check found that frm(), the base build and brms all
resolve the pair by specificity in either order. When two spellings
collapse into one slot, merge them by the precedence the other route
already has, and test both orders.

### The release review and its fixes

`dev/reviews/2026-10-29-release.md`: FIX, no blocker or major. The
fixes are `dev/rel078-release-fix2.R`, sourced at the end of
`dev/rel078-release-fix.R`, and edits of the merge and commit scripts:

1. The equiv review's 26 evidence scripts are copied and committed
   (the merge skips only `dev/review-*-out*/` folders).
2. `prior_summary()` of draws lists both spellings of a nonlinear
   intercept as written; the sampler reads the merged slot (release fix
   R1's printed record).
3. `bayes_R2()` and `loo_R2()` refuse a response named twice.
4. The commit script's dry run lists paths with `git status` and
   `git ls-files`, so it takes no lock (`git add -n` takes the index
   lock).
5. Nits: the skip-gate reason in the record (RTMBode is installed; it
   is missing from frmtmb.sample's Suggests, filed), Rtools last in
   `dev/release/run-par.sh`, a stale comment in the bin-2 adapter spec.
6. Finding 8's items are filed; the `me()` newdata item is MAJOR: on new
   data the latent value is the observed `x`, and the predictive sd is
   0.60 of brms's (`dev/rel078-fix2-me-newdata.R`).

**A dry run is only write-free if every command in it is.** `git add -n`
lists what it would add, and still takes the index lock. List with
commands that only read (`git status --porcelain` with optional locks
off, `git ls-files`), and check them against each other.

## The 0.77.0 round, 2026-10-27 to 2026-10-28

`dev/round-20261028.md` is this round's record. Each lane has its
findings (`dev/sigmainn-findings.md`, `dev/mointerop-findings.md`,
`dev/priordraws-findings.md`, `dev/reslot-findings.md`) and its review
with the fix-round checks (`dev/reviews/2026-10-27-<lane>.md`). Four
lanes off `435e7ce6` (0.76.0, committed on main, not pushed), merged
onto `435e7ce6` in this order (reslot before priordraws, which reads
its `(flat)` rows):

- `sigmainn`: under the covariance form of `ar()`, `ma()` and `arma()`,
  first order and higher, `sigma` is brms's innovation sd (BREAKING);
  the likelihood and the simulator read the marginal sd through
  `autocor_marg_sigma()`; 0.76.0's prior layer for the innovation sd is
  removed, the export `autocor_innov_sd()` with it; saved 0.76.0 fits
  are refused where an answer reads sigma.
- `mointerop`: `mo()` on one or two values, as brms (BREAKING);
  marginaleffects `vcov =`, gap-aware standard errors and brms's
  prediction arguments; the rescor bin-2 rows.
- `reslot`: one prior slot per random-effect and `rescor` parameter
  (BREAKING); `prior = "flat"` is brms's `""` in every slot; the
  named-list prior spelling refused; a `route = "fit"` table refused by
  `frm_sample()`.
- `priordraws`: `frm_sample(sample_prior = )`, `prior_draws()`, the
  stored warmup, `update()` of draws, `Evid.Ratio` from prior draws
  (BREAKING), through core's new `prior_only` field of
  `build_objective()`.

Versions: frmtmb **0.77.0** (minor, breaking); frmtmb.sample
**0.24.0** (minor, breaking), needing frmtmb 0.77.0, measured by
`dev/rel077-floor.sh`; spatial 0.3.0, survival 0.2.0, latent 0.7.1,
eam 0.13.0, coupling 0.6.1, ode 0.7.2 and learn 0.7.3 unchanged. The
release library is `C:/Users/adf44/source/r/rellib-r15`; `rellib-r14`
keeps 0.76.0.

### Decisions made at the consolidation, for the coordinator

- **The coerced fit-route table (reslot's review, R1).** Keeping the
  route through `as.data.frame()` would break the pinned rule that the
  coerced table equals a hand-written data frame
  (`test-get-prior-route.R`). Instead `as.brmsprior()` marks a data
  frame that holds frmtmb's printed `(flat)` on a `source = "default"`
  row ("table"), and frm_sample() refuses it where such a row replaces
  one of brms's proper defaults; a coerced route = "sample" table passes.
  It can refuse an intended `(flat)` edit of a coerced sample-route
  table (filed).
- **(flat) on a `mo()` simplex** stopped frm_sample() with "Invalid
  Dirichlet prior ... got 0" (found by the mointerop x reslot probe, on
  reslot's lane too). Fixed as release fix C1: the simplex keeps
  dirichlet(1), brms's reading of `""` there.
- **The 18 rows of brms's own numeric helpers** are divergences by
  policy (the coordinator's decision); the bin-2 ledger reads a policy
  verdict for an unported row from the adapter spec.
- **Dead code removed**: `flat_spec()`'s `innov_sd` store, and the
  `overrides` checks in `prior_summary.frmtmb_draws()` and
  `sample_prior_plan()` (`er_entries()` had gone with priordraws'
  rewrite).
- **frmtmb.spatial keeps 0.3.0**: only its copy of a test helper
  changed, and its tests pass on 0.76.0 with the same counts.

### What the 0.77.0 round is evidence for

**A cross-lane probe finds what neither lane could.** `(flat)` on a
`mo()` simplex failed on reslot's lane already, but no test of either
lane built it; the probe of the pair mointerop x reslot did. Probe each
pair of lanes on the merged build before the tiers run.

**`sh` with Rtools first on PATH segfaults an R child at exit.** The
bin-2 pipeline, started as `sh dev/brmsport-bin2-all.sh` with Rtools'
directories first on PATH, stopped twice on a segfault of
`dev/brmsport-bin2-survey.R` after its output was complete; the same
script exits 0 on its own, and the pipeline passed under `bash` with
the default PATH. Run the pipeline with `bash`, PATH as Git gives it.

### The release review and its fixes

`dev/reviews/2026-10-28-release.md`: FIX, one major. The fixes are
`dev/rel077-release-fix2.R`, sourced by the resolve step:

1. `[.frmtmb_prior_rows` keeps a prior table's route through a row or
   column selection and `subset()`, so frm_sample() still refuses
   frm()'s table cut down (before, `subset()` and `pf[, cols]` sampled
   `(flat)` in place of brms's defaults in silence); a coerced table is
   marked by any printed `(flat)`.
2. `?frmtmb-marginaleffects` and NEWS say the sandwich spellings are
   refused under a residual correlation term.
3. `c()` takes a prior table with its route, as brms's `c()` does.
4. The commit script exports `GIT_OPTIONAL_LOCKS=0`, so its dry run
   writes nothing.
5. Nits: a stale comment, a long line, `qskew_normal()` in the policy
   reason (the ledger regenerated once more: 633 of 823).

**A guard keyed on an attribute is only as good as the operations that
keep it.** R1 and reslot's S1 both tested the route mark through the
edits a user makes on purpose, and neither through `subset()` or a
column selection, which drop attributes in base R. When a guard rides on
an attribute, list the base generics that copy the object and test each.

## The 0.76.0 round, 2026-10-27

`dev/round-20261027.md` is this round's record. Each lane has its
findings (`dev/mocode-findings.md`, `dev/acprior-findings.md`,
`dev/loglik-findings.md`) and its review with the fix-round checks
(`dev/reviews/2026-10-27-<lane>.md`). Three lanes off `70476dc3`
(0.75.0, pushed), merged onto `70476dc3` in this order:

- `mocode`: `mo()` codes an integer from its minimum, as brms does
  (BREAKING since 0.15.0); fractional, missing, factor and out-of-range
  new data refused; `conditional_effects()` and emmeans hold `mo()` as
  brms does; prediction and marginaleffects standard errors include the
  simplex, `NaN` at an empty category; a saved 0.75.0 fit coded the old
  way is refused.
- `acprior`: frmtmb.sample's autocorrelation defaults flat on the
  natural parameter; a prior on class `sigma` under a first-order
  `cov = TRUE` `ar/ma/arma` read at brms's innovation sd; the cosy chart
  on brms's [0, 1]; declared bounds kept under a user prior; one prior
  slot per residual correlation parameter (BREAKING). New in the
  sampling API: `autocor_flat_priors()`, `autocor_bound_chart()`,
  `autocor_innov_sd()`.
- `loglik`: `log_lik()` of draws for residual covariance terms (brms's
  leave-one-out conditional) through `autocor_row_loglik()` and the
  seam slot `frmtmb_register_autocor(jacobian =)`, which `sar()` fills;
  the 13 bin-2 `sar()` and `fcor()` rows ported, 8 of them with the new
  ledger class "adapted-input".

Versions: frmtmb **0.76.0** (minor, breaking); frmtmb.sample
**0.23.0** and frmtmb.spatial **0.3.0** (minor), each needing frmtmb
0.76.0, measured by `dev/rel076-floor.sh`; survival 0.2.0, latent
0.7.1, eam 0.13.0, coupling 0.6.1, ode 0.7.2 and learn 0.7.3 unchanged.
The release library is `C:/Users/adf44/source/r/rellib-r14`;
`rellib-r13` keeps 0.75.0.

### Decisions made at the consolidation, for the coordinator

- **The sampling-API page keeps both lanes' names** (acprior's three,
  then loglik's one); the only textual conflicts outside NEWS.
- **`brmsfit-methods:924` is a divergence by policy**, as mocode's
  review asked: the block's newdata hold `Exp = 4` on every row, and
  brms builds that model only under testmode. Three neighbouring rows
  of the same block (923, 927, 937) keep their divergence outcome but
  now record the refused refit as their observation.
- **The bins 1 and 2 figure is 619 of 823**, not the 620 the brief
  expected: 607 + 13 (the bin-2 port) - 1 (row 924).
- **Two consolidation tests** in frmtmb.sample's `test-loglik-autocor.R`:
  `cosy()` with `mo()` and `ar(cov = TRUE)` through `frm_sample()` and
  `log_lik()`, against the dense conditional of each draw. The `sar()`
  prior tables with both changes are checked by a probe
  (`dev/rel076-overlap.R`), since no test file loads frmtmb.sample and
  frmtmb.spatial together.
- **The floors are measured without an install** (`dev/rel076-floor.sh`
  loads copies of rellib-r14's builds over rellib-r13), because this
  consolidation installs only into rellib-r14.
- **The lanes' dev/ scripts are tracked, the reviewers' are not** in
  the release tree, as at 0.75.0; the loglik reviewer's three output
  folders of ledger tables are left out of its lane commit too.

### The release review and its fixes

`dev/reviews/2026-10-27-release.md`: FIX, no blocker or major. The
coordinator asked for findings 1 to 5 and 7 as release fixes
(`dev/rel076-release-fix2.R`, sourced by the resolve step); finding 6
(three ledger reasons the run no longer reaches) is filed:

1. NEWS lists the refusal of a two-valued integer `mo()`.
2. The record's comparison of the two tmbstan objectives was invalid
   (tmbstan's process-global pointer, `dev/rtmb-pitfalls.md` item 23);
   the reviewer's measurement replaces it, and the backlog item is
   resolved: one ulp in the summation order, amplified by the sampler.
3. `ac_bound_theta()` takes a bound within 64 ulps of a computed end as
   that end, so `ub = 1` on a row-standardized W is accepted, and its
   refusal prints the ends in 15 digits.
4. `?frm_sample` says the sigma intercept's prior under `sigma ~ x` is
   read at the log marginal sd.
5. `log_lik(newdata =)` names `posterior_predict(newdata =)` only where
   it answers (`draws_pp_structured()`).
6. The release commit carries the review and its scripts.

### What the 0.76.0 round is evidence for

**Two tmbstan fits in one process share one objective.** tmbstan's
`sampling()` sets process-global pointers to the fit it runs, so
`log_prob()` of an earlier stanfit evaluates the latest one. The
consolidation compared two runs that way, found them bitwise equal at
800 points and called the cause of their different draws unknown; the
release review evaluated each right after its own run and found the
ulp. A comparison that cannot fail is not evidence: build the case
where the two must differ first.

**A lane's log can be older than its last fix round.** Three of the
lanes' logs that the equality rerun compares against (mocode's
`edge-lane.txt`, acprior's `agree.txt` and `agree-up.txt`) were written
before those lanes' fix rounds and differ from the merged build. Rerun
on each lane's own final library, the merged build's output is the
same line for line (`dev/rel076-equality-lanelib.sh`). Compare with the
lane's final build, not with the newest log of that name.

**An expected figure in a brief is arithmetic, not a measurement.**
The brief added the 13 bin-2 rows to 607 and did not take
off the bin-1 row the same round turns into a divergence. Regenerate,
then report what the ledger says.

**`cd dir && ( ... ) &` runs the cd in the background.** One
consolidation command started the bin-2 pipeline that way and then ran
`dev/ciharden-scan.sh` in the session's own directory, the main
checkout, which made an empty run there (two gitignored files, removed;
record, "The round's process"). Put the cd inside the background group
or use absolute paths.

## The 0.75.0 round, 2026-10-24

`dev/round-20261024.md` is this round's record. Each lane has its
findings (`dev/smallfix-findings.md`, `dev/bhaz-findings.md`,
`dev/brmsnames-1024-findings.md`, `dev/sarfcor-findings.md`) and its
review with the short-check sections (`dev/reviews/2026-10-24-<lane>.md`).
Four lanes off `18b536fc` (0.74.0 plus two CI commits), merged onto
`4fd134db` (18b536fc plus one CI commit to `pkgdown.yaml` and
`dev/release/build-docs.R`) in this order:

- `smallfix`: one refusal names every package a saved fit lacks
  (`stop_extension_parts()`), `keep_missing()` in every handler that
  could swallow it, `require_fit_packages()` at the head of methods; the
  `mixture_mvn()` test debt; the Dirichlet refusal at the model
  (BREAKING) and `print(curve, digits =)`; the CI skip gate for core.
- `bhaz`: `frmtmb_register_aterm(option =)`; brms's `bhaz()` in
  frmtmb.survival, and `cox(knots =, Boundary.knots =)`.
- `brmsnames`: brms's coefficient names where the parser's alias
  leaked (`.frm_expx` is `expx`), the prior table in brms's names and
  order, `fixef()` order of nonlinear and multivariate rows (BREAKING).
- `sarfcor`: `frmtmb_register_autocor()`, core's `fcor()`,
  frmtmb.spatial's `sar()`, `frmtmb_autocor_pars()` and the `bounds =`
  prior slot (part A); `frmtmb_covstruct_info()`, `full_rank` and the
  autoscale message (part B). The user kept both parts.

Versions: frmtmb **0.75.0** (minor, breaking); frmtmb.survival
**0.2.0**; frmtmb.spatial **0.2.0**; frmtmb.sample **0.22.0** (minor:
its NEWS has breaking changes and new features); frmtmb.latent
**0.7.1** (tests only); eam 0.13.0, coupling 0.6.1, ode 0.7.2 and learn
0.7.3 unchanged. All four changed extensions need frmtmb 0.75.0,
measured by `dev/rel075-floor.sh`. The release library is
`C:/Users/adf44/source/r/rellib-r13`; `rellib-r12` keeps 0.74.0.

### Decisions made at the consolidation, confirmed by the coordinator

The coordinator confirmed the decisions below, except one: the
consolidation kept smallfix's head check in
`recover_data.frmtmb_fit()`, and the release review showed that it
broke emmeans (next section).

- **One refusal across three seams.** sarfcor's residual-term check
  joins smallfix's collector (`seam_missing_parts()`), the "session"
  sentence names the seam that registers the part, and
  `ac_block_entry()` refuses through the same builder.
- **Two integration fixes the merged tree needed**, found by the
  consolidation's own test: `autocor_matrix()` and
  `frmtmb_autocor_pars()` check the whole fit first, and
  `frmtmb_covstruct_info()` uses `keep_missing()`.
- **The consolidation's test** of a saved fit with parts from three
  absent packages, and of a real saved `car()` and `sar()` fit. The
  brief's "cox + car + sar" cannot be one model: `sar()` takes a
  gaussian or student response, and `cox()` is refused in a
  multivariate fit.
- **frmtmb.sample is 0.22.0**, a minor bump, and **frmtmb.latent
  0.7.1** with the floor 0.75.0, because a test pins 0.75.0's message.
- **The upstream entries are renumbered**: brms-36 is bhaz's
  interval-censored `cox()`, brms-37 to brms-39 are sarfcor's; the
  references in sarfcor's findings, review and scripts follow.
- **The bin-2 `sar()` and `fcor()` rows are not ported** in this pass
  (record, "The ported brms suite").

### The release review and its fixes

`dev/reviews/2026-10-24-release.md`: FIX, no blocker. The coordinator
asked for every finding but 7 (a test-count nit, filed) as a release
fix (`dev/rel075-release-fix.R`, sourced by the resolve step):

1. (major) `emmeans()` and `ref_grid()` of a fit with a missing part
   stopped with emmeans's "Perhaps a 'data' or 'params' argument is
   needed": smallfix's head check in `recover_data.frmtmb_fit()` is
   raised inside emmeans's `try()`. The head check is removed;
   `emm_basis.frmtmb_fit()` refuses by name; both calls are in the
   saved-fit test.
2. `frmtmb_covstruct_info("sar")` names a residual correlation term.
3. One `sar()` parameter, one prior slot: no internal row in
   `default_prior()`, and a prior on it is refused by its class.
   `ar()`'s same double slot is filed.
4. frmtmb.survival's README and vignette show `bhaz()`.
5. The saved-fit step's comments name both fits.
6. `class = "lagsar"` on an error SAR names the model's `errorsar`.
7. `dev/rel075-floor.sh` installs only outside the tree and keeps
   Git's bash and PATH; rerun.

### What the 0.75.0 round is evidence for

**A head check inside someone else's `try()` is lost.** smallfix put
the fit-level check at the head of every method that could meet a
missing package, `recover_data()` among them; emmeans calls that one
inside `try()` and discards what it raises. The consolidation read the
code's own comment, kept the check, and recorded that it "refuses
first": it did, and nobody saw it. A check is placed where its caller
lets it through, and a test calls the method the way users do
(`emmeans::ref_grid()`), not the method directly.

**A safety check's refusal is reported, not worked around.** When the
tool refused a deletion written with shell variables, the
consolidation reran it with literal paths. The rule is to report the
denial and leave the deletion to the user; the record files it as an
incident.

**A merge can compose two lanes into a gap neither lane had.** Each
lane's saved-fit test passed in its own tree; only a test written for
the merged tree showed `autocor_matrix()` naming the `sar()` term alone
in a fit that also lacked a structure's package. Every integration of
two seams gets a test at the consolidation, written against the merged
tree and seen to fail without the resolution (`dev/rel075-seenfail.R`).

**A merge rerun restores generated files.** `dev/rel075-merge.sh`
restores `NAMESPACE` and `man/` to the HEAD blob, so an install without
roxygen after a rerun builds the old exports; the extensions then fail
to load ("'frmtmb_register_autocor' is not exported"). Rebuild the
release library in full after every merge rerun.

**A brief's example can be impossible.** "A saved fit with cox + car +
sar" cannot be fitted; measure that first, then test the nearest
construction and say why.

## The 0.74.0 round, 2026-10-23

`dev/round-20261023.md` is this round's record. Each lane has
`dev/<lane>-findings.md` and `dev/reviews/2026-10-23-<lane>.md`. It is
the first round under the core boundary rule (`dev/core-boundary.md`,
adopted the same day): every lane moved a feature between packages,
measured its guardrail-3 numbers first, and the user decided at the
consolidation to keep all five moves. Three lanes off `19b162b9`
(0.73.1), merged in this order:

- `splitsurv`: curve inference (`frm_curve()`, `frm_curve_deriv()`,
  `frm_curve_feature()`) from frmtmb.spline into core, with the family
  hook `post$curve_check`; the new extension frmtmb.survival with
  `cox()`, `cox_baseline()`, `royston_parmar()` and `rp_floored()`; the
  seams `frmtmb_family(simplex_pars =, aterm_data =)`;
  `R/extension-home.R`, so a saved fit names the extension its family
  needs; frmtmb.spline retired.
- `mvnlatent`: `mixture_mvn()` from core into frmtmb.latent; the
  exports `us_sigma()` and `us_theta()`; the mixture component
  interface documented in `?frmtmb-extension-api`.
- `spatial`: `frmtmb_register_covstruct()` and the covariance structure
  registry; `R/brms-vocabulary.R` and `test-guardrail1.R` (every brms
  name resolves in core, in a named extension, or is refused by name);
  the new extension frmtmb.spatial with `car()` and `spde()`;
  `frmtmb_local_registries()` exported.

Versions: frmtmb **0.74.0** (minor, breaking); frmtmb.survival
**0.1.0** and frmtmb.spatial **0.1.0** (new); frmtmb.latent **0.7.0**;
frmtmb.sample **0.21.1**; frmtmb.learn **0.7.3**; frmtmb.spline
retired; eam 0.13.0, coupling 0.6.1 and ode 0.7.2 unchanged. Every
floor was measured (`dev/rel074-floor.sh`): survival, spatial, latent
and sample need frmtmb 0.74.0; learn keeps 0.68.0. The release is in
lockstep: frmtmb.latent 0.6.2 does not load with frmtmb 0.74.0. The
release library is `C:/Users/adf44/source/r/rellib-r12`; `rellib-r11`
keeps 0.73.0.

**A release fix.** frmtmb.survival's first R CMD check --as-cran was
`Status: 1 ERROR, 1 NOTE`: `test-saved-fits.R` could not build its
"not installed" library stack under R CMD check. The coordinator
approved a release fix (`dev/rel074-release-fix.R`): one helper both
packages copy (`helper-absent-package.R`, frmtmb.spatial's two stacks
and probe), and an "installed but unloadable" arm for frmtmb.survival
that runs under R CMD check. The check is now `Status: 1 NOTE` (V8);
`dev/round-20261023.md`, "R CMD check --as-cran".

**The release review** (`dev/reviews/2026-10-23-release.md`, FIX, no
blocker) is applied as release fixes (`dev/rel074-release-review-fix.R`;
the record's "After the release review"): the README names
frmtmb.spatial and says `car()` and `spde()` are there; the README and
`vignette("brms-migration")` give one way to install every extension
(the user decided on 2026-10-23: no meta-package); the README's first
example runs; a `cox()` fit saved by frmtmb 0.73.0 is refused by name
with "Refit the model with library(frmtmb.survival) loaded"
(`old_core_family_home()`); NEWS tells users to remove frmtmb.spline;
the one-session runner watches the covariance-structure registry; a CI
job keeps the two helper copies identical; and the nits. After them:
441 of 441 files, 29752 assertions, 0 failures; frmtmb `Status: 1
NOTE`, frmtmb.sample `Status: OK`.

### Decisions made at the consolidation, accepted by the user

- **frmtmb.sample's floor rises to frmtmb 0.74.0** although its code
  loads on 0.73.0: four of its test files fail there (they read
  `frmtmb:::cs_entry()`, `frmtmb_family(simplex_pars =)` and
  frmtmb.latent 0.7.0's `mixture_mvn()`), and the rule is that a file
  that fails only on the old core names the floor.
- **The ported brms suite ran with every extension loaded**
  (`FRMTMB_PORT_EXTENSIONS=all`, a new switch of `dev/brmsport-run.R`
  and `dev/brmsport-bin2-run.R`), as guardrail 4 asks.
- **`dev/ciharden-scan.sh` has a plain tier** (`CIHARDEN_UNGATED=true`)
  and runs the nine suites.
- **The NEWS sentences over 25 words are split** (19), as at 0.73.0,
  with four edits of fact (`dev/rel074-news-split.R`).
- **`mixture_mvn()`'s row of `dev/core-boundary.md`** keeps the user's
  wording ("none; no string spelling reaches it").

### What the 0.74.0 round is evidence for

**A lane measures what it can load.** splitsurv compared the compat
table with core and the one extension it changed; the merged table with
every extension loaded also differs on 7 notes of frmtmb.learn, the
note splitsurv reworded there (`dev/rel074-compat.R`). A move's compat
check loads every extension, as `test-compat-extensions.R` does.

**Two absent-package checks compose, but one at a time.** A fit with a
family from frmtmb.survival and a structure from frmtmb.spatial is
refused by a package's name in every method that needs one, and never
fails on an internal (`dev/rel074-saved-mixed.R`); the message names
one missing package per call.

**R CMD check is a different library stack.** A test that builds its
own `.libPaths()` for a child process passed one file per process and
in one session, and failed only under R CMD check --as-cran, where the
tests see one temporary library holding the package and every
dependency. A lane that writes such a test runs R CMD check after it,
and probes the stack before it asserts, as frmtmb.spatial's does.

**A gate can hide a test from the skip count.** A file that defines its
gated tests only when the gate is set reports no skip in the plain
tier, so "rerun the files with a skip" missed 634 assertions; the
release reran every file with every gate on.

**A new package's first roxygen pass links to another package.** In a
fresh `man/`, `[cox()]` resolved to `brms::cox`, because the package's
own topic did not exist yet; the second pass links locally. Run
roxygen twice on a new package and compare.

## The 0.73.0 round, 2026-10-20 to 2026-10-21

`dev/round-20261021.md` is this round's record, with the verification
of the release tree under the reference BLAS and under OpenBLAS 0.3.26
and 0.3.32 (BLAS and LAPACK, 4 threads). Each lane has
`dev/<lane>-findings.md` and `dev/reviews/2026-10-20-<lane>.md`. Four
lanes off `4854e425` (0.72.0), merged in this order:

- `loodraws`: brms's `loo_R2()`, `loo_epred()`, `loo_linpred()`,
  `loo_predict()`, `loo_predictive_interval()` and
  `loo_model_weights()` on draws; brms's `r_eff` rule on a subset of
  draws; `posterior_average()` weights from `loo_model_weights()`; ten
  generics in core (`R/loo-generics.R`) with their refusals on a fit.
- `cdfs`: the CDFs of 23 more families (`R/families-cdf.R`), the
  log-scale window code of `row_lpdf()` and the `cdf_log` slot, brms's
  reading of a discrete censoring bound, brms's two `trunc()` checks,
  the exgaussian closed form, `simulate()`'s inverse-CDF fallback.
- `nb2dm`: `brmsfamily("negbinomial2")` and `dirichlet_multinomial()`,
  and the log-scale Dirichlet draw.
- `fuzzfix`: quadrature refuses a row in more than one block (the
  exact iterated route is `dev/fuzzfix-nested-quad.patch`), and the
  refusal of a weighted likelihood with no maximum
  (`check_weights_unbounded()`).

Versions: frmtmb **0.73.0** (minor, breaking); frmtmb.sample
**0.21.0** (minor), floor frmtmb 0.73.0 (measured: 0.21.0 does not
install over 0.72.0, `dev/rel073-floor.sh`). The six other extensions
keep their versions and floors: no lane changed a file of theirs. The
release library is `C:/Users/adf44/source/r/rellib-r11`; `rellib-r10`
keeps 0.72.0. In brms's ported suite bins 1 and 2 pass 607 of 823
(73.8%; 574 at 0.72.0), 607 of 706 (86.0%) without the decisions; bin
1 alone 392 of 494, unchanged.

### Decisions made at the consolidation, for the user to confirm

- **The emmeans leak is fixed in the generator**, with
  `withr::local_package("emmeans")` at the file's top level, which
  detaches at the end of the file (measured; `teardown_env()` would
  not).
- **rstan's Rcpp module classes are tagged as a load** in
  `dev/release/run-session.R` ("[with load of a Stan model (rstan)]"),
  measured to come from rstan alone; every other global stays
  untagged.
- **`loo_predict` joins core's `_pkgdown.yml` index**, which lane
  loodraws had left out (`pkgdown::check_pkgdown()` failed on it).
- **The NEWS sentences over 25 words are split** (28), as at 0.72.0.
- **`?posterior_average` links its weights to `sample-loo_model_weights`**
  by name: roxygen had resolved the bare `[loo_model_weights()]` to
  `loo::` or to the local re-export, depending on the library it ran
  against.

The release review (`dev/reviews/2026-10-21-release.md`, SHIP AFTER
FIXES) is applied ("After the release review" in the record): the
weights and asym_laplace check now runs on the uncensored rows of a
`cens()` model and carries `zero_inflated_asym_laplace()`; the four
core redirects of `kfold`, `reloo`, `loo_moment_match` and
`loo_subsample` point at `reference/loo_predict.html`; lane adhess's
filed poisson `trunc(lb = 1)` seed-19 item is closed by lane cdfs's
log-survivor normalizer (measured by the review).

### What the 0.73.0 round is evidence for

**A lane that adds an Rd file to another package must add its site
index entry.** Lane loodraws moved ten generics into core with a new
`man/loo_predict.Rd`; its core suite and R CMD check passed, and only
`pkgdown::check_pkgdown()` (the site workflow's own check) stopped on
the missing topic. A lane that adds or renames a topic runs
`check_pkgdown()` for the package it touched.

**A `teardown_env()` cleanup is a run's, not a file's.** The obvious
fix for an attached package, `withr::local_package(..., .local_envir =
teardown_env())`, keeps it attached for every later file of a session;
only the file's own environment detaches it at the file's end
(`dev/rel073-local-package.R`). The one-session gate is the instrument
that shows the difference.

**A three-way numbering clash is cheap only if one pass renumbers.**
Three lanes each appended a "brms-30". Renumbering one map at a time
(30 to 31, then 31 to 32) would have shifted cdfs's entries twice;
`dev/rel073-resolve.R` maps each text once, and two passages of a
review that discuss the numbering itself keep their numbers with a
note.

## The 0.72.0 round, 2026-10-14 to 2026-10-20

`dev/round-20261020.md` is this round's record, with the verification
of the release tree under the reference BLAS and under OpenBLAS 0.3.26
and 0.3.32 (BLAS and LAPACK, 4 threads). Each lane has
`dev/<lane>-findings.md` and `dev/reviews/*-<lane>.md`. Nine lanes off
`47cf659d` (0.71.0 plus the test-order fix), merged in this order:

- `testiso`: test isolation (`local_frmtmb_registries()`, the
  compatibility contract with all seven extensions loaded), the
  one-session release gate (`dev/release/run-sessions.sh`), and the
  coverage workflow (core alone, plus one job per extension). No
  package code.
- `catmulti`: brms's `categorical()` and `multinomial()` (`refcat`,
  `refcat = NA` with the reference model's degrees of freedom, the bare
  `multinomial()`), `fitted()` and `posterior_linpred()` of every
  location predictor, `logistic_normal()` in `mvbf()`, the cumulative
  tied-threshold `NaN`.
- `prilabel`: per-coefficient `sd` priors, brms's labels and order of
  nested and multi-membership groups (and of the theta parameters), one
  Student-t latent scale per factor.
- `sampleprior`: brms's default priors in frmtmb.sample, `seed =`,
  `sd_`/`cor_` draw columns; core `uniform()`, `lognormal()`, support
  guards on the tape, the logit Jacobian.
- `bin2port`: bin 2 of brms's suite on 0.71.0's families, with value
  checks (dev only).
- `ndaterm`: every addition term on `newdata`, coded as the fit coded
  it; mixture and `hmm()` term rows; the double softmax of
  `predict(newdata =)`.
- `illse2`: Cook's distance, D1 and D2 through the covariance factor;
  REML and nonlinear bodies in the design's coordinates; bounded
  Newton steps; the 400-parameter cap.
- `adhess`: the exact AD Hessian for every fit without random effects;
  RMS-scaled steps with them; "nocurv"; frmtmb.coupling's refusal.
- `drop1raw`: `drop1()`, `step()`, `update()` and `influence()` refit on
  the data the fit holds, with the fit's bases.

Versions: frmtmb **0.72.0** (minor, breaking); frmtmb.sample **0.20.0**
(minor), floor frmtmb 0.72.0; frmtmb.eam **0.13.0** (minor), floor
frmtmb 0.72.0 and Suggests frmtmb.sample (>= 0.20.0); frmtmb.latent
**0.6.2** (patch), floor frmtmb 0.72.0; frmtmb.coupling **0.6.1**
(patch), floor kept at frmtmb 0.61.0 (measured: its suite passes on
0.71.0; update the two together). Each floor was measured by
installing the extension alone over rellib-r9 (`dev/rel072-floor.sh`).
frmtmb.spline, frmtmb.learn and frmtmb.ode keep their versions. The
release library is `C:/Users/adf44/source/r/rellib-r10`; `rellib-r9`
keeps 0.71.0. In brms's ported suite bins 1 and 2 pass 574 of 823
(69.7%; 549 at 0.71.0), 574 of 706 (81.3%) without the decisions; bin
1 alone 392 of 494 (391).

### Decisions made at the consolidation, for the user to confirm

- **frmtmb.coupling keeps its floor** (frmtmb >= 0.61.0) where the
  brief and lane adhess named 0.72.0: installed alone over 0.71.0, its
  11 test files pass. A floor cannot stop coupling 0.6.0 meeting core
  0.72.0, so its NEWS lead says to update the two together.
- **frmtmb.eam suggests frmtmb.sample (>= 0.20.0)**: lane sampleprior's
  `test-sample-ndt-default.R` in frmtmb.eam fails with frmtmb.sample
  0.19.0's defaults.
- **The two consolidation fixes** (`dev/round-20261020.md`, "Found at
  the consolidation"): `confint_varcorr()` no longer spreads a
  "nocurv" NaN to rows that do not move along it, and lane
  sampleprior's draw-name test takes prilabel's `variables()` order.

### What the 0.72.0 round is evidence for

**A lane's reruns after a fix round are a subset, and the subset can
miss its own regression.** Lane adhess's full suites passed before its
fix round 1; the fix (`sdr_nan_nonpos()`, a NaN row for a non-positive
variance) was rerun on the files the lane chose, and
`test-review-v29.R` was not among them. On the merged build it failed
10 expectations, and on lane adhess's build alone too
(`dev/round-20261020.md`, "Found at the consolidation"). A fix round
that changes package code reruns the whole suite, as the round's
first build did.

**A test that writes another lane's order down is a merge conflict
git cannot see.** Lane sampleprior's new test pinned `variables()` in
0.71.0's order as "brms's names"; lane prilabel changed that order to
brms's. Each lane's suite passed; the merged one did not. When a test
asserts an order or a label, run it against the brms call it claims
to mirror rather than against the build of the day.

**Measure a floor; do not take it from the lane.** Lane adhess said
frmtmb.coupling needs frmtmb 0.72.0; installed alone over 0.71.0, its
whole suite passes, so its floor stays (`dev/rel072-floor.sh`). The
other three extensions whose floors rose fail on 0.71.0, as their
lanes said.

## The 0.71.0 round, 2026-10-13 to 2026-10-14

`dev/round-20261014.md` is this round's record, with the verification
of the release tree under the reference BLAS and under OpenBLAS 0.3.26
and 0.3.32 (BLAS and LAPACK, 4 threads). Each lane has
`dev/<lane>-findings.md` and `dev/reviews/2026-10-13-<lane>.md`. Seven
lanes off `d2ef6312` (0.70.0), merged on top of `253b3ef7` (0.70.1,
lane ci701), in this order:

- `dblbar`: every `||` term as brms reads it, `(x | gr(g, cor =
  FALSE))`, one block coded with the formula's contrasts;
  `gr(cor = )`, `mm(cor = )`; refusals of multi-column structures over
  `gr(cov/prec)`.
- `famsimplex`: `dirichlet()`, `logistic_normal()`,
  `brmsfamily("dirichlet2")`; a formula for the first location; a
  constant on a location refused (core and the extension families).
- `famuni`: `frechet()`, `gen_extreme_value()`, `discrete_weibull()`;
  frmtmb.eam's `wiener()` links in brms's order; the GEV `tmp_xi`
  chart for frmtmb.sample; `nan_unless_pos()` (`dev/rtmb-pitfalls.md`
  item 22).
- `postfix`: `frm_multiple()` methods by Rubin's rules,
  `pp_check(resp = )`, draws' `loo()` and `waic()` in brms's order,
  `conditional_effects(method = "predict")` on draws, the nonlinear
  default-start error (the nonlinear scan was removed).
- `optstart`: least-squares starts for location-scale fits,
  `restart_result()`, `lp_design_kappa()`, `fd_hessian()`'s retake.
- `illse`: accurate SEs on ill-conditioned designs through a factor of
  the covariance; the SE check on fits with a convergence warning; the
  flat simplex direction.
- `remeasure`: the vignette port and bin 2 of brms's suite (dev only).

Versions: frmtmb **0.71.0** (minor, breaking); frmtmb.sample **0.19.0**
(minor), floor frmtmb 0.71.0 (the new sampling-API exports and the GEV
chart); frmtmb.eam **0.12.0** (minor, breaking `wiener()` argument
order), floor frmtmb 0.70.0 (measured: its suite passes on 0.70.0);
frmtmb.latent **0.6.1** (patch, NEWS-only Breaking entry); frmtmb.spline
**0.10.2** (patch, no new floor: the new version works on 0.70.0 and
0.10.1 refuses loudly on the new core; update them together). The
other three extensions keep their versions. The release library is
`C:/Users/adf44/source/r/rellib-r9`; `rellib-r8` keeps 0.70.0. In
brms's ported suite bins 1 and 2 pass 549 of 823 (66.7%, 534 at
0.70.0), 549 of 709 (77.4%) without the decisions; bin 1 alone 391 of
494 (389).

### Decisions the user made in this round

- **`com_poisson` keeps frmtmb's mean parameterization.** brms 2.23.0
  fits `mu` as the COM-Poisson rate and post-processes another pmf
  (brms-24 in `dev/upstream-bugs.md`); `?brmsfamily` and
  `?frmtmb-families` say that frmtmb's `mu` is the mean.
- **Upstream bugs are written into `dev/upstream-bugs.md` only**
  (brms-24 to brms-27 this round); the user files them.

### What the 0.71.0 round is evidence for

**A trial merge with one lane is not a trial merge with the release.**
Lane illse's review ran a trial merge with lane optstart and found
`test-se-conv.R` failing; illse fixed that test. Its next test, added
in its fix round 2, had the same exposure (a premise that depends on
`frm()`'s default start) and failed 5 expectations on the seven-lane
tree. And illse's tree was on 0.70.0, so no trial merge of it had met
lane ci701's commit, with which `R/se-check.R` conflicted in four
blocks. Both were resolved at the consolidation
(`dev/round-20261014.md`, "Found at the consolidation"). A test that
pins a stop short of the maximum should give every parameter its
start, and the start must leave only the direction under test short.
Check that by removing the fix: the consolidation's first rewrite of
illse's test started every parameter at 0, so the intercept was short
too, and the test passed with illse's fix stubbed out; the release
review found it (`dev/reviews/2026-10-14-release.md`, 6a), and the
test now starts at `lm()`'s maximum with `iter.max = 0` and fails
without the fix (`dev/rel071-seconv3.R`). A test that fails on the
old build is not yet shown to pin the change you mean.
Attribute every difference a battery shows on the merged build
by running the battery on each lane's build too: here every verdict
difference of illse's false-alarm battery from 0.70.0 was lane
optstart's (the merged build equals optstart alone on 820 of 820 fits
under both BLAS), a battery optstart's own review never ran.

## The 0.70.0 round, 2026-10-07 to 2026-10-13

`dev/round-20261013.md` is this round's record, with the verification
of the release tree under the reference BLAS and under OpenBLAS 0.3.26
(BLAS and LAPACK, 4 threads, the ubuntu-24.04 runners' configuration)
and 0.3.32. Each lane has `dev/<lane>-findings.md` and
`dev/reviews/2026-10-08-<lane>.md`. Three lanes off `48c1e6c9`
(0.69.0), merged on top of `2884ccbd` (0.69.1), in this order:

- `moparity`: brms features that were refused or diverged: `mo(x) * f`
  and `(mo(x) | g)`, Dirichlet priors on `simo` and `sbhaz`,
  `update(prior =)` merging by slot, the `cox()` baseline in the
  `mo()` chart, floors for the dense blocks with several scales,
  `parnames()`, and frmtmb.sample's `cox()` baseline and non-centered
  exact `gp()`.
- `optrap`: fits that stopped short of the maximum: a unit for the
  identity-link `mu` of ten location-scale families, the restart that
  raises, `obj_settle()` on every discarded run, `newton_polish()`
  for fits without random effects, the `mo()` search.
- `seflags`: which SEs a fit reports: an exact design alias, the
  prediction test in the unit-diagonal metric, the sd boundary verdict,
  curved ridges, the degree-7 polynomial, an ill-conditioned design
  named as one (scoped down in punch round 2c: such a direction keeps
  0.69.0's NaN).

Versions: frmtmb **0.70.0** (minor, breaking); frmtmb.sample
**0.18.0** (minor, breaking), floor frmtmb 0.70.0 (it reads
`simplex_frame_terms()`); frmtmb.eam **0.11.3** (patch), floor frmtmb
0.70.0 (`test-defects.R` requires the prediction warning only 0.70.0
gives; rstan added to Suggests). The other five extensions keep their
versions and floors: no lane changed a file of theirs. The release
library is `C:/Users/adf44/source/r/rellib-r8`; `rellib-r7` keeps
0.69.1. In brms's own ported suite, bin 1 passes 389 of 494 (390 at
0.69.0): `brmsfit-methods:326` held at 0.69.0 by luck.

### Decisions the user made in this round

- **`mo(x) * f` and `(mo(x) | g)` follow brms 2.22.0's
  parameterization**, because brms 2.23.0 writes wrong Stan code for
  these terms (every column multiplied by the first covariate) and
  stops on a factor of three or more levels crossed with the main term
  (brms#1828). frmtmb fits the model brms 2.22.0 fits.
- **A Dirichlet prior on a MAP fit is a density on the simplex's
  unconstrained coordinates with the chart's Jacobian**, frmtmb's
  convention for every constrained parameter: the mode under
  `dirichlet(a)` is the mode of `dirichlet(a + 1/2)` on the weights,
  so `dirichlet(1)` is not the absence of a prior, and a concentration
  below 1/2 is refused (`?frm`, "Monotonic effects").
- **`update(prior =)` merges the new prior into the stored one by
  slot, as brms does**, and a row of a prior table with an empty prior
  returns its slot to the default, as in brms; `prior = NULL` or a
  zero-row prior keeps the stored one. A new specification is still
  checked as `frm()` checks it, where brms drops it silently.
- **Response units and `newton_polish()`**: the identity-link `mu` of
  ten location-scale families gets a unit (the MAD of the
  least-squares residuals, rounded to a power of two), and a fit
  without random effects takes Newton steps on the exact Hessian while
  it is positive definite and a step predicts a gain above 1e-6; a
  step is kept only if it gains at least 0.1 of its prediction, the
  steps are undone if they end where the Hessian does not factor, and
  a fit with random effects takes them too when its fixed design is
  near collinear (`predictor_design_kappa() > 1e5`). The last three
  are lane optrap's consolidation fixes of two defects the merged
  build showed (below).
  BREAKING: starting values and the optimizer's units change for those
  families.
- **An ill-conditioned design keeps 0.69.0's NaN**, with a message
  that names the design as ill-conditioned (and, where it applies,
  that the optimizer stopped short, with the Newton gain). Lane
  seflags' attempt to report accurate SEs there (punch round 2b) gave
  wrong finite numbers through emmeans, marginaleffects, `vcov()` read
  whole and the ordinal category route; "Accurate SEs on
  ill-conditioned designs" is its own lane (`dev/test-backlog.md`,
  Open, high). The coordinator chose the scope-down on the review's
  recommendation; the user did not pick it explicitly.
- **0.69.1 was committed straight to main** (`2884ccbd`, lane ci691,
  without a separate review round), and this round was consolidated on
  top of it as 0.70.0.

### What the 0.70.0 round is evidence for

**Each lane was right, and two of their unions were not, until lane
optrap fixed both before the release.** Every
reviewer's own reruns reproduce on the merged build, row for row (the
moparity attacks, the `cox()` study bit for bit, optrap's scale,
`mo()`, high-R^2 and wide studies, seflags' routes and false-alarm
battery). But the reruns on the merged build found defects that no
lane's own runs could show: lane optrap's unit makes raw polynomials
with `(1 | g)` stop short in silence at degree 6, and lane seflags'
correct degree-7 SEs removed the false "flat" warning that had covered
the same shortfall at degree 7; and lane optrap's `newton_polish()`
accepts a step whose actual gain is a tiny fraction of the predicted
one, which on a near-Poisson negative binomial runs the shape toward
its infinite MLE and leaves every SE NaN behind a large-gradient
warning. Lane seflags' false-alarm battery, run against the merged
build, found the second; the optrap review's polynomial probe, rerun
with an exact profile maximum, found the first. Lane optrap fixed both
in its consolidation fixes (a 0.1 gain gate with an undo, and Newton
steps on near-collinear random-effect fits), and the release tree took
them by a rerun of `dev/rel070-merge.sh`, then was verified again
(`dev/round-20261013.md`, "Found at the consolidation, fixed"). Run
each review's batteries on the merged build, not only the suites, and
keep the merge a script, so a lane's fix after the merge is one rerun.

## The 0.69.0 round, 2026-10-06 to 2026-10-07

`dev/round-20261007.md` is this round's record, with the verification
of the release tree under the reference BLAS and under OpenBLAS 0.3.32
(BLAS and LAPACK, 4 threads), the Ubuntu 26.04 runners' version; the
consolidation review (`dev/reviews/2026-10-07-release.md`) ran it under
0.3.26 as well, the 24.04 runners'. Each lane has
`dev/<lane>-findings.md` and `dev/reviews/2026-10-07-<lane>.md`.
Four lanes merged, in this order:

- `ciharden`: the test suites no longer depend on platform rounding (a
  scan of all eight suites under five BLAS and thread configurations,
  `dev/ciharden-scan.sh`, with an OpenBLAS build of R on Windows,
  `dev/ciharden-openblas.sh`); `test-perf.R` counts tape nodes and
  bytes, not time; the ported suite is seeded per block; two
  frmtmb.sample defects the runner showed; CI pinned.
- `surface`: the brms post-processing calls a ported script meets on
  an ML fit answer or refuse by name (`stancode()`, `standata()`,
  `pp_mixture()`, `add_criterion()`, `plot()`, `update()` with a stale
  prior, `frm_multiple()` pooled by Rubin's rules).
- `setier`: which standard errors a fit can report (tier 3 asked
  first, a curvature probe), boundary fits, separation, the nonlinear
  ridge with random effects.
- `optima`: fits that stopped short of the maximum (`mo()`, the probit
  tails, nlminb's rejected trial point, `cs()` ordinal mixtures).

Versions: frmtmb **0.69.0** (minor, breaking); frmtmb.sample
**0.17.0** (minor, breaking), floor frmtmb 0.69.0 (it imports the four
generics and the `mo_` helpers). The other six extensions keep their
versions and floors: no `R/` change, and the two test edits (frmtmb.eam
`test-sampling.R`, frmtmb.learn `test-families.R`) allow a warning
without requiring it and pass on 0.68.1. The release library is
`C:/Users/adf44/source/r/rellib-r7`; `rellib-r6` keeps the 0.68.1
build. In brms's own ported suite, bin 1 passes 390 of 494 (389 at
0.68.1).

### Decisions the user made in this round

- **Unseen `gp()` positions are grouped at 15 significant digits, as
  brms 2.23.0's new-data rule groups them** (`pos_rowkey()`, brms's
  paste key). Lane ciharden's exact key was reverted in its punch
  round (review B2); the 0.68.1 backlog item asking for an exact key
  is closed by this decision.
- **frmtmb.sample puts brms's default `dirichlet(1)` on every `mo()`
  simplex and reports brms's `simo_` weights. BREAKING**: the sampler
  put no density on a simplex, so the fit's coordinates were its
  prior; `prior = "flat"` keeps `dirichlet(1)`, the flat density on the
  simplex.
- **A boundary fit is reported as a message, as lme4 reports a
  singular fit**: "Boundary (singular) fit: ...", class
  `frmtmb_boundary_fit`, not the standard-error warning; `check_se =
  "stop"` makes it an error and `"ignore"` silences it. When nlminb
  stops with a non-zero code there, the gradient is within `grad_tol`
  and every lost parameter is at its edge, the message replaces the
  convergence warning, as lme4's checkConv() does.
- **The quadrature carve-out**: under `quadrature = TRUE` no boundary
  verdict is given, because the upward check that tells a boundary
  from a stop short of the maximum cannot run on a quadrature
  objective; such an sd keeps the "flat" standard-error warning, as
  at 0.68.1 (setier, punch 2b).
- **The Stan job runs on Ubuntu 26.04 in `ubuntu-next.yaml` only**
  (weekly and on demand, beside 24.04, its own cache key per image),
  never on push; `brms-likelihood.yaml` is unchanged.
- **CI is pinned to `ubuntu-24.04`**, every workflow with the dated
  comment "Pinned 2026-10-06". When `ubuntu-next.yaml` is green on
  26.04, move the pins (search the workflows for that comment).
  `ubuntu-latest` moves to 26.04 between 2026-10-19 and 2026-11-19.

### What the 0.69.0 round is evidence for

**A clean three-way merge still needs the site checked.** No lane
touched `_pkgdown.yml`, every lane's own check passed, and the merged
tree failed `pkgdown::check_pkgdown()`: lane surface's four new core
topics were in no index, and two `redirects:` entries for retired core
pages (`reference/pp_mixture.html`, `reference/stancode.html`) would
have overwritten the live pages surface brought back. Run
`check_pkgdown()` in every lane that adds or moves a topic.

**Two lanes can each be right and their union platform-dependent.**
On the merged tree, two results fail when OpenBLAS (0.3.26 or 0.3.32)
also provides LAPACK, the ubuntu-24.04 and 26.04 runners'
configuration, and pass with either version as BLAS only: a fuzz spec
errors where base fits it (lane optima's build errors too), and the
ported row `data-helpers:7` gets a false alarm on five estimable
predictions, because optima's change makes fixture 1 converge there
and the 0.68.0 estimability test then reads a lost basis with the
intercept's share zeroed (the consolidation review, B1). Neither file
runs on CI; both are filed. The lesson: a lane's OpenBLAS pass must
route LAPACK too, `dev/ciharden-openblas.sh <ver> lapack`, because
`dev/optima-openblas.sh` and `dev/cifix-openblas.sh` route BLAS only,
and lane optima's pass with the first could not show either result.
Run each lane, and the merged tree, under the runners' configuration
(`dev/ciharden-scan.sh`), not only the reference.

## 0.68.1, the CI fix, 2026-10-06

0.68.1 (with frmtmb.spline 0.10.1, floor `frmtmb (>= 0.68.1)`) fixes
the Ubuntu failures of 0.68.0: check-frmtmb.spline
(`test-difference.R:354` and `:490`), R-CMD-check on both Ubuntu jobs
and test-coverage (`test-se-check.R:383`). Lane cifix,
`dev/cifix-findings.md`; review `dev/reviews/2026-10-06-cifix.md`
(MERGEABLE). What it changed:

- core: a fit with random effects and a lost standard error gets a
  positive semi-definite joint covariance (`joint_cov_repair()`), so
  its predictions no longer read a negative coefficient variance, and
  a prediction along a lost direction gets NaN and one warning, as
  without random effects (BREAKING for those fits only);
- core: each distinct unseen `gp()` position is kriged once, so rows
  at one position are bit-identical on every BLAS;
- spline: one standard-error arithmetic in core's clamp order, one
  source for the rows without a standard error (`nonest` as well as
  `se_nonest`), and a row both grids of a difference share evaluated
  once;
- tests: the separation fit gets a budget that converges on both BLAS,
  and two fits whose sd runs to zero allow the platform-dependent SE
  warning.

`dev/cifix-openblas.sh` builds a copy of R with OpenBLAS 0.3.26, the
runners' version, which reproduced every CI symptom on this machine.
The one unverified step is the real Ubuntu runner: only a push shows
it green. Watch `test-cumulative-cs.R:132` and
`test-ordinal-mixture.R:751` when `ubuntu-latest` moves to Ubuntu 26
from 2026-10-19. Found-not-fixed items are in `dev/test-backlog.md`,
"Filed at 0.68.1"; the largest is the SE check's tier 1 accepting a
pure-noise Hessian row (117 fits in 58 test files), for a planned
round. On this hybrid CPU, compare results within one process or pin
the core type (`dev/rtmb-pitfalls.md` item 21).

## The 0.68.0 round, 2026-10-05 to 2026-10-06

**The user decided on 2026-10-06 to hold the release for lane nanse**,
which was merged onto the four-lane tree after its review
(`dev/round-20261005.md`, "Lane nanse merged"). Its check runs by
default: every `frm()` call builds the Hessian at the optimum and
warns when a parameter has no standard error, naming it and why
(`frmtmb_control(check_se = "ignore")` skips it, `"stop"` makes it an
error). The cost is 8 to 24 percent of the fit on models without
random effects (the exact Hessian), 19 to 23 percent on mixed models
with up to about 23 outer parameters (a finite-difference Hessian),
and 3 percent or less on larger mixed models, where the check waits
for the first use of a standard error (lane nanse's findings,
"Cost").

`dev/round-20261005.md` is this round's record, with the verification
of the release tree. Each lane has `dev/<lane>-findings.md` and
`dev/reviews/2026-10-05-<lane>.md` (`2026-10-06-nanse.md` for nanse).
Five lanes merged:

- `fixes`: `emmeans()` on transformed predictors, `trunc()` and `se()`
  in `conditional_effects()`, `posterior_linpred(incl_thres = TRUE)`,
  per-threshold `Intercept` rows, `confint()` names for the ordinal
  internal parameters, compat rows for `disc` and the threshold
  structures, brms's `s()` null-space basis (BREAKING), and a warning
  at the optimum when a nonlinear model's likelihood is flat.
- `gpby`: `gp(x, by = )` with brms's `cmc`, `gr`, `iso` (default
  `TRUE`, BREAKING) and prior classes `sdgp` and `lscale`; the exact
  `gp()`'s kriging covariance at new positions
  (`frm_lp_basis(extra_cov = TRUE)`, `frm_extra_cov_deriv()`), its draw
  in frmtmb.sample, and frmtmb.spline's curves over it.
- `ordmix`: ordinal mixtures (`order = "none"` and `"mu"`),
  `hurdle_cumulative()` with `thres(gr = )` and `cs()`, the
  degenerate-component and flat-direction warnings.
- `vigport`: the brms vignette port measured again (records only); its
  defects are filed.

- `nanse`: a fit says which parameters have no standard error and
  why, keeps the others' (sdreport()'s inverse lost all of them), gives
  NaN predictions along a lost direction, and `frm_allfit()` starts
  where `lme4::allFit()` does (vigport's defects 8 and 9, lane fixes'
  consolidation items 1 and 3).

Versions: frmtmb **0.68.0**; frmtmb.sample **0.16.0**, floor frmtmb
0.68.0 (`ord_thres_linpred()`, `gp_brms_natural()`, the `sdgp` and
`lscale` classes, the kriging draw, ordinal mixtures);
frmtmb.spline **0.10.0**, floor 0.68.0 (`frm_lp_basis(extra_cov =
TRUE)`, `frm_extra_cov_deriv()`); frmtmb.ode **0.7.2**, floor 0.68.0,
no code change (its test requires the flat warning); frmtmb.learn
**0.7.2**, floor 0.68.0, no code change (its test requires nanse's SE
warning). The release
library is `C:/Users/adf44/source/r/rellib-r6`; `rellib-r5` keeps the
0.67.0 build. In brms's own ported suite, bin 1 passes 389 of 494
(387 at 0.67.0).

### Decisions the user made on 2026-10-06, for this round

- **The exact `gp()` nugget stays `1e-6`.** Over 180 fits (the gpby
  re-check, r1) `1e-6` converges on every one, `1e-8` warns on 6 of 45
  and `1e-12` converges on none. Per-draw parity with brms's `1e-12`
  jitter, if wanted later, belongs to a sampled fit, not to maximum
  likelihood.
- **`posterior_linpred(incl_thres = TRUE)` on `hurdle_cumulative()`
  stays refused**, a divergence: brms returns the hurdle probability
  beside the threshold predictors times `1 - hu`, the predictor of
  nothing (`dev/upstream-bugs.md`, brms-21).
- **`cs()` on `cumulative()` is lifted**, as brms 2.23.0 fits it, with
  brms's warning; `hurdle_cumulative()` and cumulative mixture
  components follow the same rule. A row whose offsets cross two
  thresholds keeps frmtmb's `NaN` `fitted()` and `NA` draw, where brms
  returns a negative probability (brms-22).
- **`conditional_effects(method = "predict")`'s `estimate__` is the
  median** of the plug-in predictive draws, the same draws its band is
  a quantile band of, as brms reports its median. BREAKING.
- **`predict()` on an ordinal `cs()` row whose thresholds cross**:
  the row is `NA` only where the plug-in estimate crosses, as
  `fitted()` is `NaN` there; elsewhere the proportions are over the
  replicates that do not cross, and the call warns once with the
  replicates dropped per row (the release review's m3).
- **vigport's defects 8 and 9** (silent NaN standard errors on
  `mo(income) * age`; `frm_allfit()` refits a nonlinear model with
  `start = NULL`) are addressed in lane nanse, with fixes' consolidation
  items 1 and 3.

### What the 0.68.0 round is evidence for

**A test runner can answer for a missing variable.** Lane gpby's new
`test-gp-by.R` asks for a prediction without the `by = f` column and
expects frmtmb's refusal. Under `dev/release/run-tests.R`, whose global
`f` held the test file's path, R's lookup rule found that `f` and the
test saw "New factor levels" instead. R CMD check has no such global.
The runner now runs inside `local()`; a runner must leave the global
environment empty.

**Four clean lanes still need their interplay written down.** The
three `R/priors.R` conflicts were the visible part; the compat cells,
the `incl_thres` refusal and the mixture labels merged clean and were
each wrong on the merged tree until resolved. Each resolution has a
test seen to fail on a build with that one resolution undone
(`dev/rel068-mutants.R`).

## The 0.67.0 round, 2026-09-30

`dev/round-20260930.md` is this round's record, with the verification
of the release tree. Each lane has `dev/<lane>-findings.md` and
`dev/reviews/2026-09-30-<lane>.md`. Three lanes of brms parity merged:

- `ordinal`: brms's `disc` on every ordinal family,
  `threshold = "equidistant"` and `"sum_to_zero"`, and every brms link
  on `acat()`, with brms's draw names in frmtmb.sample.
- `ceplot`: `plot()` of conditional effects and of a hypothesis
  returns plot objects and takes brms's arguments; brms's effect check;
  new levels on crossed and `mm(by = )` terms in
  `conditional_effects()`; `fitted(sample_new_levels = "old_levels")`
  with one choice per grouping factor and per call; `parnames()` on a
  fit; `nsamples(incl_warmup = TRUE)`; brms's order in
  `posterior_samples(pars = )`.
- `formrobust`: addition-term expressions, `update()` that keeps the
  parameter formulas, bernoulli on any two values, `ar()` and the other
  autocorrelation functions, `autocor()`, `drop_unused_levels`, offsets
  in the grids of `conditional_effects()` and `emmeans()`, and the
  ARMA fill of a missing response on newdata.

Versions: frmtmb **0.67.0**; frmtmb.sample **0.15.0**, floor frmtmb
0.67.0 (it imports `parnames()` and calls `ord_delta_info()`,
`arma_cond_fill_dpars()`, `arma_cond_fill_epred()` and
`response_codes_newdata()`). The other six extensions are unchanged.
The release library is `C:/Users/adf44/source/r/rellib-r5`; `rellib-r4`
keeps the 0.66.0 build. In brms's own ported suite, bin 1 passes
387 of 494 (368 at 0.66.0).

### Decisions the user made on 2026-09-30, for this round

- **The ordinal default of `conditional_effects()` stays the
  per-category display**, a deliberate divergence from brms. brms's
  default is the expected category number, and its own warning calls
  that display likely invalid for ordinal families and asks for
  `categorical = TRUE`, which is frmtmb's default. brms's warning comes
  with `categorical = FALSE`. Ledger row `brmsfit-methods:217` is a
  divergence.
- **A family-default fixed `disc` is hidden, as brms hides it.** A
  `disc` held at 1 shows nowhere: not on the `Links:` line, not as a
  `Fixed dpar:`, not in `fixef(flatten = TRUE)` or `coef()`. A `disc`
  the user fixes at another value still shows.
- **Addition terms read data variables only**, as brms requires. A
  variable found only in the formula environment is refused by name,
  because predictions on newdata and refits read the term again, where
  an outside value can be missing or changed. Predictor formulas and
  offsets keep R's rule of looking in the formula environment.
- **Filed as an idea, not built: snapshot outside constants at fit
  time**, so that a predictor or offset that reads a value outside the
  data reads the same value in a later prediction or refit.
- **bernoulli codes any two values by level order, as brms does**, and
  warns when both values lie strictly between 0 and 1, since that looks
  like a proportion (lme4#682). Effect coding such as -0.5 and 0.5 does
  not warn.
- **The ARMA fill of a missing response**: frmtmb.sample's draws sample
  the fill, as brms does, and the maximum likelihood `fitted()` fills
  with the expected value, a deliberate divergence, since a fit has no
  draws to carry the fill through.

### What the 0.67.0 round is evidence for

**A worker's report can fail to arrive; read its findings file.** The
findings file is the record the lane is judged on. When a report does
not reach the coordinator, the lane's state is still in
`dev/<lane>-findings.md`, and the consolidation read each lane's
intent there: for every conflict, and for the ledger rows each lane
said it flipped.

**A small punch round can reverse the direction of a change.** Lane
formrobust's first `emmeans()` offset change went one way, its review
found brms does the other, and the punch round turned it around. Run
brms on the case, rather than only reading its code: the reversal came
from a run (`dev/formrobust-rev-log/brms-emm.txt`), not from the
source.

**A merge of two clean lanes can make a wrong answer that neither
lane has.** formrobust put offset variables in the model frame for the
grids; ceplot's effect check read every variable of the terms. Together
they accepted `effects = "time"` for a variable only an offset reads,
which brms refuses, while each lane alone stopped or answered for
another reason. Run the interplay of two lanes that touch one function
on the merged tree, with brms beside it (`dev/rel067-effoffset.R`).

**A lane's record of a ledger row can be wrong in the direction it
expects.** formrobust recorded `brmsfit-methods:955` as a class-name
divergence because `update()` "refits". On the lane's own library the
refit stops at its starting values. Read the message the merged build
records for every row whose message moved
(`dev/rel067-msgdiff.R`), not only the rows a builder stops on.

## The 0.66.0 round, 2026-09-29

`dev/round-20260929b.md` is this round's record, with the verification
of the release tree. Each lane has `dev/<lane>-findings.md` and
`dev/reviews/2026-09-29-<lane>.md`. Six lanes of brms parity merged:

- `sampfix`: frmtmb.sample reads `frm_sample(laplace = TRUE)` draws in
  their own layout (they returned NaN or finite wrong numbers) and
  refuses by name what reads the integrated values; `pp_check()`'s
  `loo_*` types; `stanfit = NULL` draws; brms's names for ordinal
  draws; one-parameter models.
- `fams2`: `xbeta()`, `zero_inflated_beta_binomial()`,
  `hurdle_cumulative()` and `cse()`.
- `aterms2`: `subset()`, `index()`, `mi(x, idx = )`, `rate()` and
  `cat()`; `nobs()` is brms's.
- `formula2`: dpar equations (`sigma1 = "sigma2"`), `cmc`, `y ~ .`, a
  list of families, and `update()` with a `bf()` delta.
- `defects`: 38 rows of the ported brms suite, among them two silent
  wrong answers (`fitted(scale = "linear")` with `cs()`, residuals of a
  missing `mi()` response).
- `postfit2`: `conditional_smooths()`, `make_conditions()`,
  `update_adterms()`, `posterior_average()`, `conditional_effects()`'s
  `surface`, `too_far`, `select_points` and `spaghetti`, a Wald band
  for a nonlinear predictor, and brms's per-row rule for which group a
  display row reads under `re_formula = NULL` (a silent wrong answer
  found by lane sampfix). `frm_bootstrap()` no longer redraws smooths.

Versions: frmtmb **0.66.0**; frmtmb.sample **0.14.0**, floor frmtmb
0.66.0 (new sampling-API exports, the ordinal inverse maps, equated
parameters); frmtmb.eam **0.11.2**, floor 0.66.0 (its `test-family.R`
reads `frmtmb:::row_aterms`; no code change); frmtmb.learn **0.7.1**
and frmtmb.ode **0.7.1** (tests only: `test-stan-identity.R` and the
scale tier's `test-scale.R` let no warning escape). frmtmb.coupling,
frmtmb.latent and frmtmb.spline are unchanged. In brms's own ported
suite, bin 1
passes 368 of 494 (306 on lane defects alone, 275 at 0.65.0).

### Decisions the user made on 2026-09-29, for this round

- **`default_prior()` and `validate_prior()` skip the response check**,
  as brms's do: a `Beta()` model on a response outside (0, 1) gets its
  table, and `frm()` still refuses the fit. An ordinal response the
  family cannot read is still refused, as brms's `extract_nthres()`
  refuses it.
- **`update(fit, data = )` is kept** and refits on the new data, as
  `stats::update()`, lme4 and glmmTMB read it. brms refuses that
  spelling. Recorded as a divergence (`brmsfit-methods:927`).
- **Laplace conditional draws stay refused.** `frm_sample(laplace =
  TRUE)` samples an approximate posterior whose use is checking the
  approximation; a call that reads the integrated values (group-level
  coefficients, a smooth's coefficients, `mi()` values) is refused by
  name, and the values are not filled in from `N(b_hat, H^-1)`.
- **`frm_bootstrap()` never redraws a smooth, `gp()` or `hsgp()`
  term**, one indexed by a grouping factor included, and
  `conditional_effects(band = "boot")` inherits the rule. This
  withdraws the whole-model default of 2026-09-24 (below).
- **Upstream bugs are listed in `dev/upstream-bugs.md`** for the user
  to file. No session files them.
- **Nobody uses the package, so break compatibility freely.** This
  round did: `nobs()`, `frm_bootstrap()`, `fitted(scale = "linear")`
  on `cs()` fits, the prior-table spellings and the ordinal draw names
  all changed, and NEWS says so under "Breaking changes".

### What the 0.66.0 round is evidence for

**Run every extension suite that can reach a changed path.** Lane
aterms2 added `subset()` and `index()` to core's compatibility table
and ran core and frmtmb.sample twice. The change broke 5 assertions in
frmtmb.eam's `test-family.R`, which the reviewer found only by running
all eight suites. `dev/lane-rules.md` now says so.

**A `test_file()` runner must attach the package.** Lane runners that
called `test_file(package = p)` without `library(p)` reported failures
in `test-conditions.R`, `test-data2.R` and `test-id-kron.R` that are
the runner's. Measured on the release build
(`dev/round-20260929b.md`): unattached, `test-conditions.R` has 3
failures and 3 errors and the other two 1 error each; attached, all
three pass. `dev/lane-rules.md` now says so.

**A small punch round can add large code, so give it a final check.**
fams2's second punch round added a "some rows" rule to the `kappa`
warning, and the final check found it warned on well-identified fits
(K1). postfit2's punch rounds replaced the whole new-level
construction of `conditional_effects()` with a per-row, per-term plan
(`R/ce-levels.R`, new), and each re-check found a new blocker in it.
Neither would have been seen without a review after the last punch
round.

**A clean textual merge can call a function another lane removed.**
sampfix's laplace probe in frmtmb.sample's `conditional_effects()`
called `ce_draw_new_levels()`, which postfit2 removed, and the two
lanes' hunks merged without a conflict. The probe is now written on
postfit2's `ce_plan_eval()`. Grep for every removed export after a
merge; the suite finds the rest.

## The 0.65.0 round, 2026-09-29

`dev/round-20260929.md` is this round's record, with the verification
of the release tree. Each lane has `dev/<lane>-findings.md` and
`dev/reviews/2026-09-29-<lane>.md`. Seven lanes merged:

- `gradcheck`: the convergence warning no longer fires on correct fits
  (289 of 720 before, 0 after); bound-aware Newton decrement.
- `csfactor`: `cs()` on a factor builds brms's treatment dummies;
  `x + cs(x)` and `mo(m) + cs(m)` refused by a rank test.
- `resmooth`: `re_formula = NA` keeps every smooth; ordinal `Est.Error`
  now carries the smooth's coefficients.
- `thresrefit`: `influence()` refits keep the fitted threshold layout
  and report failed refits.
- `arcovsample`: frmtmb.sample `log_lik()` and `loo()` for
  `cov = FALSE` ARMA; the Student-t rescor row density at large `nu`.
- `records`: the pkgcheck failures and this round's records.
- `docsci`: `.github/workflows/pkgdown.yaml` and
  `dev/release/build-docs.R`. Its deploy job skips until the owner
  switches Pages to the workflow builder; the cutover runbook is in
  `dev/docsci-findings.md`.

One more lane was opened DURING consolidation, because the release
check found frmtmb.spline's `curve-inference` vignette failing against
the new `re_formula = NA` rule:

- `splinecurve`: `allow_new_levels` through `frm_curve()`,
  `frm_curve_deriv()` and `frm_curve_feature()`, so the population
  curve of a factor-smooth model is read at an unseen level; a refusal
  of a difference between unseen `(1 | g)` levels, whose standard error
  would otherwise be exactly 0.

Versions: frmtmb **0.65.0**; frmtmb.sample **0.13.0**, floor frmtmb
0.65.0 (it calls `arma_cond_resp()` and `arma_cond_dpars()`);
frmtmb.spline **0.9.0**, floor 0.65.0 (the new `re_formula` rule and
`allow_new_levels`); frmtmb.eam **0.11.1** (a Suggests line). The
other four extensions are unchanged.

## The 0.64.0 round, 2026-09-25

`dev/parity-round-20260925.md` is the 0.64.0 round's own record. Each
lane's findings file has its validation, its numbers and its scripts.

Nine lanes merged:

- `me`: `me()` noise-free predictors and `set_mecor()`.
  `dev/me-findings.md`
- `thres`: `thres()` for the ordinal families.
  `dev/thres-findings.md`
- `grby`: `gr(g, by = )` and `mm(g1, g2, by = )`.
  `dev/grby-findings.md`
- `arcov`: `ar()`, `ma()` and `arma()` without `cov = TRUE`.
  `dev/arcov-findings.md`
- `mv`: three or more responses summed with `+`; `student()` with
  `rescor`; ordinal families in a multivariate model.
  `dev/mv-findings.md`
- `icpt0`: `0 + Intercept` and `bf(center = FALSE)`.
  `dev/icpt0-findings.md`
- `fams`: `hurdle_negbinomial()` and `zero_one_inflated_beta()`.
  `dev/fams-findings.md`
- `emm`: emmeans on nonlinear and multivariate fits.
  `dev/emm-findings.md`
- `sratio`: `sratio()` thresholds unordered, found by lane thres.
  `dev/sratio-findings.md`

Versions: frmtmb **0.64.0**; frmtmb.sample **0.12.0**, which floors on
frmtmb 0.64.0 because it needs `rescor_row_loglik()` and the new
`fit_extras(resp = )`. Every other extension is unchanged from the
0.63.0 release: frmtmb.eam **0.11.0**, frmtmb.latent **0.6.0** and
frmtmb.learn **0.7.0** keep their floor at frmtmb 0.63.0;
frmtmb.coupling **0.6.0**, frmtmb.spline **0.8.0** and frmtmb.ode
**0.7.0** keep theirs at 0.61.0.

### Verified at the release commit

Verification ran on a LINUX CONTAINER, not on the Windows box, which is
why `R CMD check` was `--no-manual` there: the container has no LaTeX.
The Windows run with the manual was done on 2026-09-28 on the fresh
install (`dev/release/check.log`; core and eam rerun in
`dev/release/check-rerun.log` after drmTMB and makeindex were
installed): core, frmtmb.eam, frmtmb.latent, frmtmb.ode and
frmtmb.spline at 1 NOTE, the environmental V8 one; frmtmb.coupling,
frmtmb.sample and frmtmb.learn OK. The ungated suite on the same tree
was 305 files, 17,893 assertions, 0 fail, 0 error
(`dev/suite-baseline.md`). The reference log-likelihoods of
`dev/machine-library.md` reproduce exactly on the container:
-295.602189818 and -332.137876329.

- Suite, core and all seven extensions, one file per process: 305
  files, 17,815 assertions. Two files fail, and both fail identically
  on the unmodified base build there: `test-pp-check-types.R` (4), from
  conda's bayesplot 1.15.0, and frmtmb.sample `test-reparam.R` (1).
- Gated: 54 files, 3,767 assertions, 0 fail, 0 error, with Stan
  compiling. `test-drmtmb-agreement.R` (131) and `test-fuzz.R` ran
  separately behind their own gates, 0 skip.
- Ported brms suite: the regenerated verdicts file and every generated
  test file are byte-identical to the committed ones. Bin 1 passes 275
  of 494, up from 252.
- `R CMD build`: OK, vignettes included.
- `R CMD check --as-cran --no-manual`: in-check tests 9,098 pass, 4
  fail, all four `test-pp-check-types.R`. The other warnings and notes
  are the container's: the locale, a missing `qpdf`, no CRAN index and
  the clock check. One warning was real, an undeclared `ordinal::` in
  `test-thres.R`; `ordinal` is now suggested.

The Windows machine got a FRESH R INSTALL on 2026-09-28, R 4.6.1, with
the user library restored from `dev/restore-cran-2026-09-28.txt` and
the manifest `dev/win-library-4.6-manifest-2026-09-28.csv` (412
packages, 402 of them from CRAN). Several Windows-side records were
stale after that and are corrected in this round: the StanHeaders pin
is gone (`dev/lane-rules.md`, `dev/machine-library.md`), and
`codemeta.json` is regenerated at 0.64.0.

**Defects the merge created, found and fixed on the branch.** A lane
can only test its own feature, so these appeared where two lanes met or
in test files a lane did not run: `ordinal_ncat()` read the first
response's family; `cs()` in a multivariate ordinal response had zero
coefficients; `lp$center` was read with `$`; two refusals shared one
message; a nonlinear body with `m[, 1]` stopped with 'argument "ei" is
missing'; nine manual port verdicts were stale. Both
`test-parity-integration.R` pins were seen failing on a build without
the fixes. The table with each cause is in
`dev/parity-round-20260925.md`.

## What is next, in order

**The docs cutover is DONE, 2026-09-29.** GitHub Pages builds from
`.github/workflows/pkgdown.yaml`: every push to main that touches the
documented sources rebuilds and deploys the eight sites, and `docs/` is
no longer tracked (it is in `.gitignore`; a local build still writes
there by default). The first deploy was of `c9d9126b`, and all 22 checks
of runbook step 5 passed on the live site. To roll back, re-track a
built `docs/` and switch Pages to `legacy` from `main:/docs` (runbook
step 7). A released site beside a development site is recorded in
`dev/docsci-findings.md` as later work, for when a tagged release
exists that people install.

**Filed at 0.66.0, in `dev/test-backlog.md`** under "Filed at the
0.66.0 release": what the six lanes left, led by a NaN the laplace
probe can pass, `predict(newdata = )` with NA responses under
`cov = FALSE` ARMA, and the bernoulli recoding of a two-valued
response.

**Filed at 0.65.0, in `dev/test-backlog.md`:** closed at 0.66.0 by
lane sampfix: `pp_check()`'s four `loo_*` types,
`posterior_predict()` and `posterior_epred()` on `laplace = TRUE`
draws, `frm_sample(laplace = TRUE)` with no random effect, and
`variables()` on the draws of an ordinal fit. Still open:
`fitted(newdata = )` on a multivariate ordinal fit errors;
`mo(m) + m` is unidentified and nothing reports it;
the finite-difference `Est.Error` at `newdata` off a `gp()`'s fitted
positions costs one evaluation pair per coefficient; standard errors
are not bound-aware at a constrained optimum.

**Then, in order:**

- **Priors on `me()` hyperparameters.** Classes `meanme`, `sdme` and
  `corme` are refused, not implemented (lane me).
- **`gr(g, by = f, cov = A)`.** Refused by name today, because brms
  correlates the by-levels through `A`, which is not a by-split
  (lane grby).
- **Latent-residual AR for non-gaussian families**, which is brms's
  other autocorrelation form (lane arcov).
- **Phases 4 and 5 of `dev/extension-gaps-plan.md` are untouched.**

**Also open, and filed in `dev/test-backlog.md`:** REML with `me()` in
`mu` is approximate and registered as conditional, and the same
argument applies to `mi()`, which is registered as working; autoscale
on covariance structures other than `us`, `diag` and Student-t;
`frm_sample()` on a one-parameter model; mixture sampling defaults for
`sigma` and `theta`; six prior spellings where frmtmb and brms disagree
on accept or refuse; missing `default_prior()` rows; a negative-hazard
penalty for `royston_parmar()`; `frm_curve()` refusing on `gamma1 ~ x`;
two core seams for frmtmb.eam (a log-difference `lcdf` slot, a refusal
of NA `dec()` on censored rows); `lba()` and `gddm()` censoring and
`lba()`/`rdm()` contaminant, not built; base under-coverage of
`log sd(log bs | s)`.

**Upstream reports, drafted and NOT filed**: RTMB `log_pnorm_both`'s
derivative (`dev/phase3b-rtmb-report-pnorm.md`); TMB `TanhOp::reverse`
(`dev/phase3b-rtmb-report-tanh.md`); drmTMB's REML and `beta_sigma`
(`dev/drmtmb-findings.md`); TMB's macOS binary and OpenMP. One more is
ready to draft: brms's `posterior_predict_hurdle_negbinomial()` does
not draw the zero-truncated negative binomial (lane fams).

**From the drmTMB comparison** (`dev/drmtmb-findings.md`), what is
left after this round: `fcor()`, boundary-corrected variance-component
tests, heritability and ICC accessors. `hurdle_negbinomial`,
`zero_one_inflated_beta` and `gr(g, by = f)` shipped at 0.64.0; a
negbinomial CDF for `trunc()` has not.

## Decisions the user made on 2026-09-29

- **Redirects** for the 104 retired core reference pages live as a
  `redirects:` block in `_pkgdown.yml`, not as static files.
- **The docs workflow has no `release:` trigger.** A push to main
  deploys; a tagged release does not redeploy an older tree. The Pages
  cutover's one-build gap is acceptable.
- **`y ~ x + cs(x)` stays refused**, in `frm()` and in `frm_sample()`
  alike. brms samples it and the prior sets the split between the global
  and category-specific parts, which the data cannot inform; `cs(x)`
  alone gives the same predictive distribution. A deliberate departure
  from brms.
- **A partial `re_formula` beside a factor smooth is ACCEPTED** and
  keeps the smooth, as brms does. This lifts the 0.63.0 refusal, whose
  reason (`NA` drops the smooth) stopped being true at 0.65.0. The
  refusal is gone entirely: its other documented case, a `car()` or
  `spde()` field, was never reachable, because a field carries the bar
  `(1 | loc)` and a formula names it like any group-level term.
- **A family added after several multivariate responses fills only the
  responses that have none.** brms gives it to every response, which
  silently overwrites an ordinal response's family; frmtmb keeps its
  own rule, a documented departure.

## Decisions the user made on 2026-09-24

- **Prior spellings brms refuses:** refuse `class = "b"` where the
  predictor has no slope, `rescor` with `resp`, and `resp = "y"` on a
  univariate model. Keep `cor` with `resp` and `Intercept` with `nlpar`
  as frmtmb extensions.
- **Several-location extension families** (`lca`, `hmm`, `lba`, `rdm`,
  `mixture_mvn`) need `dpar` on `b` and `Intercept` priors, frmtmb's own
  rule where brms has no such family (organizer's call, not objected to).
- **`frm_bootstrap()` keeps its whole-model default**, redrawing group
  effects and smooths; `re_formula = NULL` conditions on them. No new
  argument. WITHDRAWN 2026-09-29 for smooths: `frm_bootstrap()` never
  redraws a smooth, `gp()` or `hsgp()` term (see the 0.66.0 round).
- **Residual correlation at newdata counts fitted time levels**, a
  documented departure from brms, whose position-based reading is not
  consistent under marginalization.
- **Random-effect smooths under `re_formula = NA` should match brms**
  (keep them). Filed, not built.
- **Keep reporting nonzero optimizer convergence codes.**
- **`autoscale` defaults to `NULL`** (BREAKING), engaging below sd 1e-3,
  or 0.05 for a random-slope column, and falling back to the plain fit
  when its pre-fit fails.
- **eam contaminant window:** `contaminant_range =`, or with a `trunc()`
  upper bound, the fastest response to the deadline; otherwise refused.
- **eam left and interval censoring** use the boundary `dec()` names.
- **`rp_floored()`** warns when every flagged row is censored and refuses
  on a flagged event row.

**Settled earlier, do not reopen:**
- The tiebreaker: match brms, UNLESS it is clearly obvious that brms
  should be doing it the other way.
- `re_formula = ~(1 | nosuch)` stays refused. (The companion rule, that
  a partial `re_formula` stays refused on a fit with a factor-smooth
  term, was REVERSED by the user on 2026-09-29; see above.)
- `propagate_error` is the name, spelled out.
- The non-generic name collisions with brms stay, because `::` is
  sufficient in both load orders.
- A gratia older than 0.9.0, loaded before frmtmb.sample, stops it
  loading; the user accepted that.
- `inverse.gaussian` defaults to brms's `1/mu^2`.
- Duplicate priors on one slot, and duplicate group-level effects, are
  refused as brms refuses them.
- `frm_simulate(newparams =)` takes brms names only.
- `variables()` keeps frmtmb's order; frmtmb objects carry no brms class.
- `REML = TRUE` integrates the `mu` coefficients only.

## How a round runs here

Lanes in manual git worktrees off main, one item or one coherent group
per lane. A worker writes. A reviewer whose job is to FALSIFY rather
than confirm reads the same worktree against a shared reference build
of the base commit. Punch rounds go back to the worker, and a reviewer
re-checks.

    git worktree add ../frmtmb-wt-<name> -b wt-<name> <sha>

Two punch rounds is the cap, a third only for a blocker. The previous
release's library served as the reference build again this round.

Consolidation: commit each lane on its branch, merge, set versions,
roxygenise, THEN install (that order), verify the tree is unchanged by
roxygenise, run the tiers, run each suite in one session three ways
(below), commit the release and the docs separately, remove the
worktrees, prune branches, regenerate `dev/suite-baseline.tsv`. Do not
install into the release library while any lane still uses it as its
base build.

**Run each suite in one session: forward, reverse and preload.** The
tiers run one test file per R process. covr and `R CMD check` run a
whole suite in one session, in alphabetical order. 0.71.0's
test-coverage job failed only there: one file loaded frmtmb.eam, and a
later file assumed that `dec()` was not registered. With every
extension in the release library, run:

    NOT_CRAN=true bash dev/release/run-sessions.sh rel<ver> 8

It runs all eight suites through `dev/release/run-session.R` three
ways: alphabetical order, reverse order, and preload (alphabetical,
with all seven extensions loaded before the first file): 24 sessions.
Preload is the session in which no file loads an extension, so every
registry difference it reports is a test's own, and a test that
assumes an extension is absent fails there. The CI coverage job
measures core with no extension installed (`test-coverage.yaml`), so
this gate is the only run of core's suite in one session with the
extensions present.

The run passes when the last line of `dev/release/rel<ver>.log` reads
`ran 24 of 24`, every SESSION line reads `fail=0 err=0`, and every
LEAK line ends in `[with load of ...]`. A LEAK line without it is a
test that left a registry, the notice state, an option, an environment
variable, the search path or the global environment changed for the
files after it; a global or search-path LEAK is never tagged. When the
release library changes, change the `LIB` line of `run-session.R`
with the one in `run-tests.R`.

**Run `R CMD check` on a QUIET machine.** Its examples-timing NOTE
measures load here; it did not appear at the 0.63.0 release, run alone.

**Memory.** On the machine of 2026-09-28, which has 63 GB of RAM and a
fast disk, test runs need no process cap. Keep ONE TEST FILE PER R
PROCESS and run as many at once as the work needs. The history stays
because the failure mode is real on a smaller box: in the 0.63.0 round
one lane running 11 R fitting processes at once crashed the machine of
that time, and 34 of its fits had already failed with `std::bad_alloc`
(`dev/lane-rules.md`).

## What the user has settled

- **The user pushes.** No session pushes, and no git operation without
  their say so.
- **Nobody uses this package yet.** Break backward compatibility
  freely: ship the refusal, bump, and say plainly in NEWS what stops
  working.
- **Nothing pins StanHeaders.** The `pinlib` at 2.32.10 was retired on
  2026-09-17. rstan 2.32.7 compiles against the user library's
  StanHeaders 2.39.1 because
  `C:/Users/adf44/Documents/.R/Makevars.win` carries
  `CXX17FLAGS += -std=gnu++17`, and tmbstan 1.2.1 no longer samples a
  standard normal. That file is outside `%LOCALAPPDATA%`, so a library
  loss does not touch it (`dev/tmbstan121-findings.md`).
- **The R user library stays under `%LOCALAPPDATA%`** by the user's
  decision, knowing it will recur. RTMB 2.0 comes from r-universe after
  a restore, because CRAN's Windows binary is 1.9.
- Core is the user's lane except where they ask otherwise.

## What the 0.65.0 round is evidence for

Seven lanes, each with an adversarial review and one or two punch
rounds.

**The reviews found false sentences more often than false numbers.** In
four of the five code lanes the first review blocked on documentation:
a manual page that promised every short fit would warn, a help page
that said `cs()` is not available in a multivariate fit, a help page
that described which rows of an ARMA group are shifted, and a findings
file whose reasoning was wrong in both directions while its outcome was
right. Each was measured false by construction. Review the prose
against the code with the same care as the code.

**A guard failed closed again.** The withholding of the gradient
verdict on importance-corrected fits also withheld the clean line on
every such fit, well converged or not, where 0.64.0 printed it. The
worker had argued in a code comment that withholding was the safe side.
The rule stands: construct the case where the guarded thing is ABSENT,
and a default must never be less diagnostic than what it replaces.

**A count settles what a reason cannot.** A reviewer attributed a
28.9x slowdown to a batching routine returning NULL. The worker counted
batches and model evaluations and showed the routine never returned
NULL: it split per column position, which on a smooth is one batch per
coefficient. The reviewer withdrew its cause on the page.

**The `tail -f` trap bit the consolidation itself, twice.** A watcher
tailing the four tier logs made the PowerShell drivers' `Add-Content`
throw, exactly as `dev/lane-rules.md` records. Stopping the watcher did
NOT release the logs: a monitor that is stopped or expires leaves its
`tail` process running, and ten such orphans from the session's
earlier watchers were still holding files open, so the relaunched
gated tier ran all 39 files, logged none of them, and printed "GATED
ran 39 of 39". Kill `tail.exe` before trusting a log, and wait on the
driver PROCESS, never on the log.

**A lane that changes core behavior must run every extension's check,
not only their suites.** The resmooth lane updated frmtmb.spline's help
pages and `test-curve.R` for the new `re_formula = NA` rule and ran the
extension suites green, but never built frmtmb.spline, whose
`curve-inference` vignette drew a population curve at `re_formula = NA`
on a grid with no grouping column. The release check found it; the fix
needed a new `allow_new_levels` argument through the `frm_curve()`
family, a lane of its own (`dev/splinecurve-findings.md`).

**A refusal can outlive its reachable cases.** Lifting the factor-smooth
case of the partial-`re_formula` refusal left its other documented
case, a `car()` or `spde()` field, which a new guard test showed was
never reachable: both carry a `(1 | loc)` bar. The help page had said
so since 0.63.0. A guard test for a surviving branch is what found it.

**A fresh machine has no git identity.** Commits could not be made
until the user configured one, so the consolidation built and verified
the integrated tree in `../frmtmb-wt-release` first and committed
afterwards.

## What the 0.64.0 round is evidence for

Nine lanes, consolidated and verified on a Linux container.

**A lane cannot test the seam it shares with another lane.** Six
defects came out of the merge itself, not out of any lane, and two of
them were wrong answers rather than refusals. The consolidating session
found them by running the whole suite on the merged tree, which is the
only place they exist.

**Verification on one platform leaves a hole.** `--no-manual` on the
container skipped the manual sections, which is where an unescaped `%`
in Rd has bitten this project before, and the pkgcheck failures this
lane fixed were on a Windows-side check that the container run never
reached. A record round after a platform move is not optional.

## What the 0.63.0 round was evidence for

Five lanes, each with at least one adversarial review and one or two
punch rounds; one machine crash and one power loss.

**Review still finds silent wrong answers at about one per lane.** Most
of the defects that round listed were found by a reviewer, not by a
tier, and several predated the round. Until that rate falls, a result
should not be trusted without a check against brms or an exact
reference.

**A shared seed is a hidden replicate count.** Phase 3b reported a
drift-intercept interval covering 84.8 percent over 231 fits. The arms
drew their random effects right after the same `set.seed()`, so the 231
fits were 80 seeds, and an interval that knew every true drift did no
better. Fresh seeds on the released build cover 65 of 70. Coverage
claims now use seeds independent across arms, or say they are shared.

**A fix can be worse than the defect it fixes.** The autoscale default
closed a 62-unit silent stall and opened a path where a separated fit
reported success with no warning. The rule that closed it is general:
a default must never be LESS diagnostic than the setting it replaces.

**Interrupted runs are a standing condition, not an accident.** A crash
and a battery shutdown each cut every lane mid-tier that round. What
held: treat every log after the cut as void, check each saved result
reads back, verify each lane library against its source before trusting
it.

## Worktrees

None should be live once 0.67.0 is committed. The 0.67.0 round used
three lane worktrees off `57c25589` (`wt-ordinal`, `wt-ceplot`,
`wt-formrobust`) and one integration worktree, `wt-release` off
`57c25589`, where the three were combined and verified. Their private
libraries are `C:/Users/adf44/source/r/wt-<lane>-lib`; the release
library is `C:/Users/adf44/source/r/rellib-r5`, and `rellib-r4` holds
the 0.66.0 reference build. Remove a worktree and prune its branch only after its
work is merged and its evidence is committed on main under `dev/`.
