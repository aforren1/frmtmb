# Running log of the 0.90.0 consolidation (round R2)

Release tree `C:/Users/adf44/source/r/frmtmb-wt-r90merge` (branch
`r90-merge`): a7d3a6d2 (0.89.1, = origin/main) plus the six lane branches
of round R2, merged one by one by main (base3, r2cases, olre, runoff,
certlow, startchk; merge commits 60ca6264 to d735ae5f). Release library
`C:/Users/adf44/source/r/rellib-r32`, base `rellib-r31` (0.89.1 on CRAN's
RTMB 3.0 and TMB 1.9.27). brms 2.24.0 and mice 3.20.0 come from the user
library. Machine output in `dev/rel090-log/` and `dev/rel090-out/`
(gitignored). The record is `dev/round-2026-12-15.md`.

## Main's conflict resolutions, read for meaning (2026-12-15)

- R/se-check.R, `sdr_flat_lost()`: `joint_null_add(..., Nn)`, runoff's
  helper with certlow's `Nn` (the loadings on parameters the verdict does
  not name set to 0). `Nn <- N` keeps N's attributes, so the `limit` and
  `runoff` marks of earlier columns survive and the added columns get
  FALSE. `flat_kept_cov(H, N, keep)` still takes the full N, as on
  certlow's branch. Correct; it is the resolution certlow's merge notes
  and the certlow review (M1) ask for.
- R/se-check.R, `se_report()`: runoff's edge split, then `rest`, then
  certlow's `lost_flat` over `rest`, then `lost_se` over `rest & !flat`.
  The edge set takes `lost == "limit"` only and `se_lost_undetermined()`
  starts from `lost == "flat"`, so the two sets are disjoint and the
  order changes no verdict. It is the order certlow's merge notes give.
  One consequence, kept: under `check_se = "stop"` a fit with both a
  run-off and a `lost_flat` loss stops with the edge error, though
  `lost_flat`'s level ("undetermined") is the worse; certlow's comment
  "the worse level first" holds between `lost_flat` and `lost_se` only.
  The level of the fit is the worst either way. (A reorder was tried and
  reverted: it departs from both lanes' merge notes.)
- `se_limit_edge()` and `se_lost_undetermined()` both kept: correct.
- tests/testthat/test-cert-flat.R: both comments kept; the merged comment
  reads as one paragraph. Correct.
- NEWS.md: bullets unioned under one heading; regrouped at the release
  (below). dev/fitcorpus/README.md: both rows kept; the baseline rows are
  edited at the release (below).

## Release edits

- Versions: frmtmb 0.90.0; frmtmb.spatial 0.5.3 -> 0.6.0 (BREAKING:
  `sar()`'s warning becomes a frame check); frmtmb.survival 0.6.0 -> 0.6.1,
  floor `frmtmb (>= 0.90.0)` (`tier =`). frmtmb.ode and frmtmb.sample:
  test files only (`git diff a7d3a6d2 --stat -- extensions/`), not bumped.
- NEWS: "# frmtmb 0.90.0"; sections "## The start check", "## Tiers",
  "## The certificate of a fit" (certlow), "## Standard errors at a
  run-off" (runoff), "## The observation-level and one-level checks"
  (olre). One wording change: certlow's `lost_flat` bullet listed "a
  coefficient run off" among the losses that keep "se", beside runoff's
  bullet that makes a run-off coefficient an edge. Both hold, for
  different labels: the SE check's "limit" loss is runoff's edge, a
  "flat" loss on one side only keeps "se" (the zero-inflation intercept
  at -21 of the certlow review's M1). The bullet now says "a coefficient
  run off that the check labels "flat" and not "limit"". Extension NEWS:
  "# frmtmb.spatial 0.6.0", "# frmtmb.survival 0.6.1".
- Corpus: `data/baseline-089-new.tsv` (1100 rows, 55 cases) bound into
  `data/baseline-089.tsv` (3965 rows, 199 cases): same header, disjoint
  ids, rows in bind.R's file order (C order of `<id>.tsv`), CRLF; the
  sorted rows equal the two files' (md5). 254 cases (51 DEFECT, 194
  CONTROL, 9 NOREPRO), 5065 draws. README row edited, `-new` row removed.
- `dev/design-certification.md`: section 8 "Decisions in round R2" (the
  B2 rule change; the user's starts_disagree exception), and a pointer in
  "Round R2".
- Roxygen (`dev/rel090-install.sh`): core moved man/frmtmb-conditions.Rd
  only (the generated "Reasons" list: starts_refit, starts_disagree,
  starts_unread added; runoff added and ordbeta_no_max, thres_unplaced
  moved to edge). Extensions: no file moved (frmtmb.sample's
  frmtmb-draws-deprecated.Rd restored, as every release).
- codemeta.json: version 0.90.0 (`dev/rel090-codemeta.R`).
- dev/release/run-tests.R and run-session.R: `LIB` rellib-r32.
- dev/test-backlog.md: "## Filed at the 0.90.0 release (2026-12-15)" above
  the d089 section; 27 CLOSED lines under their items (olre 9, runoff 3,
  certlow 11, startchk 4); new items r2cases 11, olre 1, runoff 7, certlow
  7, startchk 12; three NOTE lines for startchk's CHANGE and KEEP
  directives (no item text edited). `dev/rel090-out/backlog-merge.pl`,
  `backlog-notes.pl` (gitignored scratch).
- Lines over 80 columns that the round added (provenance grep): three
  in R/ (comments and roxygen, rewrapped), one test comment, six test
  names (shortened; no other file names them).

## Library (`dev/rel090-install.sh`, `install-1.txt`)

rellib-r32: frmtmb 0.90.0, the eight extensions (spatial 0.6.0, survival
0.6.1), RTMB 3.0, TMB 1.9.27 and drmTMB 0.7.0 copied from rellib-r31 (the
user library holds RTMB 2.0, which moves corpus draws).

## Step 1, CRAN lag (`dev/rel090-out/cran-lag.R`, restored from 259949fc^)

Exit 1: 288 packages in the closure; 17 lag and 3 are missing, all in the
user library, which this consolidation may not change. With a newer
Windows binary: brms 2.24.1 (kept at 2.24.0 by the round's rule), cpp4r
1.3.2, curl 8.3.0, flexsurv 2.4.0, forecast 9.1.0, shiny 1.16.0,
StanHeaders 2.39.2, vctrs 0.7.4; missing carrier, lobstr, watcher. No
newer binary yet: BH, Matrix, matrixStats, nleqslv, purrr, rprojroot,
rstan, statmod, units. Left for the user.

## Focus tier (39 changed test files, every gate on, 12:56 to 13:26)

38 of 39 files fail 0, warn 0. test-fit-restart.R: 381 pass, 14 fail,
7 warn, all in certlow's new test "a ridge to a linear limit is said
once, by the limit warning" (Michaelis-Menten, seed 9002, 20 ulp draws).
A semantic conflict of certlow and startchk. `dev/rel090-ms1-mmridge.R`:
on the draws where the first fit's ridge verdict is the flat test's (not
nl_limit), the start check runs and moves the fit to an interior maximum
(Vm -0.9398, K -7.3837, logLik -353.624261), 8.307661 above the ridge
fit (-361.931921), reach 1, so starts_disagree warns; the moved fit has
neither verdict and finite SEs (0.28, 0.906). The data are drawn with
Vm -0.5, K -6. Fix (test only): the test's subject is the ridge fit's
verdicts, so it runs with `starts = 0`, as startchk's rule for fixtures
whose subject is a stop.

All 20 draws (`ms1-mmridge-all.txt`): with the check on, 13 draws carry
`nl_limit` (3 with `nl_restart`), which is on the start check's
no-maximum list, so the check does not run and the fit stays on the
ridge, 8.307661 below the interior maximum, level "undetermined" (warned).
The other 7 (first fit `code,flat`, 3 with `nl_restart`) run the check,
move to the interior maximum and warn starts_disagree (level "short").
So `nl_limit`'s premise "no maximum" is false on this fixture: the body
has a ridge to its linear limit AND an interior maximum 8.31 higher. A
lane design question for main (the no-maximum list is startchk's); not
changed here.

### Main's nl_limit measurement (2026-12-15, the skip list unchanged)

Main asked for nl_limit taken off `cert_starts_nomax_reasons` by a
dev-only mock (namespace assignment in the probe's session,
`RT_NOMAX_DROP=nl_limit`), on rellib-r32.

(a) The MM fixture (`dev/rel090-ms1-mmridge.R`, `ms1-mmridge-off.txt`):
with the skip off, 20 of 20 draws reach the interior maximum (logLik
-353.624261, gain 8.307661 over the ridge, reach 1, refit kept, code 0,
SEs 0.28 and 0.906), level "short", reasons starts_moved and
starts_disagree, one warning (frmtmb_cert_short, the starts_disagree
text). The first fits: 13 undetermined (nl_limit), 7 short (code, flat),
as with the skip on. With the skip on: 7 of 20 reach it.
(b) and (c): `dev/rel090-chainc.sh` phases nljoin and nlfiles.

## Evidence runs (started 2026-12-15 13:30)

- `dev/rel090-chainb.sh` (one process): the [JOIN], then
  `dev/rel090-chainc.sh` (one process): certlow's audit, the run-off and
  nl_limit traces, the floors.
- `dev/rel090-chain.sh` (two processes): port, plain, gated, newbase, ob,
  sess, check, docs, survey.
- Core was not reinstalled after the comment and roxygen rewraps of
  R/cert-starts.R and R/cert.R (no code changed; man/frmtmb-certificate.Rd
  re-roxygenized in the tree), so the runs read the same functions.
- The port phase stopped at bin 1 (13:37): `dev/brms-suite/` (gitignored,
  the brms 2.24.0 sources and tarballs) is not in a fresh worktree. Copied
  from the main checkout; port rerun after the chain. The plain tier runs
  NOT_CRAN only, so the suite's files skip there (`skip_unless_brms_suite`),
  and the gated tier starts after the copy.

## Step 14, provenance grep (`dev/rel090-provgrep.sh`, rerun 13:41)

The first rewrap of two lines (R/cert-starts.R roxygen of
`cert_start_check()`, @noRd; test-mo-coding.R comment) moved the overflow
to the next line; rewrapped again. Now 80 shipped paths, 5174 added lines:
0 WIDE, 0 EMDASH, 0 SUPERASSIGN, no dev/ path, lane or round name. 72 PROV
hits, every one the reason names "runoff" or "olre" in code and tests.

## Step 11, the [JOIN] (`dev/rel090-chainb.sh`, 12:57 to 13:57)

join-r32: 254 cases, 458 rows (51 DEFECT x 5 draws, 203 x 1), RTMB 3.0 and
frmtmb 0.90.0 from rellib-r32 on every log. On startchk's 199 cases
(`join-score-199.txt`, base = startchk's join-base on rellib-r31):
DEFECT 205 draws, right 78, at the maximum in value 100, silent 16;
controls 151, quiet 151; REF-BEATEN 0; ERROR 0; worse than rellib-r31 0.
The same as startchk's join-m8 on every count.

Against join-m8 draw by draw (`join-mdiff-m8.txt`): 363 shared rows, 19
differ, 0 in outcome or in the start check's refit; 95 rows are the 55
cases join-m8 lacks. The 19:
- 14 rows, a `frmtmb_cert_se` warning becomes `frmtmb_cert_undetermined`
  (level se -> undetermined on d-alias-slope-cor k3, d-nl-ridge-weakprior
  k0-2,4, n-skewn-three-bodies k0; within a short fit on d-nl-pole-four
  k0-2,4, d-ord-shift1e6-pow k2,4, d-ord-shift1e6-prod k1,2): certlow's
  `lost_flat` (an SE lost on a flat direction reads undetermined).
- 5 rows, d-wt-sigma-identity-excess k0-4: the `frmtmb_cert_se` warning
  beside the short one is gone (level short either way). Probed by lane
  library (`probe-joindiff.txt`, queued after chainc).

The 254-case score failed at the base bind: startchk's 199 base rows
predate the starts_runs and starts_vfit columns. Padded NA in the copy
(`dev/rel090-out/join-base/rows/`), rebound and rescored by
`dev/rel090-out/joinbase-rescore.sh` after chainc (the R process limit).

## Step 4a, plain tier (NOT_CRAN, one file per process, 13:37 to 15:10)

587 of 587 files (core 383, extensions 204): pass 47083, fail 0, err 0,
warn 1, skip 303 (`dev/ciharden-log/r090-plain.sum`). The warning is
frmtmb.sample's test-gev-tmp-xi.R:106, Stan's low-BFMI (known, filed LOW).
0.89.0's: 586 files, 44442 pass, 1 warn (the same), 303 skip.

## certlow's audit headline, rerun (`dev/rel090-chainc.sh` audit, 13:57 to 16:30)

certlow's 64 files and tracer on rellib-r32, every gate on as certlow ran
them: 64 RESULT lines, 12024 passes; 60 of 60 audited files with a flat
loss. 546 events (certlow: 518): lost_flat 339 (339), edge 187 (159),
held 10 (10), other 10 (10); 1525 parameter rows (1486).

The +28 are all edge events (keeps se), by file (`audit-sum.txt` against
certlow's `certlow-audit-sum6.log`): test-quadrature-nested.R +20 (the
anchored-rule test 19 -> 38, the restart off alpha = 0 test +2),
test-fit-restart.R +3 (the ridge-to-linear-limit test, 3 new), 
test-brms-names-specials.R +2, test-cert-flat.R +1, test-cert.R +1,
test-predfix.R +1. Read: startchk's refit runs the SE check again on the
refit, so a T3 fit's flat-loss call is traced twice; certlow's audit ran
without startchk. The lost_flat total is unchanged; its split by source
moves (alias 31 against 25, subspace 266 against 271). Rows whose verdict
the start check changed: test-nl-family.R's two ordinal-body tests
(certlow: short or undetermined with lost_flat; merged: certified,
starts_moved), test-brms-suite-methods.R's update and test-se-conv.R's
correlation-limit stop (undetermined -> short, starts_refit added).

## Run-off and thres_unplaced on the [JOIN] (chainc rojoin, 16:30 to 16:32)

The 13 [JOIN] cases with a `frmtmb_cert_edge` warning or message on any
draw (runoff, thres_unplaced and ordbeta_no_max are edge reasons), traced
(`dev/rel090-out/runoff-trace.R join`, the route and the build): 0 fits
carry runoff, thres_unplaced or nl_limit. The 13 are edge by other reasons
(boundary). So on the [JOIN] the question does not arise.

## Run-off and thres_unplaced in core's suite (chainc rosuite, 16:32 to 18:55)

Core's tests/testthat in one session, NOT_CRAN (the brms fit gates off),
traced (`runoff-trace.R suite`, `rosuite.tsv`): 370 files, 4224 tests,
0 failed, 0 warnings, 253 skipped. Fits whose returned certificate
carries runoff or thres_unplaced: 174 (by test file: test-se-limit.R 116,
test-ordinal-disc-thres.R 42, test-thres-refit.R 6, test-ordinal-mixture.R
4, test-quadrature-defects.R 2, test-mixture-start.R, test-quad-anchor.R,
test-thres.R, test-xbeta-zibb-hurdle-cum.R 1 each).

By tier: T1 152 (104 runoff, 48 thres_unplaced), T2 11, U 5, T3 6. The
start check runs on T3 only, so it does not run on 168 of 174. The 6 T3
fits (all runoff, all test-se-limit.R: "a zero-inflation or hurdle slope
that separates warns" 2, "a zero-inflation probability sent to 1 on a
level separates" 4): the check runs on each, moves none (refit none, gain
0, reach 17 of 17: all 16 starts end at the fit). runoff and
thres_unplaced are not on the no-maximum list, so nothing is skipped
for them today.

What skipping them would change: on this evidence, no verdict and no
estimate (0 moved); it would drop the check's cost on the 6 T3 fits and
their `starts_*` evidence. On the [JOIN] the question does not arise
(rojoin: 0 fits carry either reason). Not measured here: the brms fit
gates (the gated tier runs them untraced).

## nl_limit (b): the [JOIN] (chainc nljoin, 18:55 to 19:02)

The 31 [JOIN] cases with a nonlinear formula (`nl = TRUE`), 79 draws
(DEFECT draws 0 to 4, others draw 0), traced at the route and the build,
with the shipped list and with nl_limit taken off it (RT_NOMAX_DROP,
namespace assignment in the run's session): 0 fits carry nl_limit, first
or returned, in either arm; the two arms agree on every draw (outcome,
warning and message classes, level, refit: 79 rows, 0 differ), and both
equal join-r32 on those draws. So no [JOIN] draw has a first fit that
carries nl_limit, and the skip changes nothing there. Outcomes: 29
CORRECT-QUIET, 18 CORRECT-WARNED, 18 SHORT-WARNED, 10 SHORT-SILENT
(d-nl-cumpow-s22, d-nl-hill-step), 1 SE-WRONG-SILENT, 1 SE-WRONG-WARNED,
2 UNSCORED.

## nl_limit (c): first try failed on paths

chainc's nlfiles phase wrote Git Bash paths (`/c/...`) into the job file
that the tracer reads in R, so test_file() found no file (both arms, 2
core files; the extension trace found none for the same reason). Fixed
to `C:/...`; rerun after chainc (queued in `joinbase-rescore.sh`).

## Floors (chainc floors, from 19:02)

- frmtmb.survival with its floor lowered to 0.89.0, installed on rellib-r31
  (0.89.1): the install fails at load: `frmtmb_family(): unused argument:
  tier` (its compat rules builder). As shipped (`frmtmb (>= 0.90.0)`):
  R refuses the install ("frmtmb 0.89.1 was found, but >= 0.90.0 is
  required"). The floor is needed and holds.
- frmtmb.spatial 0.6.0 on rellib-r31's core: its tests, `r090-floor-spatial`
  (running).
- frmtmb.spatial 0.6.0 (`floor-spatial-lib`) on rellib-r31's frmtmb 0.89.1:
  8 of 8 test files, 752 pass, 0 fail, 0 err, 0 warn. Its floor
  `frmtmb (>= 0.89.0)` stays: the frame check it now uses,
  `frmtmb_register_frame_check()`, is older than 0.89.0.
- The survival floor scan ran rellib-r31's own frmtmb.survival 0.6.0 (the
  0.6.1 build could not be installed there), so it says nothing about
  0.6.1; the evidence is the two refused installs above.

## [JOIN], all 254 cases against rellib-r31 (rescored 19:07)

Base: startchk's 199 rows (padded NA for starts_runs, starts_vfit) plus
join-r31new (55 cases on rellib-r31): bound 254 cases, 458 rows.

- rellib-r31: DEFECT 255 draws, right 22, at the maximum 44, silent 61;
  controls 194, quiet 191; REF-BEATEN 0; ERROR 0.
- this build: DEFECT 255, right 98, at the maximum 120, silent 26; controls
  194, quiet 192; REF-BEATEN 0; ERROR 0.
- Controls not quiet: c-po-elflate-nl (CORRECT-WARNED, short, start check
  moved) and c-po-mix-ten (UNSCORED, moved), the same on rellib-r31.
  c-ext-spat-sar-complete is quiet now (rellib-r31: frmtmb_spatial_warning):
  frmtmb.spatial 0.6.0's sar() change, the false alarm r2cases filed.
- Worse than rellib-r31: 1 draw, n-nl-body-asym k0 (NOREPRO), CORRECT-WARNED
  -> SE-WRONG-SILENT, level certified, start check not moved (reach 9).
  On rellib-r31 the flat test called the fit undetermined and set b0 to b5
  NaN; certlow's item 1 (the affine re-read of a too-asymmetric body) now
  gives them finite SEs, and the reference has them infinite
  (se_finite_wrong = b0..b5; rellib-r31: se_lost_right 6). r2cases made the
  case NOREPRO for exactly this: the reference's eigenvalue rule loses SEs
  that a direct measurement finds identified (within 1% of lm()'s). So
  the "worse" is the item's fix scored against a reference known wrong.
- Silent draws in the new DEFECT cases: rellib-r31 20 (d-nl-ridge-weakprior-s78
  and -s79, d-po-quadsd-sn, d-sn-nest-limit, 5 each); this build 10
  (d-po-quadsd-sn, d-sn-nest-limit). The 199 cases give 41 -> 16, as join-m8. score3 counts 27 with
  the NOREPRO draw above.

score3 against join-m8: check ran 239, moved 94, agree FALSE 38, 12
disagree without a move (d-slope-prior k0-4 and 7 UNSCORED, the same
outcomes as rellib-r31); outcomes changed against join-m8: 0; silent: this
run 27 (the 255-draw sample), join-m8 16 (its 205), rellib-r31 61.

d-wt-sigma-identity-excess (`probe-joindiff.txt`): on the startchk, runoff
and certlow lane builds the fit carries olre (frmtmb_cert_se, "1 | obs
gives every observation its own random effect ... confounded with the
residual sd"); on olre's build and rellib-r32 it does not. olre's change:
`olre_confounded()` checks that the weights of each cell sum to its rows,
and here cell b's weights are 1.2. Level short on every build. The 14 se
-> undetermined rows: probes of d-alias-slope-cor k3, n-skewn-three-bodies
k0 and d-ord-shift1e6-prod k2 on rellib-r32 each carry lost_flat.

## Key test counts, split by lane (`dev/rel090-out/split-run.sh`, gated)

Each file run on the base (main checkout, a7d3a6d2, rellib-r31) and on
each lane's worktree with its review build ahead of rellib-r31:

| file | base | olre | certlow | runoff | startchk | merged (r32) |
|---|---|---|---|---|---|---|
| test-cert.R | 1149 | 1189 (+40) | 1163 (+14) | 1152 (+3) | 1161 (+12) | 1218 |
| test-se-limit.R | 394 | 394 | 568 (+174) | 736 (+342) | 394 | see gated |

test-cert.R: 1149 + 40 + 14 + 3 + 12 = 1218, the merged count. olre's own
1189 is reproduced. test-cert-flat.R: merged 1564 against runoff's 1434;
per test (TEST lines of runoff's r4ob0.3.32 log against the gated scan)
the +130 are certlow's: new tests 40 + 40 + 4 + 3, the gp() verdict test
+40 and the degenerate-mixture test +3 (renamed here).

## nl_limit (c): suite files (chainc nlfiles rerun, 19:23 to 19:30)

Files where a fit carries nl_limit: core test-fit-restart.R and
test-nl-start.R (from rosuite's trace, NOT_CRAN); the 16 extension test
files with a nonlinear formula, traced here (NOT_CRAN and the brms gate):
none carries nl_limit. Both files run in one session each arm, NOT_CRAN and
the brms gate:

| arm | test-fit-restart.R | test-nl-start.R |
|---|---|---|
| shipped list | pass 395, fail 0, warn 0 | pass 59, fail 0, warn 0 |
| nl_limit off | pass 394, fail 1, warn 0 | pass 59, fail 0, warn 0 |

First fits carrying nl_limit that reach the route (T3, the check on): 4,
all in test-fit-restart.R. Skip on: none runs (nomax nl_limit). Skip off:
- "a body on a ridge to its linear limit says so", 2 fits: the check runs,
  moves nothing (reach 3, gain 0); verdicts unchanged.
- "a ridge to a linear limit is said once" (the forced fit, the `stay`
  optimizer): runs, moves nothing (reach 1); passes.
- "a ridge that bends is read after a step across it" (`probe-bends.R`,
  `probe-bends.txt`): the check moves the fit 0.0903 higher, from the
  ridge at a 1.40e4, b 1.44e-4 (logLik -707.265762, nl_limit) to a -320,
  b -6.33e-3 (logLik -707.175460, reach 8 of 17, agree), the other branch
  of the ridge, farther from the linear limit b = 0, not nearer. The
  refit reads level undetermined, reasons starts_moved and flat
  (eigenvalue ratio 8.58e-7), one warning (frmtmb_cert_undetermined, the
  flat text) and a frmtmb_cert_moved message; a and b SEs NaN either
  way. The test's `expect_false(is.null(nl_limit_message(...)))` fails:
  the verdict that explains the fit changes from the limit to the flat
  test; the level does not.
The other 16 returned fits with nl_limit in these files (15 and 1) never
reach the route (no route row: the check is not called on them, as in
the test whose control sets `starts = 0`); the skip does not touch them.

## nl_limit off the no-maximum list (main's decision, user approved, 2026-12-15 evening)

Edits:
- R/cert-starts.R: `cert_starts_nomax_reasons` without "nl_limit"; its
  roxygen (@noRd) says why nl_limit is not a no-maximum verdict.
- R/fit.R: frmtmb_control()'s `starts` text no longer lists the ridge
  among the verdicts that run no check, and says why the check runs there
  (man/frmtmb_control.Rd by roxygen, `dev/rel090-nlfix.sh`).
- NEWS.md: the skip bullet drops "or ridge to a limit"; one new bullet
  (the start check also runs on a fit on a ridge toward a nonlinear
  term's linear limit, and can find a higher maximum inside).
- dev/design-certification.md: section 8, "Decisions in round R2", item 3.
- tests/testthat/test-fit-restart.R:
  - "a ridge to a linear limit is said once, by the limit warning" is
    split. Its 20-draw loop, at the default start check (the `starts = 0`
    pin removed), becomes "the start check leaves a ridge to a linear
    limit for the maximum": on each draw code 0, logLik -353.624261 to
    1e-4, refit kept, reasons {starts_moved, starts_disagree}, level
    short, exactly one warning (frmtmb_cert_short, the starts_disagree
    text), both SEs finite. Its forced part (the ridge stop held by an
    optimizer that stays) becomes "a fit held on a ridge to a linear
    limit says so once"; the first fit that gives the stop keeps
    `starts = 0` (its subject is the stop's verdicts), and the
    nl_limit pars assertion moved there from the loop.
  - "a ridge that bends is read after a step across it": option (i),
    pinned `starts = 0` with a why comment. It is the only test of
    nl_limit_message() on the bent shape a (exp(b x) - 1) (the others
    are the Michaelis-Menten ridge), so its subject is the first fit's
    reading of the ridge.
- Verification: `dev/rel090-nlfix.sh` (roxygen, core in a scratch library
  ahead of rellib-r32, the three files gated), queued after the port;
  core reinstalled into rellib-r32 during the newbase phase (it reads
  rellib-r31), before ob, sessions and R CMD check. The plain and gated
  tiers and the [JOIN] ran on the build before the change and are not
  rerun: (b) and (c) found no other fit that carries nl_limit at the
  route. The gated tier had run test-fit-restart.R (16:51),
  test-cert-starts.R (16:33) and test-nl-start.R (19:09) before the
  test edits.
- `dev/rel090-nlfix.sh` (after the port): roxygen moved man/frmtmb_control.Rd
  only. Core in `dev/rel090-out/nlfix-lib` ahead of rellib-r32, every
  gate on: test-fit-restart.R pass 491, fail 0, err 0, warn 0 (395 on the
  build before: the old test's 69 expectations out, the loop's 160 and the
  held fit's 5 in); test-nl-start.R 59, 0, 0, 0; test-cert-starts.R 218,
  0, 0, 0.

## The ported brms suite (step 13)

`dev/rel090-ledger.sh` rerun 19:35 with REC_JOBS=1 (one R slot), on the
build before the nl_limit change: bin 1 records 14, ledger exit 0, gen
exit 0, guards 70 of 70; generated test files unchanged (md5). bin2-all
stopped at once: `dev/brmsport-bin2-log/` (its log folder, not in the
tree) was missing, as at 0.89.0. Created; bin 2 rerun after the core
reinstall (queued).

## Step 4b, gated tier (every gate on, one file per process, 15:10 to 21:53)

587 of 587 files: pass 51016, fail 0, err 0, warn 1, skip 0
(`dev/ciharden-log/r090-ref.sum`); every lib: line names rellib-r32. The
warning is test-gev-tmp-xi.R:106, Stan's low-BFMI (known). 0.89.0's: 586
files, 48375 pass, 1 warn. The build is the one before the nl_limit
change (the three files it touches were rerun after it, above).

Key counts against the lanes' (split by lane above):
- test-ordinal-disc-thres.R 784 (runoff 784), test-ordbeta.R 517 (517),
  test-weights-unbounded.R 213 (olre 213): equal.
- test-se-limit.R 910 = runoff's 736 + certlow's +174 (base 394).
- test-cert-flat.R 1564 = runoff's 1434 + certlow's +130.
- test-cert.R 1218 = olre's 1189 + certlow +14, runoff +3, startchk +12.
- Core reinstalled into rellib-r32 at 21:53:48 (`install-nlfix.txt`, DONE),
  during newbase (rellib-r31); the installed `cert_starts_nomax_reasons`
  reads separation, frechet_nu_edge, ordbeta_no_max, prior_unbounded_local,
  nl_pole_wall. The ported suite reruns whole on it (`ledger-run2.txt`).

## Step 5, the changed test files on rellib-r31 (newbase, 21:53 to 22:03)

The 39 test files the round adds or changes (as in the tree after the
nl_limit edits), every gate on, on 0.89.1: every lib: line names
rellib-r31. 16 files fail there, as the round's new tests should:
test-ordinal-disc-thres.R 346 fail, test-se-limit.R 222, test-fit-restart.R
135 (40 warn), test-cert-flat.R 122 (3 err), test-ordbeta.R 115,
test-cert-starts.R 99 (13 err), frmtmb.spatial test-sar.R 40,
test-se-reparam.R 30 (15 warn), test-cert.R 26 (2 err), test-boot.R 20,
test-nl.R 12, test-conditions.R 4, test-weights-unbounded.R 3,
frmtmb.ode test-ode-nlf.R 2, test-se-check.R 1 (1 err),
test-quad-anchor.R 1 err. The other 23 pass on 0.89.1 too: changes that
keep a test's meaning under the start check (`starts = 0` pins, comments,
names), and tests of behavior 0.89.1 already has.
- `dev/rel090-ledger.sh` again, whole, on the reinstalled core (21:54 to
  22:07, `ledger-run2.txt`, REC_JOBS=1): bin 1 records, ledger, gen exit 0,
  guards 70 of 70; bin2-all exit 0. Bins 1 and 2 pass 732 of 1084 (67.5%);
  bin 1 alone 414 of 521; 732 of 825 without the decided non-counterparts
  (88.7%); frmtmb.sample 156 of 180. The same as 0.89.0. Ledger rows
  against HEAD's: 0 changed in either ledger (bin 1 521 rows, bin 2 526).
  Generated test files changed: 0 (md5). Tracked changes: the 14
  `dev/brmsport-log/run-*.txt` headers (library rellib-r32, frmtmb 0.90.0).

## Step 7, OpenBLAS (22:03 to 23:34, on the reinstalled core)

`dev/rel090-ob.sh`, the 41 files of `ob.jobs` (the changed test files and
the numerics files), copies of R with OpenBLAS 0.3.26 and 0.3.32 and
their LAPACK under `dev/ciharden-out/`, CORETYPE unset and Haswell: each
of the four arms 41 of 41 files, pass 10088, fail 0, err 0, warn 0; every
blas: line names the copy, every lib: line rellib-r32. `dev/ciharden-out/`
deleted by the script afterwards (checked: absent).

## Step 6a, sessions plain (rel0.90.0, 23:34 to 03:50, reinstalled core)

27 of 27 SESSION lines; fail 0 and err 0 in every one; warn 1 in each of
frmtmb.sample's three orders (test-gev-tmp-xi.R, Stan's low-BFMI, known).
243 lib: lines, all rellib-r32; 27 upstream: lines, brms 2.24.0 and mice
3.20.0. LEAK lines 70, none without a tag (46 package load, 24 extension
session state; none name package:emmeans), the same as 0.89.0's 70.
Core: 370 of 383 files, pass 36730, 36904, 37014 (forward, reverse,
preload). The orders differ in test-compat.R (898, 1072, 1188: its
registry test reads the compat features of the extensions loaded in the
session, by design), and by 1 to 5 in test-conditions.R,
test-cox-home.R, test-families-extreme.R and test-importance.R; no
failure. Extensions equal across orders (`sessions-rel0.90.0-sum.txt`).

## Step 8, R CMD check --as-cran (`dev/rel090-check.sh`, run early in the free slot beside the sessions, after the nl_limit edit)

- frmtmb 0.90.0: built 01:35 to 02:13 (with vignettes), checked 02:13 to
  05:00. Status: 2 NOTEs: examples over 5 s (`ps`, 13.11 user, 13.19
  elapsed; startchk's check read 10.48 s on a quiet machine), and V8 (the
  machine: math rendering skipped). Tests 124 min, vignettes 37 min, both
  OK. The times are under load (two session processes beside it).
- frmtmb.spatial 0.6.0: built and checked 05:00 to 05:01. Status: 1 NOTE
  (V8). Tests 39 s, OK.
- frmtmb.survival 0.6.1: built and checked 05:01 to 05:03. Status: 1 NOTE
  (V8). Tests 30 s, OK.
- No WARNING, no ERROR. Logs copied to `dev/rel090-log/check-early/`
  (the chain's check phase would remove `dev/rel090-check/`).

## Step 9 and 10, docs and installed code (`dev/rel090-docs-check.sh`, 05:07 to 05:58, in the free slot)

Roxygen over all nine packages again: 0 files moved. Installed code
against the tree (rellib-r32): 0 functions differ, 0 absent, in all nine
(frmtmb 3076 compared). check_pkgdown(): OK for all nine. Sites:
build-docs exit 0, 9 of 9 built, 2996 s (frmtmb 2577 s; under load).

## Step 12a, compat frames (`dev/rel090-survey.sh frames`)

rellib-r31 against rellib-r32: 12324 pairs each (7770 core), 0 pairs only
in one, 0 status moves, 0 note-only changes.

## The chain after the sessions (06:45)

The gated sessions run at one file per session, so each core order takes
about 11 h (test-fuzz.R alone took 14503 s in the gated suite; the whole
gated suite sums to 10.8 h of file time). Core forward and reverse started
03:36. Check and docs already ran in the free slot, so the chain must not
run them again: `dev/rel090-check.sh` and `dev/rel090-docs-check.sh` now
exit at once while `check-early.txt` and `docs-check-early.txt` exist
(set `REL090_FORCE=1` to run them). `docs-check-early.txt` is a copy of
the 05:58 `docs-check.txt`, which the chain's docs phase overwrites. The
chain then goes on to its survey phase (frames again, then the pairs at 2
R processes) without a stop.

## Step 6, gated sessions (rel0.90.0g, 03:36 to 16:18)

27 of 27; fail 0, err 0 everywhere; warn 1 in each frmtmb.sample order
(the BFMI warning). Core pass forward 40074, reverse 40248, preload 40358;
preload skips 2 (test-cox-home.R, test-families-extreme.R: messages for
an extension that is not loaded). lib: lines 243, all rellib-r32;
upstream: 27, all brms 2.24.0 and mice 3.20.0. LEAK lines 227, 0 without
a tag (200 package loads, 148 of them a Stan model; 27 extension session
state), 0 naming package:emmeans. Summary
`dev/rel090-log/sessions-rel0.90.0g-sum.txt`. The chain's check and docs
phases printed "ran early" and the survey phase started 16:18:37.

## Step 12b, survey pairs: a harness defect, fixed, rerun

The chain's survey phase (16:18 to 17:52): 172 pairs, 0 verdicts changed,
headline 89.3, Wald [84.8, 93.9], l1 metrics moved on 0 pairs. But the
translator audit read 13 BLIND blocks in 12 pairs (p056 p060 p069 p070
p087 p102 p106 p111 p114 p115 p116 p122), all `z_1[row 2]` at "fixed
points, scale 0.3", each with diag(L_1)[2] about 0.002 to 0.005 (a
correlation near 1). Every release audit since 0.81.0 read 0 BLIND.

Cause: the L1 harness reads the identity at points that are not a
maximum. It gives frm() an optimizer that returns fixed points
(`eq_jitter_optimizer()`) or the optimum stepped by 0.05
(`eq_step_optimizer()`), with `restarts = 0`. startchk's start check
then runs on those T3 fits and replaces the point with a maximum, where
the second row of z has almost no weight. The audit with `starts = 0`
added (`dev/rel090-out/translator-audit-s0.R`, the 12 pairs, rellib-r32):
40 blocks, 0 BLIND, 0 seen by less than 100 x tol.

Fix (dev/ only; no lane design or decision involved): `starts = 0` in
the four refit controls of `dev/equiv-flow.R` and
`dev/translator-audit.R`, and `eq_step_optimizer()`'s comment in
`dev/equiv-lib.R` says why. The first run's outputs are kept as
`survey-startsbug.txt`, `audit-startsbug.txt`,
`equiv-delta-startsbug.txt`. Survey (RECORD=1), delta and audit rerun.

Rerun (17:54 to 18:21, `survey2-run.txt`): 172 pairs, 0 verdicts changed
against the 0.89.1 record, l1_const, l1_grad, l2_metric and l4_z moved on
0 pairs; headline 89.3, Wald [84.8, 93.9] (0.89.0: the same); no defect
93.0 [89.2, 96.8]. Per-pair seconds 1139, median 4.6 (the first run:
4935, median 7.6; the start check's refits were most of it). Audit: 132
of 132 pairs, 130 blocks, 2 untestable, 0 BLIND, 0 seen by less than 100
x tol; 132 lib: lines rellib-r32 0.90.0. The record (results.tsv,
summary.md, the findings block) now names 0.90.0 and rel090-equiv-out.
Record, handoff and the draft commit message updated.
