# Lane hmmst (round R1, release 0.89.0): hmm_starts() muffles its refits' conditions

Base bb39de74 (frmtmb 0.88.0, frmtmb.latent 0.8.0). Build: frmtmb.latent from
this worktree in `C:/Users/adf44/source/r/wt-hmmst-lib`, core from
`C:/Users/adf44/source/r/rellib-r29` (core is not changed by this lane).

Status: DONE (2026-12-09). R CMD check --as-cran of frmtmb.latent: Status: 1 NOTE (HTML manual: V8 unavailable; dev/hmmst-check.log).

## The item

Backlog (d089, `frmtmb-wt-dcert/dev/test-backlog.md`, "### From lane dcert"),
MEDIUM: "frmtmb.latent's `hmm_starts()` muffles its refits' conditions and
calls a refit "converged" that `frm()` warns on (shown at
`frmtmb_control(grad_tol = 1e-9)` only)."

Verdict: FIXED.

The code is `extensions/frmtmb.latent/R/hmm-starts.R` (the environment file
names `R/hmm.R`; `hmm_starts()` lives in `hmm-starts.R`, its pointer from
`?hmm` is in `hmm.R`).

## What changed

This section describes the code after punch round 1 (see "## Punch list" for
what changed there and why).

1. Each refit runs under `hmm_starts_capture()`: a calling handler holds every
   warning and message the refit's `frm()` call raises and muffles it there,
   in place of `suppressWarnings(suppressMessages())`. It holds a condition
   only when the muffle restart exists (punch F3). An error still ends the
   refit and is returned as the value.
2. After the last refit, `hmm_starts_reraise()` raises the held conditions
   again, ONE condition per distinct class vector, with the refit's classes
   (a base R condition gains `frmtmb_warning` / `frmtmb_message` as its FIRST
   class, as every condition the package raises through `frm_warning()` /
   `frm_message()` does; `package = "frmtmb"` keeps `frmtmb_latent_warning`
   off the front). The text names the refits ("hmm_starts(): refits 5 and 6
   of 6 raised this warning. ...") and quotes the first refit's own text.
   Fields: `refits` (integer indexes), `conditions` (each refit's own
   condition), `call` (the `hmm_starts()` call). When the refit returned as
   `$best` is among them, the text says so ("Refit k is the fit returned as
   `$best`", and for a warning ", because no fit without a warning reached
   its optimum"). The conditions of a refit that errored are not raised again
   (punch F4).
3. The rule for `$best` (punch F1, made a pure helper in punch round 2):
   `hmm_starts_pick()` chooses after the last refit, from the whole table.
   The top is the highest logLik among the original and the refits that pass
   the gradient test (`max|grad| / |logLik| <= grad_tol`); the candidates are
   those within `mode_tol` of the top. `$best` is the original when it is a
   candidate; otherwise the highest candidate refit without a warning;
   otherwise the highest warned candidate. Ties go to the earlier refit. Only
   the highest passing refit of each kind (warned, not warned) is kept
   through the loop, since only those can be chosen. A refit that passes the
   gradient test but on which `frm()` raised a warning has status "warned":
   in both spreads and in the modes. The gradient test takes precedence
   ("not converged" when it fails). Messages (a boundary, for example) do not
   make a refit warned: in the design a message-type edge is "certified,
   edge".
4. The result gains: `$table$conditions` (most specific class of each
   condition per refit, `NA` for the original, `""` when none), `$conditions`
   (list per refit of the condition objects, including the error that ended an
   errored refit), `$best_start` (the `start` of `$best` in `$table`, 0 for the
   original) and `n_warned`. `print()` adds a "warned" line when any refit
   warned, and a "`$best` is refit k, which frm() warned on" line when that is
   the returned fit.
5. Errors are not raised again (they are counted as before, now with the
   error object in `$conditions` and its class in the table). The original
   fit's conditions are not repeated (its own `frm()` call raised them).

## Decision: one condition per class, not one per refit or one summary

Measured, `dev/hmmst-measure.R` on the lane build, log `dev/hmmst-measure.log`
(Part 1). Per call: the conditions the refits raised (= what one condition per
refit would raise) against what one per class raised:

<!-- gen:measure1 -->
```
frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29/frmtmb 
frmtmb.latent 0.8.0 C:/Users/adf44/source/r/wt-hmmst-lib/frmtmb.latent 
CASE d4 default                   n= 6 original=[] per_refit=[0,0,0,0,0,0] one_per_refit=0 one_per_class=0 classes=[] raised=[] status=[6/NA/NA/NA] secs=3.5
CASE d4 grad_tol 1e-9             n= 6 original=[frmtmb_conv_gradient] per_refit=[0,0,0,0,1,1] one_per_refit=2 one_per_class=1 classes=[frmtmb_conv_gradient] raised=[frmtmb_conv_gradient] status=[4/2/NA/NA] secs=4.9
CASE d4 grad_tol 1e-9 n=16        n=16 original=[frmtmb_conv_gradient] per_refit=[0,0,0,0,1,1,1,1,1,1,0,0,1,1,1,0] one_per_refit=9 one_per_class=1 classes=[frmtmb_conv_gradient] raised=[frmtmb_conv_gradient] status=[7/9/NA/NA] secs=11.5
CASE small iter.max 2             n= 4 original=[frmtmb_conv_code,frmtmb_conv_gradient] per_refit=[2,2,2,2] one_per_refit=8 one_per_class=2 classes=[frmtmb_conv_code,frmtmb_conv_gradient] raised=[frmtmb_conv_code,frmtmb_conv_gradient] status=[NA/NA/4/NA] secs=0.1
CASE small jitter 1e4             n= 4 original=[] per_refit=[2,2,2,2] one_per_refit=8 one_per_class=2 classes=[simpleWarning,frmtmb_fit_error,frmtmb_limit_fit,frmtmb_warning] raised=[frmtmb_limit_fit,frmtmb_warning] status=[NA/1/NA/3] secs=0.1
CASE small 2 NA rows              n= 4 original=[] per_refit=[0,0,0,0] one_per_refit=0 one_per_class=0 classes=[] raised=[] status=[4/NA/NA/NA] secs=0.1
CASE small unimodal 1             n= 8 original=[] per_refit=[0,0,0,0,0,0,0,0] one_per_refit=0 one_per_class=0 classes=[] raised=[] status=[8/NA/NA/NA] secs=0.2
CASE small unimodal 2             n= 8 original=[] per_refit=[0,0,0,0,0,0,0,0] one_per_refit=0 one_per_class=0 classes=[] raised=[] status=[8/NA/NA/NA] secs=0.3
CASE small unimodal 3             n= 8 original=[] per_refit=[0,0,0,0,0,0,0,0] one_per_refit=0 one_per_class=0 classes=[] raised=[] status=[8/NA/NA/NA] secs=0.3
CASE small unimodal 4             n= 8 original=[] per_refit=[0,0,0,0,0,0,0,0] one_per_refit=0 one_per_class=0 classes=[] raised=[] status=[8/NA/NA/NA] secs=0.3
CASE small unimodal 5             n= 8 original=[] per_refit=[0,0,0,0,0,0,0,0] one_per_refit=0 one_per_class=0 classes=[] raised=[] status=[8/NA/NA/NA] secs=0.2
CASE small unimodal 6             n= 8 original=[] per_refit=[0,0,0,0,0,0,0,0] one_per_refit=0 one_per_class=0 classes=[] raised=[] status=[8/NA/NA/NA] secs=0.3
```
<!-- /gen:measure1 -->

Reasons:
- One per refit: the refits are one model from nearby starts and raise the same
  class: on D4 at `grad_tol = 1e-9` with n = 16, 9 refits raise
  `frmtmb_conv_gradient`; at `iter.max = 2`, 4 refits raise 2 classes each, 8
  conditions. Past ten warnings R prints only "There were N warnings". One per
  class raised at most 3 conditions per call in every case measured.
- One summary condition carrying every refit's classes: one object would answer
  to `frmtmb_conv_code` and `frmtmb_conv_gradient` at once, which belong to
  different conditions, and it would mix warning and message types. The design's
  certificate raises "one condition of its own class" per level; a union class
  breaks that.
- One per class keeps each condition's class vector exactly as the refit gave it
  (a handler on `frmtmb_conv_gradient` sees it as on a single fit), bounds the
  count by the number of distinct classes, and loses nothing: every refit's own
  condition is in the `conditions` field and in `$conditions`.

## Acceptance

### dcert-repro-hmm.R, arm "tight"

Copied from `C:/Users/adf44/source/r/frmtmb-wt-dcert/dev/dcert-repro-hmm.R` to
`dev/hmmst-repro-hmm.R`; changes: `HMMST_LIB` goes ahead of rellib-r29 when set
(the after arm), and the call's conditions are printed with their classes and
`refits`, and the table's `conditions` column when present.

<!-- gen:repro -->
Before (rellib-r29), `dev/hmmst-repro-before.log`, arm "tight":

```
frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29/frmtmb 
frmtmb.latent 0.8.0 C:/Users/adf44/source/r/rellib-r29/frmtmb.latent 
-- tight 
original fit: w=[frmtmb_conv_gradient] m=[]  logLik -1096.095756 
hmm_starts() call: w=[] m=[] 
  start    logLik     grad_rel    status
1     0 -1096.096 5.628197e-07  original
2     1 -1087.996 2.655624e-07 converged
3     2 -1087.996 3.903044e-07 converged
4     3 -1096.096 1.762245e-07 converged
5     4 -1096.096 1.746460e-07 converged
6     5 -1087.996 1.233947e-06 converged
7     6 -1096.096 5.832579e-07 converged
a refit won: TRUE  best logLik -1087.996465  best_start absent 
the winning call evaluated again: w=[] m=[]  logLik -1087.996465 
  refit 1 alone: logLik -1087.996465 (table -1087.996465) w=[] m=[]
  refit 2 alone: logLik -1087.996465 (table -1087.996465) w=[] m=[]
  refit 3 alone: logLik -1096.095756 (table -1096.095756) w=[] m=[]
  refit 4 alone: logLik -1096.095756 (table -1096.095756) w=[] m=[]
  refit 5 alone: logLik -1087.996465 (table -1087.996465) w=[frmtmb_conv_gradient] m=[]
  refit 6 alone: logLik -1096.095756 (table -1096.095756) w=[frmtmb_conv_gradient] m=[]
done
```

After (lane build), `dev/hmmst-repro-after.log`, both arms:

```
frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29/frmtmb 
frmtmb.latent 0.8.0 C:/Users/adf44/source/r/wt-hmmst-lib/frmtmb.latent 

== R3 hmm_starts() and the winning refit's conditions

-- h3 
original fit: w=[] m=[]  logLik -1096.091263 
hmm_starts() call: w=[] m=[] 
  start    logLik     grad_rel    status conditions
1     0 -1096.091 1.257388e-08  original       <NA>
2     1 -1096.091 5.624644e-07 converged           
3     2 -1087.955 1.702839e-07 converged           
4     3 -1087.955 6.004763e-07 converged           
5     4 -1096.091 5.306714e-07 converged           
6     5 -1087.955 7.041943e-07 converged           
7     6 -1087.955 4.518927e-07 converged           
a refit won: TRUE  best logLik -1087.954694  best_start 2 
the winning call evaluated again: w=[] m=[]  logLik -1087.954694 
  refit 1 alone: logLik -1096.091263 (table -1096.091263) w=[] m=[]
  refit 2 alone: logLik -1087.954694 (table -1087.954694) w=[] m=[]
  refit 3 alone: logLik -1087.954694 (table -1087.954694) w=[] m=[]
  refit 4 alone: logLik -1096.091263 (table -1096.091263) w=[] m=[]
  refit 5 alone: logLik -1087.954694 (table -1087.954694) w=[] m=[]
  refit 6 alone: logLik -1087.954694 (table -1087.954694) w=[] m=[]

-- tight 
original fit: w=[frmtmb_conv_gradient] m=[]  logLik -1096.095756 
hmm_starts() call: w=[frmtmb_conv_gradient] m=[] 
   class: frmtmb_conv_gradient,frmtmb_warning,warning,condition  refits: 5,6 
  start    logLik     grad_rel    status           conditions
1     0 -1096.096 5.628197e-07  original                 <NA>
2     1 -1087.996 2.655624e-07 converged                     
3     2 -1087.996 3.903044e-07 converged                     
4     3 -1096.096 1.762245e-07 converged                     
5     4 -1096.096 1.746460e-07 converged                     
6     5 -1087.996 1.233947e-06    warned frmtmb_conv_gradient
7     6 -1096.096 5.832579e-07    warned frmtmb_conv_gradient
a refit won: TRUE  best logLik -1087.996465  best_start 2 
the winning call evaluated again: w=[] m=[]  logLik -1087.996465 
  refit 1 alone: logLik -1087.996465 (table -1087.996465) w=[] m=[]
  refit 2 alone: logLik -1087.996465 (table -1087.996465) w=[] m=[]
  refit 3 alone: logLik -1096.095756 (table -1096.095756) w=[] m=[]
  refit 4 alone: logLik -1096.095756 (table -1096.095756) w=[] m=[]
  refit 5 alone: logLik -1087.996465 (table -1087.996465) w=[frmtmb_conv_gradient] m=[]
  refit 6 alone: logLik -1096.095756 (table -1096.095756) w=[frmtmb_conv_gradient] m=[]
done
```
<!-- /gen:repro -->

### The test

`extensions/frmtmb.latent/tests/testthat/test-hmm-starts.R`, five new tests
(the second and fifth from punch round 1):
- "a refit's warning reaches the caller with its class": small chain,
  `frmtmb_control(grad_tol = 1e-12)`, 20 ulp draws (y * (1 + 2e-15 k)),
  `hmm_starts(n = 3, jitter = 1, seed = 11)`. Asserts one
  `frmtmb_conv_gradient` reaches the caller, with the class vector of the
  refit's own condition, naming exactly the refits whose `$conditions` hold
  that class; those rows are "warned" or "not converged". All warnings
  through `allow_warnings(require =)`. (Its "that refit never wins" half is
  gone: punch F1/F2.)
- "the best optimum is returned when only a warned refit reached it" (punch
  F2): probe D4, `frmtmb_control(grad_tol = 1e-9)`, 20 ulp draws,
  `hmm_starts(n = 2, jitter = 2, seed = 2)`. On every draw,
  `logLik($best) >= max(logLik of the original and the rows that pass the
  gradient test) - mode_tol`, and `$best` is the row `$best_start` names; on
  each draw where only warned refits reach the top, `$best` is a "warned" row
  and its re-raised warning says "Refit k is the fit returned as `$best`";
  and that case arises on at least one draw (`dev/hmmst-measure-f2.R`: 20 of
  20).
- "refits that raise nothing make the call raise nothing" (the control): the
  same small chain at the default control, 20 ulp draws,
  `expect_no_condition()`.
- "the refits' conditions are raised once per class": `hmm_starts_reraise()` on
  conditions built in the test (grouping, fields, the base R warning's exact
  class vector, the "returned as `$best`" text on a warning and on a
  message).
- "a refit's condition with no muffle restart is not held" (punch F3):
  `hmm_starts_capture()` on an expression that signals a warning and a message
  with `signalCondition()` and raises one of each normally.

The constructions were chosen by measurement (`dev/hmmst-measure.R` Part 2, 20
ulp draws each):

<!-- gen:measure2 -->
```
== Part 2: candidate test constructions, 20 ulp draws of y

-- default (2.3 s for 20 draws) 
tab
orig=[] raised=[] named=[] held=[] status=[converged,converged,converged] best_orig=TRUE named==held:TRUE 
                                                                                                       20 

-- gt1e12 (2.7 s for 20 draws) 
tab
orig=[frmtmb_conv_gradient] raised=[frmtmb_conv_gradient] named=[1,2,3] held=[1,2,3] status=[warned,warned,warned] best_orig=TRUE named==held:TRUE 
                                                                                                                                                20 

-- gt1e14 (3.0 s for 20 draws) 
tab
orig=[frmtmb_conv_gradient] raised=[frmtmb_conv_gradient] named=[1,2,3] held=[1,2,3] status=[warned,warned,warned] best_orig=TRUE named==held:TRUE 
                                                                                                                                                20 

-- iter2 (2.3 s for 20 draws) 
tab
orig=[frmtmb_conv_code,frmtmb_conv_gradient] raised=[frmtmb_conv_code,frmtmb_conv_gradient] named=[1,2,3] held=[1,2,3] status=[warned,warned,warned] best_orig=TRUE named==held:TRUE 
                                                                                                                                                                                  20 
done
```
<!-- /gen:measure2 -->

Seen to fail on rellib-r29 (`dev/hmmst-t-starts-before.log`):

<!-- gen:before -->
```
lib: frmtmb.latent 0.8.0 C:/Users/adf44/source/r/rellib-r29; frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29
RESULT test-hmm-starts.R pass=135 fail=84 err=4 skip=0 warn=0
DETAIL lines per test:
      1 DETAIL ERROR [$best is chosen from the whole table by one rule]
      1 DETAIL ERROR [a refit's condition with no muffle restart is not held]
      1 DETAIL ERROR [a refit's warning reaches the caller with its class]
      1 DETAIL ERROR [the refits' conditions are raised once per class]
      1 DETAIL FAIL [a refit that does not converge is counted and never wins]
      2 DETAIL FAIL [a refit's warning reaches the caller with its class]
     60 DETAIL FAIL [refits that raise nothing make the call raise nothing]
     21 DETAIL FAIL [the best optimum is returned when only a warned refit reached it]
DETAIL FAIL [a refit's warning reaches the caller with its class] Expected `any(grepl(r, seen, fixed = TRUE))` to be TRUE. | Differences: | `actual`:   FALSE | `expected`: TRUE  |  | expected a warning containing 'hmm_starts(): refit'
DETAIL FAIL [a refit's warning reaches the caller with its class] Expected `got` to have length 1. | Actual length: 0.
DETAIL ERROR [a refit's warning reaches the caller with its class] <subscriptOutOfBoundsError/error/condition> | Error in `got[[1L]]`: subscript out of bounds
```
<!-- /gen:before -->

The pin's failure on rellib-r29 is behavioral: no warning naming a refit, and
the `frmtmb_conv_gradient` handler saw 0 conditions (`got` length 0). The
grouping and capture unit tests fail there on the missing internals (the weak
form). The F2 pin holds its invariant on rellib-r29 (0.88.0 chose by
likelihood) and fails there only on the missing fields; its behavioral
failure is on this lane's FIRST build, see "## Punch list", F2.

Test helper: `extensions/frmtmb.latent/tests/testthat/helper-warnings.R` is new,
a copy of frmtmb.spatial's (`allow_warnings()`, `allow_boundary()`); latent had
none.

Existing tests changed: "a refit that does not converge is counted and never
wins" adds `n_warned` to its count identity, and it and "hmm_starts() escapes
it and reports the two optima" count "warned" rows in the converged spread
(punch F1); "a refit that errors is counted and
is in neither spread" wraps its call in `allow_boundary()`, because a refit from
`jitter = 1e4` ends with `tr12` at the end of its range and its
`frmtmb_boundary_fit` message now reaches the caller (it printed in the test
output before the wrap).

Cost: the seconds for 20 draws of each construction (fit plus
`hmm_starts(n = 3)`) are on the "-- gt1e12" (pin) and "-- default" (control)
lines of the Part 2 block above, all under 10 s; both tests also carry
`skip_on_cran()`, as every fitting test in the file does.

## Test runs

<!-- gen:tests -->
test-hmm-starts.R alone, build 3, `dev/hmmst-t-starts-after.log`:

```
lib: frmtmb.latent 0.8.0 C:/Users/adf44/source/r/wt-hmmst-lib; frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29
RESULT test-hmm-starts.R pass=488 fail=0 err=0 skip=0 warn=0
```

Build 1: one file per process, `dev/release/run-par.sh` with 2 jobs, NOT_CRAN=true
(job list built from the test directory at run time), `dev/hmmst-par/`:

```
== frmtmb.latent 14 files ==
RESULT test-bracket-access.R pass=1 fail=0 err=0 skip=0 warn=0
RESULT test-conditions-census.R pass=11 fail=0 err=0 skip=0 warn=0
RESULT test-conditions.R pass=6 fail=0 err=0 skip=0 warn=0
RESULT test-hmm-aterms.R pass=2 fail=0 err=0 skip=0 warn=0
RESULT test-hmm-starts.R pass=391 fail=0 err=0 skip=0 warn=0
RESULT test-hmm-stationary.R pass=12 fail=0 err=0 skip=0 warn=0
RESULT test-hmm.R pass=120 fail=0 err=0 skip=0 warn=0
RESULT test-lca.R pass=105 fail=0 err=0 skip=0 warn=0
RESULT test-message-uniqueness.R pass=4 fail=0 err=0 skip=0 warn=0
RESULT test-mixture-mvn-weight-se.R pass=4 fail=0 err=0 skip=0 warn=0
RESULT test-mixture-mvn.R pass=311 fail=0 err=0 skip=0 warn=0
RESULT test-prior-dpar.R pass=13 fail=0 err=0 skip=0 warn=0
RESULT test-scale.R pass=0 fail=0 err=0 skip=2 warn=0
RESULT test-structure-latent.R pass=20 fail=0 err=0 skip=0 warn=0
== frmtmb.latent END ==
HMMST-LATENT ran 14 of 14
     14 lib: frmtmb.latent 0.8.0 C:/Users/adf44/source/r/wt-hmmst-lib; frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29
DETAIL SKIP [the hmm scale row fits and reports its cost] Reason: set FRMTMB_SCALE_TESTS=true to run the scale tier
DETAIL SKIP [the lca scale row fits and reports its cost] Reason: set FRMTMB_SCALE_TESTS=true to run the scale tier
```

One session, `dev/release/run-session.R frmtmb.latent forward`,
`dev/hmmst-session-forward.log` (no LEAK line):

```
lib: frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29
lib: frmtmb.coupling 0.6.2 C:/Users/adf44/source/r/rellib-r29
lib: frmtmb.eam 0.16.0 C:/Users/adf44/source/r/rellib-r29
lib: frmtmb.latent 0.8.0 C:/Users/adf44/source/r/wt-hmmst-lib
lib: frmtmb.learn 0.8.0 C:/Users/adf44/source/r/rellib-r29
lib: frmtmb.ode 0.7.5 C:/Users/adf44/source/r/rellib-r29
lib: frmtmb.sample 0.32.0 C:/Users/adf44/source/r/rellib-r29
lib: frmtmb.survival 0.5.0 C:/Users/adf44/source/r/rellib-r29
lib: frmtmb.spatial 0.5.2 C:/Users/adf44/source/r/rellib-r29
RESULT test-bracket-access.R pass=1 fail=0 err=0 skip=0 warn=0
RESULT test-conditions-census.R pass=11 fail=0 err=0 skip=0 warn=0
RESULT test-conditions.R pass=6 fail=0 err=0 skip=0 warn=0
RESULT test-hmm-aterms.R pass=2 fail=0 err=0 skip=0 warn=0
RESULT test-hmm-starts.R pass=488 fail=0 err=0 skip=0 warn=0
RESULT test-hmm-stationary.R pass=12 fail=0 err=0 skip=0 warn=0
RESULT test-hmm.R pass=120 fail=0 err=0 skip=0 warn=0
RESULT test-lca.R pass=105 fail=0 err=0 skip=0 warn=0
RESULT test-message-uniqueness.R pass=4 fail=0 err=0 skip=0 warn=0
RESULT test-mixture-mvn-weight-se.R pass=4 fail=0 err=0 skip=0 warn=0
RESULT test-mixture-mvn.R pass=311 fail=0 err=0 skip=0 warn=0
RESULT test-prior-dpar.R pass=13 fail=0 err=0 skip=0 warn=0
RESULT test-scale.R pass=0 fail=0 err=0 skip=2 warn=0
RESULT test-structure-latent.R pass=20 fail=0 err=0 skip=0 warn=0
SESSION frmtmb.latent forward files=14/14 pass=1097 fail=0 err=0 skip=2 warn=0
```

test-hmm-starts.R under OpenBLAS with LAPACK (`dev/ciharden-openblas.sh`,
OPENBLAS_NUM_THREADS=4), `dev/hmmst-t-starts-ob26.log` and `-ob32.log`:

```
OpenBLAS 0.3.26 lapack:
lib: frmtmb.latent 0.8.0 C:/Users/adf44/source/r/wt-hmmst-lib; frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29
RESULT test-hmm-starts.R pass=488 fail=0 err=0 skip=0 warn=0
OpenBLAS 0.3.32 lapack:
lib: frmtmb.latent 0.8.0 C:/Users/adf44/source/r/wt-hmmst-lib; frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29
RESULT test-hmm-starts.R pass=488 fail=0 err=0 skip=0 warn=0
```
<!-- /gen:tests -->

## For the consolidation

- Documentation claim 6 of the design ("`?hmm_starts`: ... its "converged" is the
  certificate's"). The sentences to change, in `R/hmm-starts.R`, section "What
  the numbers mean":
  - item "converged": "A refit counts as converged when it returns without
    error, its own [frmtmb::frm()] call raises no warning, and its largest
    absolute gradient ... is at most `grad_tol`." The clause "its own
    [frmtmb::frm()] call raises no warning" becomes "its certificate is
    "certified"";
  - item "warned": "A refit that passes the gradient test but on which
    [frmtmb::frm()] raised a warning" becomes "... whose certificate is not
    "certified"";
  - item "`$best`": "Otherwise it is the candidate refit of highest
    log-likelihood among those without a warning, and when every candidate
    refit is warned, the warned candidate of highest log-likelihood" becomes
    "... among those certified ..."; "The original is a candidate whatever it
    raised, because its own call raised that and `hmm_starts()` does not see
    it" becomes a rule that reads the original's `fit$cert$level` too (and
    `hmm_starts_pick()` then takes the original's warned flag, which is
    FALSE now).
  In code, `warned <- any(vapply(run$conditions, inherits, NA, "warning"))` in
  `hmm_starts()` becomes a read of the refit's `fit$cert$level`, and the
  re-raised text ", because no fit without a warning reached its optimum"
  becomes "... no certified fit ...". Under "any warning", a warning-type EDGE
  condition (`frmtmb_separation`, the Frechet / GEV edges,
  `frmtmb_latres_dispersion`), which the design calls "certified, edge", makes
  a refit "warned"; with the certificate it should not.
- The original's verdict (`original_converged`) is still the gradient test only,
  and the original is never displaced inside `mode_tol` because its own
  warnings are not visible. With `fit$cert` both can read the original's level,
  so the incumbent is held to the same test as the refits (review F1's second
  fix).
- Brief item 3, kept as is: `?hmm` (`R/hmm.R`, section "Label switching and local
  optima", about line 231): "and `diagnose()` printing "No convergence problems
  detected". That last clause is true of this fit by a factor of 1.43: ..." It
  describes 0.88.0's `diagnose()`, which lane cert changes.
- Class names: this lane adds no class. It raises again whatever classes the
  refits raised, read at run time, so lane cert's renames reach it with no edit.
  The tests name `frmtmb_conv_gradient` (the class pin, the F2 pin, and the
  grouping unit test) and `frmtmb_boundary_fit` (the unit test,
  `allow_boundary()` in helper-warnings.R): rename them with the table.

## Not done, and why

- Errors of refits are not raised again: raising one would end the call that
  exists to survive bad starts. They are counted and kept in `$conditions`.
- `hmm_starts_scale()` calls `confint()` / `vcov_estimated()` on the ORIGINAL
  fit under `suppressWarnings()`. Not checked whether that can consume a
  deferred SE warning of the original (`se_check_at_fit()` defers above 10
  outer parameters); out of this item's scope (the original, not a refit).
- The F3 unit test was not run against build 1 (that build is overwritten in
  the lane library); the reviewer's P5 on build 1 is the record of the
  failure it pins (`dev/hmmst-rev-probe-lane.log`, "held: [signalled, no
  restart] [raised by warning()]"), and the same P5 on build 2 holds only
  "[raised by warning()]" (below).

## Punch list

Review: `dev/reviews/2026-12-09-hmmst.md` (verdict NOT MERGEABLE, MERGEABLE
AFTER PUNCH LIST once F1 and F2 are fixed). "Build 1" is the build the review
read; "build 2" is the build after this punch list, now in
`C:/Users/adf44/source/r/wt-hmmst-lib`.

### F1 (HIGH): the `$best` rule returned the local optimum. FIXED.

Rule now (`hmm_starts()`, the selection after each refit): likelihood first,
among the original and the refits that pass the gradient test. A refit
displaces the incumbent when it is higher by more than `mode_tol`, or when the
incumbent is a warned refit and this refit is within `mode_tol` of it and
raised no warning. The original is never displaced inside `mode_tol`. "Warned"
refits are in both spreads and in the modes. When the returned fit is a warned
refit, its re-raised warning says "Refit k is the fit returned as `$best`,
because no fit without a warning reached its optimum", and `print()` adds
"`$best` is refit k, which frm() warned on: no refit without a warning reached
its optimum". Updated: `?hmm_starts` (items "the spread", "converged",
"warned", new item "`$best`", `@return $best`), `print()` (spread and modes
labels say "converged or warned"), NEWS, commit message.

Reviewer's P1 and P2 (`dev/hmmst-rev-probe.R`, run unchanged with REV_LIB =
the lane library; the base and build-1 logs are the reviewer's):

<!-- gen:probe -->
```
rellib-r29 (dev/hmmst-rev-probe-base.log, the reviewer's):
frmtmb.latent 0.8.0 C:/Users/adf44/source/r/rellib-r29/frmtmb.latent 
  seeds: 12, better optimum (best_gain=8.099291): 11, LOST-BETTER-MODE: 0
build 1 (dev/hmmst-rev-probe-lane.log, the reviewer's):
frmtmb.latent 0.8.0 C:/Users/adf44/source/r/wt-hmmst-lib/frmtmb.latent 
  seeds: 12, better optimum (best_gain=8.099291): 3, LOST-BETTER-MODE: 8
build 2 (dev/hmmst-probe-rev-build2.log):
frmtmb.latent 0.8.0 C:/Users/adf44/source/r/wt-hmmst-lib/frmtmb.latent 
  seeds: 12, better optimum (best_gain=8.099291): 11, LOST-BETTER-MODE: 0

build 2, P1 per seed:
== P1 tight arm (frmtmb_control(grad_tol = 1e-9)), n = 3, jitter 2
original raised: [ frmtmb_conv_gradient ] logLik -1096.095756 
seed  1 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=1 
   ll0 -1096.095756  best -1087.996465  best_start 3  mode_tol 0.0011 
   logLik: -1096.095756 -1096.095756 -1087.996465 
   status: warned,warned,converged 
seed  2 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=1 
   ll0 -1096.095756  best -1087.996465  best_start 2  mode_tol 0.0011 
   logLik: -1096.095756 -1087.996465 -1096.095756 
   status: converged,warned,warned 
seed  3 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=2 
   ll0 -1096.095756  best -1087.996465  best_start 2  mode_tol 0.0011 
   logLik: -1096.095756 -1087.996465 -1087.996465 
   status: warned,converged,warned 
seed  4 raised=[frmtmb_conv_gradient] best_gain=0.000000 better_refits=0 
   ll0 -1096.095756  best -1096.095756  best_start 0  mode_tol 0.0011 
   logLik: -1096.095756 -1096.095756 -1096.095756 
   status: converged,warned,warned 
seed  5 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=1 
   ll0 -1096.095756  best -1087.996465  best_start 2  mode_tol 0.0011 
   logLik: -1096.095756 -1087.996465 -1096.095756 
   status: converged,warned,converged 
seed  6 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=1 
   ll0 -1096.095756  best -1087.996465  best_start 3  mode_tol 0.0011 
   logLik: -1096.095756 -1096.095756 -1087.996465 
   status: warned,converged,warned 
seed  7 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=1 
   ll0 -1096.095756  best -1087.996465  best_start 3  mode_tol 0.0011 
   logLik: -1096.095756 -1096.095756 -1087.996465 
   status: warned,warned,warned 
seed  8 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=2 
   ll0 -1096.095756  best -1087.996465  best_start 1  mode_tol 0.0011 
   logLik: -1087.996465 -1087.996465 -1096.095756 
   status: warned,warned,warned 
seed  9 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=1 
   ll0 -1096.095756  best -1087.996465  best_start 2  mode_tol 0.0011 
   logLik: -1096.095756 -1087.996465 -1096.095756 
   status: converged,converged,warned 
seed 10 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=1 
   ll0 -1096.095756  best -1087.996465  best_start 3  mode_tol 0.0011 
   logLik: -1096.095756 -1096.095756 -1087.996465 
   status: converged,warned,warned 
seed 11 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=1 
   ll0 -1096.095756  best -1087.996465  best_start 3  mode_tol 0.0011 
   logLik: -1096.095756 -1096.095756 -1087.996465 
   status: warned,warned,warned 
seed 12 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=2 
   ll0 -1096.095756  best -1087.996465  best_start 1  mode_tol 0.0011 
   logLik: -1087.996465 -1087.996465 -1096.095756 
   status: warned,warned,converged 

build 2, P2:
== P2 D4 at the default control, plus a capped raw polynomial
original raised: [ frmtmb_design_capped,frmtmb_conv_code,frmtmb_warning ] logLik -1095.456498 
call raised: [ frmtmb_design_capped,frmtmb_conv_gradient ]
    hmm_starts(): refits 1, 2, 3, 4, 5 and 6 of 6 raised this warning. Refit 1 said: The fixed design of 'y.mu1' identifies column(s) poly(x, 5, raw = TRUE)5, but t 
    hmm_starts(): refits 1, 2, 3, 4, 5 and 6 of 6 raised this warning. Refit 1 said: Large maximum absolute gradient at the optimum (0.567 at sigma2_(Intercept)): t 
   ll0 -1095.456498  best -1095.456498  best_start 0  mode_tol 0.0011 
   logLik: -1478.306026 -1478.418545 -1478.589305 -1478.356600 -1479.454377 -1478.387891 
   status: warned,warned,not converged,not converged,not converged,warned 
same model without the polynomial: call raised [  ]
   ll0 -1096.095756  best -1087.996465  best_start 1  mode_tol 0.0011 
   logLik: -1087.996465 -1087.996465 -1096.095756 -1096.095756 -1087.996465 -1096.095756 
   status: converged,converged,converged,converged,converged,converged 

```
<!-- /gen:probe -->

Build 2 returns the better optimum on as many seeds as rellib-r29 and loses
it on none (build 1: 8). In P2, every refit reaches a worse optimum (-1478
against -1095.456498), and `$best` is the original on both builds.

`print()` on build 2 when only warned refits reach the top
(`dev/hmmst-measure-f2-build2.log`, last draw):

<!-- gen:f2print -->
```
print() of the last draw's result:
<hmm_starts> 3 refits, jitter 2 (standard errors)
  converged      1 of 3
  warned         2 (frm() raised a warning on the refit), and IN both spreads below

  best logLik    -1087.996465
  `$best` is refit 2, which frm() warned on: no refit without a warning reached its optimum
  original       -1096.095756   (8.099 BELOW the best: the original fit found a local optimum)

  logLik spread, the original and the 3 converged or warned refits: 8.099290811
  logLik spread, every one of the 4 that finished    : 8.099290811

  distinct optima among the original and the converged or warned: 2
       logLik found
 -1087.996465     1
 -1096.095756     3

  seconds: 2.542 total, 0.8345 median per refit
  gradient evaluations: 21 total, 8 median per refit
```
<!-- /gen:f2print -->

### F2 (MEDIUM): the pin passed for the wrong reason. FIXED.

New test "the best optimum is returned when only a warned refit reached it"
(described under "### The test"). The construction, measured by
`dev/hmmst-measure-f2.R` (D4, `grad_tol = 1e-9`, `n = 3`, `jitter = 2`,
`seed = 2`, 20 ulp draws; the test uses `n = 2`, whose refits 1 and 2 are the
same draws) on build 1 and build 2:

<!-- gen:f2 -->
```
build 1 (dev/hmmst-measure-f2-build1.log):
frmtmb.latent 0.8.0 C:/Users/adf44/source/r/wt-hmmst-lib/frmtmb.latent 
draw  0 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
draw  1 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
draw  2 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
draw  3 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
draw  4 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
draw  5 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
draw  6 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
draw  7 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
draw  8 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
draw  9 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
draw 10 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
draw 11 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
draw 12 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
draw 13 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
draw 14 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
draw 15 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
draw 16 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
draw 17 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
draw 18 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
draw 19 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1096.095756 best_start=0 warned_only_at_top=TRUE invariant=FALSE
invariant held on 0 of 20; a warned refit alone at the best optimum on 20 of 20; 61.0 s
build 2 (dev/hmmst-measure-f2-build2.log):
frmtmb.latent 0.8.0 C:/Users/adf44/source/r/wt-hmmst-lib/frmtmb.latent 
draw  0 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
draw  1 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
draw  2 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
draw  3 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
draw  4 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
draw  5 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
draw  6 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
draw  7 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
draw  8 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
draw  9 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
draw 10 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
draw 11 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
draw 12 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
draw 13 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
draw 14 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
draw 15 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
draw 16 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
draw 17 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
draw 18 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
draw 19 logLik=[-1096.095756,-1087.996465,-1096.095756] status=[converged,warned,warned] best=-1087.996465 best_start=2 warned_only_at_top=TRUE invariant=TRUE
invariant held on 20 of 20; a warned refit alone at the best optimum on 20 of 20; 67.8 s
```
<!-- /gen:f2 -->

The test file on build 1 (`dev/hmmst-t-starts-build1.log`; the file then had
the F2 pin but not the F3 test or the new text assertions of the unit test):
the F2 pin fails by behavior, `$best` at -1096.1 where -1088.0 was reached:

<!-- gen:build1 -->
```
lib: frmtmb.latent 0.8.0 C:/Users/adf44/source/r/wt-hmmst-lib; frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29
DETAIL FAIL [the best optimum is returned when only a warned refit reached it] Expected ulp draw 0 >= `top - ms$mode_tol`. | Actual comparison: -1096.1 < -1088.0 | Difference: -8.1 < 0
DETAIL FAIL [the best optimum is returned when only a warned refit reached it] Expected `tb$status[1L + ms$best_start]` to be identical to "warned". | Differences: | `actual`:   "original" | `expected`: "warned"   |  | ulp draw 0
DETAIL FAIL [the best optimum is returned when only a warned refit reached it] Expected `named` to have length 1. | Actual length: 0.
DETAIL ERROR [the best optimum is returned when only a warned refit reached it] <subscriptOutOfBoundsError/error/condition> | Error in `named[[1L]]`: subscript out of bounds
RESULT test-hmm-starts.R pass=372 fail=3 err=1 skip=0 warn=0
```
<!-- /gen:build1 -->

The old half "that refit never wins" of the class pin is removed: under the
new rule it is false by design.

### F3 (LOW): a condition without a muffle restart was held and reached the caller twice. FIXED.

`hmm_starts_capture()` holds a warning only when `findRestart("muffleWarning")`
is not NULL, and a message only when `findRestart("muffleMessage")` is not
NULL. Pinned by "a refit's condition with no muffle restart is not held".
Reviewer's P5 on build 2 (`dev/hmmst-probe-rev-build2.log`):

<!-- gen:p5 -->
```
== P5 hmm_starts_capture() on a condition with no muffle restart
seen by the outer handler during the capture: [signalled, no restart] 
held: [raised by warning()] 

```
<!-- /gen:p5 -->

### F4 (LOW): errored refits' warnings were raised as if the refit finished. FIXED (not raised).

A refit that errored has its held list emptied (`held[i] <- list(list())`), so
none of its conditions is raised again; they and the error stay in
`$conditions` and the `conditions` column. Documented in "What the refits
raise". Reviewer's P6 on build 2 (`dev/hmmst-probe-rev-build2.log`): the
nlminb "NA/NaN function evaluation" of errored refits 1, 2 and 4 is no longer
raised; only the message and warning of refit 3, which finished, are:

<!-- gen:p6 -->
```
== P6 jitter 1e4 on the small chain (refits that error)
   raised frmtmb_limit_fit,frmtmb_boundary_fit,frmtmb_message,message,condition  refits 3 
      hmm_starts(): refit 3 of 4 raised this message. Refit 3 said: Boundary fit: tr12_(Intercept) is at the end of its range (-3043 on its link scale, moving toward -Inf). The likelihood does not fall as i 
   raised frmtmb_warning,warning,condition  refits 3 
      hmm_starts(): refit 3 of 4 raised this warning. Refit 3 said: Standard errors are not available for 3 of 6 parameters. mu2_(Intercept), sigma2_(Intercept), tr22_(Intercept): the likelihood is flat alo 
  start   status                       conditions
1     0 original                             <NA>
2     1    error  simpleWarning, frmtmb_fit_error
3     2    error  simpleWarning, frmtmb_fit_error
4     3   warned frmtmb_limit_fit, frmtmb_warning
5     4    error  simpleWarning, frmtmb_fit_error
done
```
<!-- /gen:p6 -->

### F5 (LOW): `tryCatch()` / `options(warn = 2)` lose the result. DOCUMENTED.

No code change, as the review says. `?hmm_starts`, "What the refits raise":
"To keep the result, handle these warnings with `withCallingHandlers()` or
`suppressWarnings()`, not `tryCatch()`. A `tryCatch()` handler for a warning,
or `options(warn = 2)`, ends the call at the first warning and returns no
result, as it does for [frmtmb::frm()]."

### F6 (LOW): where `frmtmb_warning` goes. DOCUMENTED.

`?hmm_starts` now says a base R warning or message "also gets
`frmtmb_warning` or `frmtmb_message` as its first class, so the `conditions`
column of `$table` (below) shows its base class, such as `simpleWarning`,
where the raised condition starts with `frmtmb_warning`". The code comment
and NEWS say "first" too. The grouping unit test pins the exact class vector
`c("frmtmb_warning", "simpleWarning", "warning", "condition")`. The class
vector is kept (not `package = NULL`): the census requires the helpers, and
every condition the package raises carries `frmtmb_warning`.

### Runs after the punch list

Listed under "## Test runs" (generated): test-hmm-starts.R one file per
process on build 2 and on rellib-r29, the latent suite in one session on
build 2, test-hmm-starts.R under OpenBLAS 0.3.26 and 0.3.32 with LAPACK, and
R CMD check --as-cran (Status line at the top of this file). The whole suite
one file per process (`dev/hmmst-par/`) is from build 1 and was not rerun; the
one-session run covers every file on build 2.

### Round 2 (punch verification, items N1 and N2)

The review's "## Punch verification" passed F1 to F6 on build 2 and raised
N1 and N2. "Build 3" is the build after this round, now in
`C:/Users/adf44/source/r/wt-hmmst-lib`.

#### N2 (LOW): the in-loop rule broke its own promises at the `mode_tol` scale. FIXED, with one property rebutted.

The selection is the pure helper `hmm_starts_pick(ll, warned, pass,
mode_tol)` in `R/hmm-starts.R`, called once after the loop on the table
(rule: item 3 of "## What changed"). `?hmm_starts` (item "`$best`", and "The
mode threshold ... decides ... which fits are candidates for `$best`"), NEWS
and the commit message state that rule and nothing else; the sentence "a
refit replaces the original only when it is higher by more than the
threshold" is gone, because the rule does not keep it (below).

The reviewer's grid, `dev/hmmst-rev-edge.R` copied to `dev/hmmst-edge.R`.
Changes: E1 drives the shipped `hmm_starts_pick()` (the in-loop condition no
longer exists), and for property C it also counts the rows on which no
choice at all (the original, or any refit) satisfies A, C and D together.
It also counts C', the rule's own form of C: the original is returned
exactly when it is within `mode_tol` of the top. Build 3,
`dev/hmmst-edge-build3.log`:

<!-- gen:edge3 -->
```
frmtmb.latent 0.8.0 C:/Users/adf44/source/r/wt-hmmst-lib/frmtmb.latent 
== E1 the shipped $best condition over a grid (mode_tol = 1)
helper: hmm_starts_pick function (ll, warned, pass, mode_tol)  
grid rows: 5832 
property C rows on which no choice satisfies A, C and D: 384 
property C' (the original exactly when it is within mode_tol of the top) violated on 0 rows
property A violated on 0 rows
property B violated on 0 rows
property C violated on 384 rows; first: original 0, refits ll=[1.05,0.4,0] warned=[TRUE,FALSE,FALSE] -> best 2
property D violated on 0 rows
property E violated on 0 rows
D needs a refit above the original by at least NA mode_tol on this grid

```
<!-- /gen:edge3 -->

Against the reviewer's counts on build 2 (`dev/hmmst-rev-edge.log`): A 18 to
0, D 188 to 0, E 1854 to 0, B 0 to 0; C 251 to 384.

C is not 0, and no rule can make it 0: on each of the 384 rows no choice
satisfies A, C and D together (the "no choice satisfies" line equals the C
count). The first such row: original 0, refits 1.05 (warned), 0.4 (not
warned), 0 (not warned), `mode_tol` 1. A allows 0.4 or 1.05; C allows only
1.05; D excludes 1.05, since 0.4 is an unwarned refit within 1 of it. These
are chains of fits each within `mode_tol` of the next, where "one optimum" is
not transitive. The rule keeps A and D (the F2 invariant, and the re-raised
text "no fit without a warning reached its optimum") and keeps C' (0 rows):
the original is returned exactly when it is within `mode_tol` of the top. On
the 384 rows it returns an unwarned candidate refit that is not more than
`mode_tol` above the original. As the review notes,
these need fits about one `mode_tol` apart; the real fits measured agree to
1e-9 or better at one optimum. The coordinator's "all three 0" therefore
holds for A and D and for C' but not for C as the reviewer coded it; this
needs the coordinator's or the user's acceptance of C' in place of C.

E2 to E4 on build 3 (same log): E2 seed 8 (n = 1, the only refit warned at
the better optimum) returns it with the "Refit 1 is the fit returned as
`$best`, because no fit without a warning reached its optimum" text; seed 2
keeps the original and raises nothing; E3 (every refit errored) raises
nothing and keeps the original; E4 (all warned at one optimum) raises one
`frmtmb_conv_gradient` naming refits 1, 2 and 3 and keeps the original.

Reviewer's P1, unchanged, on build 3 (`dev/hmmst-probe-rev-build3.log`):

<!-- gen:probe3 -->
```
frmtmb.latent 0.8.0 C:/Users/adf44/source/r/wt-hmmst-lib/frmtmb.latent 
  seeds: 12, better optimum (best_gain=8.099291): 11, LOST-BETTER-MODE: 0
== P1 tight arm (frmtmb_control(grad_tol = 1e-9)), n = 3, jitter 2
original raised: [ frmtmb_conv_gradient ] logLik -1096.095756 
seed  1 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=1 
   ll0 -1096.095756  best -1087.996465  best_start 3  mode_tol 0.0011 
   logLik: -1096.095756 -1096.095756 -1087.996465 
   status: warned,warned,converged 
seed  2 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=1 
   ll0 -1096.095756  best -1087.996465  best_start 2  mode_tol 0.0011 
   logLik: -1096.095756 -1087.996465 -1096.095756 
   status: converged,warned,warned 
seed  3 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=2 
   ll0 -1096.095756  best -1087.996465  best_start 2  mode_tol 0.0011 
   logLik: -1096.095756 -1087.996465 -1087.996465 
   status: warned,converged,warned 
seed  4 raised=[frmtmb_conv_gradient] best_gain=0.000000 better_refits=0 
   ll0 -1096.095756  best -1096.095756  best_start 0  mode_tol 0.0011 
   logLik: -1096.095756 -1096.095756 -1096.095756 
   status: converged,warned,warned 
seed  5 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=1 
   ll0 -1096.095756  best -1087.996465  best_start 2  mode_tol 0.0011 
   logLik: -1096.095756 -1087.996465 -1096.095756 
   status: converged,warned,converged 
seed  6 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=1 
   ll0 -1096.095756  best -1087.996465  best_start 3  mode_tol 0.0011 
   logLik: -1096.095756 -1096.095756 -1087.996465 
   status: warned,converged,warned 
seed  7 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=1 
   ll0 -1096.095756  best -1087.996465  best_start 3  mode_tol 0.0011 
   logLik: -1096.095756 -1096.095756 -1087.996465 
   status: warned,warned,warned 
seed  8 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=2 
   ll0 -1096.095756  best -1087.996465  best_start 2  mode_tol 0.0011 
   logLik: -1087.996465 -1087.996465 -1096.095756 
   status: warned,warned,warned 
seed  9 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=1 
   ll0 -1096.095756  best -1087.996465  best_start 2  mode_tol 0.0011 
   logLik: -1096.095756 -1087.996465 -1096.095756 
   status: converged,converged,warned 
seed 10 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=1 
   ll0 -1096.095756  best -1087.996465  best_start 3  mode_tol 0.0011 
   logLik: -1096.095756 -1096.095756 -1087.996465 
   status: converged,warned,warned 
seed 11 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=1 
   ll0 -1096.095756  best -1087.996465  best_start 3  mode_tol 0.0011 
   logLik: -1096.095756 -1096.095756 -1087.996465 
   status: warned,warned,warned 
seed 12 raised=[frmtmb_conv_gradient] best_gain=8.099291 better_refits=2 
   ll0 -1096.095756  best -1087.996465  best_start 1  mode_tol 0.0011 
   logLik: -1087.996465 -1087.996465 -1096.095756 
   status: warned,warned,converged 

```
<!-- /gen:probe3 -->

The one change from build 2 is seed 8: refits 1 and 2 are both warned at
-1087.996465, and the helper takes the higher of the two (refit 2) where the
in-loop rule kept the first. The acceptance repro on build 3
(`dev/hmmst-repro-after.log`) likewise gives `best_start 2` on arm "tight"
(refits 1 and 2 are both converged at -1087.996465, refit 2 higher in the
last digits); the raised condition is unchanged (`frmtmb_conv_gradient`,
refits 5 and 6).

#### N1 (MEDIUM): the preference for a refit without a warning was untested. FIXED.

New unit test "$best is chosen from the whole table by one rule" in
`test-hmm-starts.R`: nine explicit tables (a warned and an unwarned refit at
one optimum in both orders, with the warned one higher by less than
`mode_tol`; a warned refit alone at the top; the original within `mode_tol`;
rows that fail the gradient test or did not finish; ties), and the
reviewer's grid of 5832 tables with every order of the three refits,
asserting 0 rows for: the top (A), the original exactly when a candidate
(C'), a warned refit only when no unwarned refit is a candidate (D), and the
same log-likelihood and warning in every order (E). The F2 test stays as the
real-fit check.

Mutants, `dev/hmmst-mutant.R` (after the reviewer's `dev/hmmst-rev-mutant.R`;
it replaces `hmm_starts_pick()` in the installed namespace and runs
test-hmm-starts.R, NOT_CRAN=true). P2 is the reviewer's M2 (likelihood only,
no preference), P1 the rule of build 1 (a warned refit is never a candidate),
P0 no change:

<!-- gen:mutants -->
```
lib: frmtmb.latent 0.8.0 C:/Users/adf44/source/r/wt-hmmst-lib; frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29
mutant P2 installed
RESULT P2 test-hmm-starts.R pass=484 fail=4 err=0 skip=0 warn=0
DETAIL FAIL [$best is chosen from the whole table by one rule] Expected `pick(c(0, 1.5, 1.5, 0), c(FALSE, TRUE, FALSE, FALSE), all4, 1)` to be identical to 3L. | Differences: |   `actual`: 2 | `expected`: 3 | 
DETAIL FAIL [$best is chosen from the whole table by one rule] Expected `pick(c(0, 1.5, 1.2, 0), c(FALSE, TRUE, FALSE, FALSE), all4, 1)` to be identical to 3L. | Differences: |   `actual`: 2 | `expected`: 3 | 
DETAIL FAIL [$best is chosen from the whole table by one rule] Expected `pick(c(0, 1.2, 1.5, 0), c(FALSE, FALSE, TRUE, FALSE), all4, 1)` to be identical to 2L. | Differences: |   `actual`: 3 | `expected`: 2 | 
DETAIL FAIL [$best is chosen from the whole table by one rule] Expected `bad` to be identical to `c(top = 0L, original = 0L, warned = 0L, order = 0L)`. | Differences: |   `actual`: 0 0 1281 390 | `expected`: 0 0    0   0
lib: frmtmb.latent 0.8.0 C:/Users/adf44/source/r/wt-hmmst-lib; frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29
mutant P1 installed
RESULT P1 test-hmm-starts.R pass=385 fail=6 err=1 skip=0 warn=0
DETAIL FAIL [the best optimum is returned when only a warned refit reached it] Expected ulp draw 0 >= `top - ms$mode_tol`. | Actual comparison: -1096.1 < -1088.0 | Difference: -8.1 < 0
DETAIL FAIL [the best optimum is returned when only a warned refit reached it] Expected `tb$status[1L + ms$best_start]` to be identical to "warned". | Differences: | `actual`:   "original" | `expected`: "warned"   |  | u
DETAIL FAIL [the best optimum is returned when only a warned refit reached it] Expected `named` to have length 1. | Actual length: 0.
DETAIL ERROR [the best optimum is returned when only a warned refit reached it] <subscriptOutOfBoundsError/error/condition> | Error in `named[[1L]]`: subscript out of bounds
DETAIL FAIL [$best is chosen from the whole table by one rule] Expected `pick(c(0, 1.5, 0.4, 0), c(FALSE, TRUE, FALSE, FALSE), all4, 1)` to be identical to 2L. | Differences: |   `actual`: 1 | `expected`: 2 | 
DETAIL FAIL [$best is chosen from the whole table by one rule] Expected `pick(...)` to be identical to 3L. | Differences: |   `actual`: 1 | `expected`: 3 | 
DETAIL FAIL [$best is chosen from the whole table by one rule] Expected `bad` to be identical to `c(top = 0L, original = 0L, warned = 0L, order = 0L)`. | Differences: |   `actual`: 1763 1685 0 0 | `expected`:    0    0 0
lib: frmtmb.latent 0.8.0 C:/Users/adf44/source/r/wt-hmmst-lib; frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29
mutant P0: no change
RESULT P0 test-hmm-starts.R pass=488 fail=0 err=0 skip=0 warn=0
```
<!-- /gen:mutants -->

#### Runs on build 3

Under "## Test runs" (generated): test-hmm-starts.R alone on build 3
(pass=488) and on rellib-r29, the latent suite in one session, the file under
OpenBLAS 0.3.26 and 0.3.32 with LAPACK, and R CMD check --as-cran (top of this
file). The three mutant runs were started one after another from one shell
loop (one R process at a time), not one per shell command.

## Backlog lines

Under the item (MEDIUM, "### From lane dcert" of "## Filed in design round d089
(2026-12-08)") titled "frmtmb.latent's `hmm_starts()` muffles its refits'
conditions and calls a refit "converged" that `frm()` warns on (shown at
`frmtmb_control(grad_tol = 1e-9)` only).":

    CLOSED in round R1 (lane hmmst): the refits' warnings and messages reach the caller once per class with their classes and refit indexes; a refit frm() warned on is "warned", and $best is chosen after the loop from the whole table: the original if within mode_tol of the top, else the highest unwarned candidate, else the highest warned one (probe D4, grad_tol 1e-9, seed 4101: frmtmb_conv_gradient of refits 5 and 6 now raised).

New items: none filed. A question for the consolidation, not an item: whether
`hmm_starts_scale()`'s `suppressWarnings(confint(fit))` can consume a deferred
SE warning of the original fit (not measured; see "Not done").

## Commit message

    frmtmb.latent: hmm_starts() raises its refits' conditions

    hmm_starts() ran each refit under suppressWarnings(suppressMessages())
    and judged it by its own relative gradient test alone, so a refit that
    frm() warned on was listed "converged", and the caller heard nothing.
    On the two-state probe with a random intercept per state mean (25
    sequences of 30), fitted with frmtmb_control(grad_tol = 1e-9) and
    hmm_starts(n = 6, jitter = 2, seed = 4101), refits 5 and 6 each raise
    frmtmb_conv_gradient when run alone from the same start, and the call
    raised nothing. Now the call raises that frmtmb_conv_gradient, naming
    refits 5 and 6, and lists both as "warned"; $best is refit 2, a
    refit at the same optimum as refit 5 that raised nothing.

    Each refit's warnings and messages are held and raised again after
    the last refit, one condition per class vector, with the classes the
    refit gave them (a base R condition gains frmtmb_warning or
    frmtmb_message first), its text prefixed by the refits that raised
    it, and fields `refits` (their indexes) and `conditions` (each
    refit's own). One per refit was measured against it: on that probe
    at n = 16, 9 refits raise frmtmb_conv_gradient, which is 9 warnings
    one per refit and 1 one per class; with two optimizer iterations on a
    small chain, 4 refits raise 8 conditions of 2 classes. One summary
    condition with every class was rejected: one object would answer to
    classes of different conditions. A condition is held only when it can
    be muffled, so one signalled without the restart is not raised twice.
    The conditions of a refit that errored are not raised again; they and
    the error are kept in $conditions.

    A refit that passes the gradient test but on which frm() warned has
    the new status "warned"; it is in both spreads and the modes. $best
    is chosen after the last refit from the whole table, by
    hmm_starts_pick(): the candidates are the original and the refits
    that pass the gradient test, within the mode threshold of the highest
    of them; $best is the original when it is a candidate, else the
    highest candidate refit without a warning, else the highest warned
    candidate, whose re-raised warning and print() then say that it is
    the returned fit. Ties go to the earlier refit. The original is a
    candidate whatever it raised, since its own warnings are not visible
    to hmm_starts().

    Never returning a warned refit was measured and rejected: at
    grad_tol = 1e-9, hmm_starts(n = 3, jitter = 2, seed = s) for s = 1 to
    12 returned the better optimum (8.099291 log-likelihood units above
    the cold start) on 3 seeds, against 11 for 0.88.0; this rule returns
    it on 11 and loses it on none, and on the 12th no refit reached it.
    A rule applied refit by refit was also rejected: on a grid of 5832
    tables of three refits about one threshold apart, in every order, it
    returned a fit more than the threshold below the top on 18, a warned
    refit beside an unwarned candidate on 188, and a choice that depends
    on the order on 1854; the rule on the whole table does so on 0 of
    each. The result gains $table$conditions, $conditions, $best_start
    and n_warned.

    Tests: on a small chain with frmtmb_control(grad_tol = 1e-12), over
    20 ulp draws of y, the call raises one frmtmb_conv_gradient naming
    exactly the refits whose own conditions hold it (fails on 0.88.0:
    nothing reaches the caller); at the default control the same 20
    draws raise nothing. On the probe at grad_tol = 1e-9, seed 2, over
    20 ulp draws, only a warned refit reaches the better optimum on 20
    of 20, and $best is at it on every draw (the never-warned rule gave
    the cold start's optimum on 20 of 20). The rule itself is tested on
    tables built in the test, including the grid above; with the
    preference for a refit without a warning removed, that test fails.
    All pass under OpenBLAS 0.3.26 and 0.3.32 with LAPACK.
