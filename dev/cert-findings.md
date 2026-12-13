# Lane cert (round R1, release 0.89.0): findings

Base bb39de74 (frmtmb 0.88.0). Branch wt-r89-cert. Library
`C:/Users/adf44/source/r/wt-cert-lib`; base build `rellib-r29` (read-only).
Spec: `frmtmb-wt-dsynth/dev/design-certification.md` sections 2.2, 4, 5,
6, 7 (R1); class table `frmtmb-wt-dsynth/dev/design-d089/dsynth-retire-classes.tsv`.

## Plan (recorded before the work)

A. `R/cert.R` (new): the certificate.
   - `cert_signal(msg, level, reason, pars, kind, subclass)`: every raise
     site of a class in the table raises through it. The condition has the
     class vector `c(<subclass>, "frmtmb_cert_<level>", "frmtmb_cert",
     "frmtmb_<kind>", <kind>, "condition")` and a field `cert` (level,
     reason, pars, text, kind, pending = TRUE). Internal code that told the
     old classes apart reads `cert_reason()` instead of the old class.
   - `cert_collect(expr)`: frm() evaluates its fit inside it. A pending
     certificate condition is recorded and muffled; every other condition
     passes as before. On an error the records are emitted first, so a
     `check_se = "stop"` error keeps the warnings before it.
   - `cert_build(fit, records)`: `fit$cert` = list(level, reasons, scope,
     evidence). Calls `cert_flat_check(fit)` on a fit with outer parameters.
   - `cert_emit(cert, records)`: one condition per level (per kind and
     subclass, so a message reason stays a message and a subclass keeps its
     own name first), with the precedence of design section 4: an edge
     reason on a fit that is not certified is named by the not-certified
     condition, and the edge condition does not fire.
   - `cert_tier(fit)`: R1's tier from dcert's table and the design's
     computable rule (section 5), one function R2 replaces.
   - `cert_line(cert)`: the one line of summary() and print().
B. `R/cert-flat.R`: the stub of the interface (lane-env-r089.md).
C. Raise sites: the 27 renames, 1 removal, 7 subclasses, in core
   (fit.R, se-check.R, gp-start.R, fit-restart.R, par-template.R,
   ald-fixed.R, confint.R, families-extreme.R, families-quantile.R,
   families.R, autoscale.R, mixture-starts.R, autocor-latent.R,
   fit-end.R, predict.R). Class kept under `check_se = "stop"`. Unclassed
   lost-SE and not-PD warnings to `frmtmb_cert_se`; the nl alias warning to
   `frmtmb_cert_undetermined`. `nl_local` and `nl_pole_refused` become
   warnings.
D. Precedence defects: separation with a non-zero code no longer sets
   `se_explained = "convergence"` (only a short reason does); a gp() edge
   on a fit that is not certified is named by the not-certified condition.
E. summary(), print(), diagnose() lines; docs claims 1, 2, 3, 5, 7.
F. Tests: rename in every test of core and the eight extensions; new
   `tests/testthat/test-cert.R` (levels, classes, precedence, stop, the
   flat wiring with a mock).
G. Install core and every extension into wt-cert-lib; every suite one file
   per process; one session per suite; R CMD check per changed package;
   the [JOIN] sample on both builds; the interleaved timing on controls.

## Progress

Status 2026-12-10: DONE. Every item of the plan is done; the sections
"Acceptance", "Suites", "Driver 2 results" and "Questions from other
lanes" below hold the final numbers. The paragraph that follows is the
record of the first hand-back.

Status at the first hand-back (2026-12-09): A to F done, core installed
into wt-cert-lib (extensions: R code unchanged, their installed copies in
rellib-r29 are used; only tests of frmtmb.sample, frmtmb.spatial,
frmtmb.survival changed). Long runs in one detached driver,
`dev/cert-driver.sh`, log `dev/cert-out/driver.log` (last line "DRIVER
DONE"): (1) `dev/cert-prec.R` on both builds, (2) the [JOIN] sample on
the lane build with `dev/cert-corpus/run-all.sh` (FC_MAX_DRAWS=5 DEFECT,
=1 CONTROL), scored by `dev/cert-score.R` against
`data/baseline-088.tsv`, (3) `dev/cert-timing.R` over the 151 controls,
both builds back to back in alternating order, (4) every suite one file
per process (`dev/cert-runpar.sh all`), (5) one forward session per
suite (`dev/release/run-session.R`). Started 2026-12-09 18:00 by
PowerShell Start-Process: Windows PID 66724 (bash running
dev/cert-driver.sh; its launcher bash 47576). Next after it: read the logs, fix
failures, rerun the failing files, generate the numbers below from the
logs, R CMD check (core, frmtmb.sample, frmtmb.spatial,
frmtmb.survival), OpenBLAS run of test-cert.R / test-se-conv.R, provenance
grep, commit message.

Already run in the foreground (dev/cert-out/a.log, b.log, c.log): 17 core
files; failures found there were fixed (test expectations of the renamed
classes and of the diagnose() line).

Lane flat's report (via main, 2026-12-09): `ratio = -Inf` with
`run = TRUE` means "not flat, the test says nothing". The wiring reads a
verdict only from `flat = TRUE`; R/cert.R now also leaves "flat" out of
`scope$checks` when the ratio is not finite, and prints the ratio as it
is. test-cert.R has the case (mock, ratio -Inf). The call passes no
`hess`, as lane flat recommends. Not yet installed: the driver's suites
run on the build installed before this edit.

## How it is built

- `R/cert.R`: `cert_reasons` is the table of every reason (level,
  condition type, own class). Raise sites call `cert_signal(text, reason,
  pars)` or `cert_say(..., cert = reason)`; the condition carries the
  record in `cnd$cert` (pending). `frm()` evaluates its fit in
  `cert_collect()` and then `cert_build()` (`fit$cert`, the flat test)
  and `cert_emit()` (one condition per level, condition type and own
  class; precedence). Internal code that told old classes apart reads
  `cert_has_reason()`. A raise outside `frm()` (post-fit refusals, a
  deferred SE report) reaches the caller directly; a deferred report is
  added to the certificate by `fit_cert()` (summary, diagnose).
- Class vector: `c(<own class>, "frmtmb_cert_<level>", "frmtmb_cert",
  "frmtmb_<kind>", <kind>, "condition")`.
- An edge level with a message reason and a warning reason gives one of
  each (the edge keeps each reason's 0.88.0 condition type, design
  section 4). A subclass reason is its own condition, so a policy class
  (`frmtmb_ald_no_se`) is never merged into another edge warning (the
  corpus scorer reads the first frmtmb class).
- Precedence, edge beside a level that is not certified: the first
  not-certified condition carries the edge records among its reasons and
  appends a sentence naming the edge parameters, followed by the edge
  texts. DEVIATION from the design's wording ("names the edge
  parameters"): the texts are kept too, because the separation and
  `asym_laplace` texts carry the remedy; the leading sentence says they do
  not certify the fit.
- `se_explained = "convergence"` is now set only by a short reason
  (`chk$short`); separation (early return) and "Hessian is not positive
  definite" no longer set it.
- Tier (`cert_tier()`): NC for importance; U for a family of
  eam/learn/coupling/latent, `custom_family()` (no package attribute),
  `mixture()`, or a nonlinear body that calls an extension's export (ODE);
  T3 for a T3/T4 family (dcert's table) or a nonlinear body, a gp() or
  hsgp() block, a random slope; T1 for every response a T1 (family, link)
  pair and no random effects, REML, profile, autocor, me/mi, smooth or
  distributional submodel; else T2. A prior keeps T1 only where every
  density is log-concave (punch round 1, below); a mo() term is T3.
- R1 scope: T1 "global", T2/T3/U "local", NC "none". T3 says "local" in
  R1, since no start check runs; `?frmtmb-certificate` says the model
  class searches run where they run. R2 must change T3's `means` to
  "searched", add "starts" to `checks`, and the docs' T3 paragraph, `?frm`
  (start argument, RE3.0), the vignette's step 4 and `grad_tol`.

## Merge notes for the consolidation

- `nl_flat_message()`: its tail is now byte-identical to lane sedrop's
  (attribute `pars` = outer names). Its caller: sedrop keeps
  `frm_warning(flat_msg, ...)` and adds `se_explain(fit, attr(flat_msg,
  "pars"))`; this lane replaces the `frm_warning()` line by
  `cert_signal(flat_msg, "nl_flat", pars = attr(flat_msg, "pars"))` and
  leaves the rest. The merged hunk is cert_signal() + sedrop's lines.
- `R/families.R` `ord_unplaced` site: this lane rewrote the
  `frm_warning(..., class = if (...) "frmtmb_ord_unplaced")` call into
  `msg <- paste0(...)` + `cert_signal(msg, "ord_unplaced")` or
  `frm_warning(msg)`. sedrop inserts `se_explain()` lines just above it.
  Adjacent hunks: take both.
- `R/fit-end.R` `fit_end_checks()`: this lane changed one line in the
  `explained` handler (`inherits(w, "frmtmb_ord_unplaced")` to
  `cert_has_reason(w, "ord_unplaced")`); sedrop removes that handler.
  Take sedrop's.

## Acceptance (generated from the logs named; pasted by dev/cert-paste.py)

### The [JOIN] sample, lane build against 0.88.0

`dev/cert-corpus/run-all.sh` on `wt-cert-lib;rellib-r29` (FC_MAX_DRAWS=5
for DEFECT, 1 for CONTROL, trace off), scored by `dev/cert-score.R`
against `data/baseline-088.tsv` (rellib-r29) draw by draw. Log
`dev/cert-out/score.log`. No draw changed its outcome class (the
transition table prints one empty row: `paste()` of zero changed draws
gives " -> "). The flat test is the stub here.

<!-- gen:score -->
```
== outcome classes, DEFECT draws 0..4
       CORRECT-QUIET CORRECT-REFUSED CORRECT-WARNED SE-WRONG-SILENT
0.88.0             5               5              6               6
lane               5               5              6               6
       SE-WRONG-WARNED SHORT-SILENT SHORT-WARNED UNSCORED WRONG-REFUSED-RIGHTLY
0.88.0              27           43           71       37                     5
lane                27           43           71       37                     5

== outcome classes, CONTROL draw 0
       CORRECT-QUIET CORRECT-REFUSED CORRECT-WARNED SE-WRONG-SILENT
0.88.0           151               0              0               0
lane             151               0              0               0
       SE-WRONG-WARNED SHORT-SILENT SHORT-WARNED UNSCORED WRONG-REFUSED-RIGHTLY
0.88.0               0            0            0        0                     0
lane                 0            0            0        0                     0

controls warned: 0.88.0 0  lane 0 of 151
```
<!-- /gen:score -->

Warning and message classes on the lane build (first frmtmb class per
condition, the scorer's `fc_cond_class()`; no change to the scorer was
needed: `frmtmb_ald_no_se` stays the first class of its condition):

<!-- gen:score-classes -->
```
== warning classes on the lane build, DEFECT draws

     frmtmb_cert_short         frmtmb_cert_se       frmtmb_cert_edge 
                    94                     50                      5 
     frmtmb_ill_design frmtmb_prior_unbounded         frmtmb_warning 
                     5                      5                      5 
         simpleWarning 
                     5 

== message classes on the lane build, all sample draws

frmtmb_cert_moved  frmtmb_cert_edge 
               25                23
```
<!-- /gen:score-classes -->

### The two precedence defects (`dev/cert-prec.R`, 20 draws each)

Logs `dev/cert-out/prec-base.log` (rellib-r29) and
`dev/cert-out/prec-lane.log` (lane). A: lane dcert's run R1 (seed 2028,
code-9 report, ulp draws k = 1..20 of x). B: corpus case d-gp-hbypois,
draws 0..19, SHORT-SILENT in the baseline (gap 1.621 on every draw); the
lane's "flat arm" swaps the stub for a measured flat test (Hessian by
central differences of the gradient, unit diagonal), as lane flat's test
will be wired.

rellib-r29:

<!-- gen:prec-base -->
```
A table:
tA
code=1 w=[frmtmb_separation] m=[] 
                               20 

--
B table:
tB
SHORT-SILENT now w=[] m=[frmtmb_gp_basis,frmtmb_gp_white] 
                                                       20 
done
```
<!-- /gen:prec-base -->

lane:

<!-- gen:prec-lane -->
```
A table:
tA
code=1 w=[frmtmb_cert_edge{separation}] m=[frmtmb_cert_edge{boundary}] level=edge 
                                                                               20 

--
B table:
tB
SHORT-SILENT now w=[] m=[frmtmb_cert_edge{gp_basis+gp_white}] level=edge | flat arm w=[frmtmb_cert_undetermined{flat+gp_basis+gp_white}] m=[] level=undetermined 
                                                                                                                                                              20 
done
```
<!-- /gen:prec-lane -->

- A: on 0.88.0 the code-9 stop said separation only on 20 of 20 draws;
  on the lane build it says separation (`frmtmb_cert_edge`, a warning)
  and the group sd's boundary (`frmtmb_cert_edge`, a message) on 20 of
  20, level "edge". test-cert.R pins it on draws 0..19 for both the
  default optimizer and the code-9 report.
- B: on 0.88.0 the short fit's only signal was the gp() "Boundary fit"
  messages (`frmtmb_gp_basis`, `frmtmb_gp_white`) on 20 of 20. On the
  lane build with the stub the same edge message fires (the stub says
  nothing, so the fit is "certified, edge"); with a measured flat test
  (ratio 1.35e-08 on 20 of 20) the fit is "undetermined", the edge
  message does not fire, and the one warning carries the reasons flat,
  gp_basis and gp_white. test-cert.R pins the precedence with a mocked
  flat test on a group sd at 0 over 20 ulp draws.

### Cost

`dev/cert-timing.R` per control and build, back to back in alternating
order (`dev/cert-driver.sh` stage 3), summary `dev/cert-timing-sum.R`,
log `dev/cert-out/timing-sum.log` (stub flat test; its own cost is lane
flat's):

<!-- gen:timing -->
```
rows 302  cases 151 
summed frm(): base 24.477 s, lane 24.227 s, ratio 0.9898 
per case lane / base: median 1.0021  quartiles 0.9726 1.0323 
timing control frm_a / frm_b, summed: base 0.9842  lane 1.0145 
control a/b per case, median: base 1.0004  lane 1.0092
```
<!-- /gen:timing -->

### Each class under its new name

Tests that assert the reason or the new class (search: `grep -rnE
'"(frmtmb_)?<reason>"'` over every test directory, lines that test a
reason or class), and the corpus sample's classes above:

| old class | new class | shown by |
|---|---|---|
| frmtmb_separation | cert_edge | test-cert.R, test-ald-fixed.R, test-gp-separation.R, test-se-tier.R, test-fit-restart.R; prec A |
| frmtmb_boundary_fit | cert_edge | test-cert.R (also under stop), test-se-conv.R, test-latres.R, test-mo-coding.R, test-review-v29.R, ...; sample mcls |
| frmtmb_limit_fit | cert_edge | test-cert.R (stop), test-se-limit.R, test-family-fitend.R |
| frmtmb_gp_basis | cert_edge / cert_short | test-cert.R (stop), test-gp-white-limit.R, test-gp-field.R, test-gp-names.R, test-gp-separation.R; prec B |
| frmtmb_gp_white | cert_edge / cert_short | test-cert.R (stop), test-gp-exact-white.R; prec B |
| frmtmb_autoscale_starts | cert_moved | test-autoscale.R |
| frmtmb_mixture_step_start | cert_moved | test-mixture-starts.R, test-ordinal-mixture.R, test-nonfinite-gradient.R |
| frmtmb_mixture_swap | cert_moved | test-mixture-starts.R |
| frmtmb_nl_multistart | cert_moved | test-nl-start.R, test-nl-family.R, test-nl-starts-control.R |
| frmtmb_nl_pole_start | cert_moved | test-fit-restart.R, test-nl-starts-control.R |
| frmtmb_nl_restart | cert_moved | test-nl-start.R, test-se-limit.R, test-cert.R |
| frmtmb_prior_multistart | cert_moved | test-cold-start.R, test-fit-restart.R |
| frmtmb_ord_unplaced | cert_se | no fit case: test-cert.R (class vector of every reason); no test or corpus draw raised it in 0.88.0 (dcert 3: "classes with no test naming them"; dcert 6.1: 0 of 3634 draws) |
| frmtmb_joint_lossy | cert_se | test-slope-center.R (`expect_warning(class = "frmtmb_cert_se")`) |
| frmtmb_conv_code | cert_short | test-cert.R, test-se-conv.R, test-ald-fixed.R, test-fit-restart.R |
| frmtmb_conv_gradient | cert_short | test-cert.R, test-nl-family.R, test-grad-verdict.R |
| frmtmb_conv_gradient_nonfinite | cert_short | test-nonfinite-gradient.R (class asserted) |
| frmtmb_nl_multistart_unsettled | cert_short | test-nl-start.R, test-nl-starts-control.R |
| frmtmb_ald_local | cert_short | test-ald-fixed.R |
| frmtmb_laplace_sawtooth | cert_short | test-families-quantile.R |
| frmtmb_nl_local (now a warning) | cert_short | test-nl-family.R (asserts a warning) |
| frmtmb_nl_pole | cert_short | test-fit-restart.R, test-nl-starts-control.R |
| frmtmb_nl_pole_carried | cert_short | test-fit-restart.R |
| frmtmb_nl_pole_refused (now a warning) | cert_short | test-fit-restart.R |
| frmtmb_nl_pole_wall | cert_short | test-fit-restart.R |
| frmtmb_nl_saddle | cert_short | test-nl-family.R |
| frmtmb_nl_limit | cert_undetermined | test-fit-restart.R |
| frmtmb_converged_at_max (removed) | none | test-se-conv.R (no condition, `cert$evidence$at_max`), test-fit-restart.R |
| frmtmb_ald_no_se (sub) | own, cert_edge | test-ald-fixed.R, test-cert.R |
| frmtmb_frechet_nu_edge (sub) | own, cert_edge | test-family-fitend.R |
| frmtmb_gev_xi_nonregular (sub) | own, cert_edge | test-family-fitend.R |
| frmtmb_frechet_nu_near_edge (sub) | own, cert_edge | no fit case; class vector in test-cert.R; no test named it in 0.88.0, 0 corpus draws |
| frmtmb_gev_xi_edge (sub) | own, cert_edge | as above |
| frmtmb_gev_xi_near_edge (sub) | own, cert_edge | as above |
| frmtmb_latres_dispersion (sub) | own, cert_edge | as above |

The five rows without a fit case are the classes dcert listed as named by
no test (dcert-findings section 3) and fired on no corpus draw (6.1).
I did not construct a fit for them. Their raise sites are each one
`cert_say(..., cert = )` call; test-cert.R checks the class vector of
every reason in the table, as a warning or message and as an error.

### Lane flat's notes, and what a user sees

- `cert_flat_check()` is called without `hess`. Only `flat = TRUE` gives
  a verdict (level "undetermined", one `frmtmb_cert_undetermined`
  warning naming `pars`; a name brms has none for stays the confint()
  name, as "theta_5, theta_6", which the sentence reads with).
- `run = FALSE` with a source named (a Jacobian too asymmetric,
  "not computable") and `run = TRUE` with a ratio below -1e-6 or -Inf
  (indefinite, or a diagonal entry at or below 0) give no verdict alike:
  the level, the conditions, `fit$cert$scope` (the flat test listed among
  the checks, since it was attempted) and the summary line are the same.
  Only `fit$cert$evidence$flat` differs (`run`, `ratio` kept as it is),
  and diagnose() prints "flat test not computable here (richardson, ...)"
  against "flat test ratio -0.126 (...)". So on d-gau1e5-sdzero, where
  lane flat measured 3 of 5 draws run (ratio -0.126) and 2 not, a user
  sees the same verdict and summary line on all 5. test-cert.R pins it
  (mocks for both, compared field by field). The stub (source NA) lists
  no flat check.

## Suites

Driver 1 (`dev/cert-out/all.log`, 583 files one per process; sessions in
`dev/cert-out/sessions/`): every extension file fail 0; extension
sessions all fail 0 warn 0. Core: 6 files failed (11 expectations) and
one escaped warning, the same 11 and 1 in the core session. All are this
lane's, each fixed (driver 2 reruns them):

| file | test | cause | fails on rellib-r29 | fix |
|---|---|---|---|---|
| test-arg-refusal.R | no registered S3 method has a `...` it never touches | new `print.frmtmb_certificate()` | no (method is new) | `frm_check_dots(...)` |
| test-bracket-access.R (2) | no core file reads a hazard container with `$` | `pars$gradient` in check_convergence() | no | `pars[["gradient"]]` |
| test-cert.R | flat ratio -Inf is not a check | the build installed before the edit | n/a (new test) | reinstall; then lane flat's note changed the rule (above) |
| test-latres.R (3) | a fit at a limit of its latent residual says so | the latres limit (edge) is folded into the fit's convergence warning: design section 4 precedence | no | read the edge reason from the message or the warning |
| test-latres.R | a coefficient that lost its value beside a chain is named | same | no | read messages and warnings |
| test-mo-coding.R | a gap fit ... warns in get_vcov() (allow_boundary require) | the boundary is inside the warning (section 4) | no | assert the reason "boundary" in any condition |
| test-review-v29.R (2) | a boundary correlation reports NA bounds | same, under suppressWarnings() | no | count the reason inside the suppression |
| test-nl-family.R (warning) | a fit that is not on a saddle comes back as it was | `frmtmb_nl_local` is a warning (design section 6) | no | allow its text |

No test was loosened: each still asserts the verdict, at the condition
the design now gives it.

Leaks: 50 LEAK lines in the core session. 10 are lane flat's base
session's 10, word for word (`grep -Fxf`). 39 are "[with load of a Stan
model (rstan)]" globals and 1 is "envvars ... [with load of callr
nleqslv processx]" (test-brms-agreement.R): this session ran with
FRMTMB_BRMS_FIT_TESTS=true, so the brms fits compiled (lane flat's base
session skipped 253 tests). Untagged LEAK lines: 0.

## What R1 does not do, and what R2 must change

- No start check: T3's `scope$means` is "local" in R1. R2 sets it to
  "searched", adds "starts" to `scope$checks`, raises
  `frmtmb_cert_moved` from route B (the class is defined, nothing raises
  it yet but the seven start paths), and rewrites the T3 paragraph of
  `?frmtmb-certificate`, `?frm` (`start`, RE3.0), the vignette's step 4
  and `grad_tol` (add `starts`, design claim 7).
- `cert_tier()` is computed from dcert's table in R/cert.R; R2 replaces it
  with the registry `tier` field.
- The flat test is lane flat's; this lane wired the stub. With the real
  test, an undetermined verdict does not set the named parameters' SEs to
  NaN (design section 4 says "Their SEs are NaN"): the consolidation or
  lane sedrop decides whether `se_explain()`/the SE drop reads `pars`.
- Design claim 4 (R3) and claim 6 (lane hmmst) are not touched.
- Review item D2 (a non-zero code at a measured maximum read "short"
  while its warning said "at the maximum") is replaced by the user's
  decision of 2026-12-10 (section "D2, the user's decision", below), and
  the code warning's clause no longer claims the maximum (section
  "After driver 4").
- The gp() warning form with no short term ("the fitted field and its
  predictions hold", a prior on lscale) is "undetermined" (reason
  `gp_basis_undetermined`), a recorded deviation from the class table,
  approved by main in punch round 1 (review D3): the text says the data
  determine sdgp^2 times the product of the length scales and not each
  one, which is the definition of "undetermined", not a stop short of the
  maximum. gp_basis_message() already splits its hits into `short` (the
  likelihood still rises) and the rest; the warning is "short" when any
  hit is short.

## Punch round 1 (review dev/reviews/2026-12-10-cert.md)

1. `cert_tier()`: a `mo()` term is T3 (dcert's table: each sign of the
   scale has its own maximum). test-cert.R: `y ~ mo(m)` is T3.
2. `cert_tier()`: T1 only when `cert_prior_concave(fit$prior)`. The prior
   kinds of `parse_prior_dist()` (R/priors.R): normal, student_t, cauchy
   (parsed as student_t with df 1), exponential, logistic, gamma,
   inv_gamma, beta, uniform, lognormal, lkj, dirichlet, and "" or a bound
   alone (flat). Log-concave: flat or bound, normal, exponential,
   logistic, uniform. Shape-dependent: gamma (log-concave for shape >= 1),
   beta (both shapes >= 1), dirichlet (every alpha >= 1), lkj (eta >= 1);
   each is read from the parsed shape and is T1 only above the bound.
   Not log-concave: student_t and cauchy (any df), inv_gamma, lognormal,
   and any kind the function does not know. The concavity is judged in
   the parameter the density is written on, as dcert's row states it.
   test-cert.R: normal and logistic keep T1, cauchy, student_t and
   gamma(0.5, 1) on sigma give T2, gamma(2, 1) keeps T1, beta(0.5, 2) and
   lognormal are not concave.
3. D3: above (gp_basis_undetermined).
4. The short reasons raised outside check_convergence() do not suspend
   the SE analysis; as in 0.88.0. LOW item filed (Backlog lines). R2.
5. Provenance: "design section" removed from test-latres.R,
   test-mo-coding.R, test-review-v29.R, test-nl-family.R; "lane-measured"
   from R/cert.R. Wider scan `dev/cert-prov.sh` (log
   `dev/cert-out/prov.log`): `dev/`, design section, design-cert, dcert,
   dsynth, d089, round R1, "lane " and "lane-", backlog, and British
   spellings (analys, behaviour, colour, -ise forms, centre, favour,
   catalogue, modelling, labelled, travell, licence) in every changed or
   new shipped file against bb39de74: no count rose ("PROV SCAN DONE"
   alone).
6. "analysed" to "analyzed" in R/cert.R (the Rd is regenerated at the
   install); the scan also looks for other British spellings.
7. Old class names in comments: R/autoscale.R (the lossy joint covariance
   warning) and R/fit-restart.R (`fit$cache$conv_at_max`).
8. test-cert.R's SE-level stop test uses `mo_flat_data()` (a mo() term
   whose middle category no row holds), which surely loses an SE, and
   asserts `frmtmb_cert_se` and the reason "lost_se". The four edge stop
   classes on rellib-r29 (`dev/cert-stop.R`, log
   `dev/cert-out/stop-base.log`): every one is
   `frmtmb_error,error,condition`, with no class of its own:

<!-- gen:stop-base -->
```
frmtmb 0.88.0 C:/Users/adf44/source/r/rellib-r29/frmtmb 
group sd at 0: frmtmb_error,error,condition
negbinomial at its poisson limit: frmtmb_error,error,condition
approximate gp() at its white limit: frmtmb_error,error,condition
exact gp() at its white limit: frmtmb_error,error,condition
done
```
<!-- /gen:stop-base -->

9. NEWS: the importance-rounds warning's class (BREAKING bullet), "not
   positive definite" no longer suspending the SE check, and a folded
   subclass losing its class (in the BREAKING edge bullet).
10. The CLOSED line of the gp() "Boundary fit" item is marked pending the
    merged build with lane flat's R/cert-flat.R.
11. Driver 3 (`dev/cert-driver3.sh`, log `dev/cert-out/driver3.log`)
    reinstalled and ran the 14 touched files (all fail 0, warn 0;
    test-cert.R 689 passes); it was stopped during its sessions for the
    user's D2 decision. Driver 4 replaces it (below).

## D2, the user's decision (2026-12-10)

The user decided: a non-zero optimizer code at a measured maximum is
certified, as "false convergence (8)" already was. Implemented in
`check_convergence()` by dropping the code-8 message test from the rule
and keeping the rest of it unchanged. "Measured at the maximum" is
exactly the rule code 8 used, with no new threshold:

- a Newton step from the stop (`conv_headroom()`) gains at most
  `min(conv_at_max_tol = 2e-5, grad_tol)`, counting what the directions
  too flat for the quadratic model could hold (`flat_bound`);
- not an `importance =` fit and no exact `gp()` block (whose Newton step
  does not see the marginal's ridge);
- no other verdict of `check_convergence()` (gradient, separation,
  sawtooth, ...), and every standard error finite
  (`conv_se_all_finite()`).

Then the code's warning is not raised, `fit$cache$conv_at_max` is set
(the certificate's `evidence$at_max`), and the level is what the other
checks give: certified, or certified edge where a boundary stop
(`se_boundary_stop()`) already explains the code. A code whose
measurement fails (gain above the bound, curvature unusable) or does not
run (importance, an exact gp()) stays "short".

Tests (test-cert.R, "a non-zero code measured at the maximum is
certified"): the reviewer's fixture (120 columns plus `(1 | g)`, seed 21,
nlminb's code 1 "(9)", Newton gain 2.89e-6), 5 ulp draws (each fit takes
seconds, so skip_on_cran()): no warning, level certified or edge, no
"code" reason, `at_max` TRUE and the gain at most 2e-5 where the code is
not 0, and code not 0 on the unperturbed draw. The absent case: a code-9
report of a poisson stop really short (two iterations from c(-3, 3)), 20
ulp draws: level short, reason "code", `at_max` FALSE, one
`frmtmb_cert_short` warning. Run: test-cert.R 807 passes, test-se-conv.R
58, fail 0 (`dev/cert-out/d2.log`).

Driver 4 (`dev/cert-driver4.sh`, log `dev/cert-out/driver4.log`, last
line "DRIVER4 DONE", or "DRIVER4 STOPPED" if a draw the corpus calls
short lost its short warning): the [JOIN] sample again
(`dev/cert-out/sample`; the run before D2 kept as
`dev/cert-out/sample-preD2`), scored (`dev/cert-out/score2.log`) and
compared draw by draw with the run before D2 (`dev/cert-d2-diff.R`,
`dev/cert-out/d2-diff.log`, with each changed draw's corpus gap); then
22 touched or D2-sensitive test files one per process, the 8 extension
sessions and the core session.

## Needs the user

- Deviation, recommendation keep: an edge verdict folded into a
  not-certified warning keeps its own text after the sentence that says
  it does not certify the fit (the design asks only that the parameters
  be named). Reason: separation and asym_laplace texts carry the remedy.

## Backlog lines

Under "A non-zero optimizer code next to separation silences the SE check
for every parameter.":
  CLOSED in round R1 (lane cert): separation is an edge and no longer sets se_explained; the code-9 report gives separation and the group boundary on 20 of 20 draws (0.88.0: separation only), test-cert.R
Under "A \"Boundary fit\" message certifies gp() fits that are short of their maximum, and is their only signal.":
  CLOSED in round R1 (lane cert), PENDING the merged build with lane flat's R/cert-flat.R: an edge on a fit that is not certified is not said on its own; with a measured flat test d-gp-hbypois is undetermined on 20 of 20 draws with no edge message; with this lane's stub it stays "certified, edge", so the close holds only once the consolidation reruns d-gp-hbypois on the merged build
Under "The main fit-correctness warnings carry no class of their own.":
  CLOSED in round R1 (lane cert): the lost-SE, not-PD and failed-Hessian warnings are frmtmb_cert_se, the nonlinear alias warning frmtmb_cert_undetermined, the importance-rounds warning frmtmb_cert_short; the family fit checks, warn_nonfinite_cov() and solve_joint_precision() keep no class (out of R1's list)
Under "`diagnose()`'s \"No convergence problems detected\" and `frm()`'s verdict can disagree.":
  CLOSED in round R1 (lane cert): diagnose() prints the certificate, the same verdict frm() raised, in place of the line
Under "`?frm` says the SE check always runs at the fit.":
  CLOSED in round R1 (lane cert): `se` says when the check waits and that a short stop keeps sdreport()'s SEs
Under "The diagnostics vignette reads `frm_allfit()` agreement as evidence.":
  CLOSED in round R1 (lane cert): step 4 says agreement shows a local maximum, not the highest; step 7 says the gain is local

New items (section "Filed in round R1", subsection "From lane cert"):

- LOW. **A short verdict raised outside check_convergence() does not
  suspend the SE analysis.** Design section 4 says the SE level does not
  use the SE analysis at a stop that is not certified, but only
  check_convergence()'s short reasons set `se_explained =
  "convergence"`. The short reasons raised by the nonlinear restart and
  pole paths (nl_pole, nl_pole_wall, nl_pole_carried, nl_pole_refused,
  nl_saddle, nl_local, nl_multistart_unsettled), the gp() white-limit
  warnings (gp_basis_short, gp_white_short) and elf_scan_late()'s
  laplace_sawtooth leave it on, so an SE warning can fire beside them.
  0.88.0 behaves the same (those classes never set the flag). Found by
  the review of round R1 (lane cert, reading). For R2.

## Commit message

frmtmb: the certificate of a fit, one condition per level

Every fit frm() returns carries fit$cert (level, reasons with the
parameters each names, the scope of "certified" for the model's tier, the
number of every check), as the design of round d089 (section 4) specifies.
The verdicts of a fit are taken as their checks raise them and said once
at the end of the fit, one condition per level, condition type and own
class, of class frmtmb_cert_<level> and frmtmb_cert. summary() and print()
give the level in one line; diagnose() prints the certificate in place of
"No convergence problems detected", which needed code 0.

BREAKING: 27 classes renamed into frmtmb_cert_short, _undetermined, _se,
_edge and _moved, frmtmb_converged_at_max removed (a stop measured at the
maximum is certified and says nothing; evidence at_max keeps it), 7 kept
as their own class in front of frmtmb_cert_edge (the class table of the
design). frmtmb_nl_local and frmtmb_nl_pole_refused become warnings.
By the user's decision of 2026-12-10 a stop with any non-zero code is
certified where code 8 was: a Newton step gains at most min(2e-5,
grad_tol) counting flat directions, nothing else warned, every SE
finite. The reviewer's fixture (120 columns plus (1 | g), seed 21, an
evaluation cap at a Newton gain of 2.89e-6) is certified with no
warning; a code-9 report of a stop two iterations short stays short on
20 of 20 draws. The
lost-SE, not-positive-definite and failed-Hessian warnings become
frmtmb_cert_se and the nonlinear alias warning frmtmb_cert_undetermined.
Under check_se = "stop" an edge or SE error keeps its class; 0.88.0 lost
it for a group sd at 0, a family limit and both gp() white limits.

Precedence. Separation explains a non-zero code, so it no longer sets
se_explained = "convergence": lane dcert's run R1 (seed 2028, code-9
report, 20 ulp draws) said separation only on 20 of 20 draws on 0.88.0,
and now says separation and the group sd's boundary on 20 of 20. An edge
on a fit that is not certified is not said as an edge: the not-certified
warning names the edge parameters and keeps the edge text after a
sentence that says it does not certify the fit. On d-gp-hbypois draws
0..19 (short by 1.621, only the gp() "Boundary fit" messages on 0.88.0)
a measured flat test (ratio 1.35e-08 on 20 of 20) makes the fit
undetermined with no edge message.

The flat-direction test is called on every fit with outer parameters
(R/cert-flat.R is a stub here; its own lane writes the test). Its
verdict is read only from flat = TRUE; a test that ran on an indefinite
Hessian and one it could not compute read the same in the certificate's
level, scope and summary line, so a few ulps cannot flip them.

The tier of a model (T1, T2, T3, U, NC) is computed from its families,
links and structures by one function the registry tier replaces later.
R1 runs no start check, so T3's "certified" reads "local".

Measured: the design's [JOIN] sample (DEFECT draws 0 to 4, every
CONTROL at draw 0, 356 draws) gives the same outcome class on every draw
as the 0.88.0 baseline, 0 of 151 controls warned. frm() time on the 151
controls, both builds back to back in alternating order: 24.227 s
against 24.477 s summed (0.99), timing control frm_a/frm_b 1.01 and 0.98.

Docs: ?frm (se, the silent misses, RE3.0), ?frmtmb_control (grad_tol,
the class names), the diagnostics vignette (the certificate, steps 4 and
7), ?frmtmb-certificate, ?frmtmb-conditions, ?frmtmb-gp.

## Second run (driver 2)

`dev/cert-driver2.sh`, log `dev/cert-out/driver2.log` (last line
"DRIVER2 DONE"), started 2026-12-10 by PowerShell Start-Process, Windows
PID 119736 (launcher 120752): reinstall; the 8 fixed or changed files one
per process (all fail 0, warn 0: arg-refusal 125, bracket-access 36,
cert 543, latres 305, mo-coding 166, review-v29 187, nl-family 341,
se-conv 58 passes); test-cert.R and test-se-conv.R under OpenBLAS 0.3.26
and 0.3.32 with LAPACK; R CMD check --as-cran of frmtmb, frmtmb.sample,
frmtmb.spatial, frmtmb.survival (dev/cert-check/); the core session.
test-cert.R gained one test after the per-file rerun started (the class
vector of every reason); the OpenBLAS runs, the check and the session run
it.

Provenance grep: every modified or new shipped file (git status minus
dev/) against bb39de74 for `dev/`, `dcert`, `dsynth`, `d089`, `round R1`,
`lane `, `backlog`, `design-cert`: no count rose.

### Driver 2 results

<!-- gen:driver2 -->
```
2026-12-10 00:09:22 OpenBLAS 0.3.26 lapack: RESULT test-cert.R pass= 671 fail= 0 err= 0 skip= 0 warn= 0 
2026-12-10 00:09:28 OpenBLAS 0.3.26 lapack: RESULT test-se-conv.R pass= 58 fail= 0 err= 0 skip= 0 warn= 0 
2026-12-10 00:10:27 OpenBLAS 0.3.32 lapack: RESULT test-cert.R pass= 671 fail= 0 err= 0 skip= 0 warn= 0 
2026-12-10 00:10:33 OpenBLAS 0.3.32 lapack: RESULT test-se-conv.R pass= 58 fail= 0 err= 0 skip= 0 warn= 0 
2026-12-10 01:32:36 check: Status: 1 NOTE Status: 1 NOTE Status: 1 NOTE Status: 1 NOTE 
2026-12-10 02:52:35 session: SESSION frmtmb forward files=379/379 pass=34616 fail=0 err=0 skip=15 warn=0 leaks 50 untagged 0
```
<!-- /gen:driver2 -->

- test-cert.R: the per-file rerun (`dev/cert-out/fix.log`) counted 543
  passes because it read the file before the test "every reason is raised
  with the class vector of its level" was added (42 reasons times 3
  expectations, plus 2: 128). The OpenBLAS runs and the session read the
  current file: 671 (543 + 128). 671 is current.
- R CMD check --as-cran (`dev/cert-check/<pkg>/check.log`): Status 1 NOTE
  on frmtmb, frmtmb.sample, frmtmb.spatial and frmtmb.survival; each NOTE
  is "checking HTML version of manual ... Skipping checking math
  rendering: package 'V8' unavailable" (V8; none other).
- Core session (`dev/cert-out/sessions/frmtmb-2.txt`): 379/379 files,
  pass 34616, fail 0, err 0, skip 15, warn 0. 50 LEAK lines: lane flat's
  base 10 word for word, 39 "[with load of a Stan model (rstan)]", 1
  envvars "[with load of callr nleqslv processx]"; untagged 0.
- Extension sessions (driver 1): all fail 0, warn 0.

## Questions from other lanes

### Lane sedrop: separation beside code 1 short of the maximum

`dev/cert-weak.R` (copy of `frmtmb-wt-sedrop/dev/sedrop-weak.R`, scales
1e6, 1e7, 1e8, 5 ulp draws each), logs `dev/cert-out/weak-lane.log`,
`dev/cert-out/weak-base.log`. At normal(0, 1e7) on z:

lane:

<!-- gen:weak-lane -->
```
scale 1e+07 k 0 code 1 z 776.01 ref 968.11 w=[frmtmb_cert_edge{separation}] m=[] level=edge reasons=separation
scale 1e+07 k 1 code 1 z 776.01 ref 968.11 w=[frmtmb_cert_edge{separation}] m=[] level=edge reasons=separation
scale 1e+07 k 2 code 1 z 776.01 ref 968.11 w=[frmtmb_cert_edge{separation}] m=[] level=edge reasons=separation
scale 1e+07 k 3 code 1 z 776.01 ref 968.11 w=[frmtmb_cert_edge{separation}] m=[] level=edge reasons=separation
scale 1e+07 k 4 code 1 z 776.01 ref 968.11 w=[frmtmb_cert_edge{separation}] m=[] level=edge reasons=separation
```
<!-- /gen:weak-lane -->

0.88.0:

<!-- gen:weak-base -->
```
scale 1e+07 k 0 code 1 z 776.01 ref 968.11 w=[frmtmb_separation] m=[]
scale 1e+07 k 1 code 1 z 776.01 ref 968.11 w=[frmtmb_separation] m=[]
scale 1e+07 k 2 code 1 z 776.01 ref 968.11 w=[frmtmb_separation] m=[]
scale 1e+07 k 3 code 1 z 776.01 ref 968.11 w=[frmtmb_separation] m=[]
scale 1e+07 k 4 code 1 z 776.01 ref 968.11 w=[frmtmb_separation] m=[]
```
<!-- /gen:weak-base -->

On this lane's build alone the code-1 stop 192 short (z 776 against 968)
is level "edge" with the separation warning only, as 0.88.0 gives the
separation warning only: `check_convergence()` still returns at
separation when the code is not 0 (separation explains the code). Not
changed here, on purpose: without a prior the maximum is at infinity, and
a Newton or code verdict beside every separation would make every
separated fit "short" and hide its edge. The case is a proper prior,
where lane sedrop removes the separation verdict (design section 6);
with no separation verdict `check_convergence()` reads the code and the
Newton gain, so the merged build should give level "short". The
consolidation must run `dev/cert-weak.R` (or sedrop's script) on the
merged build and see "short" at 1e7 and 1e8 and "certified" or "edge" at
1e6 (code 0, z 778.47 against 777.55). If sedrop's verdict keeps
separation under such a prior, the answer is "edge" and that is a defect
to file, not a cert change.

### Lane nestq: `frmtmb_quad_unsettled` moved into fit_assembled()

`frmtmb_quad_unsettled` (and `frmtmb_quad_runoff`) are KEEP in the design's
class table (no quadrature case in the corpus): not renamed, not a
certificate reason. Raised by `frm_warning(..., class =
"frmtmb_quad_unsettled")` inside `fit_assembled()`, it runs inside
frm()'s `cert_collect()`, which passes every condition that is not a
pending certificate condition through unchanged, in its order. The
consolidation needs no routing. One consequence to note: such a fit can
warn that its stop is unsettled while `fit$cert$level` reads
"certified"; mapping it to a "short" reason (a row in `cert_reasons` and
`cert_signal(qf$msg, "quad_unsettled")`) would be a class change the
design's table does not make, so it is left to a later round.

## After driver 4

Driver 4 (`dev/cert-out/driver4.log`, DRIVER4 DONE). The [JOIN] sample
on the D2 build (`dev/cert-out/score2.log`, `dev/cert-out/d2-diff.log`):
0 draws worse than 0.88.0, 0 of 151 controls warned, and 0 draws whose
conditions or outcome changed against the run before D2 (so no draw's
level changed by the rule, and CERTIFIED-SHORT 0). The 22 files fail 0.
Sessions on wt-cert-lib: the 8 extensions fail 0; core 379/379, pass
34751, fail 1.

- The core fail: test-quad-escape-record.R, "a restart back on the point
  does not veto an abandoned one", required the code-1 warning of the
  escape's abandoned point. Under D2 that point is measured at the
  maximum and certified with no condition, so the warning is gone: the
  test pinned 0.88.0's warning, which the user's D2 decision changes. It
  is not order-dependent (the same fit alone), and it passes on
  rellib-r29 and before D2 (driver 1: per file and in the session, 22
  passes). The test now asserts that the verdict and the level agree: a
  code-1 warning with level "short", or no warning with `at_max` and no
  "code" reason. 23 passes (`dev/cert-out/e.log`).
- The untagged LEAK lines (eam 1, ode 6, sample 1) are all tagged
  "[extension session state]" (`frmtmb.eam::gd_cache`,
  `frmtmb.ode::ode_failure_log`, `frmtmb.ode::ode_warned`), which
  run-session.R uses for a once-per-session cache of an extension (its
  header). Each is word for word in the pre-D2 sessions of driver 1
  (`dev/cert-out/sessions/frmtmb.eam.txt`, `frmtmb.ode.txt`,
  `frmtmb.sample.txt`). Lane flat's logs hold no extension session to
  compare with. None comes from this lane's code: the caches are the
  extensions' own, which this lane does not touch.
- The at-maximum clause (review item 4): the code warning is raised only
  where the stop is not certified, so `conv_headroom_clause()` no longer
  says "so the estimates are at the maximum". Within `grad_tol` it says
  what was measured: the Newton gain, that the standard errors are
  judged as for a converged fit, and that the stop is not measured to be
  the maximum (which needs a gain of at most min(2e-5, grad_tol), no
  other verdict and every SE finite). Tests that read the old phrase now
  read "judged as for a converged fit" (test-se-conv.R, test-se-limit.R,
  test-cdfs.R, test-se-reparam.R). New test in test-cert.R: a gaussian
  fit moved off its maximum by a Newton gain of about 1e-4 (above 2e-5,
  within grad_tol), code 1, 20 ulp draws: level short, no condition with
  "at the maximum", the "judged as" clause present. test-cert.R 927
  passes (`dev/cert-out/e.log`).

Driver 5 (`dev/cert-driver5.sh`, `dev/cert-out/driver5.log`, last line
"DRIVER5 DONE"): the 6 changed files one per process and the core
session.
