# Lane quadanchor (round of 2026-11-22): the one-block rule's anchor

Base 00c68f48 (frmtmb 0.84.0, rellib-r23). Worktree
`frmtmb-wt-quadanchor`, library `wt-quadanchor-lib`. This file is the
record if the report does not arrive.

## Summary

- 5259 (MEDIUM, silent-wrong): reproduced on rellib-r23 (156 of 189
  sweep fits more than 1e-3 off the exact log-likelihood, 57 silent;
  23 of 42 run-off SYMSMALL/WEAK fits silent under the reference BLAS).
  Cause measured: TMB's `dx = 1` calibration cannot tape a rule at a
  wall (alpha past about 1e5). Change: restarts ranked by rules taped at
  their ends, a run-off restart pulled back to the point of its run a
  rule taped there reads highest, and `frmtmb_quad_unanchored` where no
  rule tapes at the estimate. After: 16 of 189 off by more than 1e-3,
  1 silent (1.6e-3, the rule's own error, item 5836's). Cost: run-off
  fits about ten times slower (median 25 s against 2.4 s).
- 5285 (MEDIUM): `pnorm_log_tape()` in `skew_normal()`; bitwise
  identical value, first and second derivative inside |alpha z| <= 1000.
- 5128 (MEDIUM): the inferred cause (width step) refuted; the measured
  cause is the kinks. Breakdown now class `frmtmb_quad_kinked` with a
  true message; the breakdown itself refiled (MEDIUM).
- 5774 (LOW): `se_limit_ranges()` reads `se_probe_fn()`.
- 5277 (LOW): diagnosed (the stall's rule read at run-off ends); 5 of
  189 before, 0 after; no separate change.
- ubuntu-next of 2026-11-23: success.
- Bump: minor (BREAKING behavior in quadrature fits and skew_normal()'s
  density). Floors: none change (no extension calls the changed
  functions; extensions reach them through core at run time).

## Instruments

- `dev/quadanchor-run.sh <ref|0.3.26|0.3.32> <log> <script> [args]`: one
  R process under the reference BLAS or an OpenBLAS build of
  `dev/ciharden-openblas.sh <ver> lapack`; log
  `dev/quadanchor-log/<log>.txt`.
- `dev/quadanchor-probe.R <lib|base> <case> [k...]`: the three skew
  normals of item 5015 (`alphax`, `symsmall`, `weak`, the data of
  `dev/quadesc-probe.R`), response times `1 + 2e-15 * k`, fitted with
  `quadrature = TRUE` from alpha's stall. Per fit: the reported
  log-likelihood, the exact marginal log-likelihood at the reported
  estimate, the difference, every warning class.
- Exact: one integral per group by `stats::integrate()` (rel.tol 1e-11)
  between the rows' walls `y - mu`, where a large alpha cuts the
  integrand off. No rule, no Laplace step.
- `dev/quadanchor-sweep.sh <lib|base> <tag>`: k = 0..20, three cases,
  three BLAS builds, two R processes; summary
  `dev/quadanchor-sweep-sum.R <tag>`. "Wrong" is a reported value more
  than 1e-3 from the exact one; "silent" is a fit with no warning.
- `dev/quadanchor-trace.R <lib|base> <case> <k>`: one fit with every
  optimizer run from a given start, every escape call and every score
  call logged, each with the exact value at its end.

## 1. Item 5259 reproduced on rellib-r23

`bash dev/quadanchor-sweep.sh base before`, summary
`sum-before.txt`:

    0.3.26-alphax fits 21 wrong 11 wrong_silent  0 diff -0.0001..+0.5477
    0.3.26-symsmall fits 21 wrong 21 wrong_silent  6 diff +0.2653..+0.2665
    0.3.26-weak fits 21 wrong 21 wrong_silent 11 diff +0.4424..+0.4430
    0.3.32-alphax fits 21 wrong 11 wrong_silent  0 diff -0.0001..+0.5477
    0.3.32-symsmall fits 21 wrong 21 wrong_silent  6 diff +0.2653..+0.2665
    0.3.32-weak fits 21 wrong 21 wrong_silent 11 diff +0.4424..+0.4430
    ref-alphax fits 21 wrong  8 wrong_silent  0 diff -0.0003..+0.5476
    ref-symsmall fits 21 wrong 21 wrong_silent 10 diff +0.2654..+0.2665
    ref-weak fits 21 wrong 21 wrong_silent 13 diff +0.4422..+0.4430
    TOTAL fits=189 wrong=156 wrong_silent=57

Silent k (no warning at all, reported value 0.27 to 0.44 high):

    ref     SYMSMALL 0,1,2,5,7,10,13,14,15,19
            WEAK 0,1,3,4,5,6,7,8,10,12,14,18,20
    0.3.32  SYMSMALL 3,5,8,11,17,18             WEAK 1,2,3,5,6,8,9,10,11,12,16
    0.3.26  the same k as 0.3.32

So under the reference BLAS 23 of the 42 SYMSMALL and WEAK fits are
silent, as the triage row says; 17 of 42 under each OpenBLAS build. The
wrong ALPHAX fits all warn, but only of the optimizer's code or the
gradient, which says nothing of the value. Every SYMSMALL and WEAK fit
ends with alpha between 1.7e5 and 1.3e7.

## 2. Why the rule cannot be anchored at a run-off alpha

`dev/quadanchor-diag.R base symsmall 0` (log `diag-sym0.txt`): along the
estimate's alpha ray (other parameters held), a rule taped at each point
against the exact value:

    alpha 1e+01 rule -85.6296378  exact -85.629638
    alpha 1e+02 rule -85.19570819 exact -85.195708
    alpha 1e+03 rule -85.19176911 exact -85.191769
    alpha 1e+04 rule -85.19182905 exact -85.191827
    alpha 1e+05 rule -85.1883     exact -85.191828
    alpha 1e+06 rule NaN          exact -85.191828
    alpha 1e+07 rule NaN          exact -85.191828

(The Laplace approximation reads -86.84 to -160.50 on the same points.)
The exact likelihood is level from alpha about 1e3 (the half-normal
limit), and the frozen rule anchored at alpha = 0 reads -84.9254 there.

The cause is TMBad's calibration (`logIntegrate_t::rescale_integrand()`,
TMB 1.9.25 `graph_transform.hpp`): the mode search and the width use
differences with a step `dx = 1`, halved only when the curvature is not
finite. A large alpha puts a wall at each row (`u = y - mu`, width
about sigma / alpha) at or next to the integrand's mode, the step
crosses it, the curvature reads about alpha^2, and the width about
1 / alpha. The adaptive integral over the rescaled variable is then
about alpha times wider than its unit: accurate at 1e4, 3.5e-3 off at
1e5, NaN at 1e6. `dx` cannot be set from an RTMB spec (TMB-7), so no
anchoring of TMB's rule can read these points.

`dev/quadanchor-floor.R base symsmall 0 -1000` (log
`floor-clamp-sym0.txt`): the clamped skew-normal density of section 4
does not change this; the rule is still NaN from 1e6.

The exact instrument against a 2e6-point trapezoid rule over +-14 group
sds that knows nothing of the walls (`dev/quadanchor-exactcheck.R`, logs
`exchk-ax.txt`, `exchk-sym.txt`):

    SYMSMALL k 0 base, alpha 9.36e6: integrate -85.19182766,
      trapezoid -85.19183772
    ALPHAX k 2 lane, alpha (5919, -16443): both -85.03930670
    ALPHAX k 0 lane, alpha (1.9e8, -5.6e8): rel.tol 1e-11 -85.10778844,
      1e-8 -85.10780533, trapezoid -85.10593141

So the instrument resolves 2e-5 at the hardest point, far inside the
1e-3 that "wrong" means. quadesc's 20001-point trapezoid read 3.4e-3
low at SYMSMALL k = 0 (-85.195206). The ALPHAX OpenBLAS and the
remaining WEAK runs of the lane's sweep use rel.tol 1e-9 (a few points
took minutes at 1e-11).

## 3. Item 5285: the skew normal's NaN gradient

RTMB 2.0's derivative of `pnorm(x, log.p = TRUE)` on the tape
(`dev/quadanchor-pnorm.R`, `dev/quadanchor-pnorm3.R`; logs `pnorm.txt`,
`pnorm3.txt`), against the Mills-ratio series:

    x          RTMB derivative   true
    -3.0e+12   1.000000e+00      3.000000e+12
    -4.46e+09  1.000000e+00      4.460000e+09
    -1.0e+09   1.000000e+00      1.000000e+09
    -1.0e+08   6.565997e+07      1.000000e+08
    -1.0e+07   9.990923e+06      1.000000e+07
    -1.0e+06   9.999802e+05      1.000000e+06
    -1.0e+04   1.000000e+04      1.000000e+04
    4001 log-spaced points of |x| in [1e2, 1e16]: lower side non-finite
      at 155 (from -3.12e9 to -2.62e14), upper side at 0

Change (`R/families.R`): `skew_normal()`'s density is
`skew_normal_lpdf()`, dskewnorm2()'s operations in its order, with
`log Phi(alpha z)` from `pnorm_log_tape()`: RTMB's `pnorm(log.p = TRUE)`
read at `e = min(max(w, -1000), 1000)`, and below -1000 continued with
`-(w^2 - 1000^2) / 2 - log(w / -1000)`. Above 1000 the value is already
-0 and the derivative 0. Its derivative on the lower side matches -x to
1.0e-4 relative over the whole scan (the next term, 1 / x^2) and is
finite at every point.

Inside [-1000, 1000] the value, the first and the second derivative are
RTMB's to the last bit: 40003 points (20000 uniform on [-1000, 1000],
20000 normal with sd 3, the two ends and 0), every value and first
derivative identical, 2000 of 2000 second derivatives identical
(`pnorm.txt`). That took one construction detail: the shift `w + cap`
must be ONE tape node. Written twice, as the probit link's `logit_eta`
writes `-cap - eta` (`R/links.R`), the two halves of its adjoint reach
`w` on either side of the density's own adjoint, and 4396 of 10000
derivatives moved by an ulp (`pnorm2.txt`, variant "probit"; the
single-node variants "e_only", "e_de", "full", "ind" 10000 of 10000
equal). The probit's link is not changed here; its record already
allows 9e-10 relative.

The NaN of item 5285 is gone from the rule: SYMSMALL k = 0's frozen rule
(anchored at the stall) along alpha's ray, gradient NaN at alpha 3e7 on
both rellib-r23 and the lane's first build (lower clamp only), finite to
3e7 with both clamps (`dev/quadanchor-nangrad.R`, logs `nan-base.txt`,
`nan-lib.txt`, `nan-lib2.txt`). The upper clamp was needed: one row's
density on the tape (`dev/quadanchor-nanrow.R`, `nanrow2.R`) had a NaN
gradient at `alpha * z = 4.4e11` (u = -3.16e11, alpha 2) where every
piece alone was finite and RTMB's derivative at that x alone was 0.
After both clamps a row's gradient is non-finite only where its value is
-Inf or next to it (|u| of 1e154 and beyond, where `z^2` overflows; every
family's density does that).

## 4. Item 5259: the change

`R/fit.R`:

- `quad_fit()` returns `score(par)`: the objective at `par` by a rule
  taped there (`tape_at()`, the tape `quad_settle()` re-anchors with),
  NA where none tapes or its value is not finite. One call costs 1.26 s
  on ALPHAX (80 rows, 16 groups; `dev/quadanchor-cost.R lib alphax 9`,
  log `cost-lib-ax.txt`, minimum of 5 blocks; the fit's own objective
  evaluates in 8e-6 s).
- `escape_stationary(score = )`, passed by `fit_assembled()` on the
  rule's escape of a one-block quadrature fit only: the incumbent and
  every restart's end are compared by score, and the gain is read on
  that scale. Scored ends compete however each ended (the quadesc veto
  on abandoned restarts guards objectives read on the frozen rule, which
  scoring removes). An end with no score is replaced by the point of its
  run with the lowest score (`escape_pullback()`: the run's last point
  and those 1, 2, 4, 8, ... before it; `escape_track()` now records the
  run's points). A run with no such point, or whose point does not gain,
  keeps its end, on the frozen rule as before, only when no scored end
  gained. An incumbent with no score turns scoring off. Without `score`
  (the Laplace objective, the Laplace escape inside `quad_fit()`, the
  nested route) the comparisons are the old ones line for line.
- `quad_settle()`: when no rule tapes at the estimate it keeps `obj` and
  `opt` as before, records `opt$quad_unanchored = c(distance = )` (in
  the optimizer's units, from the frozen rule's anchor) and warns
  `frmtmb_quad_unanchored`; with `warn = FALSE` (the sd-up restart) it
  hands the message and its warner to the caller. Its "rejected" clause
  now also says "or ended where no rule could be taped".

Two builds came before this one, both measured and replaced:

- Score only, no pullback (sweep logs `sw-after-*`, summary
  `sum-after.txt`): every wrong fit warned (0 silent of 189), but every
  SYMSMALL and WEAK fit still reported the frozen rule's value, 0.27 to
  0.44 high, and on ALPHAX, where both restarts now run off (the NaN of
  section 3 no longer stops them), the frozen rule picked the end the
  exact value ranks lower: exact below rellib-r23 by more than 1e-3 on 8
  of 21 roundings under the reference BLAS (as low as -0.1205) and 3 of
  21 under each OpenBLAS build (`compare.txt`, `dev/quadanchor-compare.R`).
- A pullback that took the last point with a finite score (bisection,
  then a scan stopping at the first): SYMSMALL stayed on its stall, 2.0
  below, on 2 of 4 and 1 of 17 roundings (`t-lib3-sym.txt`,
  `stopped/sw-final-ref-symsmall.txt`): near where taping stops a rule
  can tape and read far too low.

`quad_keep_best()`'s part of the item ("the cold template's stall then
wins as stationary") is unchanged: the candidate it drops is a run-off
end (ALPHAX k = 9: the rule anchored at the Laplace escape's point runs
to alpha 1.1e6, exact -84.99664, its re-anchor not finite;
`tr-lib-ax9.txt`). The rule's escape now finds such ends by itself.

Cost: a run-off fit tapes many more rules. Fit time over the 189 fits
of section 7 (the probe's `time`, `frm()` alone): median 25.4 s (10.5
to 75.2) on the lane against 2.4 s (1.4 to 20.4) on rellib-r23. Where it
goes, one ALPHAX k = 9 fit on the build before the final one (same
pullback, scan stopped at the first finite score; `dev/quadanchor-prof.R
lib alphax 9`, log `prof-lib-ax9.txt`): 43.9 s, 38 rules taped, Rprof
shares MakeADFun 77 percent, escape_pullback 35, the fit-end check 38
(its probes tape rules too, `se_probe_fn()`); rellib-r23 fitted it in
3.8 s. Fits that never escape a stationary point pay nothing; one that
escapes and stays where rules tape pays one score per restart plus one.

## 5. Item 5128: asym_laplace() under quadrature

The item's inferred cause (TMB's width step at a piecewise linear log
density) is refuted. `dev/quadanchor-ald.R base 1:10` (logs
`ald-base.txt`, `ald-base-4to10.txt`), the g4 design of
`dev/alapse-quad.R`, rellib-r23:

- 9 of 10 quadrature fits break down (seeds 1 to 9); seed 10 fits,
  logLik -123.2882 against exact -123.2880, with
  `frmtmb_quad_unsettled` and both convergence warnings.
- At the Laplace warm start, and at the log sd where the exact marginal
  (other parameters held) is highest, the rule tapes, reads the exact
  marginal to 1.7e-4 or better on all 20 points (e.g. seed 1:
  -126.12959 against -126.1295, -124.4522 against -124.4523), and TMB's
  calibrated widths are 0.22 to 0.66 per group (its debug output): sane.
  Its gradient there is finite.
- `dev/quadanchor-aldtrace.R base 1` (log `aldtr-base-1.txt`): every
  rule optimization in `quad_fit()` raised "NA/NaN gradient evaluation"
  after 4 to 11 evaluations, at points with a finite value (118 to 131),
  the first of them 0.008 and 0.028 from the anchor in mu's two
  coefficients (0.8998, 0.6070 to 0.8918, 0.5787).
- `dev/quadanchor-aldgrad.R base 1` (log `aldgrad-base-1.txt`): the
  rule taped at the warm start, each coordinate moved by 1e-10, 1e-6,
  1e-3 and 0.1. Moving either coefficient of mu by 0.1 makes the value
  and the gradient not finite; sigma, quantile and the log sd by 0.1
  leave both finite. A gaussian() fit of the same data, the control,
  is finite at every move.

So the cause is the kinks: a group's integrand has one at each row's
`y - mu`, and TMBad's adaptive Gauss-Kronrod rule (its integral and its
derivative's) is finite where taped and not once mu's coefficients move
the kinks 0.1 against its frozen rescaling. Step 2's route does not
cover it: the rule's optimizer cannot take a step, so re-anchoring at a
restart's end is never reached. Route (a), fixed nodes, would be finite
but not accurate at a kink either.

Not a refusal before the fit: seed 10 fits with a value right to 2e-4,
and a refusal must be a proof. The change (`R/fit.R`) acts where the fit
has already broken down: `quad_breakdown_message()` names the cause for
a response whose family is in `ald_laplace_families` and whose mu reads
a random effect (`quad_kinked_mu()`), the error gets class
`frmtmb_quad_kinked`, and the message no longer says "Refit with
quadrature = FALSE: the Laplace approximation fits this model", which
was false there (check_ald_laplace() refuses it); it names
`quantile_elf()`. zero_inflated_asym_laplace() is included by its
density (the same piecewise linear term in mu), not by a run.

## 6. Item 5774: se_limit_ranges() reads the frozen tape

`R/se-check.R`, `se_limit_ranges()`: the level test reads
`se_probe_fn(fit)` (a rule taped at each probe under one-block
quadrature; `fit$obj$fn` otherwise, so no other fit changes) instead of
`obj$fn`. The test (`test-quad-anchor.R`, "se_limit_ranges() reads rules
taped at its probes") counts the probes `quad_reanchored_fn()` answers
away from the estimate on the poisson fit of item 4867 (a level whose
counts are all zero, `fc` at its limit): more than 0 on the lane, 0 on
rellib-r23. That is the structural form; the review of lane selimit2
measured that the ranges agree on quadseam2's run-off fits and differ
only past the range, so no behavioral case was built.

## 7. Item 5259: before and after, three BLAS builds

The lane's final build, `QA_EXACT_TOL=1e-9 bash dev/quadanchor-sweep.sh
lib final` (logs `sw-final-*`), against section 1's rellib-r23 sweep.
"wrong": reported minus exact above 1e-3 in absolute value; "silent": no
warning of any class. Generated (`sum-final.txt`, `compare-final.txt`):

    BLAS    case      before wrong/silent   after wrong/silent  after max|diff|
    ref     alphax     8 /  0                   4 /  0                  0.0089
    ref     symsmall  21 / 10                   1 /  0                  0.2664
    ref     weak      21 / 13                   1 /  1                  0.0016
    0.3.32  alphax    11 /  0                   3 /  0                  0.0258
    0.3.32  symsmall  21 /  6                   2 /  0                  0.0054
    0.3.32  weak      21 / 11                   0 /  0                  0.0002
    0.3.26  alphax    11 /  0                   3 /  0                  0.0258
    0.3.26  symsmall  21 /  6                   2 /  0                  0.0054
    0.3.26  weak      21 / 11                   0 /  0                  0.0002

Totals: before 156 wrong of 189, 57 silent; after 16 wrong, 1 silent.
The silent one: WEAK k = 15 under the reference BLAS, alpha 19030,
settled, reported -74.54742 against exact -74.54899 (1.6e-3): the rule's
own error where it tapes, item 5836's, not the frozen anchor. Of the 16,
one (SYMSMALL ref k = 8) ends where no rule tapes and warns
`frmtmb_quad_unanchored` (0.266); the other 15 are within 0.026 and each
warns `frmtmb_quad_unsettled`. Over the 188 fits that end where a rule
tapes, the reported value is within 1e-3 of the exact one on 173.

Exact value reached, lane minus rellib-r23, per k (`compare-final.txt`):
SYMSMALL and WEAK above by more than 1e-3 on 16 to 19 of 21 per build
(up to 0.056) and below on none; ALPHAX above on 10 to 11 and below on 4
(ref) and 2 (each OpenBLAS), by up to 0.135 (0.3.x k = 6, 11; ref k = 0,
2, 11, 12): ALPHAX's endings near alpha (5920, -16445) differ by
rounding in how far re-anchoring takes them, on both builds.

ALPHAX under the two OpenBLAS builds gives the same numbers, as in
section 1.

## 8. Item 5277 and the ubuntu-next run

5277 (flat (Intercept), x, sigma beside run-off alphas): rellib-r23's
sweep has 5 such verdicts (ALPHAX k = 0, 19 under each OpenBLAS build,
WEAK k = 17 under the reference BLAS), each at a run-off end (alpha 1.2e6
to 8.9e6) read on the rule anchored at the stall; the final sweep has 0
of 189 (its one flat verdict names alpha_(Intercept), alpha_x, which run
off). Diagnosis: the standard-error check read the curvature of a rule
anchored at alpha = 0 at a point it cannot represent; with the estimate
now where a rule tapes, it reads that rule. Not separately changed.

Step 6: ubuntu-next run 45212221476 (scheduled 2026-11-23T16:03:54Z,
`gh run list --workflow ubuntu-next.yaml`): success, so the 0.84.0 fix
for `test-quad-escape-record.R` passed on the 26.04 runner. No first
item from it.

## 9. Tests

New file `tests/testthat/test-quad-anchor.R`, 8 tests:

1. the skew normal's tape gradient in alpha * z's tail (281 alphas,
   1e6 to 1e13) against the Mills ratio, relative error below 1e-4;
2. inside the clamp, the family's density and gradient identical to
   `RTMBdist::dskewnorm2()`'s on the tape (300 rows, 3 points); and the
   guard's absent case, that past -1000 they differ;
3. SYMSMALL, k = 0 and 2, fitted: the reported objective equals a rule
   taped at the estimate (to `quad_settle_tol`), or the fit warned
   `frmtmb_quad_unanchored` and records `quad_unanchored`;
4. `quad_settle()` with no tapeable anchor: the warning's class, the
   distance, `warn = FALSE` handing message and warner to the caller;
5. `escape_stationary(score = )` on mocked endings: frozen ranking
   without a score, scored ranking, unscored ends;
6. `se_limit_ranges()` reads rules taped at its probes (item 5774);
7. `escape_pullback()`: lowest score over the scan, non-monotone
   taping, no score;
8. asym_laplace's breakdown: class `frmtmb_quad_kinked`, quantile_elf()
   named, the refused advice absent; `quad_kinked_mu()` on mu, sigma and
   gaussian frames.

Seen failing on rellib-r23 (`bash dev/quadanchor-test.sh ref base frmtmb
tests/testthat/test-quad-anchor.R`, log
`t-base-ref-test-quad-anchor.txt`): pass=9 fail=12 err=4. The behavioral
failures: test 1 (gradient non-finite, rel Inf), test 3 (no warning,
no record, at both k: silent and wrong), test 4 (no warning), test 6
(0 probes), test 8 (no class, the refused advice present). The
symbol-missing errors (tests 5, 7 and `quad_kinked_mu`) are the weak
form. Lane, same command on `lib`: pass=42 fail=0 err=0 skip=0 warn=0.

Test 3 on every rounding (`dev/quadanchor-testulp.R`, k = 0..20, the
test's assertion and allowed warnings): PASS 21 of 21 under OpenBLAS
0.3.32 and 0.3.26 (`testulp-lib-ob332.txt`, `testulp-lib-ob326.txt`);
under the reference BLAS 15 of 15 for k = 0..14, then the process
stopped on `std::bad_alloc` inside a rule tape at k = 15 while other
lanes ran (`testulp-lib-ref.txt`); k = 15..20 alone: 6 of 6
(`testulp-lib-ref-b.txt`). So 21 of 21 under each build. Every
rule-tapeable ending's gap was at most 8.0e-6; the test allows 2 *
`quad_settle_tol` (2e-5), the runs above checked 1e-5.

## Files touched

- `R/fit.R`: `?frm` quadrature paragraph; the rule's escape call in
  `fit_assembled()` (passes `score`); the sd-up restart's warning
  (`esc$info$warn`); `quad_fit()` (`out$score`; the breakdown error's
  class); `quad_settle()` (the unanchored branch, the rejected clause's
  wording, roxygen); new `quad_unanchored_message()`,
  `quad_unanchored_warn()`, `quad_kinked_mu()`;
  `quad_breakdown_message()` (the kinked cause and advice);
  `escape_stationary()` (scored ranking, pullback, roxygen);
  `escape_track()` (records the run's points, `path()`); new
  `escape_pullback()`; fix round 2: `quad_fit()`'s `out$hold`,
  `escape_stationary(hold = )`, new `stationary_coef_idx()`; fix round
  3: `escape_stationary()` (the misread-end scan, the pulled restarts
  ranked after one hold each, the hold on a non-stationary gained end,
  the `rescanned` record field), `escape_pullback(stages = )`,
  `quad_fit()` (`tape_at()` moved before `attempt()`, `anchored`, the
  hold's one position and `off_only`), `quad_keep_best()`, the
  run-off warning's text, `fit_assembled()` (the Laplace record kept
  always), `?frm`.
- `R/families.R`: `fam_skew_normal()`'s `lpdf`; new
  `skew_normal_lpdf()`, `pnorm_log_tape()` (its form again in fix round
  3).
- `R/se-check.R`: `se_limit_ranges()`'s probe only (one hunk).
- `man/frm.Rd`: regenerated.
- `NEWS.md`: new top heading `# frmtmb (development version)`, sections
  "Convergence and standard errors" (four bullets) and "Families" (one).
- `tests/testthat/test-quad-anchor.R`: new; fix round 3 adds "a
  restart whose end a rule misreads is ranked along its run".
- `tests/testthat/test-quad-escape-record.R`: the ALPHAX test fits one
  rounding, k = 0 since fix round 3 (k = 9 in fix round 2), allows the
  two new warnings, comment updated.
- `dev/test-backlog.md`: CLOSED lines under 5128, 5259, 5277, 5285 and
  5774; section "Filed in the round of 2026-11-22", subsection "From
  lane quadanchor" (1 MEDIUM, 5 LOW since fix round 3).
- `dev/upstream-bugs.md`: an "Also" paragraph under RTMB-3 and under
  TMB-7.
- New under `dev/`: `quadanchor-*.R`, `quadanchor-*.sh`,
  `quadanchor-all.jobs`, this file. Logs in `dev/quadanchor-log/`
  (gitignored).

No compat row, brms-suite ledger row, workflow file, extension or
equivalence record changed. No equivalence pair names skew_normal or
asym_laplace with quadrature (`dev/equiv-data/results.tsv`); the bin-2
ledger's skew rows are brms helper functions decided by policy.
Outside the lane's obvious area: `R/se-check.R` (one hunk, the brief's
5774) and `R/families.R` (the skew normal's density, the brief's 5285).

## 10. Suites

Every suite, one file per process, two at a time
(`dev/release/run-par.sh quadanchor-all dev/quadanchor-all.jobs 2`,
`NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true`, `FRMTMB_RELLIB` = the lane
library, so each extension of rellib-r23 runs on the lane's core; every
per-file log names `wt-quadanchor-lib`): `QUADANCHOR-ALL ran 554 of 554`.

    frmtmb           354 files pass 29885 fail 0 err 0 skip 15 warn 0
    frmtmb.coupling   11 files pass   551 fail 0 err 0 skip  5 warn 0
    frmtmb.eam        33 files pass  1861 fail 0 err 0 skip  3 warn 0
    frmtmb.latent     13 files pass   700 fail 0 err 0 skip  2 warn 0
    frmtmb.learn      16 files pass   545 fail 0 err 0 skip  2 warn 0
    frmtmb.ode        11 files pass   549 fail 0 err 0 skip  1 warn 0
    frmtmb.sample     92 files pass  4651 fail 0 err 0 skip  1 warn 0
    frmtmb.spatial     8 files pass   634 fail 0 err 0 skip  0 warn 0
    frmtmb.survival   16 files pass   575 fail 0 err 0 skip  0 warn 0

The skips are the opt-in scale tier and the drmTMB tier, as in the
quadesc record.

Targeted files under the reference BLAS (`dev/quadanchor-targeted.sh ref
lib tg1`, logs `t-tg1lib-ref-*`), each fail 0 err 0 skip 0 warn 0:
test-quad-anchor.R 42, test-quad-escape-record.R 27,
test-stationary-passes.R 4, test-quadrature-defects.R 89,
test-skew-normal-start.R 70, test-optima.R 107,
test-quadrature-nested.R 69, test-refuse-pairs.R 43, test-cdfs.R 234,
frmtmb.latent test-hmm-stationary.R 12.

The same ten files under OpenBLAS with LAPACK
(`dev/quadanchor-targeted.sh <ver> lib tg2`, logs `t-tg2lib-<ver>-*`),
0.3.32 and 0.3.26 each: the same pass counts, fail 0 err 0 skip 0 warn
0 in every file. The drmTMB tier, which fits a skew normal, on its own
with `FRMTMB_DRMTMB_FIT_TESTS=true` (`t-drmlib-ref-test-drmtmb-agreement.txt`):
pass=131 fail=0 err=0 skip=0 warn=0.

## 11. R CMD check

`bash dev/quadanchor-check.sh` (build and `--as-cran` check inside
`dev/quadanchor-check/`, R_LIBS = lane library, rellib-r23, user library;
`_R_CHECK_CRAN_INCOMING_REMOTE_=FALSE`; pandoc and TinyTeX on PATH):
frmtmb `Status: 1 NOTE`, the V8 math-rendering NOTE of the HTML manual;
tests 49 min, OK. Only core changed, so no extension was checked.
`dev/quadanchor-check/` and `dev/ciharden-out/` were deleted afterwards.

## 12. One session per suite, three orders

`dev/release/run-sessions.sh` with `FRMTMB_RELLIB` = the lane library,
one session at a time: core as tier `quadanchor-sess` (its driver was
stopped after core's three sessions, before it repeated the extension
sessions below), frmtmb.latent and frmtmb.sample as tier
`quadanchor-sess2` (`QUADANCHOR-SESS2 ran 6 of 6`). Every session log
names `wt-quadanchor-lib`.

    frmtmb        forward 354/354 pass 29885 fail 0 err 0 skip 15 warn 0
    frmtmb        reverse 354/354 pass 30053 fail 0 err 0 skip 15 warn 0
    frmtmb        preload 354/354 pass 30159 fail 0 err 0 skip 17 warn 0
    frmtmb.latent each order 13/13 pass 700 fail 0 err 0 skip 2 warn 0
    frmtmb.sample each order 92/92 pass 4651 fail 0 err 0 skip 1 warn 0

LEAK lines without a load tag or the extension-state tag: 0 in each of
the nine. Why these three: only `skew_normal()` declares a stationary
point, and only frmtmb.latent and frmtmb.sample's tests name it (as in
the quadesc record); all nine suites ran one file per process above.

## Fix round 1 (review `dev/reviews/2026-11-24-quadanchor.md`, FIX)

### Finding 1 (MEDIUM): silent ends short of the supremum

The review's exact profile over alpha (other parameters re-optimized,
`dev/reviews/quadanchor-review-log/profile-{sym,weak}.txt`) has no
finite maximum: the supremum is the half-normal limit, SYMSMALL
-85.13571698, WEAK -74.54871708. The table now has a "short" column:
more than 1e-3 below that supremum, and how many of those carry no
warning (`dev/quadanchor-table.R before final fr4`, log
`table-fr4.txt`; ALPHAX has two alpha coefficients and no profile):

    tag    BLAS    case      wrong/silent  short/silent  max short  max |diff|
    before ref     symsmall  21 / 10       21 / 10       0.0562     0.2665
    before ref     weak      21 / 13       21 / 13       0.0321     0.4430
    before 0.3.32  symsmall  21 /  6       21 /  6       0.0564     0.2665
    before 0.3.32  weak      21 / 11       21 / 11       0.0322     0.4430
    final  ref     symsmall   1 /  0       16 /  7       0.0564     0.2664
    final  ref     weak       1 /  1        9 /  5       0.0318     0.0016
    final  0.3.32  symsmall   2 /  0       14 /  4       0.0566     0.0054
    final  0.3.32  weak       0 /  0       11 /  5       0.0318     0.0002
    fr4    ref     alphax     2 /  0       NA            NA         0.0351
    fr4    ref     symsmall   2 /  0       19 /  0       0.2908     0.0015
    fr4    ref     weak       1 /  0       12 /  0       0.0061     0.0237
    fr4    0.3.32  alphax     4 /  0       NA            NA         0.0393
    fr4    0.3.32  symsmall   1 /  0       20 /  0       0.0706     0.0015
    fr4    0.3.32  weak       0 /  0       12 /  0       0.0328     0.0007

(0.3.26 equals 0.3.32 in every row, before, final and fr4.) "final" is
the build the review read; "fr4" this round's (`QA_EXACT_TOL=1e-9 bash
dev/quadanchor-sweep.sh lib fr4`, logs `sw-fr4-*`). Totals fr4: 189
fits, no fit wrong or short without a warning; all 189 end where a rule
tapes (the reported value within 1e-3 of the exact one on 174, within
0.0393 on all), none keeps the frozen rule's value.

Change (`R/fit.R`): when the kept restart of the rule's escape was
ranked at a point of its run (a pullback), the fit warns
`frmtmb_quad_runoff` after `quad_settle()`: the estimate is where a
rule could still be read on a run that went on, the log-likelihood can
rise beyond it, the parameter may have no finite maximum. 153 of the
189 sweep fits warn so; every short fit above is among them or carries
another warning. Not done: `quad_settle()`'s "two rules agree" branch
still calls a round settled while the rule's gradient there is above
`grad_tol` (the review's SYMSMALL k = 12, 9.1e-3). Its documented
purpose is the rule's calibration noise (poisson, sd 2, groups of 3:
1.06e-3 and a false convergence warning before it), and the measured
cases are now warned by the run-off class, so it is filed (the LOW
item "The rule where it tapes near a wall", extended) rather than
changed.

Two pullback failures this round's first build showed, measured and
fixed (`dev/reviews/quadanchor-review-repro.R lib symsmall 0:6`, logs
`dev/reviews/quadanchor-review-log/fr1c-*`, `fr1d-*`;
`dev/quadanchor-trace.R lib symsmall 6`, log `tr-fr1-sym6.txt`):

- A run can jump from alpha about 3 to past 1e6 in one step and spend
  its other 128 points there: SYMSMALL k = 5 kept alpha 2.4, 1.8 below
  the supremum (first in a rerun of the review's repro whose log I
  replaced; again in `stopped-fr3/sw-fr3-ref-symsmall.txt`,
  exact -86.96166 at alpha 2.40, when the bisection below was
  dropped to save tapes).
- Next to the edge a rule can tape and read far off: 9.7 too low at
  alpha 1.28e5 (k = 6), and kept as candidates, the points of a
  bisection for the edge read high: 13 of 21 SYMSMALL fits (reference
  BLAS) 1e-3 to 0.028 off the exact value at alpha 8e4 to 1e5 (stopped
  sweep, `stopped-fr1/sw-fr1-*`); refit without them, the five worst
  read 2e-6 to 1.5e-3 off (`t-fr2-sym.txt`).

So `escape_pullback()` has three stages: the scan as before; only when
the farthest scanned point that tapes is also the best, a bisection
between it and the next scanned point for the edge, its points not
candidates; then points on the segment from the best point toward that
farthest one, at 1/4, 1/16, ... of the way, until three have a finite
score. On the 189 sweep fits this gives the table above (the fr2 sweep,
with the bisection on every run-off restart, gave the same table and a
median fit time of 38.7 s; fr4 36.9 s).

### Finding 2 (LOW): the pullback's signal

`stationary_escape` is now `c(starts, gain, pulled, kept_pulled)`:
`pulled` counts the restarts ranked at a point of their run,
`kept_pulled` is 1 when the kept one was. `quad_settle()` still
replaces the pulled point's code and message; the record and the
run-off warning carry the signal. Test 3 asserts that the warning
fires exactly when `kept_pulled` is 1.

### Finding 3 (LOW): pnorm_log_tape() outside the clamp

`R/families.R`: above `cap`, pnorm is read at `e + 40 h / (1 + h)` (the
review's form); below `-cap` the continuation adds `1 / cap^2 - 1 /
(d - cap)^2` (the `1 / w^2` term, written so that it cannot overflow).
`skew_normal_lpdf()` gives an infinite response `-Inf`, as
`dskewnorm2()` does. The review's script on the final build
(`dev/reviews/quadanchor-review-pnorm.R`, log
`dev/reviews/quadanchor-review-log/fr1b-pnorm.txt`): value against R's
pnorm below -1000 equal to the last digit at -1001, -2000, -1e4, -1e5
(1.2e-16 relative at -1100 and -1e6), derivative against the Mills
ratio equal to 0 relative; 0 at 1e200; -Inf at -1e160 and -1e200;
y = +-Inf gives -Inf as dskewnorm2(); w = +-Inf itself is NaN
(documented; no density reaches it, the infinite response is read
before). Inside [-1000, 1000] still identical in value, first and
second derivative (`dev/quadanchor-pnorm.R`, log `pnorm-fr1b.txt`:
40003, 40003, 2000 of 2000; the review's own: 10005, 10005, 2000).
New test "the skew normal's log Phi is right outside the clamp too".

### Finding 4 (LOW): fits with random effects are not bitwise

Section 3's "bitwise" holds for the density, its first and second
derivatives. Fits with random effects move through the higher
derivatives. The review's eight ordinary skew-normal fits, lane against
base, on the fix-round build (`dev/reviews/quadanchor-review-snfits.R
lib`, compared by `quadanchor-review-sncmp.R` with the review's two
base runs, log `dev/reviews/quadanchor-review-log/fr2-sncmp.txt`):
fixed, dpars, cens, weights and outlier identical to the bit; the
Laplace `(1 | g)` fit 9.0e-16 in its parameters and 2.3e-14 in its
standard errors; the quadrature fit's logLik 5.4e-13; `outlier_re`,
whose one row puts alpha * z past 1000, 1.5e-7 in logLik and 3.3e-3
relative in its standard errors (the continuation's own change). NEWS
says "at the 1e-13 level".

### Finding 5 (LOW): cost

`quad_fit()`'s `score()` is memoized by point. The review's scripts on
the fix-round build (logs in `dev/reviews/quadanchor-review-log/`):

- `quadanchor-review-dup.R` (`fr4-dup-k0.txt`, `fr4-dup-k5.txt`): k = 0
  17 calls, 15 distinct, 10.5 s of a 24.1 s fit; k = 5 21 calls, 18
  distinct, 12.9 s of 23.2 s; repeats 0.0 s in both (the review's
  build: 11 calls, 9 distinct, 6.1 to 6.8 s, the repeats taped again).
  The pullback's new stages raised the distinct tapes; a coarser scan
  was not taken, because those stages exist for runs whose scanned
  points miss the region rules tape in (k = 5 above), and dropping the
  bisection everywhere cost that case 1.8 (`stopped-fr3`).
- `quadanchor-review-testtime.sh fr4` (logs `tt-fr4-*`), base against
  lane, seconds:

      the rule's escape takes alpha off its point (ALPHAX)  11.0  165.2
      the stationary-point escape runs before the rule ...   4.6   11.2
      a quadrature sd stuck near zero is restarted ...       3.5    8.5
      test-quadrature-defects.R whole file                  31.6   43.2
      test-quad-anchor.R whole file                            -   67.1

  (the review's build: 84.3, 10.5, 8.1). Test 3 of test-quad-anchor.R
  (59.8 s) now fits one rounding, k = 0; `dev/quadanchor-testulp.R`
  carries the other 62. The ALPHAX test fits two roundings at about 80
  s each; it is skip_on_cran(), and with the coverage job's history of
  timeouts it is the largest addition (about 2.5 min over base).
- Sweep fit time (189 fits): median 36.9 s on the fix-round build, 25.4
  s on the review's, 2.4 s on rellib-r23 (filed LOW, updated).
- `quadanchor-review-leak.R symsmall 1` (`fr4-leak-sym1.txt`): 8 of 8
  checks identical after scores.

### Finding 6 (LOW): test 3's tolerance

Test 3 now bounds the gap between the reported value and the rule
taped at the estimate by `1e-4` of the escape's own gain on that scale
(about 2), not by `2 * quad_settle_tol`.

### Tests of the fix round

`tests/testthat/test-quad-anchor.R`, 9 tests now: test 3 adds the
run-off assertion and the ratio tolerance and fits k = 0 only; test 7
(pullback) adds the stage-3 case; new test 9 "the skew normal's log Phi
is right outside the clamp too" (0 above 1001 to 1e300, the lower tail
against R to `max(5 / x^6, 8 eps)` relative, -Inf at -1e160, an
infinite response -Inf on doubles and on the tape).
`test-quad-escape-record.R`'s ALPHAX test allows the run-off and the
unanchored warnings.

- On rellib-r23 (`t-fr4base-ref-test-quad-anchor.txt`): pass=9 fail=10
  err=6; test 3 fails behaviorally (no warning, no record, then the
  missing `kept_pulled` record errors). Test 9 errors there on the
  missing `pnorm_log_tape()` only: rellib-r23 has RTMBdist's density,
  right in both tails; the defect it pins was the review build's, which
  the review measured (`quadanchor-review-log/pnorm.txt`: log(0.5) at
  1e200, NaN at y = +-Inf).
- On the lane, each fail 0 err 0 skip 0 warn 0 under the reference BLAS,
  OpenBLAS 0.3.32 and 0.3.26 (`dev/quadanchor-targeted.sh <ver> lib
  tg3`, logs `t-tg3lib-<ver>-*`): test-quad-anchor.R 59,
  test-quad-escape-record.R 27, test-stationary-passes.R 4,
  test-quadrature-defects.R 89, test-skew-normal-start.R 70,
  test-optima.R 107, test-quadrature-nested.R 69, test-refuse-pairs.R
  43, test-cdfs.R 234, frmtmb.latent test-hmm-stationary.R 12.
- Test 3's assertion on every rounding (`dev/quadanchor-testulp.R`,
  now with the run-off check and the ratio tolerance; logs
  `testulp-fr4-{ref,ob332,ob326}.txt`): PASS 21 of 21 under each build;
  all 63 gaps 0 and all 63 fits warned run-off with `kept_pulled` 1.

Process notes: I reinstalled the lane library once while my own fr3
sweep was reading it; that sweep was stopped and discarded
(`stopped-fr3/`), the library reinstalled with nothing reading it, and
every result above is from runs started after that. For under a minute
three of my R processes ran at once (a ulp run ending as the timing
script started its two).

The first suite run of the fix round failed `test-no-superassign.R`
(fail 2: `escape_pullback()` used `<<-`). Its best point now lives in an
environment; the refit of SYMSMALL k = 0..6 under the reference BLAS is
identical, line for line, to the fr4 sweep's (`fr5-sym-a.txt`,
`fr5-sym-b.txt`), and test-no-superassign.R passes (16) with
test-quad-anchor.R (59). The suites below ran after that.

### Suites of the fix round

Every suite, one file per process, two at a time
(`dev/release/run-par.sh quadanchor-fr1all dev/quadanchor-all.jobs 2`,
`NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true`, `FRMTMB_RELLIB` = the lane
library; every per-file log names `wt-quadanchor-lib`):
`QUADANCHOR-FR1ALL ran 554 of 554`.

    frmtmb           354 files pass 29902 fail 0 err 0 skip 15 warn 0
    frmtmb.coupling   11 files pass   551 fail 0 err 0 skip  5 warn 0
    frmtmb.eam        33 files pass  1861 fail 0 err 0 skip  3 warn 0
    frmtmb.latent     13 files pass   700 fail 0 err 0 skip  2 warn 0
    frmtmb.learn      16 files pass   545 fail 0 err 0 skip  2 warn 0
    frmtmb.ode        11 files pass   549 fail 0 err 0 skip  1 warn 0
    frmtmb.sample     92 files pass  4651 fail 0 err 0 skip  1 warn 0
    frmtmb.spatial     8 files pass   634 fail 0 err 0 skip  0 warn 0
    frmtmb.survival   16 files pass   575 fail 0 err 0 skip  0 warn 0

### Blocked after the machine shutdown (2026-11-29)

The suite run above (`quadanchor-fr1all`, 10:44 to 12:06 on 2026-11-24)
finished before the shutdown and on the installed build of 10:40
(`install19.txt`); no R source or test file changed after that install,
so it stands. The session run `quadanchor-fr1sess` was stopped by the
shutdown (frmtmb forward only had a SESSION line) and is void; its
partial files were removed.

On resuming, every R run stops at `run-tests.R`'s check: "there is no
package called 'tmbstan'". The user library
`C:/Users/adf44/AppData/Local/R/win-library/4.6` has 218 of 411 package
directories without a DESCRIPTION (RTMB, TMB, Matrix, Rcpp, brms,
testthat's neighbours among them), all touched at 05:50 on 2026-11-29,
and nothing is restoring them (the count was 218 at 06:48 and 06:50; no
R process ran). In rellib-r23, `drmTMB/` is hollow (05:50) and
`frmtmb/` was rewritten at 05:48. The lane library holds frmtmb alone
and is intact. I did not install anything: both libraries are
read-only to the lane. Not run because of it: the three one-session
orders of frmtmb, frmtmb.latent and frmtmb.sample, the drmTMB tier on
the final build, and R CMD check of the final build.

## Fix round 2 (short check `dev/reviews/2026-11-29-quadanchor-short.md`, FIX)

### Finding 1 (MEDIUM): kept pullback points below the profile

The short check: on the fix-round build SYMSMALL's shortfall from the
half-normal limit had median 0.0276 and max 0.291 (k = 6, reference
BLAS), 31 of 63 fits more than 0.03 below, against median 0.0032 and 12
of 63 on the build the review read. The cause: a kept stage-3 point
lies on a segment between two points of the run, every parameter
interpolated, and quad_settle() rejected every step from it.

Measured why it rejects (`dev/quadanchor-gradat.R symsmall 6`, log
`gradat-sym6.txt`): the rule taped at the kept point (alpha 32003) is
finite within 1e-4 of it in mu's and sigma's coefficients and NaN at
1e-2; only alpha's own coordinate moves freely. So no step that changes
the other parameters leaves the point, on that rule, and holding alpha
alone (the review's first option) also failed there: the hold's first
optimizer step raised "NA/NaN gradient evaluation" (`holdtr-sym6.txt`,
first build of the hold).

Option chosen: the review's first one, re-optimizing the other
parameters with the run-off coordinates held, extended so that it can
work next to the wall. The second option (box only the run-off
coordinate in quad_settle()'s rejected-step retry) leaves the other
coordinates free on the same rule, which is NaN a step away, so it
meets the same wall. Change (`R/fit.R`):

- `quad_fit()` returns `hold(par, hold, toward)`: with the coordinates
  `hold` fixed a quarter and a sixteenth of the way from `toward` (the
  stall) to `par`, it optimizes the other parameters on a rule taped at
  the point, in up to 3 rounds each re-taped at the last round's end,
  each round's run capped at 25 iterations and 50 evaluations with no
  restart, keeping the run's lowest point with a finite gradient
  (`escape_track()`). The better of the two that gains more than
  `quad_settle_tol` on the score is returned. A first build also tried
  the coordinates where the pullback left them: next to the wall that
  gained at most 5e-4 (SYMSMALL k = 0, `holdtr-sym0.txt`) and cost a
  third of the step, so it was dropped.
- `escape_stationary(hold = )` applies it to a pulled-back point before
  the gain check, with `stationary_coef_idx()`, the coefficients of the
  predictors whose dpar declares a stationary point.
- Why back toward the stall is sound here: a pullback happens only on a
  run past where rules tape (alpha past about 1e5 on these designs),
  the likelihood there is level to 2e-4 from alpha 1e4 on (the review's
  profile), and the held value stays a sixteenth of the way out at
  least; the kept point is still warned `frmtmb_quad_runoff`.

The short check's shortfall table, 63 fits per case over the three
BLAS builds (`dev/quadanchor-short.R final fr4 fr8`, log
`short-fr8.txt`; fr8 is this round's sweep, `QA_EXACT_TOL=1e-9 bash
dev/quadanchor-sweep.sh lib fr8`, logs `sw-fr8-*`):

    tag    case       median     q75     max      >0.03  silent  med time
    final  symsmall   0.0032  0.0135  0.0566   12 of 63      15      18.7
    final  weak       0.0009  0.0051  0.0318    7 of 63      15      22.1
    fr4    symsmall   0.0276  0.0563  0.2908   31 of 63       0      27.6
    fr4    weak       0.0014  0.0058  0.0328   10 of 63       0      34.8
    fr8    symsmall   0.0008  0.0012  0.0047    0 of 63       0      42.5
    fr8    weak       0.0006  0.0012  0.0035    0 of 63       0      55.4

("silent": more than 1e-3 short with no warning; "final" is the build
the review read, fr4 fix round 1's.) The target (median at or below
0.0032 and 0.0009, at most 12 and 7 above 0.03, 0 silent) is met under
each build.

The 5259 table on fr8 (`dev/quadanchor-table.R before final fr4 fr8`,
log `table-fr8.txt`):

    tag    BLAS    case      wrong/silent  short/silent  max short  max |diff|
    fr8    ref     alphax     1 /  0       NA            NA         0.0064
    fr8    ref     symsmall   1 /  0        9 /  0       0.0027     0.0048
    fr8    ref     weak       0 /  0        8 /  0       0.0035     0.0002
    fr8    0.3.32  alphax     0 /  0       NA            NA         0.0003
    fr8    0.3.32  symsmall   0 /  0        6 /  0       0.0047     0.0001
    fr8    0.3.32  weak       1 /  0        8 /  0       0.0021     0.0015

(0.3.26 equals 0.3.32 in every row.) Totals over the 189 fits: every fit
warns (177 `frmtmb_quad_runoff`, 0 `frmtmb_quad_unanchored`); the
reported value is within 1e-3 of the exact one on 185 and within 0.0064
on all. Fit time: median 53.9 s, max 277.8 s, against 36.9 s on fr4 and
2.4 s on rellib-r23.

The case the short check could not build, a fit that is pulled back
and then reaches a finite maximum: not built either. SYMSMALL's design
with skew-normal residuals of true alpha 0, 0.5, 1 and 2, seeds 1 to 8
(seeds 2 to 9 at 0), 32 fits from the stall (`dev/quadanchor-pullfinite.R`,
logs `pullfin-a0.txt`, `pullfin-a05.txt`, `pullfin-a1.txt`,
`pullfin-a2.txt`): 0 pulled back, every one ending at alpha 0.33 to
10.6, code 0, no warning, its exact value above that at alpha 1e6 with
the rest held. The rule's escape gains only where the Laplace escape
left the fit on the stall, which none of these did.

### Cost (short check finding 5)

`test-quad-escape-record.R`'s ALPHAX test now fits k = 9 only, the
rounding on which 0.83.0 stopped on alpha's point under all three local
builds. k = 0 (the ubuntu-26.04 runner's data) and the other roundings
moved to `dev/quadanchor-testalphax.R` (the test's assertions, the test's
allowed warnings): k = 0 PASS under the reference BLAS, 0.3.32 and
0.3.26 (logs `testalphax-fr8-{ref,0.3.32,0.3.26}.txt`; alpha (1258,
-3626) and (823, -2286), exact -84.96887 and -84.97364 against the
Laplace fit's -86.00981).

Test file times, base against lane, the review's script
(`dev/reviews/quadanchor-review-testtime.sh`; fr4 logs `tt-fr4-*`, this
round's `tt-fr8-*`):

    file                         base fr4   lane fr4   base fr8   lane fr8
    test-quad-escape-record.R    12.3       166.3       6.4        79.7
    test-quad-anchor.R            9.5        67.1       9.8        42.6
    test-quadrature-defects.R    31.6        43.2      32.2        44.3

So the three files add 128 s over base, against 233 s before this round.
The ALPHAX fit itself is 78.8 s (two fits in fr4, 165.2 s).

### Tests of fix round 2

On the lane, each fail 0 err 0 skip 0 warn 0 under the reference BLAS,
OpenBLAS 0.3.32 and 0.3.26 (`dev/quadanchor-targeted.sh <ver> lib tg8`,
logs `t-tg8lib-<ver>-*`): test-quad-anchor.R 59,
test-quad-escape-record.R 22 (one rounding fewer),
test-stationary-passes.R 4, test-quadrature-defects.R 89,
test-skew-normal-start.R 70, test-optima.R 107, test-quadrature-nested.R
69, test-refuse-pairs.R 43, test-cdfs.R 234, frmtmb.latent
test-hmm-stationary.R 12. Test 3 of test-quad-anchor.R on every rounding
(`dev/quadanchor-testulp.R`, logs `testulp-fr8-{ref,ob332,ob326}.txt`):
PASS 21 of 21 under each build; every fit warned run-off with
`kept_pulled` 1; the largest gap 2.8e-6, against a bound of 1e-4 of the
gain (about 2e-4).

### Suites of fix round 2

`dev/release/run-par.sh quadanchor-fr2all dev/quadanchor-all.jobs 2`
(as before; every per-file log names `wt-quadanchor-lib`):
`QUADANCHOR-FR2ALL ran 554 of 554`.

    frmtmb           354 files pass 29896 fail 1 err 0 skip 15 warn 0
    frmtmb.coupling   11 files pass   551 fail 0 err 0 skip  5 warn 0
    frmtmb.eam        33 files pass  1861 fail 0 err 0 skip  3 warn 0
    frmtmb.latent     13 files pass   700 fail 0 err 0 skip  2 warn 0
    frmtmb.learn      16 files pass   545 fail 0 err 0 skip  2 warn 0
    frmtmb.ode        11 files pass   549 fail 0 err 0 skip  1 warn 0
    frmtmb.sample     92 files pass  4651 fail 0 err 0 skip  1 warn 0
    frmtmb.spatial     8 files pass   634 fail 0 err 0 skip  0 warn 0
    frmtmb.survival   16 files pass   575 fail 0 err 0 skip  0 warn 0

The one failure is not the lane's: test-curve-gratia.R, "the
max-deviation simulation is gratia's, on gratia's own inputs",
`abs(mine$crit - theirs)` 0.23 against `3 * mine$mcse` 0.01. It fails
the same way on rellib-r23 alone (`t-grbase-ref-test-curve-gratia.txt`,
pass 12 fail 1) and passed on the lane in fix round 1's suite run
(2026-11-24). Between the two, the user library was restored from CRAN
binaries (2026-11-29); it now holds gratia 0.12.1 and mgcv 1.9.5. The
file does not touch quadrature or the skew normal.

### One session per suite, three orders, fix round 2

`dev/release/run-sessions.sh quadanchor-fr2sess 2 frmtmb frmtmb.latent
frmtmb.sample` (NOT_CRAN, FRMTMB_BRMS_FIT_TESTS, FRMTMB_RELLIB the lane
library): `QUADANCHOR-FR2SESS ran 9 of 9`.

    frmtmb         forward  files 354/354 pass 29896 fail 1 err 0 skip 15
    frmtmb         reverse  files 354/354 pass 30064 fail 1 err 0 skip 15
    frmtmb         preload  files 354/354 pass 30170 fail 1 err 0 skip 17
    frmtmb.latent  each     files  13/13  pass   700 fail 0 err 0 skip  2
    frmtmb.sample  each     files  92/92  pass  4651 fail 0 err 0 skip  1

The one failure in each frmtmb order is test-curve-gratia.R, as in the
suites above. Each frmtmb count is 11 above the lane's first session run
(`quadanchor-sess2`: 29885, 30053, 30159), the passes this round's tests
add; the spread between orders is the same. LEAK lines: 176, every one
tagged `[with load of ...]` or `[extension session state]`; 0 untagged.

### drmTMB tier, fix round 2

`FRMTMB_DRMTMB_FIT_TESTS=true bash dev/quadanchor-test.sh ref lib frmtmb
tests/testthat/test-drmtmb-agreement.R fr8drm` (drmTMB 0.7.0 from
rellib-r23): pass 131 fail 0 err 0 skip 0 warn 0, as on the lane's
earlier builds (`t-drmlib-*`, `t-fr5drmlib-*`, `t-fr7drmlib-*`).

### Documentation

`?frm`'s `quadrature` entry now says that a pulled-back restart has its
other parameters optimized again with the run-off coefficients held at
1/4 and 1/16 of the way from the stationary point (`R/fit.R`,
`man/frm.Rd`). Only the roxygen block changed after the fr8 install; the
lane library was reinstalled from it (`fr9install.txt`) when no job read
it, and R CMD check below is of that source.

### R CMD check, fix round 2

`bash dev/quadanchor-check.sh` on the fr9 source (as in section 11):
`Status: 1 ERROR, 1 NOTE`. The NOTE is the V8 math-rendering one of the
HTML manual, as before. The ERROR is the tests (41 min): `[ FAIL 1 |
WARN 0 | SKIP 279 | PASS 26523 ]`, the one failure test-curve-gratia.R:64
(0.23 against 0.01), the environmental failure of the suites above, which
fails the same way on rellib-r23 alone. Examples, the `--run-donttest`
examples, vignettes and both manuals are OK. `dev/quadanchor-check/` was
deleted afterwards.

## Fix round 3 (short check 2 `dev/reviews/2026-11-30-quadanchor-short2.md`, FIX)

Base for "before" in this round: the fix-round-2 build, kept as a copy
in `C:/Users/adf44/source/r/wt-quadanchor-libfr2` before the first
reinstall (it is the fr9 install of section "Fix round 2").

### Finding 1 (MEDIUM): ends a rule tapes at but misreads

Context from the short check: on WEAK's layout with true alpha 10, 30
(seeds 4; 2 and 4), the fix-round-2 build stopped on alpha = 0 with code
0, 3.5 to 4.7 below base's ending; base (0.84.0) left the stall on all
three but reported 31.6 and 81.6 too high on two of them.

Change (`R/fit.R`, `escape_stationary()`):

- An end off the point that a rule tapes at but that reads no higher
  than the stall (though the run climbed to it on the stall's rule) is
  scanned back along its run with escape_pullback()'s first stage
  (`stages = 1`, new argument). If a scanned point reads lower by more
  than `quad_settle_tol`, the restart joins the pulled restarts, ranked
  at that point, and is counted in the new record field `rescanned`.
  A kept one is marked pulled, so the fit warns `frmtmb_quad_runoff`
  (the message now also names a rule that tapes but misreads). The hold
  is not applied to such a point (below).
- Ends that gain are not scanned. Scanning every end that left the
  point (the review's wording) kept SYMSMALL k = 0 at alpha 1.36e5, 0.064
  below its limit, against 4.7e-4 on fr8 (`sw-fr12-ref-symsmall.txt`):
  next to where taping stops a rule can read far too low, and the scan
  found such a point.
- A gained end whose rule is not stationary in the other parameters
  (gradient above `grad_tol`) gets the hold too (`hold(off_only =
  TRUE)`), and is marked pulled when the hold gains. Without it SYMSMALL
  k = 0 under the reference BLAS kept a finite end at alpha 1.36e5, 0.064
  below the limit, on fr13 (`sw-fr13-ref-symsmall.txt`): the new density
  form changed that fit's rounding so that its restart ended where a
  rule tapes, next to the wall, off the profile.

The 18 draws of the review (`dev/quadanchor-finite.R lib "c(3, 10, 30)"
1:6`, logs `finite-fr10.txt` to `finite-fr13.txt`; limit = exact
half-normal limit, others re-optimized, only where |alpha| ends above 30
or below 0.05):

    case            fix round 2          fr13 (final logic of finding 1)
    alpha 10 s 4    0     -58.684 code 0  1673   -54.4409  limit -54.4409  runoff
    alpha 30 s 2    0     -64.407 code 0  10.8   -59.8077  (base -59.689)  runoff, unsettled, conv
    alpha 30 s 4    0     -61.575 code 0  832    -58.0297  limit -58.0274  runoff
    alpha 3 s 4     3954  -65.4897 runoff 1566   -65.4911  limit -65.4889  runoff

The other 14 are unchanged to 1e-6 (each ends at a finite maximum,
alpha 0.66 to 52, with no rule escape). Alpha 30 seed 2 ends 0.12 below
base's value, warned by four classes. Alpha 3 seed 4 is 2.2e-3 below its
limit against 7.9e-4 on fix round 2: the hold now tries one held
position, not two (finding 2). The final build (fr17) gives fr13's
numbers on all 18 (`finite-fr17.txt`).

Holding a misread end's point: on fr11, where it was held, alpha 30
seed 4 ended at alpha 208, 8.6e-3 below its limit, and alpha 10 seed 4
at 418; without the hold quad_settle() from the point reached 832
(2.3e-3 below) and 1673 (at the limit). Rules tape well around the
middle of such a run, so the hold is not needed there.

New test in `test-quad-anchor.R`: "a restart whose end a rule misreads
is ranked along its run" (alpha 10, seed 4; exact log-likelihood by
integrate() split at each row's wall; alpha off its point, exact above
-56, and the run-off warning exactly when `kept_pulled`). On the
fix-round-2 copy it fails twice (alpha 8.6e-16, exact -58.7;
`t-tg10fr2-ref-test-quad-anchor.txt`); on the lane it passes.

### Finding 2 (MEDIUM): cost

#### (a) The density, measured before changing it

`dev/quadanchor-dens.R` (the review's sn_quad fit: 200 rows, 40 groups,
true alpha 4, no escape), with pnorm_log_tape() replaced in the
namespace by each form, interleaved, minimum of the runs; logs
`dens-base.txt`, `dens-lib.txt`, `dens-lib3.txt`:

    form        tape nodes  fit min (s)        what it is
    base        -           0.70               rellib-r23 (RTMBdist's density)
    plain       1           0.79, 0.97         RTMB's pnorm alone
    asis        41          1.92, 1.94         fix round 2's form
    lower       28          1.54               the lower clamp only
    nofix       32          1.66, 1.78         both clamps, no 1 / w^2 term
    slimnofix   28          1.73               nofix with log1p(h) above
    lean        32          1.67               chosen (below)
    leanlow     23          1.38               lean without the upper clamp

Every arm reads the same rule tapes (2), objective evaluations (39 or
40) and gradients (28) as base, so the whole gap from base is the
density. Each form's tape nodes are counted per row; RTMB writes every
scalar constant as one node per row, so constants count. Without the
upper clamp the gradient of one row of item 5285 is NaN again (u =
-3.16e11, alpha 2; u = -3162, alpha 3e7; `pnorm4-b.txt`, forms "lower"
and "leanlow"), so both clamps stay.

Form chosen ("lean", now `pnorm_log_tape()`): the upper side adds
`log1p(h)` in place of `40 h / (1 + h)`, and the lower tail is
`(cap^2 - m^2) / 2 - log((m + 1 / m) / (-cap - 1 / cap))` in
`m = min(w, -cap)`, which folds `-log(-m) - 1 / m^2` into one log to
`1 / (2 m^4)`. Accuracy (`dev/quadanchor-pnorm4.R`, logs
`pnorm4-a.txt`, `pnorm4-b.txt`):

    form        inside (12007 points)     lower tail, 3000 points to -1e150    abs error at -1e4
                value  d1     d2 (2000)   value rel max   d1 rel max
    asis        12007  12007  2000        3.3e-16         2.2e-16              0
    nofix-type  12007  12007  2000        5.0e-13         2.0e-12              9.9e-7
    lean        12007  12007  2000        4.4e-16         2.2e-16              0

So lean keeps the 1 / w^2 term's accuracy (the nofix forms leave 1e-6
per row) and the bitwise identity inside, and the upper side still reads
0 with a 0 derivative from 1000.5 to 1e300, and -Inf at -1e160.

The fit-level cost of the chosen form, the review's own script
(`dev/reviews/quadanchor-short2-time.R`, run through
`dev/quadanchor-run.sh`; logs `s2time-base.txt`, `s2time-lib.txt`,
minimum of 3, run one after the other on a machine other lanes share):

    fit              base     fix round 2 (review)   fr17
    pois_quad        0.19     0.19                   0.20
    bern_quad        0.26     0.28                   0.28
    gaus_quad        0.17     0.20                   0.18
    nested_quad      0.31     0.42                   0.38
    sn_fixed         0.01     0.01                   0.01
    sn_laplace       0.09     0.12                   0.13
    sn_quad          0.96     2.09                   1.69
    sn_quad_stall    0.61     1.10                   1.00

logLik equal to 10 digits on every fit but the two skew-normal
quadrature ones, which differ by 1.2e-8 and 2.8e-9: rows whose
`alpha * z` passes -1000 at a far rule node are read by the new tail,
which rounds differently, and the optimizer's path moves with it (39
against 40 objective evaluations). The skew-normal quadrature fit still
pays about 1.8 times base: both clamps are needed, and their nodes are
paid per row at every rule node.

#### (b) Run-off fits: the caps, and what they cost

Caps applied (`R/fit.R`):

- The hold tries one held position: 1/4 of the way from the stall,
  and 1/16 only when 1/4 tapes no rule or gains nothing. The review's
  order (1/16 first) was measured and lost: SYMSMALL and WEAK k = 0..6
  under the reference BLAS (`dev/quadanchor-short-sub.R`, log
  `shortsub-fr12.txt`): median shortfall 0.0038 and 0.0014 with 1/16
  first (`sw-fr12v-*`, built into the side library
  `C:/Users/adf44/source/r/wt-quadanchor-libv`), against 0.0015 and
  0.0004 with 1/4 first; on the finite design alpha 3 seed 4 ended 8.9e-3
  below its limit with 1/16 first, 2.2e-3 with 1/4.
- Holding the best pulled restart only (the review's first cap) was
  measured and dropped: on the full sweep (fr14) WEAK k = 7 under the
  reference BLAS ended at alpha 167, 0.012 below its limit (`sw-fr14-ref-
  weak.txt`), where holding each pulled restart at one position gives
  2.3e-4 (`k7-fr15.txt`). So each pulled restart is held, once, and the
  pulled restarts are ranked after the hold.

Two more changes were needed on the way, both found by the sweep:

- quad_keep_best(): among candidates of quad_fit() that are not
  stationary, one whose end a rule tapes at (`anchored`, one tape per
  such candidate) wins over one whose end none can. With the new density
  form ALPHAX's first candidate ran off to alpha 3.3e7 and its cold
  template stopped at the stall with gradient 2.5e-3, above `grad_tol`,
  so the stall was not stationary and the run-off end won on its frozen
  objective: 9 of 21 roundings under the reference BLAS ended unanchored,
  0.19 to 0.27 high (`sw-fr14-ref-alphax.txt`, `sw-fr15-*`,
  `trace3-ax0-lean.txt` against `trace3-ax0-asis.txt`). After it: 0
  unanchored (`sw-fr16-*`).
- fit_assembled() keeps `stationary_escape_laplace` also when the rule's
  escape did not run, as stationary_escape_keep() documents; ALPHAX k = 0
  now takes that path and the test read the record.

Row scaling, the review's script (`dev/reviews/quadanchor-short2-
scale2.R`; logs `s2scale-base.txt`, `s2scale-lib.txt`): SYMSMALL's 15
groups copied 1, 2 and 4 times.

    rows   base    fix round 2 (review)   fr17    rule tapes (fr17)
    60     2.0     31.0                   17.7    31
    120    3.3     72.9                   53.8    45
    240    4.2     115.9                  92.4    42

The tapes stay near 40 and each costs in proportion to the rows, so
the cost still grows with the data: about 20 times base at 240 rows.
The caps cut it by a fifth to a half, not in kind.

#### The shortfall table and the 5259 table, all 189 sweep fits

Final build fr17 (fr16 plus the record change, which moves no
estimate). Sweep `QA_EXACT_TOL=1e-9 bash dev/quadanchor-sweep.sh lib
fr16`, logs `sw-fr16-*`; `dev/quadanchor-short.R final fr8 fr16` (log
`short-fr16.txt`):

    tag    case       median     q75     max      >0.03  silent  med time
    final  symsmall   0.0032  0.0135  0.0566   12 of 63      15      18.7
    final  weak       0.0009  0.0051  0.0318    7 of 63      15      22.1
    fr8    symsmall   0.0008  0.0012  0.0047    0 of 63       0      42.5
    fr8    weak       0.0006  0.0012  0.0035    0 of 63       0      55.4
    fr16   symsmall   0.0004  0.0008  0.0033    0 of 63       0      25.2
    fr16   weak       0.0003  0.0005  0.0048    0 of 63       0      30.2

Medians and upper quartiles fall, SYMSMALL's max falls, and WEAK's max
rises from 0.0035 to 0.0048 (reference BLAS k = 20, alpha 37451, warned
`frmtmb_quad_runoff`); under both OpenBLAS builds WEAK's max is 0.0012.

`dev/quadanchor-table.R fr8 fr16` (log `table-fr16.txt`):

    tag    BLAS    case      wrong/silent  short/silent  max short  max |diff|
    fr16   ref     alphax     3 /  0       NA            NA         0.0228
    fr16   ref     symsmall   1 /  0        4 /  0       0.0033     0.0013
    fr16   ref     weak       0 /  0        3 /  0       0.0048     0.0004
    fr16   0.3.32  alphax     1 /  0       NA            NA         0.0033
    fr16   0.3.32  symsmall   2 /  0        3 /  0       0.0033     0.0083
    fr16   0.3.32  weak       0 /  0        1 /  0       0.0012     0.0007

(0.3.26 equals 0.3.32 in every row.) Totals: every fit warns (140
`frmtmb_quad_runoff`, 0 `frmtmb_quad_unanchored`); the reported value is
within 1e-3 of the exact one on 179 of 189 (185 on fr8) and within 0.023
on all (0.0064 on fr8). ALPHAX's exact values are higher than fr8's
(mean -84.976 against -84.981 under the reference BLAS, minimum -85.003
against -85.039), but 5 of its 63 fits read 1e-3 to 0.023 off, each
warned; filed LOW in `dev/test-backlog.md`. Fit time: median 28.1 s,
max 71.2 s, against 53.9 s and 277.8 s on fr8 and 2.4 s on base.

### Finding 3 (MEDIUM): k = 0 back in the test

`test-quad-escape-record.R`'s ALPHAX test fits k = 0 again (the
runner's data); k = 9 and the other roundings run in
`dev/quadanchor-testalphax.R` (default now 1..20). On fr17: k = 1..20
PASS 20 of 20 under the reference BLAS, k = 9 PASS under 0.3.32 and
0.3.26 (logs `testalphax-fr17-*`). The test at k = 0 first failed on
fr16 under all three builds (`t-tg16lib-*-test-quad-escape-record.txt`:
`stationary_escape_laplace` was NULL, since that fit no longer stops on
the stall after quad_fit() and the rule's escape did not run); with
the record kept always (finding 2b) it passes 22 of 22 under each build
(`t-tg17lib-*`).

### Finding 4 (LOW): the hold's comment

The call site now says the run-off coordinates are held "part of the
way from the stall to the point (quad_fit()'s hold)"; `?frm` and the
hold's own comment give 1/4, then 1/16.

### Tests of fix round 3

On fr16 (the record change of fr17 touches only test-quad-escape-
record.R's file, rerun on fr17), each fail 0 err 0 skip 0 warn 0 under
the reference BLAS, OpenBLAS 0.3.32 and 0.3.26 (`dev/quadanchor-
targeted.sh <ver> lib tg16`, logs `t-tg16lib-<ver>-*`):
test-quad-anchor.R 62, test-stationary-passes.R 4,
test-quadrature-defects.R 89, test-skew-normal-start.R 70,
test-optima.R 107, test-quadrature-nested.R 69, test-refuse-pairs.R 43,
test-cdfs.R 234, frmtmb.latent test-hmm-stationary.R 12;
test-quad-escape-record.R 22 on fr17 (above). Test 3 of
test-quad-anchor.R on every rounding (`dev/quadanchor-testulp.R lib
0:20`, logs `testulp-fr16-*`): PASS 21 of 21 under each build, every fit
warned run-off with `kept_pulled` 1, largest gap 8.6e-7.

Test file times, base against lane, the review's
`quadanchor-review-testtime.R` through `dev/quadanchor-run.sh`, the two
arms side by side (logs `tt-fr17-*`):

    file                         base fr8   lane fr8   base fr17  lane fr17
    test-quad-escape-record.R     6.4        79.7       5.6        33.8
    test-quad-anchor.R            9.8        42.6      19.4        43.5
    test-quadrature-defects.R    32.2        44.3      26.1        35.0

(Base fails 10 and errors 7 of test-quad-anchor.R's tests, which need
the lane's code.) The three files add 61 s over base, against 128 s in
fix round 2. The new test takes 13.6 s; the k = 0 ALPHAX fit 32.8 s.

### Suites of fix round 3

`dev/release/run-par.sh quadanchor-fr3all dev/quadanchor-all.jobs 2`
(NOT_CRAN, FRMTMB_BRMS_FIT_TESTS, FRMTMB_RELLIB the lane library, on
fr17): `QUADANCHOR-FR3ALL ran 554 of 554`.

    frmtmb           354 files pass 29899 fail 1 err 0 skip 15 warn 0
    frmtmb.coupling   11 files pass   551 fail 0 err 0 skip  5 warn 0
    frmtmb.eam        33 files pass  1861 fail 0 err 0 skip  3 warn 0
    frmtmb.latent     13 files pass   700 fail 0 err 0 skip  2 warn 0
    frmtmb.learn      16 files pass   545 fail 0 err 0 skip  2 warn 0
    frmtmb.ode        11 files pass   549 fail 0 err 0 skip  1 warn 0
    frmtmb.sample     92 files pass  4651 fail 0 err 0 skip  1 warn 0
    frmtmb.spatial     8 files pass   634 fail 0 err 0 skip  0 warn 0
    frmtmb.survival   16 files pass   575 fail 0 err 0 skip  0 warn 0

The one failure is test-curve-gratia.R (0.23 against 0.01), the
library-restore failure of fix round 2, fixed elsewhere per the
coordinator. frmtmb's count is 3 above fix round 2's (the new test).

### One session per suite, three orders, fix round 3

`dev/release/run-sessions.sh quadanchor-fr3sess 2 frmtmb frmtmb.latent
frmtmb.sample` (same environment): `QUADANCHOR-FR3SESS ran 9 of 9`.

    frmtmb         forward  files 354/354 pass 29899 fail 1 err 0 skip 15
    frmtmb         reverse  files 354/354 pass 30067 fail 1 err 0 skip 15
    frmtmb         preload  files 354/354 pass 30173 fail 1 err 0 skip 17
    frmtmb.latent  each     files  13/13  pass   700 fail 0 err 0 skip  2
    frmtmb.sample  each     files  92/92  pass  4651 fail 0 err 0 skip  1

The failure in each frmtmb order is test-curve-gratia.R. Each frmtmb
count is 3 above fix round 2's, the new test. LEAK lines: 176, all
tagged; 0 untagged.

### R CMD check, fix round 3

`bash dev/quadanchor-check.sh` on the fr17 source: `Status: 1 ERROR, 1
NOTE`. The NOTE is the V8 math-rendering one. The ERROR is the tests
(46 min): `[ FAIL 1 | WARN 0 | SKIP 279 | PASS 26526 ]`, the one
failure test-curve-gratia.R:64 (0.23 against 0.01). Examples, the
`--run-donttest` examples, vignettes and both manuals are OK.
`dev/quadanchor-check/` was deleted afterwards.
