# Lane routeb: route (b) at a boundary

Round of 2026-12-05, follow-up lane before the 0.88.0 release. Tree
`C:/Users/adf44/source/r/frmtmb-wt-routeb` (a plain copy of the
consolidated tree, no `.git`), "before" tree
`C:/Users/adf44/source/r/frmtmb-wt-rel088`, library
`C:/Users/adf44/source/r/wt-routeb-lib` ahead of `rellib-r28` (0.88.0 as
consolidated) and the user library. "0.87.1" is `rellib-r27`. Logs are
local and gitignored, under `dev/routeb-log/`; every number below is
pasted from the log named beside it.

Status: the change is final (build f2, after the review of 2026-12-07;
see "Review of 2026-12-07" and "The final pass, again"). Measured on i6 (`measure-m1.log`)
and the lane arm again on i7 (`remeasure-m2.log`). The final pass
(`dev/routeb-final.sh f1`: ulp, OpenBLAS, suites, sessions, check) is
done; its results are in "The final pass" below.

## The item

Backlog, "### From lane slopes2": "Route (b) does not take a pre-fit at a
boundary, and the convergence checks read the gradient in the user's
coordinates" (items 5778 and 5732 at 259949fc).

## The reference, and what it showed first

The standardized twin is not the reference. On the proportional-slope
design (`dev/routeb-designs.R` "bnd", the data of `dev/slopes2-bnd.R`)
lme4 2.1.0 fits the boundary exactly (theta[3] = 0), and an independent
evaluation of each fit's point (its covariance mapped to the standardized
column and handed to lme4's profiled deviance, `dev/routeb-lme4chk.R
r28 1:5`, `lme4chk-r28.log`) gives:

```
seed 1 | frmtmb logLik D -464.730690453 S -464.730777232 | devfun at D -464.730777235 | lme4 -464.730772149
seed 3 | frmtmb logLik D -453.617140169 S -453.617252179 | devfun at D -453.617252180 | lme4 -453.617245373
seed 4 | frmtmb logLik D -440.793670267 S -440.794578927 | devfun at D -440.794666222 | lme4 -440.794577836
seed 5 | frmtmb logLik D -453.042378693 S -453.042581869 | devfun at D -453.042589194 | lme4 -453.042578348
```

So 0.88.0's default reports a log-likelihood 8.7e-5 to 1.0e-3 above the
value of its own point: the user's tape loses those digits near a
singular covariance. Its point is not above the twin's (seed 1: -464.730777235
against -464.730777232) and is 5.1e-6 to 1.07e-4 below lme4's. The
"8.7e-5 to 9.1e-4 above the twin" of the filed item was that noise.

The reference script (`dev/routeb-ms.R`) therefore re-evaluates D's and
F's points on the centered tape (`vc_D`, `vc_F`; on seed 1 that gives
-464.730777236, the devfun value to 1e-9), and takes the best of D, F,
the twin on the mean and sd (S), the twin on the median and mad (R) and
lme4's ML fit of S (L, gaussian `us()` designs). Under a prior the value
is the log posterior in the raw column's units, with the sd prior on the
log sd scale (the fit's objective less logLik moved by log(sd) between
two fits, `dev/routeb-priorobj.R`). `diag_year` and `cs3_year` have no
exact twin (standardizing changes those models), so their reference is
D and F only (`dev/routeb-mssum.R`).

## The change

1. `autoscale_fit_boundary()` (R/autoscale.R, new): a pre-fit whose own
   convergence check, taken at fit time in the centered coordinates,
   found a boundary stop (`se_boundary_stop()`: every lost SE a boundary
   one, the Newton headroom with the boundary held within `grad_tol`, no
   convergence warning), whose gradient in its units is within
   `grad_tol`, and whose lost parameters are the correlations of
   two-dimensional `us()` blocks. That is the twin's own verdict on the
   same point. Route (b) (`autoscale_route_b()`) now takes such a
   pre-fit as well as a sound one and marks the point
   (`prefit_point$boundary`, `$grad`, `$se`).
2. `check_convergence()` (R/fit.R, one hunk): a fit reported at such a
   point keeps that verdict (a boundary stop, the centered gradient, no
   code or gradient warning) and builds its SE analysis then, as
   `se_boundary_stop()` does; `diagnose()` reads the same verdict.
3. `prefit_cov_boundary()` (R/autoscale.R, new) and one hunk in
   `cov_from_hessian()` (R/se-check.R): the covariance is the pre-fit's
   analysis taken through the exact map, `J V J'`, with the correlation
   held at its limit in the user's coordinates too (a 2 x 2 covariance
   is singular in both coordinates or in neither), lost as "boundary",
   held at its estimate for predictions (the `limit` attribute of the
   null direction) and named in the boundary message.

## Measured so far (build i6, or i5 where said)

Readers against the twin (`dev/routeb-readers.R`, `readers-r28.log`,
`readers-lib-i4.log`; the largest difference over the largest value):

```
0.88.0 seed 1: lost theta_1..3 nocurv | fitted se 3.0e-01 | pop se 1.1e-01 | sd_x se NaN | ranef_x se 2.8e-01
lane   seed 1: lost theta_3 boundary  | fitted se 3.5e-06 | pop se 1.8e-07 | sd_x se 6.6e-07 | ranef_x se 3.3e-06
lane   seed 3: lost theta_3 boundary  | fitted se 2.7e-06 | pop se 6.6e-06 | sd_x se 2.0e-06 | ranef_x se 5.0e-06
lane   seed 5: lost theta_3 boundary  | fitted se 4.2e-06 | pop se 4.8e-06 | sd_x se 1.9e-06 | ranef_x se 5.6e-06
```

The message is the twin's word for word (`msgs-bnd-i6.log`, and on
`grby3` seeds 4 and 6, `msgs-grby3-i6.log`), and under REML too
(`msgs-bnd-reml-i6.log`: seeds 1, 3, 4, 5 the boundary message, as the
twin; 0.88.0 warned both convergence warnings on all four,
`msgs-bnd-reml-r28.log`).

Rounding draws, y * (1 + 2e-15 k), k = 0 to 20 (`dev/routeb-ulp.R`,
`dev/routeb-ulprun.sh u1`, build i5): seeds 1, 3, 5 route (b) at the
boundary, no warning, the boundary message and the twin's lost set on 63
of 63; logLik within 4.1e-11 relative of the twin's, fitted() SEs within
2.2e-5, the slope's sd error within 4.4e-6. Absent cases: seed 2 (an
interior maximum) route (b) without the boundary branch, quiet, 21 of 21;
seed 1 with `optCtrl = list(iter.max = 8, eval.max = 12)` (a pre-fit
stopped short in the centered coordinates) both convergence warnings, no
route (b), 21 of 21; seed 1 with x = 3 z (no pre-fit) quiet, no route
(b), 21 of 21.

The new test ("a year slope proportional to its intercept is a boundary
fit", test-slope-center.R) on rellib-r28: `pass=152 fail=8`
(`t-slope-center-r28.log`): no boundary route, both convergence warnings,
no message, lost theta_1..3 "nocurv", the gradient verdict warns, logLik
8.7e-5 off, the sd error NaN, fitted() SEs 0.626 off. On the lane:
`pass=160 fail=0 err=0 skip=0 warn=0` (`t-slope-center-lib-i6.log`).

## The first measurement pass (build i6, `dev/routeb-measure.sh m1`)

Grids, the default alone, r28 against the lane (`gridcmp-*-m1.txt`):
calib gau 8 changed of 480, calib pois 0 of 480, calib2 gau 11 of 480,
calib2 pois 0 of 480, sweep 6 of 240, lane 0 of 120. Every changed fit
is a new boundary-route fit, with no log-likelihood change above 1e-6
relative. The cost script (`mscostsum-m1.txt`): lane over 0.88.0 time
median 1, worst 1.05; memory median 1, worst 1.

Each changed fit against the standardized twin (`dev/routeb-grid.R` probe
mode, `dev/routeb-gridprobe.sh`, `gridprobe-*-r28.log`,
`gridprobe-*-lib.log`; the largest difference of fitted() errors over the
largest): on 20 of the 25 the lane is within 7.3e-5 of the twin where
0.88.0 was 2.2e-5 to 0.32 off; on sweep cauchy 14 both are off, 6.4e-3
against 7.0e-3 (calib binlev 100 "1" seed 5 was 0.24 off
with both convergence warnings and its slope's sd error NaN; sweep cauchy
20 was 0.036 off). Four were worse: calib2 binlev c0 = 2 and 3 (x =
c0 + trt + 0.01 z), form `y ~ x + (1 + x | g)` seed 4 (5.9e-3 and
2.9e-3, against 9.0e-5 and 2.0e-4 on 0.88.0) and form `y ~ 1 + (1 + x |
g)` seed 5 (0.25 and 0.049, warned on both builds). The twins on the mean
and on the median agree with each other there to 2.8e-6
(`dev/routeb-twinse.R`, `twinse-lib.log`), so this was the lane's error,
not the boundary's dependence on coordinates. The cause
(`dev/routeb-tmp.R` trace, c0 = 2): the pre-fit's correlation parameter
is 148 (rho 1 - 2.3e-5), past the clamp, but it maps to 23.2 in the
user's coordinates (rho 0.99907), short of the clamp; prefit_cov_boundary()
then declined, and the user's own check read the point. Fixed in build
i7: route (b) takes a boundary stop only where its correlations are past
the clamp in the user's coordinates as well; otherwise the fit takes
0.88.0's path.

The message changes, word for word (`gridprobe-calib-*.log`,
`gridprobe-calib2-*.log`). calib gau binlev 100 "1" seed 5, 0.88.0:

    W frmtmb_conv_code Optimizer did not report convergence: false convergence (8). A Newton step from the stop would still gain 0.0399 in log-likelihood, so the estimates and their standard errors are those of a point short of the maximum
    W frmtmb_conv_gradient Large maximum absolute gradient at the optimum (11.3 at theta_1): one Newton step over the parameters no bound holds would still gain 0.0399 in log-likelihood, more than frmtmb_control(grad_tol = 0.001). The fit may not have converged. diagnose() reports all three numbers; see the 'Convergence problems' section of vignette('diagnostics') for the remedies

the lane, and the twin on both builds:

    M frmtmb_boundary_fit Boundary (singular) fit: cor_g__Intercept__x is at the limit of its range. The likelihood does not change as it moves further that way, so it has no standard error (NaN in summary(), vcov() and confint()); the other standard errors are kept. lme4 reports such a fit as singular; diagnose() lists the components at the boundary

(0.88.0's point is 1.2e-8 below the lane's on the centered tape; the
"0.0399" was read on the user's tape.) calib2 gau binlev 2 and 3 "x"
seed 4: no condition on 0.88.0, the same boundary message on build i6;
both revert to 0.88.0 on build i7 (above).

## The multi-start compare

autoscale_starts() keeps another start where its objective is lower than
the default's own by more than `grad_tol` (1e-3). A route (b) fit carries
the centered tape's value; the other starts carry the user's tape's,
which reads up to 1.85e-3 above its point's value near a singular
covariance (0.88.0's default on the out-of-sample set, `mssum-oos-m1.txt`,
"reported-minus-point"). So a start at the same maximum could have
replaced a boundary fit and said, in `frmtmb_autoscale_starts`, that it
was higher. It did not on any measured fit: the `frmtmb_autoscale_starts`
message is on the same fits on 0.88.0 and on build i6, row by row, in
every grid (0 of 2,280 changed; 49 sweep and 55 lane fits carry it on
both) and every reference set (bnd 0/0, smooth 0/0, prior 8/8, oos
10/10). That is not a proof, so build i7 reads each other start on the
centered tape too (`autoscale_centered_value()`) where the default's own
fit is a boundary stop under ML; under REML route (b) reports the user's
objective already, so both sides are on that tape.

Measured on i7 (`dev/routeb-startsgap.R`, `startsgap-i7.log`): on each of
the 10 boundary fits (bnd 1, 3, 5 and the 7 out-of-sample ones) the start
centered on the median reads its own objective 5.1e-6 to 1.27e-3 below
its centered value. On `nested_year` 1 it read 481.758718 against the
boundary fit's 481.759630, 9.1e-4 better, 8.8e-5 short of `grad_tol`,
while its centered value, 481.759988, is 3.6e-4 worse. So it could have
happened; on i7 it cannot, since both sides are on the centered tape.

## Build i7, measured (`dev/routeb-remeasure.sh m2`, `remeasure-m2.log`)

Against i6, row by row (`grid-*-lib-m1.tsv` against `-m2.tsv`,
`ms-*-lib-m1.tsv` against `-m2.tsv`): every fit is identical in
log-likelihood, SEs and conditions except the 5 that the clamp check
moves back to 0.88.0's route (calib2 binlev c0 = 2 and 3, forms "1" seed
5 and "x" seed 4, and sweep cauchy 14), which are now identical to
0.88.0 (absent from `gridcmp-*-m2.txt`).

Grids, 0.88.0 against the lane (`gridcmp-*-m2.txt`):

```
calib gau    480 fits | identical 472 | changed 8: warnings 3, messages 1, ll 0, SEs 8 | boundary route 0 -> 8
calib pois   480 fits | identical 480
calib2 gau   480 fits | identical 473 | changed 7: warnings 0, messages 0, ll 0, SEs 7 | boundary route 0 -> 7
calib2 pois  480 fits | identical 480
sweep gau    240 fits | identical 235 | changed 5: warnings 0, messages 0, ll 0, SEs 5 | boundary route 0 -> 5
lane gau     120 fits | identical 120
```

Each of the 20 against the twin (fitted() errors, largest difference over
largest; `gridprobe-*.log`, i6, unchanged on i7): the lane 1.4e-6 to
7.3e-5, 0.88.0 2.2e-5 to 0.32. The slope's sd error and sigma's: the lane
within 4.3e-5 and 5.0e-7 of the twin's; 0.88.0 NaN on two (calib binlev
100 "1" 5 and "x" 5) and up to 0.31 off. The 3 warning changes (calib
binlev 10 "x" 5: `conv_code`; binlev 100 "1" 5: `conv_code`,
`conv_gradient`; binlev 100 "x" 5: `conv_code` and an SE warning) are
fits whose twin gives the boundary message alone; the 1 message change
is binlev 100 "1" 5 (texts above). No log-likelihood moved by more than
1.8e-7 (binlev 100 "1" 5: 0.88.0's reported -456.575546592, its point
-456.575546779 on the centered tape, the lane -456.575546767).

The reference sets (`mssum-*-m2.txt`; each fit's gap below the best of
five fits, its warnings, and its reported logLik less its point's value):

```
bnd     0.87.1 / 0.88.0: conv warn 4 of 5, boundary msg 0 | lane: conv warn 1, boundary msg 3, route (b) at the boundary 3
        reported - point: 0.88.0 up to 1.01e-3 (seed 4, still off route on the lane), 2.1e-4 on seeds 1, 3, 5; lane 0 there
smooth  identical on all three: conv warn 3 of 8, all within 9.5e-6 of the reference; no route (b)
prior   0.87.1 short > 1e-3 9 of 18 (up to 7.98); 0.88.0 and lane 3 (up to 1.56), none silent; identical
oos     0.87.1 short > 1e-3 7 (silent 6, up to 31.2); 0.88.0 and lane 1 (year_zero30 10, 0.374, warned)
        conv warn at the reference: 0.88.0 14, lane 7; boundary msg 25 -> 31; route (b) 144 -> 151 (7 at the boundary)
        reported - point: 0.88.0 up to 1.85e-3, lane 4.2e-4
```

The 7 out-of-sample fits that move: `nested_year` 1 and 10, `grby_year`
3 and 5, `subset_year` 5, `grby3` 4 and 6. Each gives its twin's boundary
message word for word (`msgs-grby3-i6.log` for grby3), and each is
within 1.5e-6 of the reference (0.88.0: up to 1.34e-4, `grby3` 4). The
7 still warned at the reference are filed.

Cost (`mscostsum-m1.txt`, i6; i7 adds a centered read of the other
starts on boundary fits only, none of which the cost cells reach): time
median 1, worst 1.05; memory median 1, worst 1.

## Verdict

5778: fixed for the correlation of an intercept-and-slope block, the
item's own design (3 of 5 seeds; the 4th is a stall in the centered
coordinates, where the twin warns too, and keeps its warning). 5732:
partly fixed, 7 of the 14 fits that warned at the reference; the other 7
(blocks of dimension 3, and boundaries the route does not map), 6181
(not reached) and the priors part (route (b) does not run under a prior)
are filed under "### From lane routeb". Also filed: the user tape's
inflated logLik off the route.

Bump: patch (no API change; no BREAKING bullet: a warning becomes the
boundary message only where the twin gives it). Floor: none; no
extension calls a function this lane changed (`grep` of
`extensions/*/R` for autoscale_route_b, fit_outer_gr, cov_from_hessian,
prefit_cov, check_convergence: no hit), and the extensions' suites run
against this core from rellib-r28's builds.

## Not done, and why

- Blocks of dimension 3 or more, sd-at-zero boundaries, and a correlation
  past the clamp in the centered coordinates only: each needs its own
  map of the held direction; filed.
- Route (b) under a prior: needs a pre-fit carrying the prior; filed.
- The interior route (b) fit's starts are still compared on the user's
  tape (0.88.0's behavior, out of this item); filed with the logLik item.
- The equivalence survey and the brms-suite ledger: their slope columns
  are near 0 (ratio near 1), where no pre-fit runs; not remeasured.

## Files touched

`R/autoscale.R` (new autoscale_fit_boundary(), autoscale_centered_value()
and prefit_cov_boundary(); hunks in autoscale_route_b() and
autoscale_starts()), `R/fit.R` (one hunk in check_convergence()),
`R/se-check.R` (one hunk at the top of cov_from_hessian()), `R/confint.R`
and `man/diagnose.Rd` (diagnose()'s gradient on a boundary-route fit,
after the review), `tests/testthat/test-slope-center.R` (three new
tests), `NEWS.md` (two bullets under "## Random slopes"), `dev/test-backlog.md` (the CLOSED line
and "### From lane routeb"), and new `dev/routeb-*` scripts and this
file. Every shipped file keeps CRLF on every line. Roxygen changes only
`man/diagnose.Rd` (one sentence); every other new block is `@noRd`. Also
new: `autoscale_reml_logdet()` (REML, after the review).

## The final pass

`dev/routeb-final.sh f1` (`final-f1.log`), build f1 (the code of i7),
18:42 to 22:46.

Rounding draws, y * (1 + 2e-15 k), k = 0 to 20 (`ulp-*-lib-f1.log`,
`ulp-*-ob0.3.26-f1.log`, `ulp-*-ob0.3.32-f1.log`; reference BLAS, then
OpenBLAS 0.3.26 and 0.3.32 with LAPACK routed):

```
bnd   (seeds 1, 3, 5) 63 of 63 on each BLAS: route (b) at the boundary, no warning, the boundary message, lost theta_3 boundary as the twin
      largest: logLik 4.1e-11 / 3.8e-11 / 3.8e-11 relative to the twin; fitted() SEs 2.2e-5 / 2.5e-5 / 2.5e-5; slope sd SE 4.4e-6 / 3.6e-6 / 3.6e-6
int   (seed 2)        21 of 21 on each: route (b), interior, no condition; fitted() SEs within 1.8e-12
stall (seed 1, optCtrl iter.max 8, eval.max 12) 21 of 21 on each: no route (b), both convergence warnings
near0 (seed 1, x = 3 z) 21 of 21 on each: no pre-fit, the boundary message as the twin; fitted() SEs within 1.7e-5
```

OpenBLAS 0.3.26 and 0.3.32 (`t-*-ob0.3.2*-f1.log`), both alike:
test-slope-center.R 160, test-autoscale.R 304, test-ranef-centered.R
105, test-se-reparam-reml.R 649, each `fail=0 err=0 skip=0 warn=0`.

Every suite, one file per process, brms gate on (`ROUTEB-SUITE ran 582
of 582`; the lane's core on all 582 `lib:` lines; totals from
`dev/release/routeb-suite.log`):

```
frmtmb           378 files pass=33922 fail=0 err=0 skip=15 warn=0
frmtmb.coupling   11 files pass=551 fail=0 err=0 skip=5 warn=0
frmtmb.eam        35 files pass=1869 fail=0 err=0 skip=3 warn=0
frmtmb.latent     14 files pass=704 fail=0 err=0 skip=2 warn=0
frmtmb.learn      16 files pass=550 fail=0 err=0 skip=2 warn=0
frmtmb.ode        11 files pass=549 fail=0 err=0 skip=1 warn=0
frmtmb.sample     93 files pass=4783 fail=0 err=0 skip=1 warn=0
frmtmb.spatial     8 files pass=634 fail=0 err=0 skip=0 warn=0
frmtmb.survival   16 files pass=833 fail=0 err=0 skip=0 warn=0
```

No file failed, so none was rerun on rellib-r28. drmTMB agreement
(gated): `pass=131 fail=0 err=0 skip=0 warn=0`. Sessions (`ROUTEB-SESSIONS
ran 27 of 27`, `dev/release/routeb-sessions.log`): core forward 33922,
reverse 34096, preload 34206, each `fail=0 err=0 warn=0`; every extension
session `fail=0 err=0 warn=0` with its one-file counts; 224 LEAK lines,
every one tagged (`[with load of ...]` or `[extension session state]`),
0 untagged. R CMD check --as-cran (`check-f1.log`): `Status: 1 NOTE`, the
expected one, "checking HTML version of manual ... NOTE / Skipping
checking math rendering: package 'V8' unavailable"; tests ran (19 min).

Time on the fits i7 moves to the boundary route
(`dev/routeb-bndcost.R`, both libraries at once, least of 3,
`bndcost-lib.log`, `bndcost-r28.log`): lane over 0.88.0 0.80 to 1.01
(bnd 1, 3, 5: 0.36 / 0.43, 0.57 / 0.64, 0.45 / 0.52 s; nested_year 1
and 10: 0.86 / 0.85, 1.27 / 1.28; grby_year 3 and 5: 0.65 / 0.73,
0.47 / 0.59; subset_year 5: 0.50 / 0.50; grby3 4 and 6: 0.93 / 0.98,
0.89 / 1.04). The centered reads of the other starts take 0.01 to 0.05 s
of those (traced; proc.time() ticks at 10 ms, so these are 1 to 5
ticks). The grid cells of the cost script were measured on i6 (median 1,
worst 1.05); the i7 read runs only where the default's own fit is a
boundary stop.

## Review of 2026-12-07 (FIX, 3 items) and what was done

Review: `dev/reviews/2026-12-07-routeb.md`. Build f2 holds every change
below; `dev/routeb-final2.sh f2` (`final2-f2.log`) measures it.

FIX 1, the multi-start compare. Kept, by the coordinator's decision
(the user may override): scoring every start on one scale is a
correctness fix and does not reverse the decision to ship the starts.
- (a) NEWS bullet 2 says "under ML and under REML" (after (b), both).
- (b) REML. A boundary-route fit under REML reported the user's tape's
  criterion, 6.7e-6 to 1.95e-4 from the centered one at the same point
  (bnd seeds 1, 3, 4, 5, `y ~ 1 + (1 + x | g)`). It now reports the
  centered criterion less log |det A| of the integrated beta's map
  (new `autoscale_reml_logdet()`, the plan passed to
  `autoscale_route_b()`), and `autoscale_centered_value()` takes a start
  to the same scale. The sign was measured, not assumed: at the interior
  maximum of `y ~ x + (1 + x | g)` seed 2 the user's criterion is the
  centered one plus 1.164898033 and log |det A| is -1.164898
  (`dev/routeb-remlconst.R`, `remlconst-lib.log`). On build i8
  (`remlconst-i8.log`): for `y ~ 1 + (1 + x | g)` seeds 1, 3, 4, 5 the
  reported criterion equals the centered one bitwise (difference 0);
  for `y ~ x + (1 + x | g)` seeds 1, 3, 5 it equals the centered one less
  log |det A| (seed 1: 465.026483475 against 463.964850680 + 1.061633);
  interior seed 2 is unchanged (1.07e-9, the user's tape as before). No
  start choice changed: REML seeds 1 to 5 give the same conditions as on
  i7, none with `frmtmb_autoscale_starts` (`msgs-bnd-reml-i8.log`). The
  grids have no REML fit; the grid and reference rows against i7 are in
  "The final pass, again".
- (c) A start whose centered value cannot be read is not kept: its value
  is NA, read as Inf. Reason (the code comment): its own value is on the
  other scale, and a gain on that scale is no proof that the boundary
  fit stopped short. Comparing both on the user's tape was not chosen:
  near a singular covariance that tape is the noise this compare removes.
- (d) Test "the starts of a boundary fit are compared on the centered
  tape" (test-slope-center.R): a unit test of autoscale_starts() with
  fits standing in for the three outcomes (better by 0.01 on its own
  tape but worse centered: not kept; no centered value: not kept; truly
  better: kept, with the message). No real fixture is robust: the one
  measured near miss (`nested_year` 1) passed by 8.8e-5 on the old
  compare. With the compare reverted in the session (each start read on
  its own tape, `dev/routeb-revert.R compare`, `revert-compare.log`) the
  test fails 2 assertions; every other test of the file passes.

FIX 2, diagnose(). On a boundary-route fit `max_grad` is now the
pre-fit's gradient in its centered coordinates (`prefit_point$grad`, the
number the fit was judged on), `worst_grad` is NA, the printed line says
"in the centered coordinates the fit was judged in, at a boundary", and
`?diagnose` says so (R/confint.R, man/diagnose.Rd). Before, diagnose()
printed 0.076 at theta_2 on such a fit. The findings' earlier claim
"diagnose() reads the same verdict" held for `grad_proj` only; it now
holds for `max_grad` too. The test asserts `max_grad` equals
`prefit_point$grad`, is below `grad_tol`, and `worst_grad` is NA.

FIX 3, the clamp test. "a correlation at its limit only when centered is
not a boundary" (test-slope-center.R): x = 2 + trt + 0.01 z, seed 4,
`y ~ x + (1 + x | g)`. It asserts the pre-fit is a boundary stop by its
own check, its correlation parameter is past the clamp centered and short
of it in x's units, and the fit does not take the boundary route. Over
21 ulp draws (`dev/routeb-clampulp.R`, `clampulp-i8.log`): 21 of 21 the
pre-fit is a boundary stop, centered 148, user 23.19, clamp 70.71, no
boundary route, no warning. With the refusal reverted in the session
(`dev/routeb-revert.R clamp`, `revert-clamp.log`) the test fails; every
other test of the file passes.

NOTE 1. The gate now measures the Newton step with the boundary held
at any code, and refuses an NA (`conv_headroom()` in
`autoscale_fit_boundary()`), so the comment and the commit message say
what the code checks. Its effect on the grids and the reference sets is
in "The final pass, again".

NOTE 2: done in FIX 1 (c). NOTE 3: done in FIX 1 (b). NOTE 4: filed LOW
("The boundary route's gate refuses a pre-fit whose gradient is just
above `grad_tol` ...", the review's numbers). NOTE 5: no action (the
lane is right; the twin's warning is its own stop's). NOTE 6: NEWS and
the commit message corrected (seed 5 lost theta_1 and theta_2 only; "3
of the 4 boundary seeds"; "a 2 x 2 `us()` block"; sentences of 25 words
or fewer). NOTE 7: the commit message carries no `dev/` path and no lane
label; the backlog items cite `dev/routeb-ms.R`, `dev/routeb-mssum.R`
and `dev/routeb-lme4chk.R` (with `dev/routeb-designs.R`, which they
source, and `dev/slopes2-designs.R`, which it sources) and no log.

## The final pass, again

`dev/routeb-final2.sh f2` (`final2-f2.log`), build f2 (the code of i8),
2026-12-07 23:09 to 2026-12-08 03:22.

Row by row against build i7 (`dev/routeb-rowcmp.R`, `rowcmp-*-m3.txt`;
every column but the elapsed times):

```
reference sets (ML)  bnd 5, smooth 8, prior 18, oos 220 rows | differing 0
grids                calib gau 480, calib pois 480, calib2 gau 480, calib2 pois 480, sweep 240, lane 120 rows | differing 0
```

So NOTE 1 (the headroom at any code, NA refused) changed no fit of the
grids or the reference sets. The sets are ML only; under REML
(`remlconst-lib.log`, i7, against `remlconst-i8.log`, the code of f2) 7
rows differ, every one a boundary-route fit and only in the reported
criterion, all from FIX 1 (b): `y ~ 1 + (1 + x | g)` seeds 1, 3, 4, 5 (the
user's tape was -6.7e-6, 1.23e-5, -1.95e-4 and -7.0e-5 from the centered
criterion; now 0) and `y ~ x + (1 + x | g)` seeds 1, 3, 5 (465.026472892
to 465.026483475, 453.442966891 to 453.443047690, 451.991376351 to
451.991413459, each now the centered criterion less log |det A|). Seed 2
(interior) and `y ~ x` seed 4 (off the route) are identical. The
conditions of REML seeds 1 to 5 are the same as on i6
(`msgs-bnd-reml-i6.log`, `msgs-bnd-reml-i8.log`): the boundary message on
1, 3, 4, 5, nothing on 2, no `frmtmb_autoscale_starts`.

Against 0.88.0 the grids are as before (`gridcmp-*-m3.txt`): calib gau 8,
calib2 gau 7, sweep 5 changed, all to the boundary route, no logLik
change above 1e-6 relative; calib pois, calib2 pois and lane 0.

Rounding draws, k = 0 to 20, reference BLAS then OpenBLAS 0.3.26 and
0.3.32 with LAPACK (`ulp-*-f2.log`, `ulp-*-ob0.3.2*-f2.log`,
`clampulp-*f2.log`): bnd 63 of 63 on each the boundary route with the
twin's message and lost set (logLik within 4.1e-11 / 3.8e-11 / 3.8e-11
relative, fitted() SEs 2.2e-5 / 2.5e-5 / 2.5e-5, slope sd SE 4.4e-6 /
3.6e-6 / 3.6e-6); int 21 of 21 interior route, quiet; stall 21 of 21
both convergence warnings, no route; near0 21 of 21 no pre-fit, the
twin's message; clamp fixture 21 of 21 on each: boundary pre-fit,
centered 148, user 23.19, clamp 70.71, no boundary route, no warning.

OpenBLAS 0.3.26 and 0.3.32 alike: test-slope-center.R 171,
test-autoscale.R 304, test-ranef-centered.R 105, test-se-reparam-reml.R
649, test-grad-verdict.R 74, test-diagnostics-ux.R 134, each `fail=0
err=0 skip=0 warn=0`.

Every suite, one file per process, brms gate on (`ROUTEB-SUITE ran 582
of 582`; the lane's core on all 582 `lib:` lines):

```
frmtmb           378 files pass=33933 fail=0 err=0 skip=15 warn=0
frmtmb.coupling   11 files pass=551 fail=0 err=0 skip=5 warn=0
frmtmb.eam        35 files pass=1869 fail=0 err=0 skip=3 warn=0
frmtmb.latent     14 files pass=704 fail=0 err=0 skip=2 warn=0
frmtmb.learn      16 files pass=550 fail=0 err=0 skip=2 warn=0
frmtmb.ode        11 files pass=549 fail=0 err=0 skip=1 warn=0
frmtmb.sample     93 files pass=4783 fail=0 err=0 skip=1 warn=0
frmtmb.spatial     8 files pass=634 fail=0 err=0 skip=0 warn=0
frmtmb.survival   16 files pass=833 fail=0 err=0 skip=0 warn=0
```

No file failed. drmTMB agreement (gated): `pass=131 fail=0 err=0 skip=0
warn=0`. Sessions `ran 27 of 27`: core forward 33933, reverse 34107,
preload 34217, each `fail=0 err=0 warn=0`; every extension session
`fail=0 err=0 warn=0` with its one-file counts; 224 LEAK lines, all
tagged, 0 untagged. R CMD check --as-cran (`check-f2.log`): `Status: 1
NOTE`, "checking HTML version of manual ... NOTE / Skipping checking math
rendering: package 'V8' unavailable"; tests ran (19 min).

## Tree state

`diff -rq` against frmtmb-wt-rel088, without `dev/routeb-*`, the release
tree's own `dev/rel088*` and `.git`: `NEWS.md`, `R/autoscale.R`,
`R/confint.R`, `R/fit.R`, `R/se-check.R`, `man/diagnose.Rd`,
`dev/test-backlog.md`, `tests/testthat/test-slope-center.R`, and the run
output `dev/release/routeb-suite.log`, `routeb-suite-files/`,
`routeb-sessions.log`, `routeb-sessions-sessions/` (gitignored run
output, not for commit). The test runs remove the empty `_snaps`
directories of core and frmtmb.sample (empty and untracked in the release
tree too); the driver makes them again. `dev/ciharden-out/` and
`dev/routeb-check/` are deleted.

The dev scripts to commit (the backlog cites them; they need what they
source): `dev/routeb-ms.R`, `dev/routeb-mssum.R`, `dev/routeb-lme4chk.R`,
`dev/routeb-designs.R` (sourced by the first and the third), and
`dev/slopes2-designs.R` (sourced by `dev/routeb-designs.R`; already in
the tree). `dev/routeb-r.sh` runs them with Rtools at the end of PATH.

## Commit message

frmtmb: route (b) takes a pre-fit stopped at a correlation boundary

A random slope proportional to its intercept on a year column has its
correlation at 1 in the centered coordinates. The pre-fit stops there
at code 1 with a singular curvature. autoscale_fit_sound() refused it,
so the fit ran in the column's units. There it warned "false convergence
(8)" and a gradient of 2.9e5 to 6.1e6. It lost two or three covariance
SEs ("nocurv"). Its logLik read 8.7e-5 to 2.1e-4 above the value of its
own point, judged by lme4's profiled deviance at that point. The
standardized twin gives the boundary message. Design: y ~ 1 + (1 + x |
g), x = 2000 + 3 z, slope 0.5 times the intercept, seeds 1, 3, 5.

- autoscale_fit_boundary(): route (b) also takes a pre-fit that its own
  check calls a boundary stop. Every lost SE is a boundary one, the
  Newton step with the boundary held is measured at any code and gains
  at most grad_tol, and nothing warned. Its gradient is within grad_tol.
  What it loses is the correlation of a 2 x 2 us() block, past the
  clamp in both coordinates. A correlation at 148 centered was 23.2 in
  the column's units (x = 2 + trt + 0.01 z). Taking it read SEs 0.6
  percent off the twin's.
- check_convergence(): such a fit keeps the pre-fit's verdict, with no
  code or gradient warning. diagnose() reports that verdict's gradient,
  in the centered coordinates. In the column's units it read 0.070 to
  0.28 on seeds 1, 3, 5.
- prefit_cov_boundary(), and one hunk in cov_from_hessian(): the SEs are
  the pre-fit's held covariance through the exact map. The correlation
  is held at its limit and named in the boundary message.
- Under REML such a fit reports the centered criterion less log |det A|
  of beta's map. The column's own criterion read up to 1.95e-4 off.
- autoscale_starts(): when the default's own fit is such a fit, every
  other start is read on the centered objective too. A start without a
  centered value is not kept. On one out-of-sample fit the median start
  read 9.1e-4 better on the column's objective. That is 8.8e-5 short of
  grad_tol, and it is 3.6e-4 worse centered. This changes the user's
  multi-start only in how it scores starts.

The reference for each case is the best of five fits of the same model:
the default, autoscale = FALSE, the twins on mean and sd and on median
and mad, and lme4. Each point is re-evaluated on the centered objective.

Seeds 1, 3, 5 now give the twin's message word for word. Their fitted()
SEs are within 2.5e-5 of the twin's over 21 ulp draws each, under the
reference BLAS and OpenBLAS 0.3.26 and 0.3.32. On 0.88.0 they were up to
0.34 off. These fits are 3.5e-6 to 6.8e-6 below lme4's exact boundary
fit. Seed 4 still warns, as its twin does. Under REML, seeds 1, 3, 4, 5
give the twin's message; 0.88.0 gave both warnings.

On 22 out-of-sample designs, seeds 1 to 10, fits warned at the reference
went from 14 to 7. On 2,280 fits of the calibration grids, 20 changed,
all to this route. Their fitted() SEs are within 7.3e-5 of the twin's;
on 0.88.0 they were 2.2e-5 to 0.32 off. No logLik changed by more than
1e-6 relative. The cost cells took median 1.00 and at worst 1.05 times
0.88.0's time. The 10 fits moved to the route took 0.80 to 1.01 times.

Not covered, and filed: blocks of dimension 3, sd at zero, a flat s(w)
beside a year slope, route (b) under a prior, and a gate stricter than
the twin's check on a gradient just above grad_tol.

