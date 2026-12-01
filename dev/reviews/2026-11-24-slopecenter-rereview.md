# Re-review of lane slopecenter: fix round 1 and route (b)

Reviewer: adversarial re-review, 2026-11-24. Lane build
`C:/Users/adf44/source/r/wt-slopecenter-lib`, installed at 05:27:38,
after the last source edit at 05:27:03. Base: rellib-r23. Scripts and
logs: `dev/reviews/slopecenter-rr-*` (new), plus the first review's
`slopecenter-review-se.R` and `-testfile.R`, rerun with their output
in `slopecenter-rr-*.log`. At most two R processes ran at once; none
is left running.

## Verdict: FIX

Route (b) is right where it engages. The reported log-likelihood is
the user's objective at the point. The covariance agrees with an
independent Richardson Hessian of the pre-fit to 6.7e-7. No reported
point is below the maximum by more than 6.1e-8. No excluded case
leaks. F1, F2, F4 and F5 are fixed.

One defect blocks the merge (R1). In-sample `fitted()` standard
errors, which read the joint covariance with the random effects, are
wrong and silent where the year's spread is small:

- 2.1e-3 to 9.6e-3 off at sd 0.3;
- up to 116 percent off at sd 0.1;
- up to 1280 times off at sd 0.03.

At sd 0.1 and below, the present route warns on those fits. Route (b)
removes the warnings and keeps the wrong values.

## Findings

### R1 (HIGH): in-sample fitted() SEs wrong and silent at small spreads

Design: `y ~ x + (1 + x | g)`, x = 2000 + s z, two seeds per s
(`slopecenter-rr-lin.R`, `-rr-lin2.R`). The reference is the twin on
the standardized column. The cov.fixed check uses the twin's
Richardson Hessian.

```
                       cov.fixed SEs   fitted() SE (max rel)      population fitted SE   warnings
s 3    route b         <= 3.3e-7       2.0e-6, 9.9e-7             -                      0
s 1    route b         <= 3.8e-7       3.5e-5, 2.3e-4             1.8e-9, 2.8e-9         0
       without (b)                     4.9e-3, 4.6e-3             6.8e-3, 1.9e-2         0
       0.84.0                          5.0e-2, 5.8e-2                                    1, 1
s 0.3  route b         <= 7.0e-7       9.6e-3, 2.1e-3             1.3e-8, 1.5e-8         0
       without (b)                     4.4e-3, 3.3e-2             2.4e-5, 7.4e-5         0
s 0.1  route b         <= 4.3e-6       8.9e-3, 1.16               4.0e-8, 1.5e-7         0
       without (b)                     8.6e-2, 8.0e-2                                    2, 2
s 0.03 route b         <= 5.0e-6       97, 1280 (times)           6.3e-8, 8.1e-8         0
       without (b)                     1.0, 14.2                                         2, 2
s 0.01 route b         <= 2.5e-5       4.2e4, 3.4e4 (times)                              0
```

"Without (b)" means `autoscale_route_b()` replaced by NULL in the
session (`-rr-lin2.R`). The 0.84.0 rows are from
`slopecenter-rr-lin-before.log`.

What is right on route (b): the fixed effects, VarCorr, and population
predictions (`re_formula = NA`, through cov.fixed). What is wrong: the
fitted values with random effects, which read the joint precision.
TMB's sdreport builds that precision from `hessian.fixed = H =
J^-T Hq J^-1`, which is in the user's coordinates. Its inverse loses
digits as the ratio grows. The present route already lost them, and
silently at s = 0.3 and 1 (3.3e-2), so the defect predates route (b).
But at s <= 0.1 the present route warned, and route (b) makes the same
wrong answer silent. A decimal date over a few months (2023.4 +- 0.1)
is a realistic column. The lane's test covers only s = 3 and 1.

Fix: build the joint covariance in the pre-fit's coordinates and map
it by the exact linear map K = blockdiag(J, I (x) T per level), so
that V = K V' K'. For example, take sdreport's joint precision on the
pre-fit's tape (`opt$prefit_point$obj`) and whiten with K, as the
covariance factor already does for cov.fixed. Where that is not
possible, warn when the joint factor is lossy, as `attr(root, "lossy")`
does for cov.fixed. Add a test at s = 0.1 (and on the U route without
route b) that compares in-sample fitted SEs with the twin's as a
ratio.

### R2 (MEDIUM): route (b) does not reach the noisy fits it was built for

All four of my out-of-sample fits that still warn at the maximum
under the default have no route (b): `us3` 501, `nested` 503 and
`trt * year` 503 and 505 (`slopecenter-rr-oos-sum.log`). On these the
first review measured objective noise of 5e-5 to 1.1e-4. The 51
route-(b) fits have noise of 4.9e-10 to 5.0e-8. In both my runs and
the lane's (its 11 left), the pre-fit that `autoscale_fit_sound()`
refuses is the one with the noise. So F3's false warnings fall from 6
to 4 of 56 here, not to 0. NEWS and the backlog item should say that
route (b) does not engage there. The remaining item stays open, as
the lane says.

### R3 (LOW): the reported logLik carries the user's tape noise

`logLik(fit)` = `-fn(p*)` exactly (`slopecenter-rr-consist.log`:
+0.0e+00 on every route-(b) fit). The pre-fit's objective at its
optimum equals it to within 8e-9, at most 4 times the measured noise
(`-rr-oos-sum.log`), so the two are the same model with no constant.
Where the tape is noisy, the reported value is off by that noise: at
s = 0.01 it differs from the twin by -1.97e-4 and +1.65e-4
(`-rr-lin.log`). Recommend reporting the pre-fit's objective at `pc`
(exact in arithmetic, without the noise), and keeping `fn(p*)` as a
check.

### R4 (LOW): `optimizer = "optim"` is not excluded

The findings list "nlminb" among the conditions. The code excludes
only a function optimizer (`!is.function(control$optimizer)`). On
`trt * year` seed 9, `optimizer = "optim"` takes route (b), 3.9e-7
below the default (`-rr-excl.log`); on 5074 it does not engage. No
wrong value was seen. Either exclude non-nlminb optimizers or
correct the findings and NEWS.

### R5 (LOW): memory

`opt$prefit_point` keeps the pre-fit's tape, frame and estimates. At
n = 300 the fit is 2.3 MB against 1.3 MB with `autoscale = FALSE`,
and the RDS file is 516 KB against 366 KB (`-rr-down-fit.log`). The
copy of the frame grows with the data. Keep `pc`, `est` and the plan,
and rebuild the pre-fit's tape on demand (as readRDS() already
forces: see the passed checks).

### R6 (LOW): refit() does not take route (b)

`refit(fit, newresp = y)` starts from the fit's point, so no pre-fit
runs and `prefit_point` is NULL. On this design the fixed-effect SEs
differ by 4.1e-5 from the fit's and no warning is given
(`-rr-down-fit.log`). On a noisy design, `refit()` and
`frm_bootstrap()` replicates take the present route and can warn
where `frm()` does not. `update()` refits through `frm()` and keeps
route (b). Document this, or run the route in refit().

### R7 (LOW): the route-(b) test pins an internal flag

With route (b) switched off, only the `prefit_point` assertion fails
(lane's `t-center-norb.log`). On the unrounded data the present route
does not warn, so the behavior the route exists for, no false warning
at the maximum, is not seen to fail. Use one of the 6 of 21 rounding
draws on which the present route warns, so that the warning
assertion fails without the route. The absent cases allow three
warning texts without asserting where those fits stop. That is
acceptable as a record of the present route, but name the backlog
item there.

### R8 (merge note, consolidation): smoothsd and se_sd_move()

- `R/se-check.R`: both lanes insert a new function at the same point,
  after base line 3561 (the `  1` that ends the body of
  `se_sd_scale()`). slopecenter adds `se_sd_move()`; smoothsd adds
  `se_sd_on_y_scale()`. A three-way merge reports a conflict there.
  Keep both functions.
- No other textual overlap: slopecenter's `se_sd_gain_up()` hunk is at
  base 3508 to 3537, and smoothsd's edit of `se_sd_scale()` is at 3542
  to 3561.
- Semantics are independent. `se_sd_scale()` places the grid
  `se_sd_gain_up()` reads; `se_sd_move()` changes only how each grid
  point moves the block.
- `R/fit.R`: smoothsd's `smooth_sd_refit()` step (after base 1971)
  runs after route (b)'s block (after base 1872). On a fit with a
  smooth and a far-out slope it can replace a route-(b) `opt` (and
  drop `prefit_point`) if it gains more than `grad_tol`. Since
  `grad_tol` (1e-3) is above the noise, that is the right order, but
  test the pair at consolidation.
- cumse, nlpole, aldglobal, quadanchor and parity3 touch none of the
  fix round's functions. aldglobal's `R/confint.R` hunks (base 635 to
  700 and 1829) are away from the lane's two lines (1371 and 1736).

## Checks that passed

1. **F1, F2, F4, F5 against my scripts.**
   - F1 (`slopecenter-rr-se-after.log`, `-rr-se2-after.log`): the
     quadratic in a year gives fixed-effect SEs within 2.6e-7 (seed 7),
     2.1e-6 (seed 8) and 4.1e-8 (seed 9) of the Richardson twin,
     fitted SEs within 5.1e-6, and no warning, under the default and
     `autoscale = FALSE`.
   - F2: seed 9 is at the maximum (+1.1e-9).
   - 5074: intercept SE 1.0e-7, sds 9e-8, correlation -6.8e-5, fitted
     2.1e-6. REML, profile and ratio 5 are unchanged from the first
     review. The 41-unit-short `autoscale = FALSE` fit, silent on
     0.84.0 and on the first build, now warns ("theta_2: the fit
     stopped short").
   - F4 (`-rr-oos-sum.log`): `nested` 506 under `autoscale = FALSE`
     warns again ("theta_5: the fit stopped short"). Short and silent
     F fits: 19 of 49 on 0.84.0 and on the first build, 1 of 49 now.
   - F5: test 4 asserts `se_lost` before the new function, and `f2`
     uses `allow_warnings()` with named texts. `test-slope-center.R`:
     `pass=75 fail=0 err=0 skip=0 warn=0` (`-rr-t-after.log`).
2. **Point, logLik, H, cov.fixed and gradient at p***
   (`slopecenter-rr-consist.log`; 11 designs: a year at sd 3, 0.3 and
   0.03; a correlation near +1 in the centered coordinates, twice; a
   slope sd near 0, twice; two slopes; `me()`; `mi()`;
   `optimizer = "optim"`):
   - logLik + fn(p*) = 0.0 on every fit.
   - `Hq` against an independent Richardson Hessian of the pre-fit's
     objective: at most 6.6e-7 (max-entry relative). SEs from
     `J Hq^-1 J'` against it: at most 6.7e-7.
   - Richardson Hessian of the USER's objective at p*, taken by J:
     8.0e-5 to 3.4e-2 where the tape is smooth enough, and 210 times
     off at sd 0.03 (its noise). SEs from it: 1.5e-4 to 2.7e-2. The
     pre-fit's Hessian is the accurate one.
   - Gradient taken by J: the route's `J^-T g` and the user's own
     gradient agree to every printed digit on every smooth tape
     (6.2e-5 to 5.8e-3 in centered units). At sd 0.03 they differ
     (1.3e-4 against 0.13), which is the user tape's noise (1.2e-5).
   - Leak test: on `me()` and `mi()` models route (b) engages, reaches
     the twin's maximum (8.7e-9, 2.8e-9), and the user's gradient
     equals the route's, so the pre-fit is the user's model there.
     The structural guard against a leak: the polish from p* on the
     user's tape must gain no more than 10 times the noise, and a
     different model would gain by more.
   - The correlation near +1: the pre-fit is not sound, route (b) is
     not taken, and the present route stands. The slope sd near 0:
     route (b) is taken and correct.
3. **The noise gate** (`slopecenter-rr-oos-sum.log`, 51 route-(b)
   fits of 56):
   - No reported point is below the reference by more than 1e-4; the
     largest is 6.1e-8.
   - Noise: median 2.0e-9, maximum 5.0e-8. Gain of the polish: at most
     6.1e-8.
   - A 13-point quadratic residual at h = 1e-5 cannot be inflated by
     smooth curvature, a near-flat direction or a small sd. Higher
     terms over +-6e-5 are below 1e-13 of the curvature, and the
     sd-near-0 designs read 6.8e-10 and 1.3e-9.
   - Only a kink within 6e-5 of p* could inflate it. frmtmb's floors
     are at log sd -345 and at a correlation at its limit, and bounds
     are excluded, so I found none to build. The inner solver's warm
     start is the real noise the gate is meant to measure.
4. **Exclusions** (`slopecenter-rr-excl.log`; 5074 and `trt * year`
   seed 9):
   - Route (b) is taken under the default, under `autoscale = TRUE`
     and with `start =`.
   - It is NOT taken with a prior on the Intercept or on sd, REML,
     `profile = TRUE`, `importance = 20`, a function optimizer,
     `student()` (whose nu bound is a finite bound) or
     `autoscale = FALSE`.
   - `quadrature = TRUE` refuses the vector block before any of this.
   - Whitened designs exist only under REML or profile, which are
     already excluded.
   - `"optim"` is taken (R4).
5. **Downstream** (`slopecenter-rr-down-*.log`):
   - saveRDS() then readRDS() in a fresh process gives identical
     vcov, fixef, fitted SEs (in and out of sample), the gradient,
     `diagnose()` output, Wald and profile `confint()`. The pre-fit
     tape retapes.
   - `update()` keeps route (b) at the same log-likelihood. `refit()`:
     see R6.
   - `frm_bootstrap(nsim = 5)` and `frm_multiple()` ran without
     warnings.
   - emmeans: not tested (my reference grid named a column with no
     fixed effect; the error is mine).
6. **Cost** (`slopecenter-rr-cost.log`, recomputed from the lane's
   TSVs), the default over `autoscale = FALSE` where it engaged:

   | Fits | Build | Median | 90th percentile | n |
   |---|---|---|---|---|
   | Out of sample | fix3 | 1.14 | 2.12 | 200 |
   | Out of sample | rb1 | 0.971 | 2.09 | 200 |
   | Grids | fix3 | 1.14 | 1.80 | 1520 |
   | Grids | rb1 | 1.33 | 2.17 | 1520 |

   This is the lane's table exactly. On the grids route (b) costs
   about 17 percent more at the median.
