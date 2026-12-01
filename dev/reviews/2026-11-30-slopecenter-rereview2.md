# Second re-review of lane slopecenter: fix round 2

Reviewer: adversarial re-review, 2026-11-30. Lane build
`C:/Users/adf44/source/r/wt-slopecenter-lib` (the `fix2j` build of the
findings). Base: rellib-r23. Scripts and logs:
`dev/reviews/slopecenter-rr2-*`. Each Rscript ran alone in its own
shell command. At most two of my R processes ran at once, and only one
ran during the cost measurement. No git operations.

## Verdict: FIX

On the route the lane measured, the centered joint precision is right:

- in-sample `fitted()` SEs within 3.9e-7 of the twin;
- `ranef(condVar = TRUE)` within 1.3e-6;
- predict()'s group-effect draws within 1.4e-5;

at sd 1 down to 0.01, with no warning. But two public readers outside
the lane's list are now wrong:

- **F1:** `marginaleffects::predictions()` with its default vcov
  returns NaN for every row, with a warning, on every fit with a slope
  ratio above 2, down to an age of 40 +- 10. 0.84.0 gave these within
  5e-6.
- **F2:** with a cluster vcov (`~ g`), the SEs are up to 220 percent
  off, with no warning.

Three more findings are MEDIUM: a fit without route (b) loses 0.7 to
2.5 percent silently (F3), the probe can understate the loss by up to
8.6 times (F4), and the prior warning fires on accurate fits (F5).

## Findings

### F1 (HIGH): marginaleffects predictions() are NaN on every centered fit

`slopecenter-rr2-mfx3.R`, `y ~ x + (1 + x | g)`, default fit,
`predictions(fit)` with marginaleffects' default `vcov = TRUE`, seeds
11 and 12:

```
x                ratio   0.84.0: NaN rows, SE vs twin     lane: NaN rows, warning
40 + 10 z        4.3     0 of 300, 7.1e-7 / 5.0e-6        300 of 300, yes
2000 + 300 z     7.0     0 of 300, 1.2e-6 / 5.9e-6        300 of 300, yes
2000 + 30 z      70      0 of 300, 1.8e-6 / 4.9e-6        300 of 300, yes
2000 + 3 z       697     0 of 300, 9.6e-5 / 7.9e-5        300 of 300, yes
```

- It happens with and without route (b): it also happens at age seed
  12 and at 300 z, where `prefit_point` is NULL.
- The warning says "The fixed design of this fit is ill-conditioned,
  so that covariance is held as a factor". That is the wrong cause.
- The mechanism: `cov_held_as_factor()` (`R/interop.R` 1443) refuses
  whenever `sdr$cov_fixed_root` or `sdr$joint_root` exists.
  `sdr_centered_joint()` now sets `joint_root` (with `lossy` FALSE) on
  every fit with a centered block below the dense limit. `prefit_cov()`
  sets `cov_fixed_root` on every route-(b) fit.
- So this round turned a correct 0.84.0 result, on designs as common as
  an age slope, into NaN.
- The lane's suites did not catch it: the interop tests use no year or
  age slope.
- Fix: refuse only a factor that cannot carry the product. One way is
  the `lossy` attribute the lane already sets (`cov_products_lossy()`).
  Another is to measure the cancellation that the illse review guarded
  against, rather than the mere presence of a factor. Test that
  `predictions()` on an age slope (ratio 4) and a year slope (ratio
  697) matches the twin.
- Also check emmeans (`R/interop.R` 706 reads `cov_fixed_root` or
  `joint_root`). I did not measure it.

### F2 (HIGH): the cluster-sandwich reader is wrong and silent

`interop_joint_from_outer()` (`R/interop.R` 867) takes
`Wrr = solve(Q_rr)` and `J = -Wrr Q_rf` from the mapped joint precision
in the user's coordinates. It serves
`marginaleffects::predictions(vcov = ~ g)` and the other user vcovs.
No probe covers it: `joint_center` is kept only without `joint_root`
or with `cov_fixed_prop`, and the lane's list of readers does not name
it.

- `slopecenter-rr2-mfx2.log` (public path, seed 12), SE against the
  twin's `predictions(vcov = ~ g)`, 0 warnings:
  - sd 1: 2.0e-5
  - sd 0.03: 5.8e-3
  - sd 0.01: 1.6 (160 percent)
- `slopecenter-rr2-mfx.log` (seed 11): sd 0.1: 3.9e-4; sd 0.01: 2.2.
- `slopecenter-rr2-readers.log`, `interop` column (`a' V a` on
  in-sample loads, default fits): 1.6e-4 and 2.3e-4 at sd 0.1; 5.9e-3
  and 8.6e-3 at sd 0.03; 1.3 and 1.5 at sd 0.01.

Fix: form `Wrr = K_r Qc_rr^-1 K_r'` and `J = K_r Jc K_f^-1` from the
centered tape, as the lane's own note proposes for `joint_cov_repair()`.
Or at least run `joint_reader_check()` for this reader too. Add the
cluster vcov to the year test.

### F3 (MEDIUM): without route (b), outer SEs and condSD lose digits silently

When route (b) does not engage, the fit takes the present route. That
happens when the pre-fit is not sound, when the polish gains more than
10 times the noise, or under `optimizer = "optim"`. On the present
route the outer Hessian is the user's tape's, differenced along U. The
centered joint precision is handed that Hessian (`J' Hn J`), so it
inherits the outer loss, and the reader probe cannot see it.

`slopecenter-rr2-more.log` part (c) has route (b) switched off in the
session. These fits are at the twin's maximum (within 1.1e-8 to
2.6e-7), with 0 warnings. cov.fixed SE against the twin's Richardson
Hessian, mapped exactly:

```
sd 3    fixed 3.9e-6, 1.1e-6 ; theta <= 3.6e-6        fitted SE 5.7e-5, 1.2e-5
sd 1    fixed 6.9e-3, 2.1e-2 ; theta <= 4.9e-4        fitted SE 4.9e-3, 4.6e-3
sd 0.3  fixed 5.9e-8, 1.6e-5 ; theta 7.1e-4, 1.0e-3   fitted SE 8.7e-4, 4.4e-4
```

With route (b) on, the same fits are within 7e-7 everywhere.
`slopecenter-rr2-readers.log`, `norb` rows: condSD 1.2e-2 and 2.5e-2
at sd 1, and 8.0e-4 and 1.0e-3 at sd 0.3. The probe reads 4.5e-9 to
6.9e-9, quiet.

This predates fix round 2 (the first re-review measured 4.9e-3 at
sd 1 without route b). But the coordinator asked whether any route
still loses digits silently, and this one does. In my out-of-sample
set, 5 of 56 fits took this route.

Fix: wherever `centered_tape()` exists, take the outer Hessian on it
(as `prefit_outer_hessian()` does), at the fit's estimates mapped. The
tape is already rebuilt for the joint precision, so the Hessian costs
one more set of gradient differences.

### F4 (MEDIUM): the probe understates the reader's loss; 1e-5 is too loose

Above the dense limit (`joint_root_max = 10`,
`slopecenter-rr2-readers.log`, `root10` rows), I compared the probe (a
relative error of a variance) with the in-sample `fitted()` SE error
against the twin:

| sd | Probe | fitted SE error | Warns? |
|---|---|---|---|
| 1 | 6.6e-9, 1.4e-8 | 2.7e-8, 6.0e-8 | no |
| 0.3 | 8.2e-7, 1.6e-6 | 1.1e-6, 3.4e-6 | no |
| 0.1 | 2.5e-5, 2.0e-5 | 2.2e-5, 4.4e-5 | yes |
| 0.03 | 9.5e-4, 7.5e-4 | 1.1e-3, 2.4e-3 | yes |
| 0.01 | 2.3e-2, 2.7e-2 | 3.1e-2, 5.8e-2 | yes |

- The lane's table puts the probe beside the SE error. But the probe
  is a variance, and a variance's relative error is about twice its
  SE's. In variance terms, fitted() reads 1.8 to 8.6 times what the
  probe says (8.6 at sd 1 seed 12).
- With `joint_probe_tol = 1e-5`, a fit can pass quietly with a
  variance loss up to about 8.6e-5, an SE error of about 4.3e-5. That
  is eight times the 5e-6 the roxygen of `joint_probe_tol` promises.
  No measured fit fell in that gap (sd 0.3 is at 3.4e-6, sd 0.1 warns),
  but the margin is the probe's luck.
- The loads are synthetic: the fixed effects and one level, two sign
  patterns, at the first and the last level. A fitted() row is
  `(X_i, Z_i)`, and the worst row is not among them.
- Fix: probe with the reader's actual loads (the in-sample rows of
  X and Z; at n rows that is n quadratic forms in a W that already
  exists), or lower the tolerance to 1e-6 on the variance. Record the
  table in variance terms.
- No false warning above the limit: every warned fit has a real SE
  error of at least 2.2e-5.

### F5 (MEDIUM): the prior warning fires on accurate fits

Under a prior there is no centered tape, and `sdr$joint_lossy` warns
at the first `fitted()` whatever the loss (`slopecenter-rr2-more.log`
part (b), `prior(normal(0, 100), class = b)`; fitted SE against the
twin with the same prior):

```
sd 300 (ratio 7):   7.4e-7, 4.4e-6   warns
sd 30  (ratio 70):  9.0e-7, 4.0e-6   warns
sd 3   (ratio 697): 2.4e-5, 5.6e-5   warns
```

At ratios 7 and 70 the SEs meet the lane's own 5e-6, and the warning
is false. The lane rules say a warning on a correct fit is worse than
none. Any fit with a prior and a slope ratio above 2 hits this: an age
slope with any prior warns at `fitted()`. Where the fit has no prior
and the loss is real, the same readers give the right values at sd 0.1
(sd 1 to 0.1 in the `prior` rows of `-rr2-readers.log`: 1.3e-3 to
8.6e-2). The warning is right there.

Fix: measure rather than assume. For example, run `joint_probe()`'s
comparison against a centered tape built with the prior carried into
the centered coordinates (a normal prior on a linear map is linear),
or use an a-priori bound from `cond(T)` per level. Warn only above the
tolerance.

### F6 (LOW): repaired covariance: fitted SEs 7 to 10 times worse than round 1, below the tolerance

The quadratic in a year (seeds 7 to 9, `cov_fixed_prop`;
`slopecenter-rr2-more.log` part (d)): fitted SE against the twin is
2.0e-5, 3.3e-5 and 3.8e-5. On the round-1 build it was 2.9e-6, 5.1e-6
and 3.5e-6 (`slopecenter-rr-se2-after.log`). The probe reads 6.4e-11
to 9.7e-11, quiet. The loss is outside the inverse the probe measures
(the repaired outer block or its coupling `Q_rf`). 3.8e-5 is above
`joint_probe_tol`'s own SE equivalent (5e-6), and silent. condSD is
within 5.2e-6.

### F7 (merge notes)

- parity3's `re_cov_ctx()` (`frmtmb-wt-parity3/R/methods-fit.R` 2722)
  already reads `sdr$joint_root` when it is there (route "jc" with
  `root`). The lane's note that it "should read `sdr$joint_root`" is
  satisfied.
- Two parity3 routes need a decision at consolidation:
  - parity3 sends any fit with `cov_fixed_root` (every route-(b) fit)
    to `get_joint_cov()`, which is right.
  - Above the dense limit without a repair, its "sparse" route takes
    `Matrix::Cholesky(Q)` in the user's coordinates for coef()'s
    mode-coefficient covariances. That reader is not probed. Its
    `joint_precision()` call does trigger `joint_reader_check()`, but
    the check measures the dense inverse, not the sparse one.
- cumse's `joint_cov_whole()` (`frmtmb-wt-cumse/R/se-reparam.R` 557)
  returns the repaired covariance first (`joint_cov_held()`), then
  `joint_cov_inverse()`, which reads `joint_root` when present and
  otherwise calls `solve_joint_precision()`. A root with a `rows`
  attribute goes to `jcs_joint_cov(white = TRUE)`. The lane's centered
  root has no such attribute, so it is formed as `root root'`. The lane's note and its
  `joint_reader_check()` branches (`cov_fixed_prop` set: `solve(Q_rr)`;
  else `solve_joint_precision(Q)`) match cumse's readers. cumse's
  `Vinverse` cache keys on `Q`, which the centered map sets once, so
  no stale entry.
- Not in the lane's list: `interop_joint_from_outer()` (F2),
  `cov_held_as_factor()` (F1), and `jcs_joint_cov()`'s sparse
  Cholesky of `Q_rr`. `jcs_joint_cov()` returns NULL when `joint_root`
  or `cov_fixed_root` exists, so it is reached only above the limit
  without route (b).

## Checks that passed

1. **Readers on route (b) below the dense limit**
   (`slopecenter-rr2-readers.log`, `default` rows; sd 1 to 0.01, seeds
   11 and 12, log-likelihood within 6.3e-13 of the twin, no warning):
   in-sample `fitted()` SE at most 3.9e-7, ranef condSD (slope) at
   most 1.3e-6, predict()'s draws (`z' Qrr^-1 z` through the drawer's
   own sparse Cholesky) at most 1.6e-5. This matches the lane's table.
2. **Above the dense limit**, condSD (sparse centered solves) is within
   2.6e-6 at sd 0.03 and 2.0e-5 at sd 0.01, and the drawer within
   1.4e-5. The probe warns exactly where the fitted SE error exceeds
   2e-5 (F4 for the margin).
3. **The prior arm warns** at every sd where the loss is real.
   Readers report at most one warning per fit.
4. `coef()` returns estimates only (20 x 2, no Est.Error), on the lane
   and on 0.84.0. It is not an SE reader in this tree; parity3 adds
   one (F7).

## Cost (F8, LOW): the rise on the grids is real, not noise

I re-measured with only my one R process running the lane's own grid
scripts, in turn, on the lane library (`slopecenter-rr2-cost-run.R`,
log `-rr2-cost.log`, 632 s). Other lanes' processes were on the
machine (22 R processes at the start, R CMD checks and session runs);
I could not stop those. The default's time over `autoscale = FALSE`
where it engaged, 1520 fits:

```
this run (fix2j)   median 1.50, 90th 2.40   (calib 1.20 / 2.17 twice; calib2 1.80 / 2.75, 1.71 / 2.60)
lane fix2f         median 1.50, 90th 2.40
lane rb1           median 1.33, 90th 2.17
lane fix3          median 1.14, 90th 1.80
```

My run reproduces the lane's fix2f figures to three digits on a
differently loaded machine, so the lane's attribution of the rise from
1.33 / 2.17 to "OpenBLAS running beside it" does not hold. Fix round 2
costs about 13 percent more at the median, and route (b) and round 2
together 32 percent more than fix3. The likely source is the centered
tape and its second sdreport at fit time; I did not profile it.
Record it as a measured cost in the findings and NEWS, or move the
centered joint work behind the first reader.

The lane's out-of-sample figure (1.00 / 1.80) was not re-measured.
