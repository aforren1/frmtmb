# Review of lane slopecenter (round of 2026-11-22)

Reviewer: adversarial review, 2026-11-24. Base 00c68f48 (rellib-r23),
lane build `C:/Users/adf44/source/r/wt-slopecenter-lib` (checked: the
installed `opt_basis()` has `recov = FALSE`, so the build is the final
tree). Every script and log below is under `dev/reviews/` in the lane
worktree, named `slopecenter-review-*`. Logs are local.

## Verdict: FIX

The centering itself is right: the map is exact on every structure I
built, and out of sample the default reaches the maximum on all 56 of my
fits where 0.84.0 stopped short on 47. But the outer-Hessian change,
which applies whatever `autoscale` is, breaks a model that 0.84.0 fitted
correctly: a raw polynomial in a calendar year beside a random year
slope. It gives standard errors 2.75 times too large with no warning,
or NaN with a false warning, and, through autoscale_choose(), it makes
the default keep a fit 14.3 units short (F1, F2). Fix those two before
the merge.

## Findings

### F1 (HIGH): outer_re_hessian() takes the place of the design's coordinates

`se_reparam_cov()` and `headroom_reparam_hessian()` now take
`outer_re_hessian(fit, p, free) %||% reparam_hessian_refined(fit$obj, p, M)`.
`outer_re_hessian()` differences along `outer_re_basis()`, which
reparameterizes only the covariance block (the diagonal `par_units`
elsewhere). `reparam_basis()`'s `M` also holds the fixed design's block.
Where the fixed design is ill-conditioned too (`y ~ x + I(x^2) + (1 + x
| g)`, x = 2000 + 3 z), the Hessian the route receives has no design
coordinates. Its condition number at unit diagonal is 3.35e12, the
route returns NULL, and the tiers read the natural Hessian.

Evidence (`slopecenter-review-se.R`, `-quad.R`, `-quad2.R`; reference:
the same model on the standardized column, Richardson Hessian by
numDeriv, coefficients mapped to x's units):

```
y ~ x + I(x^2) + (1 + x | g), x = 2000 + 3 z     fixef SE / reference   fitted SE   warnings
seed 7, default and autoscale = FALSE  before    1 - 2.0e-6              1.2e-5      0
                                       after     2.751                   0.574       0
seed 8, default                        before    1 + 1.8e-6              9.9e-5      0
                                       after     NaN                     0.299       "Large maximum absolute gradient (385 at I(x^2))"
seed 9, default                        before    at the maximum, 1 - 2.4e-7         0
                                       after     14.3 units short, NaN SEs, 3 warnings (F2)
```

`slopecenter-review-quad.R` (seed 7): `se_reparam_cov()` as built
returns NULL; with `outer_re_hessian()` replaced by NULL in the session,
it returns SEs at 1.000 of the reference for all three coefficients.
`-quad2.R` mode B (outer_re_hessian() off) restores seeds 7 and 8
exactly (SE 21880, 22160 against 60190 and NaN); mode C
(outer_re_basis() off) restores seed 9 as well.

The regression reaches `autoscale = FALSE` users, because the Hessian
change runs whatever `autoscale` is.

Fix: difference along the whole basis. Build the coordinates from
`reparam_basis()`'s `M`, with each `"recov"` block through its exact map
(outer_re_coords()) and each design block linear (`at + M q`), and use
them in fit_outer_hessian(), se_reparam_cov() and the headroom. At the
least, take outer_re_hessian() only where `M` has no design block, and
reparam_hessian_refined(M) otherwise (mode B shows that this is enough
for seeds 7 and 8). Add a test: the quadratic in a year, seeds 7 to 9,
SEs as a ratio to the twin, no warning, at the maximum, over 21
roundings.

### F2 (HIGH): the default now keeps a short plain fit over a seeded fit at the maximum

Seed 9 of the design above. On 0.84.0 the default reached the maximum.
On the lane it keeps the plain fit, 14.3 log-likelihood units short.
`autoscale = TRUE` reaches the maximum. The pre-fit is "not converged"
(x and x^2 are collinear in the pre-fit too), so autoscale_choose()
decides. It keeps the seeded fit only if that fit warns at least as
often as the plain one, or warns never and is `autoscale_fit_sound()`.
A raw quadratic in a year is never sound in `par_units` (condition
below 1e-8). On 0.84.0 the plain fit was short and silent (0 warnings),
so the seeded fit won. On the lane, the plain fit's gradient check
correctly warns ("Large maximum absolute gradient (67 at I(x^2))"),
so the plain fit "warns more" and wins (`-quad2.R`, modes A and B).

A correct new warning flips the choice to the wrong fit. The cause is
the rule, not the warning. Fix: do not count the plain fit's own
non-convergence warnings (gradient, headroom, false convergence) in its
favor; or judge `autoscale_fit_sound()` in the basis the SEs use (the
design and covariance coordinates of F1). Measure the fix on the
separated and skew-normal cases the rule was built for.

### F3 (MEDIUM, user decision; confirms the lane's filed item): false warnings at the maximum

Out of sample (`slopecenter-review-oos.R`, my designs, seeds 501 to
508), the default reaches the maximum on all 56 fits, and 6 of them
warn: `us3` 501, `nested` 503, and `trt * year` 501, 503, 505, 507.
That is 4 of 8 on `trt * year`, which the new ratio rule now engages.
The lane's own `fac_year` count is 5 of 10. The filed item gives totals
only (19 of 220, 12 of 1200). NEWS says "36 to 12 of 1200". Give the
per-design rate for `trt * year` in both.

The cause, measured independently (`slopecenter-review-noise.R`): the
objective along each centered theta coordinate, minus its quadratic
fit (h = 1e-5, 13 points):

```
fit              user's tape            centered twin's tape
fac 505          5.8e-5 to 1.1e-4       2.5e-10 to 4.1e-10
us3 501          4.8e-5 to 7.5e-5       3.2e-10 to 6.3e-10
nested 503       5.4e-8 to 2.3e-7       5.1e-12 to 1.1e-11
two_slopes 501   3.5e-10 to 9.5e-10     1.4e-13 to 2.2e-13   (no warning)
```

On fac 505 the raw correlation parameters are 2.1e5 and -1.5e5. The
gradient in the centered coordinates is 1.8e4, which is noise. `Hq` is
indefinite (eigenvalues -4.45e9 and 4.62e9, and `|Eq| / |Hq|` = 1). The
lane's diagnosis (the `us()` density in the user's parameterization
loses digits near a singular Sigma) holds. A consequence it does not
state: on such fits the reported log-likelihood is uncertain at about
1e-4 (fac 505 is 1.4e-4 ABOVE its twin). So a "short by 1.37e-3"
verdict near the threshold is close to the noise.

Is "the Hessian on the pre-fit's centered objective" sound? In exact
arithmetic, yes. The Laplace marginal is invariant under `b = T b'`. My
check (`slopecenter-review-exact.R`) gives the linear predictors equal
to 6e-14 and the block density equal to 1e-10 after the Jacobian
`n_levels log|det T|`. Conditions:
(a) No prior and no bound acts on the centered block's theta or on a
centered fixed column. The pre-fit puts priors on the scaled
parameters, so its objective is then a different one.
(b) Under `autoscale = FALSE` there is no pre-fit, so a centered tape
must be built for the Hessian alone.
(c) The false warnings come from the gradient and convergence checks
as well as the SEs, so those checks must read the centered tape too.
(d) sdreport's joint precision must be mapped by `T` per level.
A stronger route under (a): report the pre-fit's optimum mapped back
exactly, and polish it on the user's tape only where that gains more
than its own noise.

### F4 (LOW): a short autoscale = FALSE fit lost its only warning

`nested` seed 506, `autoscale = FALSE`, 0.389 short. 0.84.0 warned
"Standard errors are not available ... theta_3 ... flat". The lane is
silent (`slopecenter-review-oos-sum.log`). On the lane's own grids and
out-of-sample logs, no short F fit lost its warning and 38 gained one
(`slopecenter-review-fsil.R`). So this is rare, but it happens. Record
it with the LOW item on short fits below the threshold.

### F5 (LOW): tests

- On rellib-r23 (`slopecenter-review-t-before.log`): `pass=15 fail=24
  err=2 warn=4`. The lane recorded 27 failures with the seed-9 case
  still in. Tests 2 and 3 fail for behavioral reasons. Tests 1 and 4
  only error on a missing symbol (weak form). The behavioral assertion
  of test 4, `expect_false(se_edge_cor(f, ...)[j])`, never runs on base.
  Move it before the call to `se_cor_inner_centered()`, so that it is
  seen failing. After: `pass=55 fail=0 err=0 skip=0 warn=0`.
- Test 4 fits `f2` under `suppressWarnings()`. The lane's own filed LOW
  says that fit warns falsely. The lane rules ask for
  `allow_warnings(..., allowed = )` and forbid hiding a defect behind a
  muffled warning. Name the two texts.
- Tolerances are ratios to measured quantities (`1e-8 * |lz|`,
  `rel()` to the twin). OK.
- The removed seed-9 `trt * year` case: the removal is honest and the
  case is filed. But the out-of-sample rate is about 50 percent on that
  design (F3), so put a test that accepts each valid outcome on the
  backlog item.
- There is no test for a design block beside a centered block (F1).

### F6 (LOW): NEWS overstates the Hessian change

"Each now agrees with the same model on the centered column within
1e-4" and "whatever `autoscale` is" are true for the designs measured.
F1 shows a model where the change makes SEs wrong. After the fix, keep
the claim to what was measured.

## Checks that passed

1. **Item 5025 out of sample** (`slopecenter-review-oos.R`,
   `-oos-sum.R`; 7 designs (two slopes, three slopes, nested, `cs()` of
   two, `gr(by =)`, `trt * year`, poisson two slopes) times seeds 501
   to 508. The reference is the larger of lme4 ML and frmtmb on the
   standardized columns; no arm exceeds it by more than 1.3e-4):

   ```
   default short (> 1e-3)   before 47 of 56 (silent 2, max 61.9)   after 0 of 56 (max 7.6e-5)
   autoscale = TRUE short   before 48 of 56                        after 0 of 56
   time D / F, per-design medians  before 0.74 to 7.21             after 0.26 to 1.73
   ```

2. **Item 5074** (`slopecenter-review-se.R`; relative error against
   the Richardson twin): fixed intercept SE -6.3e-3 before, +1.5e-5
   after; sd SEs -0.19 before, 6.5e-6 after; correlation SE NaN
   before, -7.3e-5 after; fitted SEs 6.7e-2 before, 8.5e-6 after; one
   warning before, none after. REML: 4.0e-3 / 6.2e-2 (with false
   convergence) before, 9.6e-5 / 2.1e-5 after. `profile = TRUE`:
   8.8e-3 before, 4.5e-5 after. REML with `autoscale = FALSE`: 6.4e-4
   before, 1.6e-5 after. A ratio-5 column with `autoscale = FALSE`,
   correct before: 5e-6 before, 1.7e-7 after. So the Hessian change does
   not hurt fits that were right, except F1.
3. **The back-map is exact** (`slopecenter-review-exact.R`). For random
   parameters mapped from the pre-fit to the user's coordinates: the
   linear predictor agrees to 7e-14 relative; `T Sigma' T'` agrees with
   Sigma to 1.2e-15; the block density with the Jacobian agrees to
   1.9e-10. This holds for `us()` with three slopes, `trt` plus a year
   (fixed base 1 + trt), `gr(by =)` (one block per by-level, each with
   its own T), `cs()` of two, `gr(dist = "student")`, `gr(cov = A)`,
   `gr(prec = Q)`, a `|p|` block across mu and sigma, weights with an
   offset, rows dropped for NA, `mvbind()`, poisson, nested, a fixed
   `me()` and a `mi()` model. `cs()` of three, `||`,
   `gr(cov =, cor = FALSE)` (split into 1-column blocks) and a block
   with `mo()` are not centered.
   `cs()` at dimension 2 is closed under T: its theta is two free log
   sds and t with rho = -1 + 2 / (1 + e^-t) = tanh(t / 2) on (-1, 1),
   which is every positive definite 2 x 2 matrix. Under `gr(cov = A)`,
   `(I (x) T)(A (x) Sigma')(I (x) T') = A (x) T Sigma' T'`, so the
   user's A is kept. A block with a theta the frame maps to a constant
   is refused centering (autoscale_center_block()).
   The reported fit is always the second stage on the user's frame, so
   exactness affects only the start.
4. **Fixed-effect centering on all non-qualifying columns**
   (`slopecenter-review-fixcen.R`; f, a 3-level factor whose year mean
   moves, `f + x`, `f * x`, a 1e-4-scale x, and rows thinned with
   `frmtmb.unit_ls_cells = 60`): after against before, fixef within
   2.1e-4 relative (the log-likelihood 3.8e-8 higher), SEs within
   3.8e-6, predictions at new data (with a level-by-year cell outside
   the data) within 1.6e-4, prediction SEs within 1.1e-6, a contrast
   `hypothesis()` within 1.1e-5, `conditional_effects()` within 1.6e-4,
   no warnings either way. That is the optimizer's tolerance, nothing
   more.
5. **Overlap with cumse.** No textual conflict. In base line numbers,
   cumse's `R/se-reparam.R` hunk is at 536 to 550 (joint_cov_whole()
   and new functions after it). The lane's hunks are at 65 to 161
   (reparam_basis()) and 797 to 815 (se_reparam_cov()). In
   `R/se-check.R`, cumse is at 4326 to 4677 (se_lost_message(),
   se_pred_warn()); the lane is at 45 to 120 and 635 to 668. cumse does
   not touch `R/fit.R` or `R/autoscale.R`. nlpole, aldglobal and
   quadanchor do not touch the lane's functions. Semantically
   independent: cumse's `joint_cov_held()` reads `cov_fixed_prop` and
   `get_joint_cov()`, which the lane does not change. The lane's tier-4
   `root` (M = the U Jacobian) is a square factor, as before.

## Files written by this review

`dev/reviews/slopecenter-review-{exact,oos,oos-sum,se,quad,quad2,noise,fixcen,fsil,testfile}.R`
and their `.log` / `.tsv` / `.rds` outputs, and this file. Nothing
else was changed. At most two R processes ran at once; none is left
running.
