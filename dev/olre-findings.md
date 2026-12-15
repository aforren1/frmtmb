# Lane olre (round R2): the observation-level and one-level checks

Base a7d3a6d2 (frmtmb 0.89.1). Build: `C:/Users/adf44/source/r/wt-olre-lib`
ahead of rellib-r31 (RTMB 3.0, brms 2.24.0, R 4.6.1); "before" arm:
rellib-r31 alone. Every log header prints the arm, frmtmb's library, RTMB
and brms, and (since the review) the BLAS and LAPACK that R reports and
the R home of the process (`dev/olre-hdr.R`). Logs are gitignored; every
number below is pasted from the log named beside it.

The review (`dev/reviews/2026-12-14-olre.md`, verdict FIX) found M1 to
M3 and m1 to m5. Section "Review fixes" gives each; the sections below
are updated to the fixed build. The full driver (suites, sessions,
[JOIN], R CMD check) ran on the pre-review build; after the fixes every
test file that names olre, weights with sigma, or `mo()` was rerun, one
file per process (section "Review fixes").

## Files changed

- `R/fit.R`: `check_re_structure()` (nlev_1 through a nonlinear formula;
  `olre_confounded()` moved last in the olre `if`; the olre verdict names a
  `mo()` simplex), new `nlev1_body_partner()`, `olre_confounded()` (random
  effect on sigma seen through `Z`; one `mo()` term beside an intercept
  with `w * exp(-2 * o)` the same on every row; the weights of each cell
  sum to its rows), the roxygen of `check_olre` and a small hunk of
  `check_nlev_1` (startchk owns the rest of that roxygen).
- `R/se-check.R` (small hunk, `se_explained_pars()`): an olre verdict
  explains the simplex of a `mo()` term on sigma.
- `man/frmtmb_control.Rd` (roxygen).
- `tests/testthat/test-cert.R`: in "a structure's verdict is given only
  where it confounds", weights of 0.5 moved from the present cases to an
  absent case (level "edge"); three new `test_that()` blocks after it.
- `tests/testthat/test-weights-unbounded.R` (outside the lane's brief,
  one pin): in "a free coefficient that moves one cell's rows alone is
  refused", `expect_true(all(grepl(olre, r1$warns)))` passed on the
  build only because `r1$warns` was empty. It now asserts no olre
  warning, no olre reason and level "edge" (section "Rerun after the
  review fixes").
- `NEWS.md`: new top heading `# frmtmb (development version)`, six
  bullets (four BREAKING).

Bump: minor (0.90.0, the round's). No new dependency or floor.

## Per item

### 1. student() (LOW): no verdict; documented

Measured (`dev/olre-probe1.R student`, log `dev/olre-probe1-st-re-before.log`,
rellib-r31; the check does not reach student(), so the lane's build gives
the same): `y ~ x + (1 | obs)`, student(), n 300, tau 0.5, sigma 0.6, data
drawn with nu in {3, 5, 10, 30, 100, 1000}, seeds `100 * s + nu`:

```
arm: before | frmtmb 0.89.1 (C:/Users/adf44/source/r/rellib-r31) | RTMB 3.0 | brms 2.24.0 | R 4.6.1
student nu 3 seed 1 | certified |  betad:sigma_(Intercept)=-0.2704 (SE 0.11848) betad:nu_(Intercept)=1.3122 (SE 0.37732) theta:theta_1=-1.7006 (SE 1.46928)
student nu 3 seed 2 | certified |  betad:sigma_(Intercept)=-0.2219 (SE 0.12101) betad:nu_(Intercept)=1.2236 (SE 0.38579) theta:theta_1=-3.1244 (SE 27.67749)
student nu 5 seed 1 | edge   boundary[sd_obs__Intercept] |  betad:sigma_(Intercept)=-0.2281 (SE 0.06771) betad:nu_(Intercept)=1.9098 (SE 0.47815) theta:theta_1=-6.9768 (SE NaN)
student nu 5 seed 2 | certified |  betad:sigma_(Intercept)=-0.2237 (SE 0.13281) betad:nu_(Intercept)=2.3400 (SE 0.72297) theta:theta_1=-4.0282 (SE 211.83516)
student nu 10 seed 1 | edge   boundary[sd_obs__Intercept] |  betad:sigma_(Intercept)=-0.2737 (SE 0.06730) betad:nu_(Intercept)=2.7537 (SE 0.94343) theta:theta_1=-7.8123 (SE NaN)
student nu 10 seed 2 | edge   boundary[sd_obs__Intercept] |  betad:sigma_(Intercept)=-0.1943 (SE 0.07312) betad:nu_(Intercept)=3.1242 (SE 1.48949) theta:theta_1=-7.9645 (SE NaN)
student nu 30 seed 1 | edge   boundary[sd_obs__Intercept] |  betad:sigma_(Intercept)=-0.2466 (SE 0.06927) betad:nu_(Intercept)=5.2180 (SE 10.42701) theta:theta_1=-5.7560 (SE NaN)
student nu 30 seed 2 | se   limit[nu_(Intercept)] lost_se[sigma_(Intercept),sd_obs__Intercept] |  betad:sigma_(Intercept)=-0.2620 (SE NaN) betad:nu_(Intercept)=19.5964 (SE NaN) theta:theta_1=-1.3237 (SE NaN)
student nu 100 seed 1 | se   limit[nu_(Intercept)] lost_se[sigma_(Intercept),sd_obs__Intercept] |  betad:sigma_(Intercept)=-0.2828 (SE NaN) betad:nu_(Intercept)=19.1450 (SE NaN) theta:theta_1=-1.3012 (SE NaN)
student nu 100 seed 2 | edge   boundary[sd_obs__Intercept] |  betad:sigma_(Intercept)=-0.3030 (SE 0.06621) betad:nu_(Intercept)=3.2422 (SE 1.43266) theta:theta_1=-7.3710 (SE NaN)
student nu 1000 seed 1 | se   limit[nu_(Intercept)] lost_se[sigma_(Intercept),sd_obs__Intercept] |  betad:sigma_(Intercept)=-0.2955 (SE NaN) betad:nu_(Intercept)=19.0549 (SE NaN) theta:theta_1=-1.9108 (SE NaN)
student nu 1000 seed 2 | edge   boundary[sd_obs__Intercept] |  betad:sigma_(Intercept)=-0.2762 (SE 0.06975) betad:nu_(Intercept)=3.4154 (SE 1.82420) theta:theta_1=-7.6285 (SE NaN)
student nu fixed 3 | certified |  betad:sigma_(Intercept)=-0.4068 (SE 0.08073) theta:theta_1=-1.2200 (SE 0.35662)
student nu fixed 30 | certified |  betad:sigma_(Intercept)=-0.2882 (SE 0.14314) theta:theta_1=-2.0138 (SE 4.55035)
student nu fixed 1000 | certified |  betad:sigma_(Intercept)=-0.3382 (SE 0.79407) theta:theta_1=-1.3557 (SE 6.07682)
```

- With nu fixed (`bf(nu = )`) the likelihood is not flat at any nu: at nu
  1000 the fit is certified with sigma's SE 0.794 and the sd's 6.08 (log
  scale), large but finite and the curvature's own. So a verdict of
  confounding is never a proof for student().
- With nu free, 3 of the 12 fits run nu to its limit (log(nu) about 19),
  and the existing verdicts say it: "se" with `limit[nu_(Intercept)]` and
  `lost_se[sigma_(Intercept), sd_obs__Intercept]`. Six read "edge" with
  the sd at its boundary, three "certified" with finite SEs.
- Decision: no olre verdict for student(). `?frmtmb_control` now says
  that the tails separate the two only where nu is small, that the SEs
  grow with nu, and that a nu at its limit is reported with the SEs it
  loses (item 8).

### 2. mo() on sigma (LOW): fixed, new verdict

`sigma ~ mo(z)` is `a + b * m_z` with `m` monotone from 0 to 1: it reaches
every monotone vector of cell values. tau^2 moves every cell's sigma^2 by
the same amount, which keeps their order, so the likelihood is flat
along a curve inside the constraint. The fit's logLik equals that of
`sigma ~ factor(z)` to the last printed digit (-469.4170369, seed 1,
`dev/olre-probe1-mo-nl-before.log`). `olre_confounded()` now accepts one
`mo()` term (no multiplier, one column) beside a constant column, the
cells being its codes. `w * exp(-2 * o)` must be the same on every row,
not only inside each cell (review M3): the trade moves cell c's sigma^2
by `delta * s_c`, which keeps the cells' order only where `s` is one
number. The weights-sum rule of item 6 applies per cell. Not
accepted (not saturated or not free): `sigma ~ 0 + mo(z)` (the lowest
level's sigma is fixed at 1), `sigma ~ g + mo(z)`, two `mo()` terms, a
`mo()` with a multiplier.

20 ulp draws (`dev/olre-accept.R`, logs `dev/olre-accept-{before,after}.log`):

```
arm: before | frmtmb 0.89.1 (C:/Users/adf44/source/r/rellib-r31) | RTMB 3.0 | brms 2.24.0 | R 4.6.1
arm: after | frmtmb 0.89.1 (C:/Users/adf44/source/r/wt-olre-lib) | RTMB 3.0 | brms 2.24.0 | R 4.6.1
COUNT mo arm=before: olre in 0 of 20, warned 0 of 20; levels se:20
COUNT mo_absent arm=before: olre in 0 of 20, warned 0 of 20; levels certified:20
COUNT mo arm=after: olre in 20 of 20, warned 20 of 20; levels se:20
COUNT mo_absent arm=after: olre in 0 of 20, warned 0 of 20; levels certified:20
```

### 3. A random effect on sigma (LOW): no verdict; a false verdict removed

The check meant to skip a sigma with a random effect, but it tested the
linear predictor's `comp_ids`, which the frame deletes (R/frame.R,
`lp[["comp_ids"]] <- NULL`), so on 0.89.1 `sigma ~ 1 + (1 | h)` (30
levels) got the olre verdict (level "se") with both sds' SEs finite.
Measured (`dev/olre-probe1.R resig`):

```
arm: before | frmtmb 0.89.1 (C:/Users/adf44/source/r/rellib-r31) | RTMB 3.0 | brms 2.24.0 | R 4.6.1
sigma ~ (1|h), H 5 seed 1 | ERROR: The optimizer failed on this model (gaussian, ML, nlminb): NA/NaN gradient evaluati | 
sigma ~ (1|h), H 5 seed 2 | ERROR: The optimizer failed on this model (gaussian, ML, nlminb): NA/NaN gradient evaluati | 
sigma ~ (1|h), H 10 seed 1 | ERROR: The optimizer failed on this model (gaussian, ML, nlminb): NA/NaN gradient evaluati | 
sigma ~ (1|h), H 10 seed 2 | ERROR: The optimizer failed on this model (gaussian, ML, nlminb): NA/NaN gradient evaluati | 
sigma ~ (1|h), H 30 seed 1 | se   olre[sd_obs__Intercept,sigma_(Intercept)] |  betad:sigma_(Intercept)=-0.1706 (SE 0.09419) theta:theta_1=-1.7913 (SE 0.75086)
sigma ~ (1|h), H 30 seed 2 | se   olre[sd_obs__Intercept,sigma_(Intercept)] |  betad:sigma_(Intercept)=-0.2860 (SE 0.10561) theta:theta_1=-1.5775 (SE 1.24548)
arm: after | frmtmb 0.89.1 (C:/Users/adf44/source/r/wt-olre-lib) | RTMB 3.0 | brms 2.24.0 | R 4.6.1
sigma ~ (1|h), H 5 seed 1 | ERROR: The optimizer failed on this model (gaussian, ML, nlminb): NA/NaN gradient evaluati | 
sigma ~ (1|h), H 5 seed 2 | ERROR: The optimizer failed on this model (gaussian, ML, nlminb): NA/NaN gradient evaluati | 
sigma ~ (1|h), H 10 seed 1 | ERROR: The optimizer failed on this model (gaussian, ML, nlminb): NA/NaN gradient evaluati | 
sigma ~ (1|h), H 10 seed 2 | ERROR: The optimizer failed on this model (gaussian, ML, nlminb): NA/NaN gradient evaluati | 
sigma ~ (1|h), H 30 seed 1 | certified |  betad:sigma_(Intercept)=-0.1706 (SE 0.09419) theta:theta_1=-1.7913 (SE 0.75086) theta:theta_2=-0.9202 (SE 0.18384)
sigma ~ (1|h), H 30 seed 2 | certified |  betad:sigma_(Intercept)=-0.2860 (SE 0.10561) theta:theta_1=-1.5775 (SE 1.24548) theta:theta_2=-2.2746 (SE 0.84754)
```

The likelihood is not flat: tau^2 moves each log sigma_h by a different
amount, which the normal law of the u_h reads. No verdict is a proof, so
none is given; `olre_confounded()` now returns FALSE where sigma has a
`Z`. `?frmtmb_control` says the split can be weakly identified there.

20 ulp draws (`dev/olre-accept.R`, logs `dev/olre-accept-{before,after}.log`):

```
arm: before | frmtmb 0.89.1 (C:/Users/adf44/source/r/rellib-r31) | RTMB 3.0 | brms 2.24.0 | R 4.6.1
arm: after | frmtmb 0.89.1 (C:/Users/adf44/source/r/wt-olre-lib) | RTMB 3.0 | brms 2.24.0 | R 4.6.1
COUNT resig arm=before: olre in 20 of 20, warned 20 of 20; levels se:20
COUNT resig arm=after: olre in 0 of 20, warned 0 of 20; levels certified:20
```

### 4. nlev_1 through a nonlinear formula (LOW): fixed

`nlev1_body_partner()`: for a one-level scalar block on nlpar `b` whose
own fixed design does not hold its column `z`, it looks for another
nlpar `a` such that every nonlinear formula of the response that reads
`a` or `b` has identical `D(body, a)` and `D(body, b)`, and `z` lies in
`a`'s fixed design (its `mo()` columns dropped). Equal partial
derivatives everywhere mean the formula reads the two only through
`a + b`, so the shift `u * z` of `b` is undone by `-u * z` on `a`: a
proof. A formula `D()` cannot read (an unknown function) is taken as not
confounded. Not covered (documented by omission): a product such as
`a * exp(b)`, confounded through a scale rather than a sum.

Probe (`dev/olre-probe1.R nl`, seed 4, n 200; sd on the log scale):

```
arm: before | frmtmb 0.89.1 (C:/Users/adf44/source/r/rellib-r31) | RTMB 3.0 | brms 2.24.0 | R 4.6.1
y ~ a + b, a ~ 1, b ~ 0 + (1|g1) | edge   boundary[sd_g1__b_Intercept] |  theta:theta_1=-11.4192 (SE NaN)
y ~ a + b + c * x, a ~ 1, b ~ 0 + (1|g1), c ~ 1 | edge   boundary[sd_g1__b_Intercept] |  theta:theta_1=-11.8059 (SE NaN)
ye ~ exp(a + b), a ~ 1 + x, b ~ 0 + (1|g1) | edge   boundary[sd_g1__b_Intercept] |  theta:theta_1=-13.81892 (SE NaN)
y ~ a + b, a ~ 0 + f, b ~ 0 + (1|g1) | edge   boundary[sd_g1__b_Intercept] |  theta:theta_1=-11.2180 (SE NaN)
absent: yx ~ a + b * x, a ~ 1, b ~ 0 + (1|g1) | certified |  theta:theta_1=-0.3717 (SE 0.70982)
absent: y ~ a + b, a ~ 0 + x, b ~ 0 + (1|g1) | certified |  theta:theta_1=0.5087 (SE 0.70753)
own design (caught before): y ~ a + b, a ~ 1, b ~ 1 + (1|g1) | edge   nlev_1[sd_g1__b_Intercept] |  theta:theta_1=-11.8059 (SE NaN)
arm: after | frmtmb 0.89.1 (C:/Users/adf44/source/r/wt-olre-lib) | RTMB 3.0 | brms 2.24.0 | R 4.6.1
y ~ a + b, a ~ 1, b ~ 0 + (1|g1) | edge   nlev_1[sd_g1__b_Intercept] |  theta:theta_1=-11.4192 (SE NaN)
y ~ a + b + c * x, a ~ 1, b ~ 0 + (1|g1), c ~ 1 | edge   nlev_1[sd_g1__b_Intercept] |  theta:theta_1=-11.8059 (SE NaN)
ye ~ exp(a + b), a ~ 1 + x, b ~ 0 + (1|g1) | edge   nlev_1[sd_g1__b_Intercept] |  theta:theta_1=-13.81892 (SE NaN)
y ~ a + b, a ~ 0 + f, b ~ 0 + (1|g1) | edge   nlev_1[sd_g1__b_Intercept] |  theta:theta_1=-11.2180 (SE NaN)
absent: yx ~ a + b * x, a ~ 1, b ~ 0 + (1|g1) | certified |  theta:theta_1=-0.3717 (SE 0.70982)
absent: y ~ a + b, a ~ 0 + x, b ~ 0 + (1|g1) | certified |  theta:theta_1=0.5087 (SE 0.70753)
own design (caught before): y ~ a + b, a ~ 1, b ~ 1 + (1|g1) | edge   nlev_1[sd_g1__b_Intercept] |  theta:theta_1=-11.8059 (SE NaN)
```

20 ulp draws (`dev/olre-accept.R`, logs `dev/olre-accept-{before,after}.log`):

```
arm: before | frmtmb 0.89.1 (C:/Users/adf44/source/r/rellib-r31) | RTMB 3.0 | brms 2.24.0 | R 4.6.1
arm: after | frmtmb 0.89.1 (C:/Users/adf44/source/r/wt-olre-lib) | RTMB 3.0 | brms 2.24.0 | R 4.6.1
COUNT nl arm=before: nlev_1 in 0 of 20, warned 0 of 20; levels edge:20
COUNT nl_absent arm=before: nlev_1 in 0 of 20, warned 0 of 20; levels certified:20
COUNT nl arm=after: nlev_1 in 20 of 20, warned 20 of 20; levels edge:20
COUNT nl_absent arm=after: nlev_1 in 0 of 20, warned 0 of 20; levels certified:20
```

### 5. The cell test before the cheap tests (LOW): fixed

`olre_confounded()` is now the last condition of the olre `if`, after
`n_levels == n_obs`, `dim == 1`, the family and the dpar. Timing
(`dev/olre-timing.R`, log `dev/olre-timing.log`): one process, the same
frame of `y ~ x + (1 | g)` (1000 levels), the a7d3a6d2 copy of
`check_re_structure()` and `olre_confounded()` evaluated in the namespace
("before") interleaved with the installed lane build ("after"), 7 rounds;
results `identical()`:

```
arm: after | frmtmb 0.89.1 (C:/Users/adf44/source/r/wt-olre-lib) | RTMB 3.0 | brms 2.24.0 | R 4.6.1
rows 100000: before 0.120 0.150 0.110 0.110 0.100 0.100 0.110 s (median 0.110); after 0.000 0.000 0.000 0.000 0.000 0.000 0.000 s (median 0.000)
rows 100000: olre_confounded() alone 0.110 0.110 0.110 0.110 0.110 s
rows 1e+06: before 1.330 1.180 1.190 1.200 1.240 1.220 1.170 s (median 1.200); after 0.000 0.000 0.000 0.000 0.000 0.000 0.000 s (median 0.000)
rows 1e+06: olre_confounded() alone 1.200 1.190 1.230 1.210 1.230 s
```

### 6 to 9. `?frmtmb_control` and NEWS (LOW): fixed

The check_olre block now states the cell rule as `w * exp(-2 * o)` the
same on every row of a cell, and (review M2) the weights of each cell
summing to its number of rows. A weight multiplies its row's
log-likelihood, so with the effect integrated out a live row adds
`(1 - w) * log(sigma)` beside its normal term; the trade moves the
cell's log(sigma), so the likelihood is flat only where `sum(w)` equals
the rows. Pinned in test-cert.R: weights 0.5 / 1.5 with sigma offset
`0.5 * log(w)` fire; 0.5 / 1.2 with the same offset, constant 0.8 and
constant 0.5 do not and read "edge". The block also states a numeric
predictor with two values as in effect a factor (pinned: `sigma ~ x2`,
x2 in {0, 1}, fires), the mo() case, the random effect on sigma, and the
student() case as measured in item 1. No line of the check_olre or
check_nlev_1 block is over 80 characters now (the two long lines were
3530 and 3548 of R/fit.R). No sentence of the new NEWS section or of the
check_olre block is over 25 words (review m4; list items counted one by
one). NEWS: the released 0.89.0 section is not edited (new sections
only); the new bullets state the corrected rule, and a BREAKING bullet
says that weights not summing to the rows no longer warn.

## Review fixes

### M1. `NCOL(NULL)` is 1 before R 4.4.0

`olre_confounded()` now tests sigma's random-effect design with
`!is.null(sig[["Z"]]) && ncol(sig[["Z"]]) > 0L`, and
`nlev1_body_partner()` skips a predictor with `is.null(l[["X"]]) ||
!NCOL(l[["X"]])`. No other `NCOL`/`NROW` in the lane's hunks reads a
value that can be NULL (the mo() branch reads `X` only after the
`nl_body` and `is.null(X)` exits). Frames probed (`dev/olre-probe-null.R`):
sigma's `Z` is NULL where sigma has no group term; a nonlinear `mu`'s
`X` is NULL, but it has a body and is skipped first, so the `X` guard of
`nlev1_body_partner()` is defensive.

New test "the structure checks read a design with no columns as none"
(test-cert.R): it runs `olre_confounded()` and `nlev1_body_partner()`
once as installed and once with an `NCOL` that returns 1 for NULL (the
pre-4.4.0 rule) put in front of the namespace, and expects TRUE and "a"
both times. It does not depend on the R that runs it. It catches the
defect (`dev/olre-m1-check.R`, log `dev/olre-m1-check.log`; the
pre-review guard put back into the installed body):

```
arm: after | frmtmb 0.89.1 (C:/Users/adf44/source/r/wt-olre-lib) | RTMB 3.0 | brms 2.24.0 | R 4.6.1
guard swapped: 1 
fixed, NCOL(NULL) = 1: TRUE 
pre-review, NCOL(NULL) = 1: FALSE 
pre-review, this R's NCOL: TRUE 
```

### M2. The weights of each cell must sum to its rows

A row of weight w contributes the integral over u of
`N(y; mu + u, sigma^2)^w N(u; 0, tau^2)`, which is
`sigma^(1 - w) * N(y; mu, tau^2 + sigma^2 / w)` up to a constant. The
trade along the flat curve moves the cell's `log(sigma)`, so with
`w * exp(-2 * o)` constant the likelihood is flat only where
`sum(1 - w)` is 0 in each cell. `olre_confounded()` now also requires
`abs(sum(w) - n_c) / n_c <= 1e-12` in each cell (the mo() cells for
mo()), over rows with `w * exp(-2 * o) > 0`. Profiles of the fixtures
(`dev/olre-probe-m23.R`, log `dev/olre-probe-m23-after.log`, seed 1,
n 400, profile log-likelihood over tau):

```
arm: after | frmtmb 0.89.1 (C:/Users/adf44/source/r/wt-olre-lib) | RTMB 3.0 | brms 2.24.0 | R 4.6.1
PROFILE w 0.5/1.5, o = log(w)/2    sum(1-w)=  0.0  0.01:-518.346 0.10:-518.346 0.20:-518.346 0.35:-518.346 0.50:-518.346 0.65:-518.346 
PROFILE w 0.5/1.2, o = log(w)/2    sum(1-w)= 60.0  0.01:-433.210 0.10:-433.579 0.20:-434.724 0.35:-438.062 0.50:-443.837 0.65:-452.993 
PROFILE w 0.8, o = 0               sum(1-w)= 80.0  0.01:-393.752 0.10:-394.216 0.20:-395.646 0.35:-399.779 0.50:-406.770 0.65:-417.396 
PROFILE w 0.5, o = 0               sum(1-w)=200.0  0.01:-246.099 0.10:-246.821 0.20:-249.007 0.35:-254.998 0.50:-264.121 0.65:-276.010 
```

Where the sum is not the rows the maximum is at tau 0, and the fit reads
"edge" (boundary). test-cert.R now pins 0.5 / 1.5 with the cancelling
offset as present; 0.5 / 1.2 with that offset, constant 0.8 and
constant 0.5 as absent with level "edge". The `w7` case (weights below
1 in sum inside each cell) was already absent.

20 ulp draws of the test's fixtures (`dev/olre-ulp-tests.R`, logs
`dev/olre-ulp-tests-{before,after}.log`), olre verdicts. "pre-review
lane" is the lane's build with the pre-review `olre_confounded()`
swapped in (`dev/olre-prefix-ulp.R`, log `dev/olre-prefix-ulp.log`):

| case | rellib-r31 | pre-review lane | after |
|---|---|---|---|
| w 0.5 (w_half) | 20 of 20, se 20 | 20 of 20, se 20 | 0 of 20, edge 20 |
| w 0.5/1.2 + offset (w_off) | 20 of 20, se 20 | 20 of 20, se 20 | 0 of 20, edge 20 |
| w 0.8 (w_08) | 20 of 20, se 20 | 20 of 20, se 20 | 0 of 20, edge 20 |
| w 0.5/1.5 + offset (w_pair, present) | 20 of 20, se 20 | 20 of 20, se 20 | 20 of 20, se 20 |

### M3. mo(): `w * exp(-2 * o)` the same on every row

The mo() branch now pools all live rows into one cell for the
`w * exp(-2 * o)` test (the weights-sum test stays per mo() cell). The
review's case, sized down to n 1000 (seed 7, offset 0 / 0.7 / 0 / 0.7
over the four levels of z, tau 0.5): the profile still has a strict
maximum near 0.5 (`dev/olre-probe-m23-after.log`; at k = 0 the fit reads
se with reason lost_se, no olre):

```
PROFILE mo + offset 0/.7/0/.7, n 1000  0.10:-1274.662 0.25:-1272.334 0.40:-1269.650 0.50:-1269.191 0.60:-1270.893 0.75:-1280.749 
```

Pinned in test-cert.R as absent (no olre warning, no olre reason). 20
ulp draws, olre verdicts:

| case | rellib-r31 | pre-review lane | after |
|---|---|---|---|
| mo + offset 0/.7/0/.7 (mo_off) | 0 of 20 (no mo() verdict there) | 20 of 20 (se 19, short 1) | 0 of 20 (certified 3, se 16, short 1) |
| mo, no offset (present) | 0 of 20 (se 20, lost_se) | 20 of 20 | 20 of 20, se 20 |

### Minor

- m1. The resig case is pinned on the frame (`dry_run = "frame"`): no
  olre warning and no `se_explained` attribute. 20 of 20 ulp draws.
- m2. `dev/olre-hdr.R` prints `extSoftVersion()`'s BLAS (empty on
  Windows R), `La_library()` and `La_version()`, the R home, and a line
  "BLAS in use": for an OpenBLAS copy its version (read from the DLL's
  config string), path and md5; else the path of R's reference
  `Rblas.dll`.
- m3. The [JOIN] sample holds no olre or nlev_1 case on either arm (0
  rows match "olre", "nlev_1", "single level" or "own random effect",
  per the review's `dev/olre-rev-join.log`). Its "0 draws differ" result
  shows that the change leaves the corpus as it was; it does not
  exercise the change.
- m4. NEWS and Rd sentences split to at most 25 words; NEWS bullet 6 is
  rewrapped.
- m5. Commit message, the CLOSED line for "cell rule too strictly", and
  the section "Does any correct fit now warn or lose an SE?" updated.

## Tests

`tests/testthat/test-cert.R`:
- "a structure's verdict is given only where it confounds" (edited):
  weights of 0.5 moved from the present cases to an absent case (no
  olre warning or reason, level "edge").
- "an observation-level sd confounded through mo(), not a group" (new):
  mo() fires (level "se", olre pars with the simplex, no lost_se);
  `sigma ~ mo(z) + x` quiet; `sigma ~ 1 + (1 | h)` quiet on the frame;
  `sigma ~ x2` and weights 0.5 / 1.5 with the cancelling offset fire;
  0.5 / 1.2 with the offset and constant 0.8 quiet (level "edge"); mo()
  with a sigma offset 0 / 0.7 / 0 / 0.7 (n 1000) quiet.
- "the structure checks read a design with no columns as none" (new,
  M1).
- "a one-level term is lost where the formula adds another nlpar" (new):
  three present cases fire nlev_1 naming nlpar 'a'; `a + b * x` and
  `a ~ 0 + x` quiet.

Seen to fail on rellib-r31 (`dev/olre-test-cert-before.log`; the M1
block errors there because `nlev1_body_partner()` does not exist):

```
lib: C:/Users/adf44/source/r/rellib-r31 frmtmb 0.89.1 
      9 FAILED: a one-level term is lost where the formula adds another nlpar
      3 FAILED: a structure's verdict is given only where it confounds
     11 FAILED: an observation-level sd confounded through mo(), not a group
      1 FAILED: the structure checks read a design with no columns as none
RESULT test-cert.R pass=1164 fail=23 err=1 skip=0 warn=0
```

On the build, reference BLAS (`dev/olre-test-cert.log`), then OpenBLAS
0.3.26 and 0.3.32 with LAPACK (`dev/olre-ob-drive.sh`, rerun after the
fixes; the copies were rebuilt with `dev/ciharden-openblas.sh <ver>
lapack` and deleted after):

```
olre-test-cert.log: lib: C:/Users/adf44/source/r/wt-olre-lib frmtmb 0.89.1 
olre-test-cert.log: RESULT test-cert.R pass=1189 fail=0 err=0 skip=0 warn=0
olre-ob0.3.26-test-cert.log: BLAS in use: OpenBLAS 0.3.26 at C:\Users\adf44\source\r\frmtmb-wt-olre\dev\ciharden-out\Rob0.3.26-lapack\bin\x64\libopenblas.dll (md5 b0838c318cbfd7275e5a6b46152d44c0)
olre-ob0.3.26-test-cert.log: RESULT test-cert.R pass=1191 fail=0 err=0 skip=0 warn=0
olre-ob0.3.32-test-cert.log: BLAS in use: OpenBLAS 0.3.32 at C:\Users\adf44\source\r\frmtmb-wt-olre\dev\ciharden-out\Rob0.3.32-lapack\bin\x64\libopenblas.dll (md5 404968fd517a9e3daeadff814f6be970)
olre-ob0.3.32-test-cert.log: RESULT test-cert.R pass=1191 fail=0 err=0 skip=0 warn=0
```

The pass count differs by 2 between the reference BLAS and OpenBLAS, as
it did before the review (1174 and 1176); fail is 0 on all three.

Rounding: every new assertion reads a check that runs before the fit
(the structure of the model), except the levels ("se", "edge") and the
absence of lost_se beside the mo() verdict, which read the fit. The 20
ulp draws of the test's own fixtures (`dev/olre-ulp-tests.R`):

```
olre-ulp-tests-before.log: ULPCOUNT arm=before w_half=0 mo=0 mo_x=20 resig_frame=0 x2=20 w_pair=20 w_off=0 w_08=0 mo_off=20 nl_present=0 nl_absent=20 (of 20)
olre-ulp-tests-after.log: ULPCOUNT arm=after w_half=20 mo=20 mo_x=20 resig_frame=20 x2=20 w_pair=20 w_off=20 w_08=20 mo_off=20 nl_present=20 nl_absent=20 (of 20)
olre-ob0.3.26-ulp.log: ULPCOUNT arm=after w_half=20 mo=20 mo_x=20 resig_frame=20 x2=20 w_pair=20 w_off=20 w_08=20 mo_off=20 nl_present=20 nl_absent=20 (of 20)
olre-ob0.3.32-ulp.log: ULPCOUNT arm=after w_half=20 mo=20 mo_x=20 resig_frame=20 x2=20 w_pair=20 w_off=20 w_08=20 mo_off=20 nl_present=20 nl_absent=20 (of 20)
```

OLRECOUNT lines (olre verdicts and levels per case) are in each ulp log;
the after-arm lines are the same on the three BLAS builds except mo_off's
levels (reference: certified 3, se 16, short 1; both OpenBLAS: certified
4, se 15, short 1), where the assertion (no olre) holds on all.

## Suites, sessions, check, corpus

Driver `dev/olre-drive.sh` (log `dev/olre-out/drive.log`):

```
START 20:40:09
A jobs 586 20:40:10
A SUITES ran 586 of 586 00:56:07
B SESSIONS ran 27 of 27 04:40:26
C bound 199 cases, 363 rows 04:52:16
D Status: 1 NOTE 06:38:22
OLRE DRIVE DONE 06:38:22
```

A. One file per process (`dev/olre-out/suites.log`, files in `dev/olre-out/suites-files/`):

```
lib: frmtmb 0.89.1 C:/Users/adf44/source/r/wt-olre-lib; frmtmb 0.89.1 C:/Users/adf44/source/r/wt-olre-lib
upstream: RTMB 3.0 C:/Users/adf44/source/r/rellib-r31
files with frmtmb from wt-olre-lib: 586 of 586
totals: pass=48315 fail=1 err=0 skip=29 warn=1
files with a fail, err or warn:
RESULT test-codemeta.R pass=3 fail=1 err=0 skip=0 warn=0
RESULT test-gev-tmp-xi.R pass=16 fail=0 err=0 skip=0 warn=1
```

B. Sessions (`dev/olre-out/sessions.log`):

```
SESSION frmtmb forward files=382/382 pass=37444 fail=1 err=0 skip=15 warn=0
DETAIL FAIL test-codemeta.R [codemeta.json carries the version of DESCRIPTION] Expected `have` to be identical to `unname(desc[1L, "Version"])`. | Differences: | `actual`:   "0.89.0" | `expected`: "0.89.1" |  | regenerate it: codemetar::write_codemeta() at the repository root
SESSION frmtmb reverse files=382/382 pass=37618 fail=1 err=0 skip=15 warn=0
DETAIL FAIL test-codemeta.R [codemeta.json carries the version of DESCRIPTION] Expected `have` to be identical to `unname(desc[1L, "Version"])`. | Differences: | `actual`:   "0.89.0" | `expected`: "0.89.1" |  | regenerate it: codemetar::write_codemeta() at the repository root
SESSION frmtmb preload files=382/382 pass=37728 fail=1 err=0 skip=17 warn=0
DETAIL FAIL test-codemeta.R [codemeta.json carries the version of DESCRIPTION] Expected `have` to be identical to `unname(desc[1L, "Version"])`. | Differences: | `actual`:   "0.89.0" | `expected`: "0.89.1" |  | regenerate it: codemetar::write_codemeta() at the repository root
SESSION frmtmb.coupling forward files=11/11 pass=549 fail=0 err=0 skip=5 warn=0
SESSION frmtmb.coupling reverse files=11/11 pass=549 fail=0 err=0 skip=5 warn=0
SESSION frmtmb.coupling preload files=11/11 pass=549 fail=0 err=0 skip=5 warn=0
SESSION frmtmb.eam forward files=35/35 pass=1869 fail=0 err=0 skip=3 warn=0
SESSION frmtmb.eam reverse files=35/35 pass=1869 fail=0 err=0 skip=3 warn=0
SESSION frmtmb.eam preload files=35/35 pass=1869 fail=0 err=0 skip=3 warn=0
SESSION frmtmb.latent forward files=14/14 pass=1101 fail=0 err=0 skip=2 warn=0
SESSION frmtmb.latent reverse files=14/14 pass=1101 fail=0 err=0 skip=2 warn=0
SESSION frmtmb.latent preload files=14/14 pass=1101 fail=0 err=0 skip=2 warn=0
SESSION frmtmb.learn forward files=16/16 pass=550 fail=0 err=0 skip=2 warn=0
SESSION frmtmb.learn reverse files=16/16 pass=550 fail=0 err=0 skip=2 warn=0
SESSION frmtmb.learn preload files=16/16 pass=550 fail=0 err=0 skip=2 warn=0
SESSION frmtmb.ode forward files=11/11 pass=549 fail=0 err=0 skip=1 warn=0
SESSION frmtmb.ode reverse files=11/11 pass=549 fail=0 err=0 skip=1 warn=0
SESSION frmtmb.ode preload files=11/11 pass=549 fail=0 err=0 skip=1 warn=0
SESSION frmtmb.sample forward files=93/93 pass=4781 fail=0 err=0 skip=1 warn=1
DETAIL WARN test-gev-tmp-xi.R [a mixture of GEV components is named, not charted] There were 1 chains where the estimated Bayesian Fraction of Missing Information was low. See | https://mc-stan.org/misc/warnings.html#bfmi-low
SESSION frmtmb.sample reverse files=93/93 pass=4781 fail=0 err=0 skip=1 warn=1
DETAIL WARN test-gev-tmp-xi.R [a mixture of GEV components is named, not charted] There were 1 chains where the estimated Bayesian Fraction of Missing Information was low. See | https://mc-stan.org/misc/warnings.html#bfmi-low
SESSION frmtmb.sample preload files=93/93 pass=4781 fail=0 err=0 skip=1 warn=1
DETAIL WARN test-gev-tmp-xi.R [a mixture of GEV components is named, not charted] There were 1 chains where the estimated Bayesian Fraction of Missing Information was low. See | https://mc-stan.org/misc/warnings.html#bfmi-low
SESSION frmtmb.survival forward files=16/16 pass=838 fail=0 err=0 skip=0 warn=0
SESSION frmtmb.survival reverse files=16/16 pass=838 fail=0 err=0 skip=0 warn=0
SESSION frmtmb.survival preload files=16/16 pass=838 fail=0 err=0 skip=0 warn=0
SESSION frmtmb.spatial forward files=8/8 pass=634 fail=0 err=0 skip=0 warn=0
SESSION frmtmb.spatial reverse files=8/8 pass=634 fail=0 err=0 skip=0 warn=0
SESSION frmtmb.spatial preload files=8/8 pass=634 fail=0 err=0 skip=0 warn=0
SESSIONS ran 27 of 27
LEAK lines 224, untagged 0
```

C. [JOIN] sample on the build, scored, against rellib-r31's rows of the same draws (`dev/olre-join-compare.R`, log `dev/olre-join-compare.log`):

```
new rows: 363 | controls warned: 0 of 151 
new outcomes by kind:
         
          CORRECT-QUIET CORRECT-REFUSED CORRECT-WARNED SE-WRONG-SILENT
  CONTROL           151               0              0               0
  DEFECT              9               5             13               1
  NOREPRO             4               0              2               0
         
          SE-WRONG-WARNED SHORT-SILENT SHORT-WARNED UNSCORED
  CONTROL               0            0            0        0
  DEFECT               21           40           74       37
  NOREPRO               1            0            0        0
         
          WRONG-REFUSED-RIGHTLY
  CONTROL                     0
  DEFECT                      5
  NOREPRO                     0

== against base3 : ../frmtmb-wt-base3/dev/base3-out/r31/results.tsv 
frmtmb in base: 0.89.1 
draws in both: 363 of 363 
draws that differ (outcome, warned or classes): 0 

== against startchk : ../frmtmb-wt-startchk/dev/startchk-out/join-base/results.tsv 
frmtmb in base: 0.89.1 
draws in both: 363 of 363 
draws that differ (outcome, warned or classes): 0 
OLRE JOIN COMPARE DONE
```

D. R CMD check --as-cran, core (`dev/olre-out/check.log`, copied before `dev/olre-check/` was deleted):

```
* checking whether package 'frmtmb' can be installed ... [39s] OK
* checking R code for possible problems ... [82s] OK
* checking examples ... [51s] OK
* checking examples with --run-donttest ... [57s] OK
* checking tests ...
  Running 'testthat.R' [87m]
 [87m] OK
* checking re-building of vignette outputs ... [345s] OK
* checking HTML version of manual ... [27s] NOTE
Status: 1 NOTE
Skipping checking math rendering: package 'V8' unavailable
```

The check's NOTE is "Skipping checking math rendering: package 'V8'
unavailable" (the HTML manual step): the library holds no V8, so it is the
environment, not the package.

Two failures are known issues on the base and not this lane's: test-codemeta.R
(codemeta.json says 0.89.0 at a7d3a6d2) and frmtmb.sample's
test-gev-tmp-xi.R (a Stan low-BFMI warning escapes).

A to D ran on the pre-review build. The review fixes only remove
verdicts (M2, M3) or guard a test that reads the same on R 4.6.1 (M1),
and the [JOIN] sample holds no olre or nlev_1 case. Main ruled that no
per-lane rerun of A to D is needed: the consolidation runs them all on
the merged tree.

### Rerun after the review fixes

Driver `dev/olre-rerun-drive.sh` (PID 815735, log
`dev/olre-out/rerun-drive.log`, last line `OLRE RERUN DONE`):
re-roxygenize, then the 90 test files that name olre, an
observation-level term, weights with a sigma formula, or `mo()` (job
list `dev/olre-out/rerun-jobs.txt`: 74 core, 11 frmtmb.sample, 2
frmtmb.eam, 2 frmtmb.spatial, 1 frmtmb.latent), one file per process,
two at a time (`dev/olre-out/rerun.log`).

Roxygen (`dev/olre-out/roxy2.log`) wrote no file: `man/` matches the
roxygen, and `man/frmtmb_control.Rd` is the only changed Rd.

`dev/olre-out/rerun-drive.log`:

```
START 07:16:41
ROXY rc=0 07:17:08
RERUN RERUN ran 90 of 90 07:34:59
OLRE RERUN DONE 07:34:59
```

Every file loaded frmtmb 0.89.1 from wt-olre-lib (90 of 90 per-file
logs name it). Totals by package, from the RESULT lines of
`dev/olre-out/rerun.log`:

| package | files | pass | fail | err | skip | warn |
|---|---|---|---|---|---|---|
| frmtmb | 74 | 11286 | 0 | 0 | 0 | 0 |
| frmtmb.sample | 11 | 903 | 0 | 0 | 0 | 0 |
| frmtmb.eam | 2 | 294 | 0 | 0 | 0 | 0 |
| frmtmb.spatial | 2 | 331 | 0 | 0 | 0 | 0 |
| frmtmb.latent | 1 | 105 | 0 | 0 | 0 | 0 |

No file has a non-zero fail, err or warn.

A pass can hide a pin whose meaning the weights-sum rule changed: a
test that allows the olre warning (`allow_warnings`) or says that every
warning is it (`all(grepl(...))`). Every pin that requires the olre
warning or reason still passed, so those fits still meet the rule.
`all(grepl(olre, ...))` occurs once in the 90 files:
test-weights-unbounded.R, `sigma ~ 1 + fac` with weights 0.8 / 1.05 by
cell and a normal(0, 1) prior on sigma's Intercept. On rellib-r31 it
warned olre (level se); on the build it gives no warning at all (level
edge), so the pin passed with nothing to test. The new outcome is right:
the cells' weights do not sum to their rows, and the fit's own objective
falls away from tau 0 (`dev/olre-probe-wu.R`, logs
`dev/olre-probe-wu-{before,after}.log`; the profile is the same on both
arms, which differ only in the verdict):

```
arm: after | frmtmb 0.89.1 (C:/Users/adf44/source/r/wt-olre-lib) | RTMB 3.0 | brms 2.24.0 | R 4.6.1
cell a: rows 40, sum(w) 32.00, sum(1 - w) 8.00
cell b: rows 40, sum(w) 42.00, sum(1 - w) -2.00
warnings: 0 
level: edge | reasons: boundary[sd_obs__Intercept] | logLik -94.28888193 | code 0 
fit: theta -10.3755 (tau 3.119e-05), objective 95.225083
PROFILE tau 0.001: -objective -95.2251
PROFILE tau 0.010: -objective -95.2259
PROFILE tau 0.100: -objective -95.3058
PROFILE tau 0.200: -objective -95.5566
PROFILE tau 0.350: -objective -96.3157
PROFILE tau 0.500: -objective -97.6875
PROFILE tau 0.700: -objective -100.6194
arm: before | frmtmb 0.89.1 (C:/Users/adf44/source/r/rellib-r31) | RTMB 3.0 | brms 2.24.0 | R 4.6.1
level: se | reasons: olre[sd_obs__Intercept,sigma_(Intercept),sigma_facb] | logLik -94.28888193 | code 0 
```

The pin now asserts no olre warning, no olre reason and level "edge".
test-weights-unbounded.R after the change (`dev/olre-wu-test.log`,
`dev/olre-ob0.3.{26,32}-wu-test.log`, OpenBLAS copies rebuilt for this
run and deleted after):

```
BLAS in use: R's reference Rblas.dll at C:\Program Files\R\R-4.6.1\bin\x64\Rblas.dll
RESULT test-weights-unbounded.R pass=213 fail=0 err=0 skip=0 warn=0
BLAS in use: OpenBLAS 0.3.26 at C:\Users\adf44\source\r\frmtmb-wt-olre\dev\ciharden-out\Rob0.3.26-lapack\bin\x64\libopenblas.dll (md5 b0838c318cbfd7275e5a6b46152d44c0)
RESULT test-weights-unbounded.R pass=213 fail=0 err=0 skip=0 warn=0
BLAS in use: OpenBLAS 0.3.32 at C:\Users\adf44\source\r\frmtmb-wt-olre\dev\ciharden-out\Rob0.3.32-lapack\bin\x64\libopenblas.dll (md5 404968fd517a9e3daeadff814f6be970)
RESULT test-weights-unbounded.R pass=213 fail=0 err=0 skip=0 warn=0
```

(211 in the rerun before the change: the one expectation became three.)

No other pin needed a change. The `allow_warnings(..., olre)` wrappers
allow the warning and do not require it, so they hold with or without
it.

Process count. The OpenBLAS builds run one R process at their end (the
BLAS benchmark, 2.1 s measured on a rebuilt copy). The 0.3.26 build log
was last written at 07:08:52 and the two ulp runs it overlapped ended
at 07:08:27 and 07:08:28. The 0.3.32 build log was last written at
07:10:12, and the one ulp run beside it ended at 07:09:46. So no more
than two R processes ran at once.

## Gates

| Gate (brief) | Result |
|---|---|
| Each new verdict seen absent on rellib-r31, firing on 20 ulp draws, quiet on the absent case on 20 | mo 0 -> 20 of 20, absent (mo + x, mo + cell offsets) 0 of 20; nl 0 -> 20 of 20, absent 0 of 20; the removed resig verdict 20 -> 0 of 20; the removed weighted verdicts (w 0.5, 0.5/1.2 + offset, 0.8) 20 -> 0 of 20 each, edge 20 of 20 |
| Review M2, M3: before/after on 20 ulp draws | see "Review fixes" (each 20 -> 0, present cases 20 of 20 kept) |
| brms equivalent | run on all four cases (section below); not rerun for the review fixes, which only remove verdicts |
| Item 5 timing, interleaved, by a script | 0.110 -> 0.000 s (1e5), 1.200 -> 0.000 s (1e6) |
| Every suite one file per process, fail 0 | pre-review build: 586 of 586 files, the only fail and warn are the two known base issues; after the review fixes: the 90 files that name olre, weights with sigma, or mo(), fail 0 err 0 warn 0 in every package; one pin of test-weights-unbounded.R made explicit (section "Rerun after the review fixes") |
| OpenBLAS 0.3.26 and 0.3.32 runs of every new warning assertion | after the review fixes: test-cert.R fail 0 on both; ulp fixtures 20 of 20 on every case on both; each log names its OpenBLAS version and path |
| R CMD check --as-cran, core | Status: 1 NOTE (V8, environment) |
| [JOIN] controls: 0 of 151 warned | 0 of 151 (all CORRECT-QUIET) |
| Sessions, untagged LEAK | 27 of 27 sessions, untagged LEAK 0 |

## Does any correct fit now warn or lose an SE?

No, for each change. The pre-review build did give a false verdict on
two kinds of fit the review found (M2, M3); both are fixed:
- mo() on sigma: the new verdict fires only where the proof holds (one
  `mo()` beside a constant column, `w * exp(-2 * o)` the same on every
  row, the weights of each mo() cell summing to its rows). On those fits
  rellib-r31 already read "se" with these SEs lost (`lost_se` names the
  same five parameters, `dev/olre-probe1-mo-nl-before.log`); the build
  gives the same SEs and changes the reason. The absent cases
  `sigma ~ mo(z) + x` (certified on 20 of 20 draws on both builds) and
  mo() with a sigma offset that differs between the levels (no olre on
  20 of 20; 20 of 20 with the pre-review rule, a false reason in place
  of lost_se, no SE changed) are quiet.
- Weights that do not sum to the rows of each cell: 0.89.1 and the
  pre-review build gave the olre verdict (level "se") where the maximum
  is at tau 0. The build reads "edge" with the boundary reason there
  (20 of 20 on each of three cases): the olre verdict is replaced by the
  boundary reason, which is true there. No SE is lost that was there
  before (the sd's SE was NaN on both). Fits whose weights sum to the
  rows (weights 1, or 0.5 / 1.5 with the cancelling offset) keep the
  verdict.
- Random effect on sigma: a warning is removed; the SEs are the same on
  both builds (resig table above). Nothing is added.
- nlev_1 through the formula: fires only where `D()` proves the sum and
  the partner's design holds the column. On those fits rellib-r31 read
  "edge" with the sd at 0 and its SE NaN (boundary); the build reads
  "edge" with the same NaN and the nlev_1 warning. The absent cases
  (`a + b * x`, `a ~ 0 + x`) read certified with the sd's SE (0.710,
  0.708) on both builds.
- Item 5 moves a test, not a decision: `identical()` results in the
  timing script.
- Across the [JOIN] sample (363 draws) no outcome, warned flag or warning
  class differs from rellib-r31, and every suite file passes apart from
  the two known base issues (the suites were not run on rellib-r31).
  Both were measured before the weight and mo() fixes, which only remove
  verdicts; the consolidation reruns them.

## brms 2.24.0 on the cases

`dev/olre-brms.R` (the acceptance fixtures at k = 0, brms's default
priors, normal(0, 10) on nlpar a, 4 chains of 2000 with 1000 warmup,
seed 1, log `dev/olre-brms.log`). Reading: on the mo() case the sampler
does not mix (579 divergent, max Rhat 1.382; b_sigma_Intercept and
bsp_sigma_moz correlate -0.99), as a flat likelihood makes it. On the
one-level nl case `b_a_Intercept` and the one group effect correlate
-1.00 and the sd's posterior is its prior's spread (90% [0.154, 4.740]),
while in the absent case (`a + b * x`) the two are uncorrelated (-0.03)
with posterior sds 0.041 and 0.043. On the random effect on sigma brms
also mixes badly (343 divergent, max Rhat 1.266): the split is weakly
identified, as the documentation now says, and frmtmb's fit there has
finite SEs (no verdict).

```
arm: after | frmtmb 0.89.1 (C:/Users/adf44/source/r/wt-olre-lib) | RTMB 3.0 | brms 2.24.0 | R 4.6.1
Warning message:
package 'Rcpp' was built under R version 4.6.2 
Warning messages:
1: There were 579 divergent transitions after warmup. See
https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
to find out why this is a problem and how to eliminate them. 
2: There were 197 transitions after warmup that exceeded the maximum treedepth. Increase max_treedepth above 10. See
https://mc-stan.org/misc/warnings.html#maximum-treedepth-exceeded 
3: There were 4 chains where the estimated Bayesian Fraction of Missing Information was low. See
https://mc-stan.org/misc/warnings.html#bfmi-low 
4: Examine the pairs() plot to diagnose sampling problems
 
5: The largest R-hat is 1.38, indicating chains have not mixed.
Running the chains for more iterations may help. See
https://mc-stan.org/misc/warnings.html#r-hat 
6: Bulk Effective Samples Size (ESS) is too low, indicating posterior means and medians may be unreliable.
Running the chains for more iterations may help. See
https://mc-stan.org/misc/warnings.html#bulk-ess 
7: Tail Effective Samples Size (ESS) is too low, indicating posterior variances and tail quantiles may be unreliable.
Running the chains for more iterations may help. See
https://mc-stan.org/misc/warnings.html#tail-ess 

#### mo: y ~ x + (1 | obs), sigma ~ mo(z) 
divergent: 579 | max Rhat: 1.382 
  sd_obs__Intercept      median 0.608  90% [0.456, 0.680]  sd 0.069
  b_sigma_Intercept      median -2.101  90% [-4.221, -0.878]  sd 1.003
  bsp_sigma_moz          median 0.669  90% [0.286, 1.381]  sd 0.328
  correlation of the draws:
                  sd_obs__Intercept b_sigma_Intercept bsp_sigma_moz
sd_obs__Intercept              1.00             -0.61          0.57
b_sigma_Intercept             -0.61              1.00         -0.99
bsp_sigma_moz                  0.57             -0.99          1.00
Warning messages:
1: There were 343 divergent transitions after warmup. See
https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
to find out why this is a problem and how to eliminate them. 
2: There were 4 chains where the estimated Bayesian Fraction of Missing Information was low. See
https://mc-stan.org/misc/warnings.html#bfmi-low 
3: Examine the pairs() plot to diagnose sampling problems
 
4: The largest R-hat is 1.27, indicating chains have not mixed.
Running the chains for more iterations may help. See
https://mc-stan.org/misc/warnings.html#r-hat 
5: Bulk Effective Samples Size (ESS) is too low, indicating posterior means and medians may be unreliable.
Running the chains for more iterations may help. See
https://mc-stan.org/misc/warnings.html#bulk-ess 
6: Tail Effective Samples Size (ESS) is too low, indicating posterior variances and tail quantiles may be unreliable.
Running the chains for more iterations may help. See
https://mc-stan.org/misc/warnings.html#tail-ess 

#### resig: y ~ x + (1 | obs), sigma ~ 1 + (1 | h) 
divergent: 343 | max Rhat: 1.266 
  sd_obs__Intercept      median 0.502  90% [0.146, 0.623]  sd 0.140
  b_sigma_Intercept      median -0.489  90% [-1.189, -0.117]  sd 0.318
  sd_h__sigma_Intercept  median 0.692  90% [0.391, 1.277]  sd 0.266
  correlation of the draws:
                      sd_obs__Intercept b_sigma_Intercept sd_h__sigma_Intercept
sd_obs__Intercept                  1.00             -0.67                  0.63
b_sigma_Intercept                 -0.67              1.00                 -0.80
sd_h__sigma_Intercept              0.63             -0.80                  1.00
Warning messages:
1: There were 119 divergent transitions after warmup. See
https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
to find out why this is a problem and how to eliminate them. 
2: There were 1 transitions after warmup that exceeded the maximum treedepth. Increase max_treedepth above 10. See
https://mc-stan.org/misc/warnings.html#maximum-treedepth-exceeded 
3: Examine the pairs() plot to diagnose sampling problems
 
4: Bulk Effective Samples Size (ESS) is too low, indicating posterior means and medians may be unreliable.
Running the chains for more iterations may help. See
https://mc-stan.org/misc/warnings.html#bulk-ess 
5: Tail Effective Samples Size (ESS) is too low, indicating posterior variances and tail quantiles may be unreliable.
Running the chains for more iterations may help. See
https://mc-stan.org/misc/warnings.html#tail-ess 

#### nl: y ~ a + b, a ~ 1, b ~ 0 + (1 | g1) 
divergent: 119 | max Rhat: 1.018 
  sd_g1__b_Intercept     median 1.583  90% [0.154, 4.740]  sd 1.454
  b_a_Intercept          median 1.640  90% [-1.181, 4.383]  sd 1.736
  r_g1__b[a,Intercept]   median 0.018  90% [-2.715, 2.845]  sd 1.735
  correlation of the draws:
                     sd_g1__b_Intercept b_a_Intercept r_g1__b[a,Intercept]
sd_g1__b_Intercept                 1.00          0.04                -0.04
b_a_Intercept                      0.04          1.00                -1.00
r_g1__b[a,Intercept]              -0.04         -1.00                 1.00
Warning messages:
1: There were 241 divergent transitions after warmup. See
https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
to find out why this is a problem and how to eliminate them. 
2: Examine the pairs() plot to diagnose sampling problems
 
3: Bulk Effective Samples Size (ESS) is too low, indicating posterior means and medians may be unreliable.
Running the chains for more iterations may help. See
https://mc-stan.org/misc/warnings.html#bulk-ess 
4: Tail Effective Samples Size (ESS) is too low, indicating posterior variances and tail quantiles may be unreliable.
Running the chains for more iterations may help. See
https://mc-stan.org/misc/warnings.html#tail-ess 

#### nl absent: y_slope ~ a + b * x, a ~ 1, b ~ 0 + (1 | g1) 
divergent: 241 | max Rhat: 1.041 
  sd_g1__b_Intercept     median 1.330  90% [0.449, 3.970]  sd 1.094
  b_a_Intercept          median 0.980  90% [0.915, 1.054]  sd 0.041
  r_g1__b[a,Intercept]   median 0.690  90% [0.619, 0.761]  sd 0.043
  correlation of the draws:
                     sd_g1__b_Intercept b_a_Intercept r_g1__b[a,Intercept]
sd_g1__b_Intercept                 1.00         -0.03                 0.04
b_a_Intercept                     -0.03          1.00                -0.03
r_g1__b[a,Intercept]               0.04         -0.03                 1.00
```

## Defects found, not fixed

- `bf(y ~ x + (1 | obs), sigma ~ 1 + (1 | h))` with 5 or 10 levels of h
  stops with "NA/NaN gradient evaluation" (nlminb) or "L-BFGS-B needs
  finite values of 'fn'" (optim) on 4 of 4 data sets (seeds 51, 52, 101,
  102; `dev/olre-probe-resig.R`, log `dev/olre-probe-resig.log`), the same
  on rellib-r31. Without the observation-level term the same data fit
  and are certified. Whether a maximum exists is not measured. Filed
  below.

## Not done

- No verdict for student() or for a random effect on sigma (no proof).
- nlev_1 through a product (`a * exp(b)`) is not covered.

## Backlog lines

Closed (each under the item of that exact title, filed at 0.89.0, "From
the release review"):

- Under "**student() is no longer in the observation-level check.**":
  `CLOSED in round R2 (lane olre): no verdict, none is a proof: nu fixed at 1000 is certified with finite SEs (sigma 0.794, sd 6.08 on the log scale); a free nu at its limit already reads se [limit, lost_se] (3 of 12 fits); ?frmtmb_control states it`
- Under "**The observation-level check does not look at mo() terms on sigma.**":
  `CLOSED in round R2 (lane olre): an intercept and one mo() term on sigma is saturated over the mo() levels inside its constraint; olre fires there when w * exp(-2 * o) is the same on every row and each level's weights sum to its rows (20 of 20 ulp draws, 0 of 20 on rellib-r31, which read se [lost_se]); sigma ~ mo(z) + x and a sigma offset that differs between the levels stay quiet (20 of 20 each)`
- Under "**The observation-level check does not look at random effects on sigma.**":
  `CLOSED in round R2 (lane olre): no verdict (not a proof; both sds have SEs). The check did not see the random effect (comp_ids is deleted from the frame) and gave olre on sigma ~ 1 + (1 | h): 20 of 20 ulp draws on rellib-r31, 0 of 20 now (certified)`
- Under "**The one-level check (nlev_1) tests one predictor at a time.**":
  `CLOSED in round R2 (lane olre): nlev_1 also fires where every nonlinear formula reads the term's nlpar and another only through their sum (identical D()) and the other's fixed design holds the column; 20 of 20 ulp draws (rellib-r31 0, edge [boundary]); a + b * x and a ~ 0 + x quiet (20 of 20). A product such as a * exp(b) is not covered`
- Under "**The observation-level check runs its cell test on every grouped block before its cheap tests.**":
  `CLOSED in round R2 (lane olre): olre_confounded() is the last condition of the olre if; check_re_structure() on a 1000-level y ~ x + (1 | g) frame, median of 7 interleaved: 0.110 s -> 0.000 s at 1e5 rows, 1.200 s -> 0.000 s at 1e6`
- Under "**NEWS and `?frmtmb_control` state the cell rule too strictly.**":
  `CLOSED in round R2 (lane olre): the rule is w * exp(-2 * o) constant in a cell and the cell's weights summing to its rows (a weight multiplies its row's log-likelihood, so other sums identify the split, with the maximum at sd 0). The check now tests both; ?frmtmb_control and NEWS state both. Weights 0.5/1.5 with a cancelling offset fire; 0.5/1.2 with it, constant 0.8 and constant 0.5 gave olre on 0.89.1 (20 of 20 ulp draws each) and now read edge (20 of 20); pinned in test-cert.R`
- Under "**`?frmtmb_control` says that a numeric predictor of sigma separates the two variances.**":
  `CLOSED in round R2 (lane olre): ?frmtmb_control says a numeric predictor with two values is in effect a factor (pinned: fires)`
- Under "**`?frmtmb_control` overstates student()'s case.**":
  `CLOSED in round R2 (lane olre): ?frmtmb_control says the tails separate the two only where nu is small, and how a large nu shows`
- Under "**Two roxygen lines of the check_olre block of `?frmtmb_control` are over 80 characters.**":
  `CLOSED in round R2 (lane olre): no line of the check_olre or check_nlev_1 block is over 80 characters`

New:

- LOW. **An observation-level term beside a random effect on sigma stops
  with an error when the sigma groups are few.** `bf(y ~ x + (1 | obs),
  sigma ~ 1 + (1 | h))`, n 300, tau 0.5, sigma 0.6 with log-normal group
  factors (sd 0.4): with 5 or 10 levels of h, 4 of 4 data sets stop with
  "NA/NaN gradient evaluation" (nlminb) or "L-BFGS-B needs finite values
  of 'fn'" (optim), on 0.89.1 and on round R2's lane olre build; the same
  data without the observation-level term fit and are certified, and
  with 30 levels the model fits and is certified. Whether a maximum
  exists is not measured. Seeds 51, 52, 101, 102 (`10 * H + s`).

## Commit message

```
frmtmb: the olre and nlev_1 checks read mo(), sigma groups, nl sums

The observation-level check (olre) and the one-level check (nlev_1)
missed confounded models on one side and warned on identified ones on
the other: a random effect on sigma, and weights that do not sum to the
rows of a cell.

Weights. A weight multiplies its row's log-likelihood, so with the
effect integrated out a row adds (1 - w) * log(sigma) beside a normal
term of variance tau^2 + sigma^2 / w. The trade along the flat curve
moves the cell's log(sigma), so the likelihood is flat only where
w * exp(-2 * o) is constant in a cell and the cell's weights sum to
its rows. olre_confounded() now tests both. 20 ulp draws (seed 1,
n 400): weights 0.5 / 1.2 with a sigma offset of log(w) / 2, and
constant 0.8, gave olre on 20 of 20 on 0.89.1 with the maximum at an
observation-level sd of 0 (profile log-likelihood -433.210 at tau 0.01,
-452.993 at 0.65); they now read edge (20 of 20). Constant 0.5 (seed
11) the same. Weights 0.5 / 1.5 with the cancelling offset sum to the
rows and keep the verdict (flat at -518.346). A pin of
test-weights-unbounded.R (sigma ~ 1 + fac, weights 0.8 / 1.05 by cell,
summing to 32 and 42 over 40 rows) said that every warning was the olre
one, which held on the build with no warning at all; the fit's
objective falls from -95.2251 at tau 0.001 to -100.6194 at 0.7, so it
now asserts no olre verdict and level edge.

mo() on sigma. sigma ~ mo(z) is a + b * m_z with m monotone from 0 to
1, so it reaches every monotone set of cell values over the levels of
z. A change of the observation-level variance moves every cell's
sigma^2 by the same amount and keeps their order: the likelihood is
flat inside the constraint (its logLik equals that of sigma ~
factor(z), -469.4170369, seed 1). olre_confounded() now accepts one
mo() term (no multiplier) beside a constant column, the cells being its
codes. w * exp(-2 * o) must be the same on every row, not only in each
cell: the trade moves cell c's sigma^2 by delta * s_c, which keeps the
order only where s is one number. The verdict and se_explained_pars()
name the simplex. 20 ulp draws of a fixture drawn from the model (seed
1, n 400): olre 0 of 20 on 0.89.1 (level se, reason lost_se) and 20 of
20 now; sigma ~ mo(z) + x 0 of 20 on both, certified. A sigma offset
of 0 / 0.7 / 0 / 0.7 over the levels (seed 7, n 1000; the profile has
a strict maximum near tau 0.5) gets no verdict on 20 of 20 draws; with
the rule read per cell it got one on 20 of 20.

Old R. NCOL(NULL) is 1 before R 4.4.0, so a test of sigma's
random-effect design by NCOL() would read every sigma without one as
having one and switch the check off. Both new checks test is.null()
first; a test runs them under an NCOL() with the old rule.

A random effect on sigma. The check meant to skip it, but tested the
predictor's comp_ids, which the frame deletes, so sigma ~ 1 + (1 | h)
got the olre verdict with both sds' SEs finite (sd_obs log-sd SE 0.75
and 1.25 on seeds 301 and 302, 30 levels). The normal law of the group
effects separates the two, weakly, so no verdict is a proof: the test
now reads the predictor's Z. 20 ulp draws (seed 301): olre 20 of 20 on
0.89.1, 0 of 20 now (certified).

nlev_1 through a nonlinear formula. A one-level term on nlpar b, with
the constant in nlpar a and y ~ a + b, is confounded through the
formula; the check read b's own design only and the fit said only the
boundary message. nlev1_body_partner() finds an nlpar a such that every
formula of the response that reads a or b has identical D() in each
(so it reads them only through a + b) and a's fixed design holds the
term's column. 20 ulp draws (seed 4, n 200): nlev_1 0 of 20 on 0.89.1
(edge, boundary) and 20 of 20 now; a + b * x and a ~ 0 + x stay quiet
and certified (20 of 20).

student(): no verdict. With nu fixed at 1000 the fit is certified with
finite SEs (sigma 0.794, sd 6.08 on the log scale), so confounding is
never a proof; a free nu that runs to its limit already reads se
(limit, lost_se) in 3 of 12 fits drawn with nu from 3 to 1000.

Cost. olre_confounded() ran on every grouped block before the cheap
tests; it is now the last condition. check_re_structure() on a
1000-level y ~ x + (1 | g) frame, median of 7 interleaved runs: 0.110 s
-> 0.000 s at 1e5 rows, 1.200 s -> 0.000 s at 1e6.

?frmtmb_control states the cell rule (w * exp(-2 * o) constant in a
cell, the weights summing to its rows), a numeric predictor with two
values as a factor, the mo() and sigma-group cases, and student() as
measured; its check_olre and check_nlev_1 lines are at most 80
characters.

The fit corpus's [JOIN] sample (DEFECT draws 0 to 4, NOREPRO and
CONTROL draw 0, 363 draws) gives the same outcome, warned flag and
warning classes on every draw as 0.89.1 on the same library; 0 of 151
controls warn. This was measured before the weight and mo() fixes,
which only remove verdicts; the consolidation reruns it. The sample
holds no olre or nlev_1 case, so it shows only that the change leaves
other fits alone.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
```
