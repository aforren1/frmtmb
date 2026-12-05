# Lane misc, round of 2026-12-03 (brms 2.24.0, mice 3.20.0)

Base: 51f65ffe (frmtmb 0.86.0). Worktree `frmtmb-wt-misc`, library
`wt-misc-lib`. Brief: `round-briefs/r087-misc.md`. Logs are in
`dev/misc-out/` (gitignored); every number below is pasted from them.

## Item 1. mice 3.20.0, D1 and D2 (CI red): FIXED IN THE TEST

Verdict: mice 3.20.0 is right, and so is mice 3.19.0. frmtmb's pooling
algebra is right. The test compared two fits that were each short of
their optimum, and the new imputations made the gap visible.

### What changed in mice

`dev/misc-mice-dump.R` prints `D1`, `D2`, `D3` and the helpers they
call from each mice (logs `misc-out/mice319.txt`, `mice320.txt`). The
`D1()` bodies are identical. `D2()` gains only an `htest` branch.
`get.dfcom()` reads `stats::nobs()` before `length(residuals())`, which
is the same for a glm. So the D1 and D2 formulas did not change.

What changed is the data. mice 3.20.0 fixes PMM tie-breaking ("PMM
results change for tied predicted values", its NEWS), so `mice()` with
the test's seed imputes other values: the sum of the imputed `x` over
the 8 sets is -216.5328 under 3.19.0 and -182.1754 under 3.20.0
(`misc-out/probe319.txt`, `probe320.txt`, `dev/misc-mice-probe.R`).

### Where the 2.3e-5 comes from

`dev/misc-mice-probe.R` (arm 320, the test's seed 9 and mice seed 3)
compares each imputation's frmtmb fit with `glm()` run to
`epsilon = 1e-14`:

- frmtmb's fits stop with coefficients up to 2.305e-06 (relative) from
  glm's optimum and gradients up to 1.88e-04 (imputations 3, 5 and 6).
- D1 then differs from mice by 2.324e-05, D2 (wald) by 4.186e-05 and
  the constrained D1 by 2.088e-05, as on CI. The largest term is the
  RIV, a variance of the coefficients across imputations.
- Under mice 3.19.0 (`probe319.txt`) the same fits were up to 1.103e-06
  short and the differences 3.143e-06, 3.316e-06 and 6.066e-06: inside
  the 1e-5 tolerance by luck.

Two causes, one on each side:

1. **The test's optimizer control did not do what its comment said.**
   It passed `frmtmb_control(optimizer = "optim", optCtrl =
   list(method = "BFGS", reltol = 1e-14))`. frmtmb's `"optim"` is
   always L-BFGS-B and passes only `maxit`, `factr`, `pgtol`, `trace`
   and `REPORT` (`optimize_obj()`, `R/fit.R`), so `method` and `reltol`
   were dropped in silence. The fit's message is
   `CONVERGENCE: REL_REDUCTION_OF_F <= FACTR*EPSMCH`, L-BFGS-B at its
   default `factr = 1e7` (`misc-out/stop.txt`, `dev/misc-mice-stop.R`).
   The `reltol` entry also turned `newton_polish()` off, as any named
   tolerance does. Filed (backlog, MEDIUM).
2. **mice's reference fits were short too.** `glm()` at its default
   `epsilon = 1e-8` returns the covariance at the iterate before its
   last. Against `epsilon = 1e-14` its coefficients agree to 3.71e-12
   but its covariance only to 3.04e-05 (mice 3.20.0 imputations) or
   5.04e-06 (3.19.0) (`misc-out/grid320.txt`, `grid319.txt`).

On the 3.20.0 imputations, mice on the tight glm fits agrees with
`mitml::testModels()` on the same fits (both D1 and D2) to the printed
digits (`probe320.txt`), as expected: mice's D1 and D2 call mitml.

### Controls measured

`dev/misc-mice-ctl.R` (`misc-out/ctl.txt`, `ctl2.txt`), largest
relative coefficient error against tight glm over the 8 imputations:

| control | mice 3.19.0 data | mice 3.20.0 data |
|---|---|---|
| default (nlminb + Newton polish) | 1.236e-05 | 1.012e-05 |
| the test's old "optim" control | 1.103e-06 | 2.305e-06 |
| nlminb, `rel.tol = 1e-14` | 1.236e-05 | 6.262e-06 |
| L-BFGS-B, `factr = 1`, `pgtol = 0` | 4.990e-08 | 6.443e-08 |

nlminb at `rel.tol = 1e-14` not moving its stop is the open backlog
item "`frmtmb_control(optCtrl = list(rel.tol = 1e-14))` does not move a
stop"; not this lane's.

`dev/misc-mice-grid.R` and `misc-mice-grid2.R` run each candidate over
20 perturbations of the covariates (`x` and `z` times `1 + 2e-15 k`,
k = 0..19) against mice on tight glm fits. Worst relative difference
over the row (statistic, df1, df2, p, RIV) and warnings:

| control | data | warnings | D1 | D2 wald | D1 constraint | D2 likelihood |
|---|---|---|---|---|---|---|
| L-BFGS-B factr 100 | 3.20.0 | 0 | 2.42e-08 | 3.59e-08 | 2.73e-07 | 4.85e-13 |
| L-BFGS-B factr 100 | 3.19.0 | 14 | 7.03e-08 | 1.70e-07 | 3.56e-07 | 5.61e-13 |
| BFGS (custom optimizer) | 3.20.0 | 0 | 5.62e-07 | 9.69e-07 | 7.50e-07 | 2.81e-13 |
| BFGS (custom optimizer) | 3.19.0 | 0 | 6.40e-07 | 1.49e-06 | 3.73e-07 | 3.18e-13 |

The 14 warnings are "Optimizer did not report convergence: ERROR:
ABNORMAL_TERMINATION_IN_LNSRCH" (L-BFGS-B's line search at the
optimum; L-BFGS-B at factr 1 to 1e4 gave 14 to 61 per 20 draws). So the
test now passes `optimizer =` a function that runs `optim(method =
"BFGS", reltol = 1e-15)`, which is what the old comment intended, and
fits `glm()` with `epsilon = 1e-14`. Worst case 1.49e-06 against the
test's 1e-5: a margin of 6.7.

### D3 against mice 3.20.0

mice 3.20.0's `D3()` now evaluates the deviance at the pooled
parameters, nuisance parameters included, for lm, gaussian glm and
lmer, and at the pooled coefficients for binomial and poisson glm
(`d3.pars.glm()`, dump `misc-out/mice320-d3.txt`).
`dev/misc-mice-d3.R` (`misc-out/d3-320.txt`):

- Poisson, the test's case: frmtmb and mice 3.20.0 agree to 2.97e-08
  (df2) and 1.0e-08 (p). mitml has no D3 for glm.
- Gaussian lm (seed 73, 200 rows, 25 percent of `x` missing, mice seed
  5, m = 6): mice 3.20.0 and mitml agree to 2e-13. frmtmb differs by
  2.33e-04 in the statistic, 1.38e-03 in df2, 2.13e-03 in p and
  1.21e-03 in the RIV. The cause is the pooling scale of sigma: frmtmb
  pools log sigma (its optimizer's parameter, documented), mice and
  mitml pool sigma^2. The hand-written D3 with sigma pooled on the
  variance scale gives statistic 10.15896283 and RIV 0.218539465, which
  are mice's 10.158962834 and 0.218539464974; on the log scale it gives
  frmtmb's 10.15659963 and 0.2188043609.
- mice 3.19.0's poisson D3 is wrong on the test's case
  (`dev/misc-mice-d3pois.R`, `misc-out/d3pois-319.txt`): its mean
  deviance difference at the pooled point is 16.12402 where the one at
  the pooled coefficients is 16.11904, and its RIV is 0.03939 against
  the formula's 0.04580. mice 3.20.0 gives the formula's value to the
  printed digits (`d3pois-320.txt`).

`?anova.frmtmb_multiple` said mice's D3 re-estimates the nuisance
parameters and that mitml uses frmtmb's form. Both statements were
false for mice 3.20.0, and the second was false before it too. The page
now states the pooling scale and the measured size of the difference.

**D3 pooling scale: DECIDED 2026-12-03, keep the log scale (the user,
through main).** The question was: pool the residual variance and
the covariance blocks on the variance scale, as mice 3.20.0 and mitml
do, or keep the optimizer's scale (log sigma, log sd and the Cholesky
correlation factor)? Meng and Rubin (1992) leave the scale open and
advise a scale on which the estimates are near normal, which favors the
log scale. Recommendation: keep frmtmb's scale. It is defined for every
family's distributional parameters, where "the variance scale" is not
(shape, nu, phi), and the difference is 0.1 percent in the RIV on the
gaussian case above. Matching mice would need a per-parameter back
transform for D3 alone. The backlog QUESTION is closed with the
decision.

### Test change

`tests/testthat/test-pooled-anova.R`, first block (renamed "D1, D2 and
D3 match mice on a poisson GLM"): the BFGS optimizer function, glm at
`epsilon = 1e-14` spelled out in the call (mice's `D3()` evaluates the
call again, so a local variable is not found), and a D3 comparison
skipped below mice 3.20.0. The header comment on D3 now names the
pooling scale. Tolerances unchanged (1e-5 relative, 1e-8 for D2
likelihood).

Seen failing first: the 51f65ffe file on rellib-r25 with mice 3.20.0
gives pass=61 fail=3, at 2.3e-05, 4.2e-05 and 2.1e-05
(`misc-out/t-old-base.log`). The new file on rellib-r25: mice 3.20.0
pass=65 fail=0 skip=0 (`t-new-base.log`); mice 3.19.0 pass=64 fail=0
skip=1, the D3 assertion (`t-new-base319.log`).

## Item 2. brms #1939, gr(cov = A), negative Cholesky entries: MATCHED

Verdict: frmtmb already fits brms 2.24.0's model. It builds the block
covariance as the Kronecker product of A and the term covariance
(`covstruct_core[["gr_cov"]]$nll`, `R/covstruct.R`), and its draws and
the sampler's non-centered factor take `chol()` of the whole matrix, so
no entry of chol(A) is ever compared with a threshold. brms 2.23.0's
`scale_r_cor_cov()` and `scale_r_cor_by_cov()` skipped every entry
`Lcov[i, j] <= 1e-10`, negative ones included; 2.24.0 tests
`abs(Lcov[i, j]) > 1e-10` (diff of the two trees' `inst/chunks/`).
frmtmb refuses `gr(g, by = , cov = )`, so the `_by_` variant has no
counterpart here.

Case (`tests/testthat/test-grcov-negchol.R`): A is a 12 x 12 random
correlation matrix (seed 1939); chol(A) has 33 negative entries among
its 78 nonzero ones, the most negative -0.3131
(`dev/misc-grcov-probe.R`, `misc-out/grcov-probe.txt`). 240 rows, seed
2.

- frmtmb's logLik against a dense gaussian log density written out in
  the test at the fit's estimates, for `(1 + x | gr(g, cov = A))` and
  for a bivariate `(1 | q | gr(g, cov = A))`: relative difference below
  1e-8 in both. The same dense check with brms 2.23.0's matrix
  (`L+ L+'`, the factor without its negative entries) differs by more
  than 1e-3, so the check sees the defect it guards.
- brms's own log_prob through `brms_lp_check(joint = TRUE)` on the
  random-slope case (`misc-out/t-negchol-brms224.log`,
  `t-negchol-brms223.log`, the test file with the version skip removed
  and `frmtmb.brms_lp_report` on):
  - brms 2.24.0: `LPCHECK const -1.136868377e-13 grad 9.65e-15 ours
    -249.5803894`, pass.
  - brms 2.23.0: `LPCHECK const -13.2581933 grad 11.4 ours
    -249.5803894`, 2 failures: brms 2.23.0's program is another model.
- The equivalence survey's gr(cov) pairs (p081, p086, p087, p113) use
  A = 0.5^|i - j| (`eq_A()`, `dev/equiv-specs.R`), whose Cholesky factor
  has no negative entry, so brms 2.23.0 and 2.24.0 write the same model
  there and no recorded verdict moves. The gated identities in
  `test-mi-mm-brms-l1.R` use the same matrix. No parity test matched
  brms 2.23.0's dropped entries.

Tests: the new file passes 9 of 9 on rellib-r25 with brms 2.24.0 and
FRMTMB_BRMS_FIT_TESTS=true (`misc-out/t-negchol-base.log`). The
ungated tests cannot fail on rellib-r25: there is no frmtmb defect to
pin; they guard the Kronecker block. The gated test needs brms 2.24.0
(`skip_if_not_installed("brms", minimum_version = "2.24.0")`).

## Item 3. brms #1935, factor-matrix newdata: FIXED

brms 2.24.0 keeps the `dim` of a factor in `newdata` (its
`validate_newdata()`), reads a character matrix as that factor, and
refuses only the new levels newdata uses (`droplevels()` first). Run on
brms 2.24.0 (`dev/misc-mrf-brms.R`, `misc-out/mrf-brms224.txt`,
`brm(empty = TRUE)` and `standata(newdata = )` on brms's own test case):

| newdata | brms 2.24.0 | frmtmb 0.86.0 | lane |
|---|---|---|---|
| fit `s(node, by = weight, bs = "mrf")`, node a factor matrix | builds | error at the end of `frm()` | fits |
| factor matrix | Zs = w Zs(unit), 2.2e-16 | (no fit) | = weighted unit rows, 2.8e-17 |
| character matrix | same, 2.2e-16 | (no fit) | = factor matrix |
| level n9 used, weight 0 or 0.5 | "New factor levels are not allowed" | (no fit) | refused |
| unused extra level, levels reordered | accepted, 2.2e-16 | (no fit) | accepted, same value |
| vector mrf, character newdata | predicts | error in mgcv | predicts |
| vector mrf, level n9 used | refused | "subscript out of bounds" | refused |

brms 2.23.0 cannot even build `standata(newdata = )` for the factor
matrix ("replacement has 16 rows, data has 4",
`misc-out/mrf-brms223.txt`): that was #1935.

frmtmb's defects (`misc-out/mrf-probe.txt`, `mrf-newlev-before.txt` on
rellib-r25 and on the lane build before the second fix):

1. `frm()` of the factor-matrix model stopped in its last step with
   "invalid 'row.names' length", in `me_modeldata()` (`R/fit.R`), which
   builds the data marginaleffects reads: `data.frame()` reads a factor
   matrix as one long factor and drops its `dim` (`dev/misc-mrf-trace3.R`,
   `misc-out/mrf-trace3.txt`). Fix: split a factor matrix into one
   factor column per matrix column (`node.1` to `node.4`), as
   `data.frame()` splits a numeric matrix.
2. `predict(newdata = )` passed a character vector or matrix and new
   levels straight to mgcv's `PredictMat()`, which stopped with "'names'
   attribute [1] must be the same length as the vector [0]", "subscript
   out of bounds" or "`by' variable must be same dimension as smooth
   arguments". Fix: `smooth_newdata_levels()` (`R/predict.R`), called in
   `pred_design()`, reads each factor variable of a smooth by label
   against the fitted levels, keeps a matrix's `dim`, and refuses a used
   new level by name. It leaves the grouping factor of an `fs` or `re`
   smooth to `smooth_newdata_check()`, whose `allow_new_levels = TRUE`
   path predicts the population curve there.

The same reading reaches a factor `by` variable of a smooth, which
was a silent defect (`dev/misc-byfac.R`, seed 5, 200 rows,
`y ~ s(x, by = f)` with f in a, b; logs `misc-out/byfac-*.txt`):

| newdata f | rellib-r25 | lane | brms 2.24.0 (`misc-byfac-brms.R`) |
|---|---|---|---|
| factor a, b, c | 0.860404 0.299423 0.012016: the new level c gets no smooth, in silence | refused | "New factor levels are not allowed" |
| character a, b | "Can't find by variable" (mgcv) | 0.860404 0.299423 | accepted |

With f also in the parametric part (`y ~ f + s(x, by = f)`) the
parametric check refused c before and still does. NEWS marks the
refusal BREAKING.

After both fixes (`misc-out/mrf-newlev-after.txt`) every row of the
table above is brms 2.24.0's decision; prediction at new rows equals the
weighted sum of the unit-row predictions to 2.8e-17, and mgcv's own
`gam(method = "ML")` on the same model predicts 0.1450135 0.08023166 0
where frmtmb predicts 0.1450135 0.08023171 0 (`mrf-probe-lane.txt`).

Numeric matrix predictors (`s(X, by = L)`, mgcv's summation
convention) fitted before and still do (`misc-out/mrf-trace2.txt`).
That fit prints "edf of the penalized part -0.38" for a smooth whose sd
is at zero; filed (LOW).

Test: `tests/testthat/test-mrf-newdata.R`, 15 expectations. On
rellib-r25 with brms 2.24.0: fail=1 error=5 (every block; the first three
at "invalid 'row.names' length", the by-factor block on its new level, which
predicted in silence, and on the character by in mgcv, the vector one in
mgcv)
(`misc-out/t-mrf-base.log`). On the lane build: pass=15
(`t-mrf-lane.log`).

## Item 4. brms #1450, mixture(refcat = NA): ADDED (user chose option A)

What brms 2.24.0 does (`dev/misc-refcat-brms.R`,
`misc-out/refcat-brms224.txt`): `mixture(..., refcat = NA)` accepts only
`NULL` or `NA` ("For mixture models, 'refcat' can only be NULL or NA."),
needs a formula for every `theta<k>` when any is predicted ("When
'refcat = NA', all mixing proportions must be predicted."), ignores
`refcat` when none is, and takes the log mixing weights as
`theta<k> - log(sum_j exp(theta<j>))`, with no reference held at 0. The
parameters are brms's usual ones: `b_theta1_Intercept`, `b_theta1_x`,
`b_theta2_Intercept`, `b_theta2_x`. It adds no constraint. Its default
priors are `logistic(0, 1)` on each `Intercept` of `theta<k>` and flat on
each slope, and its documentation says the model "is only weakly
identified" and asks for informative priors.

Why this stops on a decision: the softmax is unchanged when the same
constant is added to every `theta<k>`, so the likelihood of
`bf(y ~ 1, theta1 ~ x, theta2 ~ x)` is exactly flat along two directions
(both intercepts up by c; both slopes up by c). A frmtmb fit is maximum
likelihood, or MAP under `frm(prior = )`; it applies no default prior.
brms's sampler gets the intercept direction from its default
`logistic(0, 1)` priors, and the slope direction from nothing (an
improper posterior unless the user sets a prior). So "do what brms does"
has no single meaning for an ML fit:

- (A) Accept `refcat = NA` as brms writes it and fit the flat likelihood.
  The estimates of the theta coefficients are then arbitrary along the
  shift and the fitted mixing proportions are not; the standard-error
  check would name the flat direction. With priors that have a density
  on every shared direction the MAP is identified.
- (B) Accept it only with such priors, and refuse otherwise. The
  refusal is a proof (the exact invariance), but deciding "every shared
  direction" means intersecting the column spaces of the K theta
  designs.
- (C) Add a constraint brms does not have (sum to zero), which changes
  the parameters' meaning from brms's.

Recommendation: (A), documented as brms documents it: the fit is brms's
model, the warning on the flat direction is correct for it, and the
predictions do not depend on the shift. The first hand-back stopped
here; the user chose (A) on 2026-12-03.

### Implementation of (A)

- `mixture(..., refcat = NULL)` (`R/families.R`): `NULL` or one `NA`,
  anything else refused with brms's message. `refcat_na` travels in the
  family's `mix` list and through `mix_rebuild`, and the family carries
  `refcat = NA` so that its print says "Reference category: none".
- `mixture_theta_reference()`: under `refcat = NA`, a formula for every
  theta or brms's refusal ("When 'refcat = NA', all mixing proportions
  must be predicted"), then a rebuild with `ref = NA`; with no theta
  formula, unchanged (brms ignores `refcat` there).
- `mixture_build()` and `mixture_build_ordinal()`: with `ref = NA`
  every `theta<k>` is a dpar and none is held at 0 in `log_pi()`.
- `R/mixture-starts.R`, `mixture_ord_swap_starts()`: the weights' swap
  moves each component's own coefficients when there is no reference.
- `R/priors.R` needs nothing: `mix_weight_simplexes()` finds K theta
  predictors, not K - 1, and leaves the Dirichlet out, as brms does when
  the weights are predicted.
- `?mixture`: section "Mixing weights without a reference component"
  and `@param refcat`.

### Measured (lane build, `dev/misc-refcat-probe.R`, seed 1450, n = 400)

Two gaussian components, `bf(y ~ 1, theta1 ~ x, theta2 ~ x)` under
`refcat = NA`, against `bf(y ~ 1, theta2 ~ x)` (component 1 the
reference), `misc-out/refcat-probe.txt`:

- Names: `mu1_Intercept mu2_Intercept theta1_Intercept
  theta2_Intercept theta1_x theta2_x`, brms's.
- logLik -777.906465555 against -777.906465559.
- theta2 - theta1: -0.1139733 and 1.053007, against the reference fit's
  theta2 -0.1139818 and 1.053.
- `mixture_probs()` max abs difference 7.03e-06; `fitted()` max
  relative 2.66e-06; the weight of component 1 against 1 minus the
  reference fit's weight of component 2, 3.09e-06.
- One warning: "Standard errors are not available for 4 of 8
  parameters. theta1_(Intercept), theta1_x, theta2_(Intercept),
  theta2_x: the likelihood is flat along them ..."; mu and sigma keep
  their standard errors.

brms 2.24.0's own log_prob at frmtmb's estimate, through
`brms_lp_check()` (flat priors, `misc-out/t-rcna-report.log`):
`LPCHECK const 0 grad 0.000147 ours -777.9064656`.

Other calls (`dev/misc-refcat-probe2.R`, `misc-out/refcat-probe2.txt`):
`fitted()`, `mixture_probs()`, `logLik()` and
`frm_linpred(dpar = "theta2", type = "response")` are silent;
`fitted(dpar = "theta1")` warns that its 400 predictions have no
standard error, and `predict()` that it takes its draws at the
estimates. The weights are identified, so the first is a defect of the
prediction SE (filed MEDIUM). A prior `normal(0, 1)` on the intercept
and slope of theta1 only, or on both thetas, gives a silent fit with
every standard error finite. With no theta formula `refcat = NA` gives
the default fit's logLik bit for bit.

Three components, ordinal components (`cumulative()`) and latent
classes (`groups = ~g`) under `refcat = NA` each reach their reference
fit's logLik (-1229.94855527 both; -380.872328571 and -380.87232857;
-461.829945303 and -461.829945302) with the one flat-direction warning
(`dev/misc-refcat-probe3.R`, `misc-out/refcat-probe3.txt`). AIC counts
the extra theta coefficients (2483.9 against 2479.9 on three
components); documented and filed LOW.

Over 20 ulp perturbations of y (`dev/misc-refcat-ulps.R`,
`misc-out/refcat-ulps.txt`): 20 of 20 fits give exactly one warning
naming the four coefficients; logLik relative difference 4.97e-12,
theta difference 7.27e-05 standard errors, weights 1.44e-05 of their
sd; the prior fit is silent with finite SEs, 20 of 20.

Test: `tests/testthat/test-mixture-refcat-na.R`. On rellib-r25 with
brms 2.24.0: error=4, every block, "mixture() has no argument `refcat`"
(`misc-out/t-rcna-base.log`, before the ordinal block was added). On
the lane build, gated: pass=25 (`t-rcna-lane.log`); the full count is
in the second driver's log.

## Item 5. stanli backend: NOTHING TO ADD

No frmtmb vocabulary or argument check lists brms backends. `grep`
for `backend` and `cmdstanr` over `R/` and `extensions/*/R/` finds only
comments and frmtmb.ode's own solver backend; the brms-suite shims drop
the argument by name (`brms_sampling_args`,
`tests/testthat/helper-brms-suite.R`), not by value. No message to lane
ordbeta is needed.

## OpenBLAS (LAPACK routed too), the lane's new and changed test files

`dev/ciharden-openblas.sh <ver> lapack`, `OPENBLAS_NUM_THREADS=4`, run
through `dev/misc-run-test.R` on the lane build (logs
`misc-out/ob0326-*.log`, `ob0332-*.log`); `dev/ciharden-out/` deleted
after.

| file | 0.3.26 | 0.3.32 |
|---|---|---|
| test-pooled-anova.R | pass=65 fail=0 | pass=65 fail=0 |
| test-grcov-negchol.R (ungated) | pass=6 skip=1 (the gated block) | pass=6 skip=1 |
| test-mrf-newdata.R | pass=15 fail=0 | pass=15 fail=0 |

## Files touched

- `R/fit.R`: `me_modeldata()` splits a factor matrix (item 3).
- `R/predict.R`: `smooth_newdata_levels()`, called once in
  `pred_design()` (item 3).
- `R/multiple.R` and `man/anova.frmtmb_multiple.Rd`: the D3 paragraph
  (item 1).
- `R/families.R` (shared: `mixture()`, `mixture_theta_reference()`,
  `mixture_build()`, `mixture_ordinal()`, `mixture_build_ordinal()`),
  `R/mixture-starts.R` (`mixture_ord_swap_starts()`) and
  `man/mixture.Rd` (item 4).
- `tests/testthat/test-mixture-refcat-na.R` (new, item 4).
- `tests/testthat/test-pooled-anova.R` (item 1),
  `tests/testthat/test-grcov-negchol.R` (new, item 2),
  `tests/testthat/test-mrf-newdata.R` (new, item 3).
- `NEWS.md`, `dev/test-backlog.md` (section "Filed in the round of
  2026-12-03", subsection "From lane misc").
- `dev/misc-*` scripts and this file. `dev/misc-run-tests.R`,
  `misc-run-par.sh`, `misc-run-session.R` and `misc-run-sessions.sh`
  are copies of the `dev/release/` harness with this lane's libraries.

## brms 2.24.0 tests in this lane's area (new or changed against 2.23.0)

- `tests.data-helpers.R`: new block "validate_newdata handles factor
  matrix columns" (#1935). It reads brms internals
  (`validate_newdata()`, `standata()`); its behavior is checked here by
  `test-mrf-newdata.R`.
- `tests.stancode.R`: two new `expect_match2()` on
  `abs(Lcov[icov, jcov]) > 1e-10` (#1939), Stan code only; and a
  `refcat = NA` mixture block (#1450).
- `tests.families.R`: three new lines in the mixture family test,
  `mixture(gaussian, gaussian, refcat = NA)`. With item 4 added,
  frmtmb's `mixture()` returns a family whose `refcat` is `NA`, `NULL`
  by default, and refuses `refcat = 1` with brms's message, so the
  lines should hold for frmtmb too (read from the code, not run; the ledger is
  regenerated at consolidation). No ledger file edited.

## Final pass (detached driver)

`dev/misc-driver.sh`, started 2026-12-03 15:02 as PID 183621, log
`dev/misc-out/driver.log`, last line `MISC DRIVER DONE`. It runs all
566 test files (core 366, extensions 200) gated on the lane build two
at a time (`misc-out/lanegated.log`), each file with a failure, error
or no RESULT line again on the base build (`basegated.log`), the
27 one-session runs ungated (`sessions.log`), and `R CMD check
--as-cran` on core (`misc-check/check-frmtmb.txt`). It ended at
23:07:51 (before item 4 was implemented).

Per-file tier, gated, lane build (`misc-out/lanegated.log`, 566 of 566
with a RESULT line; sums per package):

| package | files | pass | fail | err | skip | warn |
|---|---|---|---|---|---|---|
| frmtmb | 366 | 31633 | 4 | 0 | 15 | 0 |
| frmtmb.coupling | 11 | 551 | 0 | 0 | 5 | 0 |
| frmtmb.eam | 33 | 1861 | 0 | 0 | 3 | 0 |
| frmtmb.latent | 13 | 700 | 0 | 0 | 2 | 0 |
| frmtmb.learn | 16 | 545 | 0 | 0 | 2 | 0 |
| frmtmb.ode | 11 | 549 | 0 | 0 | 1 | 0 |
| frmtmb.sample | 92 | 4650 | 1 | 0 | 1 | 0 |
| frmtmb.spatial | 8 | 634 | 0 | 0 | 0 | 0 |
| frmtmb.survival | 16 | 569 | 6 | 0 | 0 | 0 |

The skips are the drmTMB, fuzz and scale tiers, gated by their own
variables. Every failing file fails the same way on the base build
with brms 2.24.0 (`basegated.log`, 5 of 5): `test-brms-likelihood.R`
fail=2 (row 22c, lane ordinal), `test-guardrail1.R` fail=1 (ordbeta,
lane ordbeta), `test-draws-spellings.R` fail=1 (lane ppout),
`test-cox-bhaz.R` fail=6 (lane cox), and `test-brms-lik-cdfs.R` fail=1:
"continuous families: censored rows are brms's likelihood", brms's
log_prob gradient 0.00138 against the tolerance 0.001 at frmtmb's
estimate, on the lane build and on the base build alike. That one is
in no lane's list; it reads brms 2.24.0's censored likelihood (lane
trunc's area).

Sessions, ungated (`misc-out/sessions.log`, 27 of 27): fail 3 in each
core session (test-brms-likelihood row 22c twice, test-guardrail1
once), 1 in each frmtmb.sample session (test-draws-spellings), 6 in
each frmtmb.survival session (test-cox-bhaz), 0 elsewhere; err 0 and
warn 0 in all 27. Core runs 353 of 366 files and frmtmb.sample 87 of
92: the others skip at file level (`skip_unless_brms_suite()`,
`skip_unless_brms()`). 70 LEAK lines, every one tagged "[with load of
...]" or "[extension session state]"; no untagged LEAK line.

R CMD check --as-cran, core: "Status: 1 ERROR, 1 NOTE". The ERROR is
the tests: `test-brms-likelihood.R:1634` and `:1635` (row 22c, lane
ordinal) and `test-guardrail1.R:170` (lane ordbeta); [ FAIL 3 | WARN 0
| SKIP 280 | PASS 28255 ]. The NOTE is the V8 math-rendering one.
test-pooled-anova.R passes there.

## Second pass (after item 4), detached driver 2

`dev/misc-driver2.sh`, PID 680832, log `dev/misc-out/driver2.log`,
ended `MISC DRIVER2 DONE` 2026-12-04 00:36:58. Every test file naming
`mixture(`, `mixture_probs` or `refcat`, plus the lane's four files,
gated, lane build (`misc-out/mixgated.log`, 99 of 99):

| package | files | pass | fail | err | skip | warn |
|---|---|---|---|---|---|---|
| frmtmb | 74 | 10480 | 2 | 0 | 0 | 0 |
| frmtmb.eam | 4 | 319 | 0 | 0 | 0 | 0 |
| frmtmb.latent | 3 | 536 | 0 | 0 | 0 | 0 |
| frmtmb.sample | 17 | 1609 | 0 | 0 | 0 | 0 |
| frmtmb.survival | 1 | 45 | 0 | 0 | 0 | 0 |

The 2 failures are `test-brms-likelihood.R` row 22c (lane ordinal).
Lane files: test-pooled-anova.R pass=65, test-mrf-newdata.R pass=15,
test-grcov-negchol.R pass=9, test-mixture-refcat-na.R pass=29, all
with fail=0 err=0 skip=0 warn=0.

R CMD check --as-cran, core: "Status: 1 ERROR, 1 NOTE". Tests [ FAIL 3
| WARN 0 | SKIP 281 | PASS 28281 ]: `test-brms-likelihood.R:1634`,
`:1635` (lane ordinal) and `test-guardrail1.R:170` (lane ordbeta). The
NOTE is V8's math rendering. Every other check step is OK.

The `test-brms-lik-cdfs.R` censored-gradient failure of the first pass
is lane trunc's; main confirms it on the merged tree. No action here.

## Fix round 1 (review of 2026-12-04, verdict FIX)

The answers, with every number, are in
`dev/reviews/2026-12-03-misc-fix.md`. In short:

- HIGH 1 fixed (BREAKING): a mixing weight's SE now takes the delta
  method through every theta predictor (`softmax_dpar_se()`,
  `R/predict.R`; `softmax = TRUE` on the hooks of `mixture()` and
  frmtmb.latent's `mixture_mvn()`). Under `refcat = NA` the SE is now
  the reference-category fit's, with or without a prior (ratios within
  5.1e-4 and 9.1e-6 over 20 ulp draws). Item 4's statement above that a
  predicted weight has no standard error is superseded: only
  `predict()` still draws at the estimates.
  `test-unpinned-seams.R`'s pin of the old one-predictor rule, and the
  two docs that stated it, now describe the fix.
- MEDIUM 2 fixed (BREAKING): `optimizer = "optim"` refuses an optCtrl
  name L-BFGS-B does not read; item 1's account of the old silent drop
  stays as the record of why the test changed.
- MEDIUM 3: OpenBLAS 0.3.26 and 0.3.32 with LAPACK pass every new and
  changed file.
- MEDIUM 4: all 570 files, the 27 sessions and both checks ran on the
  final code; the only failures outside other lanes were the three of
  test-unpinned-seams.R, fixed and rerun (pass=28).
- LOW 5 to 8 fixed; two LOW items filed (`re`/`fs` characters, fixed
  mixing proportions).
