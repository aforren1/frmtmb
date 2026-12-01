# Lane parity3: brms's shape for ML `ranef()` and `coef()`, a validity check, `?huber`

Round of 2026-11-22, base 00c68f48 (frmtmb 0.84.0). Brief:
`C:/Users/adf44/source/r/round-briefs/r085-parity3.md`. Worktree
`frmtmb-wt-parity3`, library `wt-parity3-lib` (core and all eight
extensions installed from the worktree). Every change is uncommitted.
Logs are local, under `dev/parity3-out/` and `dev/parity3-tests/`; every
number below is pasted from the log named beside it.

STATUS: fix round 3 done (2026-11-30); see "Fix round 1" to "Fix round 3" at the end, which supersede the sections above where they differ. Before it: see "Fix round 1" to "Fix round 3" at the end, which supersede the sections above where they differ. Before it: Items 7103, 7075 and the ?huber wording are complete; every suite run; R CMD check of frmtmb and frmtmb.spatial Status: 1 NOTE each (V8, expected). Bumps: frmtmb minor (BREAKING ranef()/coef() shape, condVar removed, the expand seam's condsd slot removed, a new refusal). frmtmb.spatial patch (an unused slot dropped). Floors: frmtmb.spatial, frmtmb.sample, frmtmb.ode and frmtmb.survival tests read the new shape, so their frmtmb floor must rise to the release that carries it.

## Scripts

- `dev/parity3-data.R`: the data both arms of the ranef()/coef()
  comparison read (seed 20261122, 200 rows, 20 groups `g`, `h` in two
  levels, an ordinal `ord`).
- `dev/parity3-brms-ranef.R`: brms 2.23.0 on five models (sleepstudy
  `(Days | Subject)`, a distributional `(1 | g)` in mu and sigma, a
  cumulative `(1 | g)`, an interaction `(1 | g:h)`, and no group term),
  2 chains of 2000 iterations, seed 20261122, rstan. Log
  `brms-ranef.txt`, values `brms-ranef.rds`.
- `dev/parity3-ranef-cmp.R`: frmtmb on the same models, side by side
  with brms's saved arrays; `PARITY3_ARM=base` gives the base build's
  `ranef(condVar = TRUE)` and `coef()`. Logs `ranef-cmp.txt`,
  `ranef-cmp-base.txt`.
- `dev/parity3-skew-data.R`, `dev/parity3-skew-fit.R`,
  `dev/parity3-skew-exact.R`, `dev/parity3-skew-grid.R`,
  `dev/parity3-skew-check.R`, `dev/parity3-skew-exactmax.R`: item 7075.
- `dev/parity3-brms-arse.R`: brms's refusal of se() beside ARMA with
  cov = FALSE, read from its namespace.
- `dev/parity3-huber-cover.R`: item 3, the coverage run behind `?huber`.
- `dev/parity3-install.sh`, `dev/parity3-runpar.sh`: install, and one
  test file per R process through `dev/release/run-tests.R`.

## Item 7103: `ranef()` and `coef()` of a fit in brms's shape

### What brms 2.23.0 returns (read, not recalled)

`dev/parity3-brms-ranef.R`, log `dev/parity3-out/brms-ranef.txt`:

- `ranef()` and `coef()`: a plain list keyed by grouping factor; each
  entry an array `levels x c("Estimate", "Est.Error", "Q2.5", "Q97.5") x
  coefficients`, no other attributes. sleepstudy: `$Subject` 18 x 4 x 2,
  coefficients `Intercept Days`.
- `coef()` holds every population-level coefficient: the distributional
  model gives `Intercept sigma_Intercept x sigma_z` (the varied ones
  first); the cumulative model `Intercept[1] Intercept[2] Intercept[3] x`.
- `probs = c(0.1, 0.5, 0.9)` gives `Estimate Est.Error Q10 Q50 Q90`;
  `probs = 0.9` gives `Estimate Est.Error Q90`.
- `pars = "Intercept"` on the distributional model keeps `Intercept`
  and `sigma_Intercept`; `groups = "nonesuch"` gives an empty list.
- `summary = FALSE`: `draws x levels x coefficients` (2000 x 18 x 2),
  with an `nchains` attribute on ranef's.
- An interaction group `g:h` is keyed `g:h` with levels `g01_a g01_b ...`.
- No group-level terms: ranef stops with "The model does not contain
  group-level effects."; coef with "No group-level effects detected.
  Call method 'fixef' to access population-level effects."
- coef's `Est.Error` is the SD of the summed draws: level 308 of
  sleepstudy reads 13.23332 for both.

### What changed

`R/methods-fit.R`: `ranef.frmtmb_fit()` and `coef.frmtmb_fit()` return
that shape. `Estimate` is the mode (ranef) or fixed effect plus mode
(coef); `Est.Error` is from the joint covariance `get_joint_cov()`:
for each displayed coefficient, a sparse gradient row over the joint
vector (`re_block_jac()`: the identity for a positionwise block, the
columns predictions read, `sm_delta_cols()`, for `rr`, exact `gp()` and
esicar), and for coef the population-level coefficient's row added
(`coef_lp_joint_pos()`, and `fd_gradient_row()` of the family's
threshold map for an ordinal threshold), so the variance of the sum
carries the covariance of the fixed and random parts. Variances by
`jc_rowvar()` in chunks of 256 rows; `jc_nonest()` rows are NaN, one
`se_pred_warn()` per call. `probs` is honored (it was refused);
`summary = FALSE` and `robust = TRUE` stay refused, as `fixef()`
refuses them. `condVar` is removed (BREAKING); `as.data.frame()` always
has `condsd`. `[[`/`$` by block label, `print()` and `as.data.frame()`
read 3-D arrays. A fit whose objective has no `b` (nested quadrature,
`importance =`) gives NaN `Est.Error` with a warning of class
`frmtmb_modes_no_condsd`. `R/multiple.R`: `ranef()` and `coef()` of
`frm_multiple()` pool each group array with `multiple_pool_summaries()`
(Rubin, Barnard-Rubin t interval). The expand seam's `condsd` slot is
removed (`R/covstruct-seam.R`), and frmtmb.spatial's `car()` no longer
registers it: ranef reads the projection through the Jacobian, which
gives `diag(P V P')` exactly (test-car.R asserts it at 1e-12).

### Side by side, frmtmb and brms on the same data

`dev/parity3-ranef-cmp.R`, log `dev/parity3-out/ranef-cmp.txt` (brms's
values are posterior means and SDs, so they differ by the prior and
the posterior's shape; the comparison is the shape and the size):

| model | what | frmtmb | brms | dims and dimnames identical |
|---|---|---|---|---|
| sleep | ranef | Subject 18 x 4 x 2 | Subject 18 x 4 x 2 | TRUE |
| sleep | coef | Subject 18 x 4 x 2 | Subject 18 x 4 x 2 | TRUE |
| dist | ranef | g 20 x 4 x 2 | g 20 x 4 x 2 | TRUE |
| dist | coef | g 20 x 4 x 4 | g 20 x 4 x 4 | TRUE |
| ord | ranef | g 20 x 4 x 1 | g 20 x 4 x 1 | TRUE |
| ord | coef | g 20 x 4 x 4 | g 20 x 4 x 4 | TRUE |
| inter | ranef | g:h 40 x 4 x 1 | g:h 40 x 4 x 1 | TRUE |
| inter | coef | g:h 40 x 4 x 2 | g:h 40 x 4 x 2 | TRUE |

`probs = c(0.1, 0.5, 0.9)`, `coef(probs = 0.9)` and `pars =
"Intercept"`: SAME shape as brms on all four models. No group terms:
ranef stops with brms's words; coef returns the coefficient vector
(documented, kept by decision).

Values, level 1 to 3, first coefficient (Estimate / Est.Error):

| model | | frmtmb | brms |
|---|---|---|---|
| sleep ranef Intercept | 308 | 2.8157 / 13.6537 | 2.1436 / 14.0924 |
| | 309 | -40.0485 / 13.8289 | -40.3584 / 13.8046 |
| sleep coef Intercept | 308 | 254.2208 / 12.9451 | 253.5079 / 13.2333 |
| | 309 | 211.3566 / 13.1297 | 211.0059 / 12.7408 |
| dist ranef Intercept | g01 | -1.1875 / 0.3112 | -1.1803 / 0.3366 |
| dist coef Intercept | g01 | -0.3285 / 0.2556 | -0.3330 / 0.2659 |
| ord ranef Intercept | g01 | -1.0403 / 0.5623 | -1.1466 / 0.5993 |
| ord coef Intercept[1] | g01 | -0.0906 / 0.5487 | -0.0076 / 0.5861 |
| inter ranef Intercept | g01_a | -1.2245 / 0.3674 | -1.2104 / 0.3713 |
| inter coef Intercept | g01_a | -0.3379 / 0.3417 | -0.3362 / 0.3490 |

Checks in the same log: coef's `Est.Error` against `sqrt(g' V g)` formed
by hand from the joint covariance: max relative difference 0 (sleep,
dist) and 6.6e-12 (ord, the threshold's gradient by differences). The
two wrong forms over the right one: sum of the two SDs 1.547 to 1.612
(sleep), 1.834 to 2.178 (dist), 1.375 to 1.529 (ord); root of the summed
variances 1.163 to 1.196, 1.344 to 1.567, 1.041 to 1.137. ranef's
`Est.Error` against `sqrt(diag V)` of `b`: max relative 0. Against the
base build's `ranef(condVar = TRUE)` (`ranef-cmp-base.txt`): the same
modes and condSD (sleep 308: 2.815697119 / 13.65373581 on base; 2.8157 /
13.6537 printed on the lane), and coef's estimates are the base data
frames' values.

### Readers updated

Core tests (`re_est()` in `tests/testthat/helper-brms.R` gives one
array's Estimate slice as a matrix): helper-brms.R, helper-stan.R, and
test-arg-refusal, -autoscale (now also compares `Est.Error` under the
column rescale), -bcm-latent-mixtures, -bcm-signal-detection,
-brms-layout, -brms-likelihood, -brms-methods (gated: dimnames of
`coef()` and `ranef()` identical to brms's on the sleepstudy shape),
-brms-names, -brms-names-specials, -brms-parity-defects,
-brms-shapes-punch, -brms-shapes-punch2, -brms-surface-mixed,
-double-bar, -effects, -gp-noncentered, -gr-by, -id-kron, -importance,
-input-validation, -interop, -methods, -mm, -mo-factor-re,
-multiple-methods, -nl, -nlf, -priors-bounds-grcov,
-quadrature-defects, -quadrature-nested, -re-formula-partial,
-review-v29, -rl-example, -se-reparam, -se-tier, -simulate-newdata,
-sugar, -tre, -v14, -v16. New: test-ranef-brms-shape.R (29
expectations; on rellib-r23 2 pass, 2 fail, 5 errors: the dimnames have
length 2 where brms's have 3, and `probs` is refused; log
`dev/parity3-tests/new-base/`). Extensions: frmtmb.ode test-ode;
frmtmb.sample test-brms-pins, -draws-methods (the per-draw fit-side
estimate is fixef plus the mode, read without forming a covariance at a
draw), -sampling-ported; frmtmb.spatial helper-brms, test-car,
test-spde; frmtmb.survival test-frailty, -rp-floored. Vignettes:
brms-migration (one bullet on the new shape), case-studies,
reinforcement-learning, spectral (missed by my grep, found when R CMD
build failed on it: `ranef(fit_h)$id[, "logf"]`), frmtmb.spatial's
spatial. No R code of an
extension reads a fit's ranef() or coef(); frmtmb.spatial's `car()`
lost its `condsd` slot. No `frm_compat()` row changes: the rows that
name ranef() say nothing about its shape.

A nested-quadrature fit (`quad_nested`) and an objective with no `b`
(importance, non-nested quadrature) give NaN `Est.Error` and warn: on
the nested fit, sdreport()'s joint covariance has a `b` block, but it is
not that of the modes (the old `condVar` refused there for that reason),
so `re_no_condsd()` keeps the old answer's meaning.

### Generated brms-suite rows this flips (not edited; regenerated at consolidation)

`tests/testthat/test-brms-suite-methods.R` and the bin-2 files under
`dev/brmsport-bin2/` are generated. Rows brmsfit-methods:811
(`dim(ranef1$visit) == c(nvisits, 4, 2)`) and :814
(`dimnames(ranef1$visit)[[3]] == "Trt1"`) should now hold where
`dev/brmsport-verdicts-manual-fit.tsv` records "divergence"; bin-2
rows :136, :140, :142 (`coef()` dims) in
`dev/brmsport-bin2-verdicts-manual.tsv` likewise. See the gated run
for what each did.

## Item 7075: skew_normal with se(s, sigma = TRUE) beside ar(cov = FALSE)

Data: case `skew_se_ar_cond` of `dev/arspat-l1d.R` (12 groups of 6,
seed 29), generator copied to `dev/parity3-skew-data.R`.

### frmtmb's fit (base build)

`dev/parity3-skew-fit.R`, log `skew-fit.txt`: logLik -89.9533545728,
code 0; Intercept 0.722 (SE 0.10), x 0.741 (0.03), sigma 0.326 (0.10),
alpha 32.13 (14.99), sderr 0.839 (0.10), ar[1] 0.422 (0.07). One
warning: "The Laplace approximation of ar(t, g) is biased ... the
first-order correction moves log(sderr) or ar[1] by 354". The variance
of alpha (224.7 in cov.fixed) is what makes the shift 354: it is `V
grad(C)` with alpha flat.

### The exact marginal

The model in frmtmb's coordinates (R/autocor-latent.R): per group z ~
N(0, I_6), err_t = sderr (z_t + ar z_{t-1}), y_t ~ skew_normal(X beta +
err_t, sqrt(sigma^2 + s_t^2), alpha). Check of the reimplementation:
its own Laplace value at frmtmb's estimates is -89.9533545728, frmtmb's
logLik -89.9533545728, difference 0 at 10 decimals; its own Laplace
maximum is frmtmb's estimates (`skew-exactmax2.txt`, head).

Exact value by a forward recursion on a grid of one latent (row t reads
z_t and z_{t-1} only), trapezoid rule on [-8, 8]
(`dev/parity3-skew-grid.R`, log `skew-check.txt`):

| point | Laplace | grid h = 0.02 | h = 0.01 | h = 0.005 | IS, N = 1e5 (MC se) |
|---|---|---|---|---|---|
| frmtmb's fit | -89.953355 | -95.35538976 | -95.35538976 | -95.35538976 | -94.570 (0.82) |
| same, alpha = 2 | -96.099275 | -95.43386531 | -95.43386531 | -95.43386531 | -95.415 (0.0074) |

The grid is converged to 1e-8. Importance sampling from a t at the mode
is not reliable here (the large alpha gives the posterior of z a soft
wall): 0.8 nats off at the fit, 2.5 MC standard errors off at alpha = 2.
The grid is the reference.

Exact maximum (`dev/parity3-skew-exactmax2.R`, log `skew-exactmax2.txt`:
grid h = 0.05 on [-6, 6] for the search, BFGS from frmtmb's estimates
and from a start moved to alpha = 4; the end re-read at h = 0.01, the
search grid's error there 9.9e-6). The first version
(`dev/parity3-skew-exactmax.R`, reltol 1e-10) was stopped by me after
70 minutes on its first start.

| | Laplace (frmtmb) | exact maximum |
|---|---|---|
| exact log-lik there | -95.35538976 | -92.75611266 |
| Laplace there | -89.95335457 | -96.11038114 |
| Laplace minus exact | +5.402 | -3.354 |
| Intercept | 0.7216 | 0.9399 (+2.16 SE) |
| x | 0.7410 | 0.6608 (-2.61 SE) |
| sigma | 0.3256 | 0.0144 (-2.98 SE) |
| alpha | 32.13 | 14.75 (-1.16 SE) |
| sderr | 0.8395 | 0.7847 (-0.55 SE) |
| ar[1] | 0.4217 | 0.4603 (+0.58 SE) |

(SE: frmtmb's own.) The start from frmtmb's estimates ended at
-92.76905858 with alpha still 32.14 and sigma 0.145, beside the moved
start's -92.75612257: the exact likelihood is flat in alpha and runs
sigma toward 0, so the exact maximum is near the edge of sigma and its
alpha is not determined. The alpha profile at the end of the script did
not run: the script stopped on a naming error in its last print, after
every number above was written.

### Decision: refuse, as brms does

The Laplace fit is not valid: its log-likelihood is 5.4 nats above the
exact one at its own optimum, the exact maximum is 2.6 nats higher, and
the slope, intercept and sigma move by 2.6, 2.2 and 3.0 of frmtmb's
standard errors. Refused by name (`check_autocor_latent()`, class
`frmtmb_autocor_se_latent`) with brms's message, for any latent family
and any ARMA term with cov = FALSE, `se(s)` or `se(s, sigma = TRUE)`.
Gaussian is already refused by `check_autocor_cond()` with the same
words; consistent.

Why brms refuses (`dev/parity3-brms-arse.R`, log `brms-arse.txt`): in
`stan_ac()`, `if (!acframe_arma$cov) { if (is.formula(bframe$adforms$se))
stop2(err_msg, " when including known standard errors.") }`, before any
branch on the family. An implementation limit of brms's program, not a
statement about the model; its cov = FALSE program for skew_normal
without se() is the latent `err = sderr * zerr` plus `Err[n, 1:Kar] *
ar`, which frmtmb fits.

The bias warning: its number (354) is not the shift of log(sderr) or
ar[1] at the exact maximum (-0.068 and +0.039); it is driven by the
variance of alpha. But it is right that the fit is biased; the bias is
in the coefficients and sigma. With se() refused the warning is not
reached for this model, so it is not changed. The family without se(),
or with cov = TRUE, still fits and still warns (shifts 273 and 29 on the
test's data, `dev/parity3-se-latent-probe.R`); whether those fits are
valid is filed below.

Test: `tests/testthat/test-autocor-se-mi.R`, "se() beside a latent cov =
FALSE residual is refused, as brms": 2 FAIL on rellib-r23 (the fit
returns; `dev/parity3-tests/fix4-base/`), 89 pass on the lane.

## Item 3: `?huber`

`dev/parity3-huber-cover.R` on rellib-r23, logs `huber-cover.txt` (t3,
contaminated) and `huber-cover-hetero.txt`; y ~ x, 200 rows, 500 data
sets per error law (seeds 1..500), bootstraps of 200 refits on data
sets 1..20. Mean SE over the Monte Carlo SD of the slope (coverage of
the 95% Wald interval in brackets):

| errors | MC sd | Hessian | frm_bootstrap() | row sandwich (CR0) | row bootstrap |
|---|---|---|---|---|---|
| t3 | 0.0912 | 1.045 (0.960) | 1.077 | 1.000 (0.946) | 1.032 |
| 90% N(0,1), 10% N(0,10^2) | 0.0918 | 1.325 (0.990) | 1.415 | 0.999 (0.950) | 1.053 |
| t3 * exp(0.6 x) | 0.1360 | 0.896 (0.914) | 0.870 | 0.973 (0.926) | 0.991 |

`frm_bootstrap()` is parametric (it simulates from the fitted Huber
model), so it follows the Hessian, not the truth. `?huber` ("Robust
regression" in R/families.R) now says that, names the row sandwich and
a row bootstrap, and carries this table, consistent with
`?asym_laplace` and `ald_se_routes`.

## Test runs (one file per R process, lane library first)

Driver `dev/parity3-runpar.sh` through `dev/release/run-tests.R`; every
log's `lib:` line reads `wt-parity3-lib` for frmtmb and the package.

- Core, whole suite, `NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true`: 354
  files, pass 29907, fail 2, err 0, skip 15, warn 0 (logs
  `dev/parity3-tests/coreall-final/`). The first pass (`coreall`) was
  stopped at 184 of 354 by the coordinator's restart, and 4 of its gated
  files failed on "No space left on device" during Stan compiles (the
  C: drive was full then; 77 GB free when checked after); the 174 files
  that had not run clean were rerun (`core2`), all four of those clean.
  The 2 failures are the generated `test-brms-suite-methods.R` rows
  brmsfit-methods:811 and :814, which now HOLD where they were recorded
  "divergence"; their manual rows are deleted from
  `dev/brmsport-verdicts-manual-fit.tsv` (the generated file follows at
  consolidation). The 15 skips are the opt-in tiers: test-curve-scale
  (FRMTMB_SCALE_TESTS), test-drmtmb-agreement (13, FRMTMB_DRMTMB_FIT_TESTS),
  test-fuzz (FRMTMB_FUZZ); none reads ranef() or coef().
- Extensions, every file, gated: frmtmb.sample 92 files pass 4651;
  frmtmb.spatial 8 / 634; frmtmb.eam 33 / 1861; frmtmb.latent 13 / 700;
  frmtmb.learn 16 / 545; frmtmb.ode 11 / 549; frmtmb.coupling 11 / 551;
  frmtmb.survival 16 / 575. Fail 0, err 0, warn 0 everywhere; skips 1,
  0, 3, 2, 2, 1, 5, 0, all the scale tier (FRMTMB_SCALE_TESTS)
  (`dev/parity3-tests/extall/`). This ran before the 7075 refusal was
  added; no extension test fits a latent residual beside se() (grep).
- Bin 2 of the ported brms suite, `dev/brmsport-bin2-run.R frmtmb
  test-brms-suite-bin2-methods.R` in record mode (log
  `bin2-methods.txt`, record `bin2-methods-rec.tsv`): rows
  brmsfit-methods:136, :140 and :142 (frmtmb) now hold; their rows are
  deleted from `dev/brmsport-bin2-verdicts-manual.tsv`. :138
  (`coef(summary = FALSE)`) stays a divergence; the frmtmb.sample row of
  :142 is unchanged.

## One session per suite, three orders

`NOT_CRAN=true FRMTMB_RELLIB=<lane lib> bash dev/release/run-sessions.sh
parity3-sess 2` (log `dev/release/parity3-sess.log`): 27 of 27
sessions, fail 0, err 0, warn 0 in each, no DETAIL FAIL/ERROR/WARN line
and no LEAK line. frmtmb forward/reverse/preload pass 26798 / 26966 /
27072 (341 of 354 files report, the rest skip whole at their top
without the brms gate); coupling 551 x3; eam 1855 x3; latent 700 x3;
learn 474 x3; ode 549 x3; sample 4286 x3 (87 of 92 files); survival 575
x3; spatial 551 x3.

## OpenBLAS

`dev/ciharden-openblas.sh 0.3.26 lapack` (Rblas 74 symbols to
OpenBLAS, Rlapack 616), then the numerical files with that R,
`OPENBLAS_NUM_THREADS=4` (`dev/parity3-tests/ob0326/`):
test-ranef-brms-shape 29, test-se-tier 115, test-autoscale 288,
test-gr-by 71, test-se-reparam 79, test-autocor-se-mi 89,
test-multiple-methods 114, test-methods 68, frmtmb.spatial test-car
132; fail 0, err 0, warn 0. 0.3.32 not run: no new assertion sits near
a rounding-decided branch (each compares a value with its own formula
at 1e-8 to 1e-12 relative, or a strict inequality with a margin of
14 percent or more: the root of the summed variances over the right SD
was 1.041 at the least, `ranef-cmp.txt`). For the same reason no ulp
perturbation was run. `dev/ciharden-out/` deleted.

## Files shared with other lanes (checked 2026-11-24 against their trees)

- `R/methods-fit.R`: cumse edits lines 45-78, 1688-1756 (vcov) and 2928
  of the base; this lane edits 1763-2035 (coef) and 2212-2604 (ranef
  and its print/as.data.frame/merge helpers). No overlap.
- `R/families.R`: aldglobal edits 9265-9273 (asym_laplace docs),
  quadanchor 4418-4439; this lane 9331-9338 (huber docs). No overlap.
- `tests/testthat/test-autoscale.R`: slopecenter edits 578-584 and
  621-646; this lane 351-355 (the ranef/coef comparison) and 603-611.
  Separate hunks, 18 and 9 lines apart.
- `R/fit.R`: this lane edits the roxygen at 241-245 (nested quadrature
  and ranef). The nearest other hunk is quadanchor's at base line 260
  (the same roxygen block, 15 lines on); slopecenter (2843-2893),
  nlpole (3144-3151), aldglobal (7007), smoothsd (1971) are far.
- `NEWS.md`: a new top section, as every lane adds one.

## R CMD check --as-cran

`dev/parity3-check.sh` (built and checked in `dev/parity3-check/`,
deleted after; logs copied to `dev/parity3-out/check-*-00check.log`),
`_R_CHECK_CRAN_INCOMING_REMOTE_=FALSE`, pandoc and TinyTeX on PATH,
R_LIBS lane, rellib-r23, user library.

- frmtmb: Status: 1 NOTE (HTML manual, V8 unavailable). Tests 29 min OK,
  vignettes 314 s OK. The first build failed on `spectral.Rmd`
  (`ranef(fit_h)$id[, "logf"]`, the old shape), fixed, then the check
  above.
- frmtmb.spatial: Status: 1 NOTE (the same).

Not checked: frmtmb.sample, frmtmb.ode, frmtmb.survival, whose only
change is test files; their suites ran file by file and in one session
in three orders, clean.

## Not done, and why

- The alpha profile of the exact likelihood (item 7075): the script
  stopped on a print after the decision's numbers were written; the
  decision does not need it.
- OpenBLAS 0.3.32 and ulp perturbation: see the OpenBLAS section.
- `latres_shift_tk()`'s misleading number and the validity of
  skew_normal's other latent fits: filed (backlog, "Filed in the round
  of 2026-11-22", lane parity3), not changed.

## Fix round 1 (review `dev/reviews/2026-11-24-parity3.md`)

### R1 (HIGH): no dense joint covariance in ranef() and coef()

`R/methods-fit.R`: `re_cov_ctx()` picks the route.
- A fit that lost no standard error and holds no factor of its
  covariance, and has no latent residual or whitened REML design: route
  "sparse" (`re_sparse_rowvar()`). The variance of a mode is
  sdreport()'s `diag.cov.random`; a row that reads one mode and some
  population-level positions `o` adds `g_o' V_oo g_o + 2 s g_o' V_oj`
  from `X = Q^-1 E_o`, one sparse Cholesky solve per position in `o`. A
  row that reads several modes (`rr`, exact `gp()`, esicar) solves for
  the positions it reads, up to `options(frmtmb.ranef_dense_max = )`
  (8000).
- A latent residual or whitened REML fit: `get_joint_cov()`, held
  sparse there already. A repaired fit (a lost SE, or a factor held):
  the dense covariance, as before, unless the fit has more than
  `frmtmb.ranef_dense_max` parameters; then NA with a warning of class
  `frmtmb_ranef_dense`.
- Neither method leaves `Vjoint` in `fit$cache` (`re_joint_cov()` removes
  what it added).

Values before and after (`dev/parity3-fix-values.R`, logs
`fix-values-old.txt` on the build before the fix, `fix-values-new.txt`
after; nine models: sleepstudy ML and REML, distributional, cumulative,
interaction, gr(by), rr(), exact gp() beside (1 | g), a latent ar()
beside (1 | h) on poisson): every Estimate identical; largest |new/old -
1| of Est.Error 1.11e-15 (sleep), 8.88e-16 (sleep REML), 5.55e-16
(dist), 2.22e-16 (ord), 6.66e-16 (inter), 0 (grby, latres), 2e-15 (rr),
3.24e-14 (gp); no NA cell on either side.

Cost, the review's own script rerun on the fix
(`dev/reviews/parity3-review-perf.R`, `P3R_ARM=lane`, logs
`dev/parity3-out/fix-review-perf.txt` and `fix-review-perf50k.txt`):

| levels | ranef() | coef() | before the fix (review) |
|---|---|---|---|
| 1000 | 0.11 s, 245 MB | 0.08 s, 192 MB | 0.16 s 271 MB; 0.12 s 225 MB |
| 5000 | 0.31 s, 214 MB | 0.32 s, 225 MB | 1.31 s 560 MB; 1.21 s 766 MB |
| 10000 | 0.63 s, 240 MB | 0.66 s, 240 MB | 3.66 s 1663 MB; 3.29 s 2412 MB |
| 50000 | 3.86 s, 312 MB | 3.67 s, 318 MB | not run (extrapolated 34 and 50 GB) |

`dev/reviews/parity3-review-cache.R` (log `fix-review-cache.txt`, 5000
levels): `saveRDS(fit)` 2.5 MB before ranef(), 2.9 MB after (was
194.4 MB); `fit$cache$Vjoint` 0.0 MB.

Tests: test-ranef-brms-shape.R "ranef() and coef() leave no dense joint
covariance in the fit" (3000 levels; `fit$cache$Vjoint` NULL; fails on
the build before the fix, `dev/parity3-tests/fixr-old/`); test-se-tier.R
asserts the size guard on its repaired gr(by) fixture with
`frmtmb.ranef_dense_max = 10` (NA and the warning). The existing
tests that compare Est.Error with `get_joint_cov()` by hand
(test-ranef-brms-shape.R, test-se-tier.R) now compare the sparse route
with the dense formula.

### R2 (MEDIUM): two frm_compat() rows

`R/compat.R`, rows `importance / group:post_fit` and `quadrature /
group:post_fit`: "ranef(), fitted(), predict() and residuals() are
NA-free" now reads that the modes of ranef() and coef() and fitted(),
predict(), residuals() are NA-free, and the Est.Error and quantile
columns of ranef() and coef() are NaN where they read a mode, with the
warning `frmtmb_modes_no_condsd`. NEWS, `?ranef`, `?coef.frmtmb_fit` and
the quadrature text of `?frm` (R/fit.R) say "quadrature = TRUE, nested
or not, or importance =".

### R3 to R8

- R3: coef() on such a fit sets NaN only on the columns that read a mode
  (`gd$modes`, set where a mode is added); the others take fixef()'s
  Est.Error. test-quadrature-defects.R asserts it (failed before:
  `fixr-old/`).
- R4: `ranef()` of a `gr(g, by = f)` term carries brms's `attr(, "by")`
  on its level names (subsetting drops it, so it is put back on the
  array). test-gr-by.R asserts it (failed before).
- R5: `gp_field_condsd()` removed from R/predict.R.
- R6: `check_autocor_cond()`'s refusal has class
  `frmtmb_autocor_se_latent`; test-autocor-se-mi.R asserts it on
  gaussian() and student() (errored before: no such class).
- R7: `?huber`'s table and coverage to two decimals, with "a second set
  of seeds moved them by up to 0.08, so read each one to about 0.05";
  "misspecified" replaced by "not correct for the data".
- R8: R/fit.R roxygen rewrapped to 80 columns; `ranef(condVar = TRUE)`
  is refused with class `frmtmb_ranef_condvar` and names the Est.Error
  column (`ranef_refuse_condvar()`, also in ranef.frmtmb_multiple());
  test-ranef-brms-shape.R asserts it (failed before).

### Fix round 1: runs

- Core, whole suite, gated (`dev/parity3-tests/fix-core/`): 354 files,
  pass 29918, fail 4, err 0, skip 15, warn 0. The 4: the generated
  test-brms-suite-methods.R rows 811 and 814 (as before, regenerated at
  consolidation), and 2 in test-bracket-access.R: my `ctx$route`,
  `ctx$names`, `ctx$Q`, `ctx$dvar` read a list with `$`. Changed to
  `[[`; test-bracket-access.R then 36 pass, 0 fail, and the files that
  read the new code rerun on that build (`fix3b/`): test-ranef-brms-shape
  34, test-se-tier 117, test-quadrature-defects 93, test-importance 346,
  test-quadrature-nested 70, test-gr-by 72; all fail 0, err 0, warn 0.
- Extensions, every file, gated (`fix-ext/`): sample 92 files pass 4651;
  spatial 8 / 634; eam 33 / 1861; latent 13 / 700; learn 16 / 545; ode
  11 / 549; coupling 11 / 551; survival 16 / 575. Fail 0, err 0, warn 0;
  skips the scale tier only.
- One session per suite, three orders (`dev/release/parity3-sess2.log`):
  27 of 27, fail 0, no LEAK line. frmtmb 26811 / 26979 / 27085; the
  extensions as before.
- R CMD check --as-cran of frmtmb (log
  `dev/parity3-out/check-frmtmb-00check-fix1.log`): Status: 1 NOTE (V8).
  frmtmb.spatial did not change in this round.
- OpenBLAS 0.3.26 with LAPACK (`dev/parity3-tests/ob0326b/`,
  `OPENBLAS_NUM_THREADS=4`): test-ranef-brms-shape 34, test-se-tier 117,
  test-autoscale 288, test-gr-by 72, test-multiple-methods 114,
  test-quadrature-defects 93, test-importance 346, frmtmb.spatial
  test-car 132; fail 0, err 0, warn 0. `dev/ciharden-out/` deleted.

## Fix round 2 (short check `dev/reviews/2026-11-24-parity3-short.md`)

- S1 (MEDIUM): `re_cov_ctx()` now sends a fit with `sdr$joint_root` or
  `fit$beta_whiten` to route "jc" (get_joint_cov(), which reads the
  factor). Chosen over solving in the whitened precision because it is
  the route predictions take, so the two agree by construction, and it
  keeps the cost: such a fit's covariance is dense only below
  joint_root_limit() (4000 parameters), and above it get_joint_cov()
  holds it sparse in the whitened coordinates; the 10000-level ML fit
  has no whitener and stays on the sparse route. The short check's
  `parity3-short-white.R` rerun on this build (log
  `dev/parity3-out/fix2-short-white.txt`): every REML degree 8 to 10
  design takes route jc, coef() and ranef() max |sparse/dense - 1| 0,
  and the Intercept column against fitted() 0 (was 4.8e-6 to 9.9e-4).
  New test (test-ranef-brms-shape.R): degree 9 on [0, 100], REML,
  coef()'s Intercept Est.Error equals fitted()'s at x = 0 to 1e-10;
  on the fix-round-1 build it failed (0.2107156 against 0.2107197,
  `dev/parity3-tests/f2-old/`).
- S2 (LOW): the route test now also sends `sdr$cov_fixed_prop` to "jc",
  so it is get_joint_cov()'s repair test. `Matrix::Cholesky()` moved
  into `re_cov_ctx()` inside `tryCatch()`: a joint precision that does
  not factor takes route "jc" (dense, behind the size guard), never an
  error or a silent number. Not constructed, as the review could not
  construct it either.
- S3 (LOW): an ordinal extra is marked unknown only when there is a
  joint vector to read it against; on the "nob" route it has none, so
  the R3 rule applies. `parity3-short-r3.R` rerun
  (`fix2-short-r3.txt`): under quadrature, cumulative thresholds NaN,
  acat thresholds NaN and its `cs()` columns `x[1]` to `x[3]` equal
  fixef()'s SE; under importance, cumulative thresholds NaN (acat with
  cs() and gr(by) are refused by importance). New assertions in
  test-quadrature-defects.R (cumulative and acat with cs()); 3 failures
  on the fix-round-1 build (`f2-old/`).
- `?ranef` and NEWS now name the jc route's fits (repaired, held as a
  factor, whitened REML or profile).

Runs on the fix-round-2 build (`dev/parity3-tests/f2-new/`, one file
per process): test-ranef-brms-shape 35, test-quadrature-defects 99,
test-se-tier 117, test-bracket-access 36, test-importance 346,
test-quadrature-nested 70, test-gr-by 72, test-multiple-methods 114,
test-autoscale 288, test-methods 68, test-se-reparam 79,
test-message-uniqueness 6; fail 0, err 0, warn 0.

`dev/parity3-fix-values.R` against the pre-fix values
(`fix2-values-new.txt`): every Estimate identical, Est.Error within
3.24e-14 (gp) and 2e-15 elsewhere, no NA cell, as in fix round 1.

Cost, `parity3-review-perf.R` at 10000 levels (`fix2-review-perf.txt`):
ranef() 0.75 s, 269 MB; coef() 0.72 s, 240 MB. In the same run frm()
took 2.05 s against 1.61 s in fix round 1's run, so the machine was
slower; the route of this fit did not change.

## Fix round 3 (second short check `dev/reviews/2026-11-24-parity3-short2.md`)

### T1 (MEDIUM): the factor route no longer forms V

`re_cov_ctx()`: a fit with `sdr$joint_root`, no `attr(, "rows")`, and
nothing repaired (`se_lost` empty, no `cov_fixed_root`, no
`cov_fixed_prop`, which is `joint_cov_repair()`'s own entry test) gets
a jc context built from the root: `V = NULL`, `root = joint_root`,
names from the joint precision, nothing lost. On that route
`jc_rowvar()` reads `root` only, and `jc_nan_lost()` returns before it
reads `V` when nothing is lost, so `joint_cov_whole()`'s `tcrossprod()`
is never reached. Values unchanged:

- `dev/reviews/parity3-short-white.R` rerun (`fix3-short-white.txt`):
  identical to fix round 2's log (`diff` on every line but the header).
- `dev/reviews/parity3-short-route.R` rerun (`fix3-short-route.txt`):
  identical to the reviewer's `parity3-short2-route.txt` (lines with
  timings removed before the `diff`).
- `dev/parity3-fix-values.R` (`fix3-values-new.txt`): identical to fix
  round 2's comparison table.

Cost (`dev/reviews/parity3-short2-bigwhite.R`, REML, rerun,
`fix3-bigwhite.txt`; ranef() on a formed sdreport, coef() on a fresh
fit as the script runs it):

| levels (P) | ranef() | coef() | reviewer's before |
|---|---|---|---|
| 1000 (1010) | 0.10 s, 207 MB | 0.44 s, 281 MB | 0.17 s; 0.52 s |
| 3990 (4000) | 1.26 s, 563 MB | 22.50 s, 812 MB | 13.32 s; 34.12 s |
| 5000 (5010, held sparse) | 0.19 s, 394 MB | 1.14 s, 441 MB | 0.21 s; 1.11 s |

coef() at 3990 includes the fit's first sdreport. `dev/parity3-fix3-prof.R`
(`fix3-prof.txt`) times the parts on a fresh fit: `sdr_of()` 20.39 s
(paid once by any SE method), then ranef() 1.32 s and coef() 1.89 s;
Rprof of that coef(): 1.20 of 1.22 s in `re_joint_rowvar()` (the row
products), none in `joint_cov_whole()` or `tcrossprod()`.

Test: test-ranef-brms-shape.R "ranef() and coef() read a whitened fit's
factor, not V" mocks `joint_cov_whole()` to stop, with the sdreport
formed, and asserts finite Est.Error and coef() equal to fitted() at
1e-10. On the fix-round-2 build it failed twice (the stop was caught and
the columns came out NA; `dev/parity3-tests/f3-old/`); on this build the
file has 38 pass, 0 fail (`f3-new/`).

### Fix round 3: the final runs

One file per R process, `NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true`, two at
a time; the runner now writes each process's exit status into its log.
All 554 processes exited 0 and wrote a RESULT line: no segfault at
launch was seen in this run. Every `lib:` line reads the lane library
for both frmtmb and the package.

- Core (`dev/parity3-tests/f3-core/`): 354 files, pass 29930, fail 2,
  err 0, skip 15, warn 0. The 2 failures are the generated
  test-brms-suite-methods.R rows brmsfit-methods:811 and :814, which hold
  now and wait for the ledger to be regenerated (their manual rows are
  deleted). Skips: the opt-in tiers test-drmtmb-agreement 13,
  test-curve-scale 1, test-fuzz 1.
- Extensions (`f3-ext/`): sample 92 files pass 4651; spatial 8 / 634;
  eam 33 / 1861; latent 13 / 700; learn 16 / 545; ode 11 / 549;
  coupling 11 / 551; survival 16 / 575. Fail 0, err 0, warn 0; skips
  the scale tier only.
- The files the second short check listed as not run, in those runs:
  test-brms-methods.R (gated) 1016 pass; frmtmb.sample
  test-draws-methods.R 178 and test-sampling-ported.R 215; frmtmb.ode
  test-ode.R 72; frmtmb.survival test-rp-floored.R 81; all fail 0, err 0,
  warn 0.

### Fix round 3: blocked on 2026-11-29 (the user library is hollow)

After the machine shutdown of 2026-11-24 the coordinator asked me to rerun
what was in flight: the three-order sessions (`parity3-sess3`) and
`R CMD check` of frmtmb. The one-file-per-process core and extension runs
above had finished on 2026-11-24 (f3-core.log 10:01, f3-ext.log 10:32),
after the last install of the lane library (09:17, install12.log), so they
stand and were not rerun.

Before rerunning, `dev/parity3-libcheck.R` (a fit on every package) failed
at once: "there is no package called 'generics'". The user library
`C:/Users/adf44/AppData/Local/R/win-library/4.6` has 218 of 410 package
directories EMPTY, every one modified 2026-11-29 05:50, Matrix, TMB, RTMB,
brms, rstan, testthat and generics among them (list in
`dev/parity3-out/libstate-20261129.txt`). In `rellib-r23`, `drmTMB` is
empty too (05:50:20). The lane library `wt-parity3-lib` is intact (9 of 9
non-empty, frmtmb 09:17 on 2026-11-24, the extensions 02:57). No process of
mine ran on 2026-11-29 before the check, and the lane installs only into
its own library. The user library is read-only to a lane, so I did not
repair it.

Not done because of this: the three-order sessions and R CMD check of
frmtmb on the fix-round-3 build. Everything else of fix round 3 is done
(T1 code and test, the value comparisons, the cost, the full core and
extension suites gated, the reviewer's listed files).

### Fix round 3: after the library restore (2026-11-29 and 30)

The coordinator restored the user library (218 packages reinstalled as
CRAN binaries, drmTMB 0.7.0 back in rellib-r23). `dev/parity3-libcheck.R`
then loads all nine packages from the lane library and fits (log
`dev/parity3-out/libcheck-after-restore.txt`: logLik -148.854439075,
the T1 branch present).

- One session per suite, three orders (`dev/release/parity3-sess3.log`):
  27 of 27 sessions. Every extension session fail 0, err 0, warn 0, no
  LEAK line (counts as in fix round 1). frmtmb forward / reverse /
  preload: pass 26820 / 26988 / 27094, fail 1 each, the same assertion:
  test-curve-gratia.R "the max-deviation simulation is gratia's, on
  gratia's own inputs", `abs(mine$crit - theirs)` 0.23 against
  `3 * mine$mcse` 0.01.
- That failure is the restored library's, not the lane's. The file run
  alone on the lane build and on rellib-r23 (`PARITY3_BASE=1`) fails the
  same assertion on both (12 pass, 1 fail each, exit 0;
  `dev/parity3-tests/gratia-lane/`, `gratia-base/`). gratia is now 0.12.1
  (installed 2026-11-29 21:42); the 2026-09-28 manifest
  (`dev/win-library-4.6-manifest-2026-09-28.csv`) lists 0.11.2, and the
  lane's own gated core run of 2026-11-24 had this file clean. Filed in the backlog (MEDIUM, lane parity3's section), not fixed: the lane does not touch the gratia
  comparison.
- R CMD check --as-cran of frmtmb on the fix-round-3 build (log
  `dev/parity3-out/check-frmtmb-00check-fix3.log`): Status: 1 NOTE (V8);
  tests 27 min OK, vignettes 381 s OK (the gratia test is not reached
  there without NOT_CRAN).
