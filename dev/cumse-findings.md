# Lane cumse: prediction SEs of a REML fit with a lost parameter

Round of 2026-11-22, base 00c68f48 (frmtmb 0.84.0, `rellib-r23`). Brief:
`round-briefs/r085-cumse.md`. Items: 4915 (HIGH), 4953, 4891, and the
LOW items 4942, 4933, 4972, 4963, 4979, 5750 where the change reaches
them. Logs are under `dev/cumse-out/` (gitignored); every number below is
pasted from them. "base" is `rellib-r23`, "lane" is
`C:/Users/adf44/source/r/wt-cumse-lib`.

Status: fix round 2 done; R CMD check 1 ERROR (the restored
library's gratia, base alike) and 1 NOTE (section "Fix round 2").

## 1. Item 4915: cause

Reproduced on base (`Rscript dev/cumse-cumlost.R base 2 4000`,
`cumlost-base-s2.txt`):

    lost: theta_1 nonfinite
    max Est.Error: 5.5931  rows above 0.5: 289 of 900

Where the lost parameter enters (`Rscript dev/cumse-probe.R base 2`,
`probe-base-s2.txt`):

- The group log sd is -354.9, so the whitened joint precision's `b`
  diagonal is `exp(709.8)` = 1.797692e+308 (the largest double) and its
  `theta` row is NaN.
- `sdr_unwhiten()`'s `chol()` of that precision fails, so the fit has no
  `joint_root`. `joint_cov_whole()` then fell back to
  `solve_joint_precision()`, which is NaN in every entry. Under REML
  `fit_draw_space()` read `joint_cov_whole()`: its `V` was NaN in all 8
  drawn rows, and its `root` NULL.
- The repaired covariance (`get_joint_cov()`, `joint_cov_repair()`) is
  right: `cov_fixed_prop` holds `theta` at variance 0, the inner block is
  inverted in the whitened coordinates (`joint_cov_white_inner()`), and
  it carries a factor (`root`).
- fit_fd_se() takes the factor route only where `fit_draw_space()` has a
  `root`. Without one it read the repaired natural `V` (fd_joint_cov())
  and differenced each natural coefficient of a degree-5 raw polynomial:
  `J V J'` loses every digit there.

So the cause is neither the lost parameter's variance (0 in the repaired
covariance, which is right) nor the estimability test (no row moves
along the sd at fixed group effects), nor the link transform. It is the
reader: under REML every reader of `joint_cov_whole()`
(`fit_draw_space()`, `vcov()`, `hyp_par_cov()`) took the inverse of a
joint precision that is singular or not finite along the lost direction,
where `get_joint_cov()` took the repaired covariance. fitted() mixed the
two.

## 2. The change

- `joint_cov_whole()` (`R/se-reparam.R`) returns the repaired covariance
  of `get_joint_cov()` wherever the standard-error check repaired it
  (`joint_cov_held()`), with its factor and its `jc` entry; elsewhere the
  inverse as before (`joint_cov_inverse()`, which `get_joint_cov()`'s own
  fallback now calls). On the sparse route the factor's rows at `beta`
  and the outer parameters come from `jcs_root_rows()`
  (`R/joint-sparse.R`).
- `joint_cov_inverse()` is memoized in `fit$cache` with the `Q` it
  inverts (item 4891).
- `get_joint_cov()` and `jcs_joint_cov()` mark the entry `repaired`.
- `fit_draw_space()` (REML branch, `R/brms-shapes.R`) carries `jc`,
  `boundary_only` and `lost` as the ML branch does, so fit_fd_se() gives
  NaN to a row that moves along a lost direction, and predict() reads a
  loss as on ML. fit_fd_se() differences the lost and null-loaded
  parameters on the factor route too, for the estimability test only.
  `jc_at()` (`R/predict.R`) restricts a get_joint_cov() entry to a block.
- `vcov()` under REML (`R/methods-fit.R`) shows a lost parameter as NaN,
  as the ML branch and the boundary message say (item 4953).
- `hyp_par_cov()` under REML (`R/confint.R`): `V` shown with NaN, `Vp`
  the repaired covariance, `jc` over its own positions (`jc_pos`, read by
  hyp_prop_var(); `outer_pos` stays NULL, so hypothesis(vcov = ) and
  method = "profile" still refuse REML).
- `summary()`'s coefficient standard errors under REML read the joint
  covariance (`par_se_beta_joint()`, `R/methods-fit.R`) where sdreport()'s
  `diag.cov.random` is not it (section 4).
- The lost-parameter warning (`se_lost_message()`, `R/se-check.R`) under
  REML no longer says the coefficients' standard errors are not
  repaired: they are, so it reads as on ML.
- Item 4972: `emm_basis()` (`R/interop.R`) takes the grid route where the
  fit holds `joint_root` as well as `cov_fixed_root`.
- Item 4963: `jcs_fd_root()` solves with `qr.solve(tol = 0)`.

## 3. Item 4915: acceptance

Against the independent reference of the sparsese short check
(`Rscript dev/cumse-ref-cum.R s30 2 <base|lane>`, a copy of
`dev/reviews/sparsese-short-cum.R` with the libraries moved;
`ref-{base,lane}-s2.txt`). The reference writes the logit cumulative
likelihood, finds the inner mode by Newton, holds the group effects at
their mode, and takes `Vf` from a Richardson Hessian. "rel" is
`max |pkg / ref - 1|` over every entry; "pkg Vf" is the same with the
reference propagating the package's own `Vf`.

| arm | route | rows | max pkg | max ref | rel | rel, pkg Vf |
|---|---|---|---|---|---|---|
| base | dense | 12 new | 5.2859 | 0.0709 | 1.128e+02 | NaN |
| base | dense | 900 in-sample | 5.5931 | 0.1492 | 1.413e+02 | NaN |
| base | sparse | 12 new | 5.2859 | 0.0709 | 1.128e+02 | NaN |
| base | sparse | 900 in-sample | 5.5931 | 0.1492 | 1.413e+02 | NaN |
| lane | dense | 12 new | 0.0709 | 0.0709 | 1.072e-05 | 2.572e-08 |
| lane | dense | 900 in-sample | 0.1492 | 0.1492 | 1.246e-05 | 4.152e-08 |
| lane | sparse | 12 new | 0.0709 | 0.0709 | 1.073e-05 | 3.021e-08 |
| lane | sparse | 900 in-sample | 0.1492 | 0.1492 | 1.246e-05 | 4.087e-08 |

Entries above 0.5 (`dev/cumse-cumlost.R <arm> 2 4000`): base 289 of 900,
lane 0 of 900. The remaining 1e-5 is the package's `Vf` against
the reference's Richardson `Vf` (6.673e-05 scaled), which is item 4942,
not this one: with the package's `Vf` the reference agrees to 4e-8.

On the lane the fit's warning reads "The other standard errors are kept,
and a prediction that moves along these directions gets none"; fitted()
warns nothing, and no entry is NaN: no row moves along the sd with the
group effects held. summary() gives the thresholds and coefficients
finite standard errors with the sd held (Intercept[1] 654.60; the
reference's `sqrt(Vf[1, 1])` is sqrt(4.2853339e+05) = 654.62), where base
gave NaN and NA.

Over 20 draws that move the covariate by `k * 2e-15` of itself
(`Rscript dev/cumse-cumdraws.R <arm>`, `cumdraws-{base,lane}.txt`),
against the same model without the group term (REML), which is what the
fit is with the sd held at 0. Every draw lost theta_1 as "nonfinite" at
log sd -354.891 on both arms.

| 20 draws | in-sample rel | new rows rel | summary() rel |
|---|---|---|---|
| base | 1.413e+02 to 1.414e+02 | 1.127e+02 to 1.128e+02 | NA |
| lane | 7.2e-07 to 5.3e-05 | 6.4e-07 to 4.6e-05 | 2.0e-06 to 1.4e-04 |

The spread on the lane comes from the two fits' outer Hessians, each
taken by differences (item 4942).

Other readers (`Rscript dev/cumse-readers.R <arm>`,
`readers-{base,lane}.txt`): conditional_effects() was right on base
(max se__ 0.20986 against 0.20987 without the group term) and is
unchanged. predict() draws at the estimates with its warning on both
arms: the loss is "nonfinite", not "boundary", and predict() draws from
a held covariance only where every loss is a boundary, as on ML (filed
LOW). `posterior_epred()` belongs to frmtmb.sample's draws objects and
does not read this covariance.

## 4. Found beside 4915: summary()'s coefficient SEs under REML

`Rscript dev/cumse-corfixed.R <base|lane>`
(`corfixed-{base,lane}.txt`): the `(1 + x1 | g)` design of
`dev/reviews/sparsese-short-vcovneg.R` (seed 2), whose correlation is lost
at its boundary. On base, summary() gave the coefficients the variances
of the WHITENED coordinates: `sdr_unwhiten()` replaces
`diag.cov.random`'s `beta` entries only where its factor exists, and here
`chol()` failed.

| | Int. | x1 | x2 | x3 | x4 | x5 |
|---|---|---|---|---|---|---|
| base summary() | 0.1537 | 0.0294 | 0.0187 | 0.0186 | 0.0181 | 0.0183 |
| base vcov() | 106.37 | 371.92 | 513.72 | 350.46 | 118.12 | 15.742 |
| lane summary(), vcov() | 106.39 | 371.99 | 513.79 | 350.50 | 118.13 | 15.743 |
| GLS at the estimates | 106.36 | 371.91 | 513.70 | 350.45 | 118.12 | 15.742 |

The base z value of x1 was 4752. GLS, `(X' S^-1 X)^-1`, holds the
variance parameters at their estimates; the lane adds their propagated
part, now with the repaired `Vf`. Silent wrong value, pre-existing, not
filed before: filed and closed in the backlog (HIGH).

## 5. Item 4953: vcov(full = TRUE)

`Rscript dev/cumse-vcovfull.R <base|lane>` (`vcovfull-{base,lane}.txt`):

| design, entry | base | lane | `cov_fixed_prop` |
|---|---|---|---|
| sd 0, REML: theta_1 variance | 1.157381e+08 | NaN | 0 (held) |
| sd 0, REML: sigma variance | 0.002604165 | 0.002604165 | 0.002604165 |
| cor, REML: theta_3 (lost) | -1.698601e+05 | NaN | 0 (held) |
| cor, REML: theta_1 | 1.760928e-02 | 2.420682e-01 | 2.420682e-01 |
| cor, REML: theta_2 | 1.768055e-02 | 4.632213e-02 | 4.632213e-02 |

The ML fit of the sd design prints NaN in theta_1's row on both arms.
VarCorr() of the cor design now agrees with summary()$random: sd
Est.Error 0.1107 and 0.0881 (base 0.0299 and 0.0544), and the
correlation's and the covariance's Est.Error are NaN (base 0).

## 6. Item 4891: cost

`Rscript dev/cumse-cost.R <arm> 3500 1 <gsd>` (gaussian REML, degree-7
raw polynomial, 3500 groups of 2 rows, 3510 joint parameters, the
default limit, so the dense route), `cost-{base,lane}-3500-s1-g*.txt`.
Each reader called twice in a row in one process; seconds from
`system.time()`. Each result's sum and max agree to all 11 printed
digits between the arms. Nothing was lost at either group sd.

| reader | gsd | base call 1 | base call 2 | lane call 1 | lane call 2 |
|---|---|---|---|---|---|
| vcov() | 0.3 | 8.20 | 7.23 | 8.27 | 0.00 |
| vcov(full = TRUE) | 0.3 | 7.30 | 7.87 | 0.00 | 0.00 |
| hypothesis() | 0.3 | 7.61 | 7.13 | 0.08 | 0.06 |
| fitted(newdata) | 0.3 | 6.75 | 0.00 | 0.02 | 0.00 |
| predict(newdata), 200 draws | 0.3 | 14.22 | 13.34 | 0.72 | 0.22 |
| vcov() | 0 | 7.11 | 6.13 | 7.03 | 0.00 |
| vcov(full = TRUE) | 0 | 6.78 | 6.79 | 0.00 | 0.00 |
| hypothesis() | 0 | 6.17 | 6.34 | 0.06 | 0.07 |
| fitted(newdata) | 0 | 6.59 | 0.02 | 0.02 | 0.02 |
| predict(newdata), 200 draws | 0 | 14.28 | 14.26 | 0.72 | 0.20 |

The first reader pays the dense `root root'` once (7 to 8 s); every later
one reads the memo. The default of `frmtmb.joint_root_max` is not
changed (the item's user decision is moot for this cost). Not measured:
in-sample fitted() of the gaussian fit (157 to 217 s in the item), which
does not form `V` through joint_cov_whole(); its cost is the rows times
the dense factor, and the memo does not reach it.

## 7. The LOW items

- 4963 (`Rscript dev/cumse-qrsolve.R <arm>`, `qrsolve-{base,lane}.txt`):
  jcs_fd_root() on a sparse joint covariance whose three drawn
  parameters have sds (1, 2, ratio) with correlation 0.5 and one group
  effect. Scaled `max |K K' + Vrest - V|`:

  | sd ratio | base | lane |
  |---|---|---|
  | 1 | 1.57e-16 | 1.57e-16 |
  | 1e3 | 5.42e-15 | 5.42e-15 |
  | 1e6 | 5.57e-11 | 5.57e-11 |
  | 1e7 | 1.11e-09 | 1.11e-09 |
  | 1e8 | ERROR singular matrix 'a' in solve | 2.73e-09 |
  | 1e9 | ERROR | 9.86e-09 |
  | 1e12 | ERROR | 1.21e-05 |

- 4972: emmeans(~ f) SE against frm_linpred() at emmeans's grid on a
  whitened REML fit (`sparse_route_data(1)`, `y ~ f + x1..x7 + (1 | g)`,
  the test in `test-se-reparam-reml.R`): base 1.0379e-03 (dense route)
  and 1.917e-04 (sparse route) relative; lane below 1e-7 on both.
- 4979: not constructed. The fallback (`joint_cov_inverse_of()`, sparse
  rows present but `jcs_joint_cov(whole = TRUE)` NULL) needs the inner
  block `Q_rr` of the whitened precision, or the Schur complement, to
  fail to factor while the whole precision factored
  (joint_root_rows()). A principal block of a positive definite matrix
  and its Schur complement are positive definite, so this needs a
  rounding failure at the margin of definiteness, which no fit here
  produced. Where a parameter is lost the reader now takes the repaired
  covariance, which keeps NaN and the "size" warning there
  (joint_cov_repair()'s `too_big`), so the silent route is left only for
  a fit that lost nothing.
- 4942 and 4933 (accuracy of the outer Hessian and the whitened tape):
  not reached. The change reads the covariance; it does not compute the
  outer Hessian or the tape. The 1e-5 left in section 3 is 4942's.
- 5750 (non-local limit test on routes other than fitted()'s mean): not
  reached. `jc_limit_extrap()` is not changed; the REML draw space and
  hypothesis() now carry `jc`, so jc_nonest() runs on them, but no
  `limit_range` is passed there (`jc_at()` drops it), as on ML.

## 8. Tests

New or changed assertions, each seen failing on base first
(`dev/release/run-tests.R`, `NOT_CRAN=true`; base = no `FRMTMB_RELLIB`;
logs `dev/cumse-out/{base,lane}-test-se-*.txt`):

| file | base pass/fail/err/skip/warn | lane |
|---|---|---|
| test-se-reparam-reml.R | 236/123/0/0/0 | 359/0/0/0/0 |
| test-se-check.R | 133/2/0/0/1 | 135/0/0/0/0 |

The 123 base failures are the four new tests in test-se-reparam-reml.R:
the cumulative test (fitted() 141.3 and 112.7 relative off, summary() NA,
on each of 20 draws), the emmeans test (1.0379e-03 and 1.917e-04), and
the NaN/held test (the lost row finite, the outer block not
`cov_fixed_prop`, summary() 0.99996 relative off vcov() on each of 20
draws, and one draw below the GLS bound at 0.99977). The qr.solve unit
test was added after this run; on base it stops with "singular matrix
'a' in solve" (`qrsolve-base.txt`). test-se-check.R's flipped test fails
on base on the message, and its escaped "NaNs produced" warning is
base's summary() reading a negative whitened variance.

Every suite, one file per process, two at a time
(`bash dev/release/run-par.sh cumse-suite-all dev/cumse-all.jobs 2`,
`NOT_CRAN=true`, `FRMTMB_RELLIB` = the lane library; every log's `lib:`
line names the lane's core; log `dev/release/cumse-suite-all.log`):
CUMSE-SUITE-ALL ran 553 of 553.

| package | files | pass | fail | err | skip | warn |
|---|---|---|---|---|---|---|
| frmtmb | 353 | 26902 | 0 | 0 | 243 | 0 |
| frmtmb.coupling | 11 | 551 | 0 | 0 | 5 | 0 |
| frmtmb.eam | 33 | 1855 | 0 | 0 | 5 | 0 |
| frmtmb.latent | 13 | 700 | 0 | 0 | 2 | 0 |
| frmtmb.learn | 16 | 474 | 0 | 0 | 13 | 0 |
| frmtmb.ode | 11 | 549 | 0 | 0 | 1 | 0 |
| frmtmb.sample | 92 | 4286 | 0 | 0 | 18 | 0 |
| frmtmb.spatial | 8 | 551 | 0 | 0 | 6 | 0 |
| frmtmb.survival | 16 | 575 | 0 | 0 | 0 | 0 |

The skips are the ungated tier's (`FRMTMB_BRMS_FIT_TESTS` unset). No
extension calls a changed function except through core's own
(`frmtmb.latent` calls `frmtmb::vcov_estimated()`), so the extensions
were not reinstalled: they load the lane's core from the lane library.

Every suite in one session, three ways
(`bash dev/release/run-sessions.sh cumse-suite-sess 2`, `NOT_CRAN=true`,
`FRMTMB_RELLIB` = the lane library; log
`dev/release/cumse-suite-sess.log`): CUMSE-SUITE-SESS ran 27 of 27.
Every extension session: fail 0, err 0, warn 0 in all three orders
(frmtmb.sample runs 87 of 92 files, as at earlier releases). Core:

    SESSION frmtmb forward files=340/353 pass=26894 fail=0 err=1 skip=243 warn=0
    SESSION frmtmb reverse files=340/353 pass=27069 fail=0 err=1 skip=243 warn=0
    SESSION frmtmb preload files=340/353 pass=27176 fail=0 err=0 skip=245 warn=0

(340 of 353 is the count earlier rounds record, 337 of 350 at 0.84.0's
lanes.) The two errors are one per session, in different files, and
neither reads a changed function:

- forward, test-data2.R: `saveRDS(fit_env, f_env)`: "error writing to
  connection";
- reverse, test-quadrature-defects.R: `std::bad_alloc` in
  `TransformADFunObjectTemplate`.

Both passed in the other two sessions and in the one-file runs, and
rerun alone afterwards (`dev/cumse-out/rerun-*.txt`):
`RESULT test-data2.R pass=29 fail=0 err=0 skip=0 warn=0` and
`RESULT test-quadrature-defects.R pass=89 fail=0 err=0 skip=0 warn=0`.
The disk was at 93 percent while the sessions ran and five lanes shared
the memory, so these read as the machine's; they are recorded, not
explained further. No LEAK line is untagged: every one carries
`[with load of ...]`.

## 9. OpenBLAS with LAPACK

`bash dev/ciharden-openblas.sh <0.3.26|0.3.32> lapack`, then
`bash dev/cumse-openblas.sh` (4 OpenBLAS threads, the lane library;
logs `dev/cumse-out/openblas/`). Every `lib:` line names the lane's core.

| file | 0.3.26 | 0.3.32 |
|---|---|---|
| test-se-reparam-reml.R | pass=361 fail=0 err=0 | pass=361 fail=0 err=0 |
| test-se-check.R | pass=135 fail=0 err=0 | pass=135 fail=0 err=0 |
| test-ordinal-fitted.R | pass=129 fail=0 err=0 | pass=129 fail=0 err=0 |
| test-predict-lp-basis.R | pass=30 fail=0 err=0 | pass=30 fail=0 err=0 |

skip=0 and warn=0 in all eight. test-se-reparam-reml.R holds 361 (two
more than the reference-BLAS run of section 8, which predates the
qr.solve unit test's two assertions). Item 4915's reference
(`dev/cumse-ref-cum.R s30 2 lane`) under OpenBLAS, the same on both
versions:

| route | rows | rel | rel, pkg Vf |
|---|---|---|---|
| dense | 12 new | 2.249e-05 | 1.035e-08 |
| dense | 900 in-sample | 2.654e-05 | 1.714e-08 |
| sparse | 12 new | 2.249e-05 | 9.367e-09 |
| sparse | 900 in-sample | 2.654e-05 | 2.122e-08 |

## 10. What this lane did not do, and what needs the user

- No case was built where a REML `fitted()` row moves along a lost
  direction, so the NaN-and-warning branch that `fit_draw_space()` now
  gives REML fits (the ML branch's `jc`) is exercised only in its
  absent case: on the 4915 fit the lost sd's column of J is
  differenced, and no row is flagged (no NaN, no warning). hypothesis() and
  VarCorr() reach their branch on the cor design (the correlation's and
  the covariance's Est.Error are NaN, section 5).
- A REML fit whose standard-error check re-measured a span
  (`cov_fixed_prop` set with nothing lost) now reads the repaired
  covariance in vcov() and the draws too, as get_joint_cov() already did
  for the predictions. No test in the nine suites changed by it
  (section 8); no fit of that kind was measured on its own.
- The in-sample fitted() of the 4891 gaussian design (157 to 217 s in
  the item) was not measured: it does not read joint_cov_whole().
- The default of `frmtmb.joint_root_max` is unchanged.
- Filed (backlog, "Filed in the round of 2026-11-22", lane cumse): the
  summary() defect of section 4 (HIGH, closed here); predict() at the
  estimates on a sd lost as "nonfinite" at its boundary (LOW); a REML
  fit whose repair fails keeps the old readers (LOW, not constructed).
- Bump: minor (a BREAKING behavior change of vcov(), summary() and the
  warning text on REML fits with a lost parameter). Floor: none new;
  the change uses only core functions and base R.
- Needs the user: nothing blocking. The NEWS BREAKING bullet changes
  the lost-parameter warning on REML fits (lane nanse review m5 had made
  it differ from ML's); the test that pinned the old wording
  (test-se-check.R) is flipped, not deleted.

## 11. Files

R: `R/se-reparam.R` (joint_cov_whole(), joint_cov_held(),
joint_cov_inverse(), joint_cov_inverse_of()), `R/joint-sparse.R`
(`repaired` flag, jcs_root_rows(), qr.solve tol), `R/predict.R`
(get_joint_cov() `repaired` and its fallback, jc_at()),
`R/brms-shapes.R` (fit_draw_space() REML branch, fit_fd_se()),
`R/confint.R` (hyp_par_cov() REML branch, hyp_prop_var() `jc_pos`),
`R/methods-fit.R` (vcov_estimated() REML branch, par_est_se(),
par_se_beta_joint()), `R/se-check.R` (se_lost_message() only),
`R/interop.R` (emm_basis()'s `held`). Tests:
`tests/testthat/test-se-reparam-reml.R` (four tests added),
`tests/testthat/test-se-check.R` (one test flipped). `NEWS.md`,
`dev/test-backlog.md`. Scripts: `dev/cumse-*.R`, `dev/cumse-*.sh`,
`dev/cumse-check.ps1`, `dev/cumse-*.jobs`.

## 12. R CMD check --as-cran (core)

`powershell -File dev/cumse-check.ps1`: `R CMD build` and
`R CMD check --as-cran` inside `dev/cumse-check/`, `R_LIBS` = the lane
library, rellib-r23, the user library;
`_R_CHECK_CRAN_INCOMING_REMOTE_=FALSE`; pandoc and TinyTeX on PATH.
Tests ran 49 minutes.

    * checking HTML version of manual ... [32s] NOTE
    Skipping checking math rendering: package 'V8' unavailable
    Status: 1 NOTE

The one NOTE is the expected V8 note. Only core changed, so no extension
was checked. `dev/cumse-check/` and `dev/ciharden-out/` were deleted
afterwards.

## Fix round 1 (review `dev/reviews/2026-11-24-cumse.md`)

Logs `dev/cumse-out/fx1-*`, `f2*`, `f1draws-*`. Base = rellib-r23,
lane = the lane library after this round. The round-0 lane build is no
longer installed; its numbers are the review's.

### F1 (HIGH): coefficients held at a lost direction that moves them

Change. `joint_cov_lift()` (`R/predict.R`, called from
`joint_cov_repair_meta()` on the dense and the sparse route) lifts each
lost direction of a REML or `profile = TRUE` fit into the coefficients,
`null[jb, ] = J[jb, ] null[f, ]` with `J = -Qrr^-1 Qrf` in natural
coordinates, and measures the coefficients in the unit-diagonal metric
of the joint precision. A column that spans only variance components at
their boundary is not lifted: such a component is held there, as the
boundary message says and as ML holds it (lifted, the gaussian
`(1 + x1 | g)` fit whose correlation is at its boundary lost every
coefficient, where its ML fit keeps them). `jc_coef_lost()` gives NaN
to every coefficient the lifted direction moves (jc_nonest()), in
vcov() (`R/methods-fit.R`), summary() (`par_se_beta_joint()`), fixef()
(reads vcov()) and hypothesis() (`hyp_par_cov()`). `hyp_delta_var()`
no longer overwrites a NaN with the sum along the factor: it did, and
the review's `x1 = 0` read 3255.6 beside the NaN warning. The REML
clause of the lost-parameter warning now reads "The other standard
errors are kept, with these held; a coefficient or a prediction that
moves along these directions gets none" (`se_lost_message()`).

Coefficient SEs (summary()), review design `cumse-review-cum7b.R
<arm> 1:8` (`fx1-cum7b-{base,lane}.txt`), against the RTMB reference's
marginal SE. The round-0 lane gave 0.0241 to 0.168 of the marginal on
every coefficient at seeds 1 to 3 (review table).

| seed | lost | base x1..x7 | lane x1..x7 | ref x1, x7 |
|---|---|---|---|---|
| 1 | tau_raw_1 flat | NaN x6, x7 0.11376 | NaN x7 | 134939.7, 1872.8 |
| 2 | tau_raw_1 concave | NaN x7 | NaN x7 | 120178.1, 1731.1 |
| 3 | tau_raw_1 concave | NaN x6, x7 0.062722 | NaN x7 | 119579.4, 1687.7 |
| 4 | tau_raw_1 concave | NaN x6, x7 0.095724 | NaN x7 | 112872.6, 1617.8 |
| 5 | theta_1 bnd, tau_raw_1 | 8448.49 .. 288.03 | NaN x7 | 112904.6, 1584.8 |
| 6 | tau_raw_1 concave | NaN x7 | NaN x7 | 123402.5, 1688.5 |
| 7 | tau_raw_1 flat | NaN x6, x7 0.11366 | NaN x7 | 129742.2, 1799.7 |
| 8 | tau_raw_1 concave | NaN x7 | NaN x7 | 109813.2, 1559.1 |

Base's finite values are 3.7e-5 to 6.3e-5 of the reference (x7, seeds 1,
3, 4, 7) and 0.075 to 0.18 (seed 5). hypothesis() and fixef() of seed
1 (`cumse-review-cum7d.R lane`, `fx1-cum7d-lane.txt`): x1 and x7 NaN in
both, with "2 of 2 hypotheses move along a direction the fit does not
determine (a parameter without a standard error: tau_raw_1)".

### F2 (MEDIUM): fitted() on the F1 fits

With the lift alone the estimable rows read the held covariance: the
reference's own held/marginal ratio is 0.7914 to 1.0000 over seeds 1 to
8 (`f2check-lane.txt`). The remainder is lambda (g'd)^2, the variance
along the lifted direction d with lambda = 1 / its curvature, up to
0.259 of a row's variance at seed 1 (`dev/cumse-f2ref.R 1:3`,
`f2ref.txt`), though every row's cosine with d is at most 8.2e-7: a
curvature of 1.3e-9 makes a tiny cosine count. The package's own
objective measures that curvature by second differences
(`dev/cumse-f2curv.R 1:3`, `f2curv.txt`): quadratic from steps 64 to
4096, 1.3069e-9, 1.6756e-9, 1.6944e-9 at seeds 1 to 3, against the
reference's 1.310e-9, 1.675e-9, 1.68e-9. The fit-time outer Hessian
reads it as -3.75495e-07, -8.42708e-08, -1.72394e-08 at seeds 1, 3, 8,
while its cross terms with the lost threshold are within 0.2 to 8 percent
of the reference's at seeds 3 and 8, and one is 43 percent off at seed 1
(3.64e-7 against 6.40e-7; `dev/cumse-f2hess.R`, `f2hess.txt`).

Change. `joint_cov_marginal()` (`R/predict.R`, both routes): for each
lost direction `U` confirmed quadratic and positive by se_obj_curv(),
`W = H U` is measured by central differences of the gradient at the
steps the curvature took, the fit's outer Hessian takes `W` on the span
of `U`, and `Vf` is its inverse (without the Hessian or `W`,
`U B^-1 U'` is added). A first version put only the measured curvature
into the Hessian and kept its cross terms: fitted() was then within
9.138e-04 over the 8 seeds, but one OpenBLAS 0.3.26 draw (seed 1,
k = 15) read 1.414e-02 off; that draw's optimizer stopped at a threshold
of -879.3 against the reference's -9.2e-5, along the nearly flat ridge,
and the reference at the package's own estimates has an indefinite joint
precision there (`dev/cumse-f2path.R 1 15`, `f2path-ob26-k15.txt`). The
test therefore takes the reference at the package's estimates and skips
a draw where that reference is not finite. A flat
direction (an sd at 0, a correlation at its bound, the 4915 sd) is not
confirmed and stays held. fit_fd_se() differences every drawn
parameter for the estimability test on the factor route and corrects
the product along each lost direction by one difference along it
(`fd_null_exact()`, `R/brms-shapes.R`). se_pred_warn() names the lost
parameters when given the fit (fitted(), frm_linpred(), hypothesis(),
VarCorr()).

fitted() Est.Error against the reference's marginal SE, 900 entries per
seed (`dev/cumse-f2check.R <arm> 1:8`, `f2check-{base,lane}.txt`):

| seed | base max | base med | lane NaN | lane max | lane med | > 1e-3 |
|---|---|---|---|---|---|---|
| 1 | 1.048e+04 | 1.372e+03 | 0 | 3.858e-04 | 3.296e-05 | 0 |
| 2 | 1.565e+03 | 5.590e+01 | 0 | 4.760e-05 | 6.617e-06 | 0 |
| 3 | 2.134e+04 | 2.297e+03 | 0 | 3.126e-04 | 3.352e-05 | 0 |
| 4 | 1.392e+02 | 1.408e+00 | 0 | 1.804e-04 | 3.821e-05 | 0 |
| 5 | 1.846e-01 | 4.118e-02 | 0 | 2.663e-04 | 7.315e-05 | 0 |
| 6 | 1.149e+04 | 7.552e+02 | 0 | 2.002e-04 | 1.002e-05 | 0 |
| 7 | 2.111e+04 | 2.580e+03 | 0 | 4.714e-04 | 3.784e-05 | 0 |
| 8 | 1.098e+04 | 6.556e+02 | 0 | 1.094e-04 | 1.618e-05 | 0 |

With the reference taken at the package's estimates, as the test takes
it (`dev/cumse-f1draws.R lane 1 0:19 at`): reference BLAS, 18 of 20
draws lose tau_raw_1 and fitted() is within 2.097e-05 to 7.562e-04 on
each, the other two (k = 2, 7) lose nothing (the HIGH item below);
OpenBLAS 0.3.26, 14 draws lose it, within 4.0e-05 to 8.89e-04 on 13,
and k = 15's reference is not finite; 6 lose nothing
(`f1draws-{lane,ob26}-at.txt`).

The round-0 lane gave NaN in 900 of 900 at seeds 1 to 3 (review). No
fitted() warning on any seed: no row is flagged.
`cumse-review-cum7.R lane 7 1:3` (`fx1-cum7-lane.txt`): fitted SE NaN
0 of 900; |Est - ref| 1.772e-06, 1.248e-06, 4.503e-07.
conditional_effects() of seed 1 (`fx1-cum7d-lane.txt`): 59 of 300
se__ NaN with the warning naming tau_raw_1, the rest 0 to 4.61; it
moves x1 with x2..x7 held at their means, off the data (the review's
"checks with no defect").

Found in the ulp draws, pre-existing, filed HIGH: seed 1 with the
covariate moved by `k * 2e-15`, draws k = 2 and 7 lose nothing and read
the Hessian's noise as the threshold's curvature
(`dev/cumse-f1draws.R <arm> 1`, `f1draws-*.txt`): summary() 0.8497 and
0.9563 relative off the reference, fitted() 0.1354 and 0.1393, on base
and lane alike. The other 18 draws lose tau_raw_1: coefficients NaN 7
of 7, fitted() NaN 0 of 900, max rel 1.032e-04 to 8.033e-04. The new
test asks only the draws that lose it. Filed MEDIUM beside it: the
check loses a direction the objective confirms, so the coefficients
stay NaN where the reference's marginal SEs are finite.

Question for the user (recommendation first): confirm a lost direction
by the objective in se_tier3() (the MEDIUM item) and re-measure a kept
one within the Hessian's noise (the HIGH item). Both are verdicts of the
check, outside the readers this lane owns; with them the coefficients of
these fits would get the reference's finite marginal SEs (0.97 of the
ML fit's) instead of NaN, and draws k = 2 and 7 would stop being wrong.

### F3 (MEDIUM): rank-deficient drawn block

Change. `jcs_psd_factor()` takes the eigen route where chol()
succeeded but `kappa(R)^2 >= 1e12`; `jcs_fd_root()` solves in the scale
of the drawn parameters' own sds. With the eigen route alone, 5 of the
test's rank-2 draws still read Vrest[b, b] 2.0e-6 to 4.19e-4 off 0.25
(first lane run of this round, before the scaled solve). `tol = 0`
stays: the factor now has full column rank in fact, not only by
construction. The unit test checks `Vrest[4, 4] / 0.25 - 1` on the 1e9
case and on every rank-2 draw the review's script takes (seed 11,
log-scale sd 8). The review's own script was not rerun: launching it
for its three settings at once was denied by the permission system,
and per the rules it was not split or worked around.

### F4, F5, F6

F4 and F5 are filed LOW in the lane's backlog section. F6: the emmeans
test runs 20 ulp draws of the response, each on both routes.

### Tests, fix round 1 (`dev/cumse-out/fx1-*-test-*.txt`)

| file | base pass/fail/err/skip/warn | lane |
|---|---|---|
| test-se-reparam-reml.R | 300/208/1/0/33 | 601/0/0/0/0 |
| test-se-check.R | 133/2/0/0/1 (section 8) | 135/0/0/0/0 |

Base fails every new or changed test of the first file: the lift test
(47), the NaN/held test (61), the 4915 test (60), the emmeans draws (40)
and the jcs_fd_root() test (an error at its 1e9 case); its 33 warnings
are base's "NaNs produced" escaping in the lift test. The 4915, 4953
and summary() numbers of sections 3 to 5 are unchanged on this round's
build (`fx1-ref-lane-s2.txt`, `fx1-vcovfull-lane.txt`,
`fx1-corfixed-lane.txt`).

OpenBLAS with LAPACK on this round's build (`bash dev/cumse-openblas.sh`
after `dev/ciharden-openblas.sh <0.3.26|0.3.32> lapack`; logs
`dev/cumse-out/openblas/`; every `lib:` line names the lane's core):

| file | 0.3.26 | 0.3.32 |
|---|---|---|
| test-se-reparam-reml.R | pass=570 fail=0 err=0 | pass=570 fail=0 err=0 |
| test-se-check.R | pass=135 fail=0 err=0 | pass=135 fail=0 err=0 |
| test-ordinal-fitted.R | pass=129 fail=0 err=0 | pass=129 fail=0 err=0 |
| test-predict-lp-basis.R | pass=30 fail=0 err=0 | pass=30 fail=0 err=0 |

skip=0 and warn=0 in all eight. test-se-reparam-reml.R counts fewer
passes than under the reference BLAS (601) because more of its ulp
draws keep the threshold there (6 of 20 at seed 1, against 2) and are
not asked. The first OpenBLAS run of this round failed one assertion on
both versions: the k = 15 draw of section F2, before the test took its
reference at the package's estimates. Item 4915's reference under
OpenBLAS is unchanged (2.249e-05 new rows, 2.654e-05 in-sample).

Every suite, one file per process, two at a time
(`bash dev/release/run-par.sh cumse-suite-fx1 dev/cumse-all.jobs 2`,
`NOT_CRAN=true`, `FRMTMB_RELLIB` = the lane library; 553 of 553 `lib:`
lines name the lane's core; log `dev/release/cumse-suite-fx1.log`):
CUMSE-SUITE-FX1 ran 553 of 553.

| package | files | pass | fail | err | skip | warn |
|---|---|---|---|---|---|---|
| frmtmb | 353 | 27142 | 0 | 0 | 243 | 0 |
| frmtmb.coupling | 11 | 551 | 0 | 0 | 5 | 0 |
| frmtmb.eam | 33 | 1855 | 0 | 0 | 5 | 0 |
| frmtmb.latent | 13 | 700 | 0 | 0 | 2 | 0 |
| frmtmb.learn | 16 | 474 | 0 | 0 | 13 | 0 |
| frmtmb.ode | 11 | 549 | 0 | 0 | 1 | 0 |
| frmtmb.sample | 92 | 4286 | 0 | 0 | 18 | 0 |
| frmtmb.spatial | 8 | 551 | 0 | 0 | 6 | 0 |
| frmtmb.survival | 16 | 575 | 0 | 0 | 0 | 0 |

Core in one session, three ways (`bash dev/release/run-sessions.sh
cumse-suite-fx1sess 2 frmtmb`, log `dev/release/cumse-suite-fx1sess.log`):

    SESSION frmtmb forward files=340/353 pass=27142 fail=0 err=0 skip=243 warn=0
    SESSION frmtmb reverse files=340/353 pass=27310 fail=0 err=0 skip=243 warn=0
    SESSION frmtmb preload files=340/353 pass=27416 fail=0 err=0 skip=245 warn=0

No untagged LEAK line. The extensions' sessions were not rerun: their
one-file runs above pass, and in the round-0 sessions every one passed
in all three orders on the same core paths.

The base run of test-se-reparam-reml.R in the table above was repeated
on the file's final version (reference at the package's estimates,
skip of a non-finite reference): the same 300/208/1/0/33 and the same
failures per test (`fx1-base-test-se-reparam-reml.txt`).

R CMD check --as-cran of core on this round's build
(`powershell -File dev/cumse-check.ps1`, as in section 12): tests ran
50 minutes.

    * checking HTML version of manual ... [33s] NOTE
    Skipping checking math rendering: package 'V8' unavailable
    Status: 1 NOTE

The one NOTE is the expected V8 note. `dev/cumse-check/` and
`dev/ciharden-out/` were deleted afterwards.

### Files touched in fix round 1

`R/predict.R` (joint_cov_repair() passes `J`'s coefficient rows and calls
joint_cov_marginal(); joint_cov_repair_meta() lifts; new
joint_cov_lift(), jc_coef_lost(), joint_cov_marginal(); se_pred_warn()
calls take the fit), `R/joint-sparse.R` (jcs_joint_cov() lift and
marginal, jcs_psd_factor() condition test, jcs_fd_root() scaled solve),
`R/brms-shapes.R` (fit_fd_se() differences every drawn parameter on the
factor route, fd_null_exact(), the warning takes the fit),
`R/confint.R` (hyp_par_cov() NaN for moved coefficients,
hyp_delta_var() keeps a NaN, the warning takes the fit),
`R/methods-fit.R` (vcov_estimated() and par_se_beta_joint() NaN for
moved coefficients, VarCorr()'s warning takes the fit), `R/se-check.R`
(se_lost_message() REML clause, se_pred_warn() names the lost
parameters). `tests/testthat/test-se-reparam-reml.R` (cum7_data(),
cum7_reference(), the lift test; the jcs_fd_root() test checks
Vrest[b, b] and adds rank-2 draws; the emmeans test runs 20 ulp draws),
`NEWS.md`, `dev/test-backlog.md` (four items filed). Scripts:
`dev/cumse-f1draws.R`, `dev/cumse-f2check.R`, `dev/cumse-f2curv.R`,
`dev/cumse-f2hess.R`, `dev/cumse-f2null.R`, `dev/cumse-f2path.R`,
`dev/cumse-f2ref.R`.

## Fix round 2 (user decision of 2026-11-24, option (a))

Scope widened to the standard-error check's verdict. Logs
`dev/cumse-out/r2*`, `dev/release/cumse-suite-r2b*`. The short check
of fix round 1 (`dev/reviews/2026-11-24-cumse-short.md`) is SHIP; its
S1 is goal 1 below, S2 is filed, S3 is answered below.

### The rule

One rule for both goals, in `se_axis_remeasure()` (`R/se-check.R`),
called by `cov_from_hessian()` before its tiers (the old body is now
`cov_from_hessian0()`):

- A row of a finite-difference Hessian is unresolved when its diagonal
  is at most `se_axis_mult` (100) times the row's own noise, the largest
  entry of `E` in it (the asymmetry the run measured), and that noise is
  at most `se_axis_rel` (1e-6) of the Hessian's largest diagonal (the
  rest of the Hessian is precise). An exact AD Hessian is never asked.
- Such a row is asked of the objective: `se_obj_curv()` along the axis.
  Where the second differences are quadratic and positive, the row
  becomes `H e_i` from central differences of the gradient at the step
  that took, and `E` there the difference from the half step.
- The measurement stands only where it is the curvature and not a
  secant: the gradient's difference agrees with the objective's, and
  with the half step's, within `se_axis_agree` (1 percent). A diagonal
  within `se_axis_keep` (10 percent) of the measurement, or resolved
  beyond its noise and agreeing with it, is kept.
- Where the objective is flat along the row or not quadratic (an sd at
  0, a correlation at its bound, the 4915 sd), nothing changes and the
  verdicts after decide as before.
- `se_tier3()`'s empty-row floor (`se_empty_row`) does not apply to a
  measured row (its noise is the measurement's): beside a log sd at 0
  (seed 5) the measured threshold row, largest entry 3e-7, was emptied
  by it. This is the one line changed inside se_tier3().
- Where the rule changed the Hessian, cov_from_hessian() never returns
  tier 1 (whose callers keep sdreport()'s inverse of the old Hessian).

Functions touched in `R/se-check.R`: `cov_from_hessian()` (now a
wrapper), `cov_from_hessian0()` (the old body, unchanged),
`se_axis_remeasure()` and four constants (new), `se_tier3()` (the
empty-row floor), and, from round 1, `se_lost_message()` and
`se_pred_warn()`. Outside it: `par_est_se()` (`R/methods-fit.R`) now
also muffles sdreport()'s "NaNs produced" where the covariance was
measured again (`cov_fixed_prop` set), whose `diag.cov.random` is not
the one read (par_se_beta_joint()); it escaped 22 times in the new test
before.

Noise against curvature on the review's design
(`dev/cumse-r2noise.R lane cum7 1 <k>`, `r2f-noise-cum7.txt`), the
first threshold:

| draw k | H_ii | row noise | ratio | objective curvature (step) |
|---|---|---|---|---|
| 0 | -3.7549e-07 | 4.256e-07 | 0.8823 | 1.3069e-09 (4096) |
| 2 | 5.9607e-08 | 3.177e-07 | 0.1876 | 1.3069e-09 (4096) |
| 7 | 9.7675e-07 | 1.815e-07 | 5.382 | 1.3069e-09 (4096) |

The other rows read 9.0e6 to 3.9e7 times their noise and are not
asked. The reference's eigenvalue is 1.310e-9. On the cases that lose
correctly (`r2f-noise-other.txt`): the gaussian sd at 0 (theta 0.0858
times its noise) and the correlation at its bound (theta_3 5.7e-7 times)
are asked and read NA (not quadratic); the 4915 sd's row is NaN and not
asked.

### Goal 1: the F1 design loses nothing (S1)

`cumse-review-cum7b.R lane 1:8` (`r2f-cum7b-lane.txt`): summary()
coefficient SEs over the RTMB reference's marginal SE.

| seed | lost (lane) | pkg / marginal | ref x1 |
|---|---|---|---|
| 1 | none | 1..1 | 134939.7 |
| 2 | none | 1..1 | 120178.1 |
| 3 | none | 0.999..0.999 | 119579.4 |
| 4 | none | 0.999..0.999 | 112872.6 |
| 5 | theta_1 boundary | 1..1 | 112904.6 |
| 6 | none | 1..1 | 123402.5 |
| 7 | none | 0.999..0.999 | 129742.2 |
| 8 | none | 1..1 | 109813.2 |

(Seed 1, x1: 135118.3 against 134939.7.) Base and fix round 1: NaN
(table of fix round 1). Seed 5's sd is at 0 and stays lost, correctly.

### Goal 2: no silent wrong value on the 20 ulp draws, three BLAS

`dev/cumse-f1draws.R lane 1 0:19 at` under the reference BLAS and
OpenBLAS 0.3.26 and 0.3.32 (`r2f-f1draws-{ref,ob26,ob32}.txt`, summed
by `dev/cumse-r2sum.R`), against the reference at the package's own
estimates:

| BLAS | nothing lost | coef NaN | fitted NaN | coef max rel | fitted max rel |
|---|---|---|---|---|---|
| reference | 20 of 20 | 0 | 0 | 0.002869 | 0.0007574 |
| OpenBLAS 0.3.26 | 20 of 20 | 0 | 0 | 0.003211 | 0.000889 |
| OpenBLAS 0.3.32 | 20 of 20 | 0 | 0 | 0.003211 | 0.000889 |

On OpenBLAS draw k = 15 the reference is not finite at the package's
estimates: the optimizer stopped with the threshold at -879.3, where
the reference's optimum is -9.2e-5 (0.03 of the threshold's SE of
27662 away along the ridge), and the reference's joint precision is
indefinite there. Against the reference at its own optimum that draw's
coefficients are within 7.777e-04 and its fitted() within 1.414e-02
(`r2-f1draws-ob26-k15-opt.txt`): the 1.4 percent is the place the fit
stopped, not the rule. Before (fix round 1 build, same draws): 2 of 20
draws (6 of 20 under OpenBLAS 0.3.26) kept the threshold with
coefficient SEs 0.85 to 0.96 relative off and fitted() 0.14, in silence.

### Constraints

Which fits the rule reaches: an R profile (`dev/cumse-r2hook.R`, as
R_PROFILE_USER) prints a line per Hessian the rule changed. Over every
suite, one file per process (`dev/release/cumse-suite-r2b.log`), it
changed a Hessian in one file only: test-se-reparam-reml.R, 20 times,
all on this design (diagonal after 1.307e-09). Every other fit of the
nine suites goes through cov_from_hessian0() with the Hessian it had, so
its covariance is unchanged by construction. A first version of the rule
(without the agreement checks and the share of the largest diagonal)
changed Hessians in 8 more files and failed 5 assertions of
test-autoscale.R (a diagonal of 43.45 read 36.93 at a step of 1, a
secant), with 3 escaped warnings (`dev/release/cumse-suite-r2.log`); the
three checks were added for that.

Cases that now lose correctly keep their verdict: the short check's
flat cases rerun on this build (`r2f-flat-*.txt`: gaussian sd at 0 with
x and with x..x^5, cumulative sd at 0, cumulative x..x^5 seed 3 and
4915 "nonfinite", the correlation at its bound) and its aliased design
(`r2f-alias.txt`) print the same `seed` and `RESULT` lines as the short
check's logs, digit for digit.

Equivalence survey: every pair of the record measured on the lane
build (`bash dev/cumse-equiv.sh`, one pair at a time, with the counter;
`dev/cumse-equiv-out/`, compared by `dev/cumse-equiv-cmp.R`):

    pairs in the record 172, measured 172
    verdict same 169, level same 171, L4 ok same 172
    pairs where the axis rule fired: 0 ()

The rule changed no Hessian in any pair, so no pair's standard errors
moved; the 16 pairs with an L4 level (the standard errors against the
posterior) print the record's z values digit for digit. The three
verdicts that differ (p002, p069, p072) are each the record's own
`verdict_measured` ("defect"), which the record adjudicates to its
`verdict` ("divergence by decision", "equivalent", "divergence by
decision"); p069's level reads L1+L4 where the record's reads L4,
with l1_ok TRUE in both and the same L4 z values. Not a change of the
standard errors.

Cost of the check (`bash dev/cumse-r2trace.sh`, `r2trace/*.txt`):
seconds in cov_from_hessian() per SE test file, base and lane, one
process per file.

| file | calls | base s | lane s | lane axis changes |
|---|---|---|---|---|
| test-se-check.R | 38 | 0.31 | 0.48 | 0 |
| test-se-conv.R | 18 | 0.12 | 0.18 | 0 |
| test-se-exact-hessian.R | 11 | 0.00 | 0.03 | 0 |
| test-se-flags.R | 33 | 0.32 | 0.62 | 0 |
| test-se-limit.R | 95 | 1.01 | 1.12 | 0 |
| test-se-lost-re-predict.R | 3 | 0.03 | 0.08 | 0 |
| test-se-reparam-inv.R | 10 | 0.04 | 0.04 | 0 |
| test-se-reparam-reml.R | 195 / 215 | 0.84 | 5.04 | 20 |
| test-se-reparam.R | 23 | 0.38 | 0.46 | 0 |
| test-se-tier.R | 59 | 0.64 | 0.65 | 0 |

The extra time where nothing changes is the objective asked along a
flagged row that then reads flat (an sd at 0); in the REML file the 20
measured rows (two thresholds' steps of 4096 and the gradient pairs)
and the base arm's 20 fewer calls (its failing tests stop early).

### S3: fixef() and its warning

fixef() reads `suppressWarnings(vcov(object))` (`R/methods-fit.R`,
fixef.frmtmb_fit()): it never warns about a NaN of its own, by design,
pre-existing; the fit's own warning, summary(), vcov() and hypothesis()
say it. In the short check's run hypothesis() had warned first. Not
changed.

### Tests, fix round 2

New: "an unresolved REML threshold is measured by the objective"
(`test-se-reparam-reml.R`), 20 ulp draws: every coefficient finite and
within 1e-2, fitted() within 5e-3 of the reference at the package's
estimates. The round-1 lift test now runs with se_axis_remeasure()
mocked out (`local_mocked_bindings()`), which is the lost case it
covers, and asks only the draws that lose the threshold.

| file | base pass/fail/err/skip/warn | lane |
|---|---|---|
| test-se-reparam-reml.R | 304/213/2/0/33 | 683/0/0/0/0 |

On base the new test fails 52 times, and its 33 warnings are "NaNs
produced"; the lift test errors (the function it mocks does not exist
there).

### Suites, sessions, OpenBLAS (final build)

Every suite, one file per process, with the counter
(`bash dev/release/run-par.sh cumse-suite-r2b dev/cumse-all.jobs 2`,
`R_PROFILE_USER=dev/cumse-r2hook.R`; log
`dev/release/cumse-suite-r2b.log`; 553 of 553 `lib:` lines name the
lane's core): CUMSE-SUITE-R2B ran 553 of 553.

| package | files | pass | fail | err | skip | warn |
|---|---|---|---|---|---|---|
| frmtmb | 353 | 27224 | 0 | 0 | 243 | 0 |
| frmtmb.coupling | 11 | 551 | 0 | 0 | 5 | 0 |
| frmtmb.eam | 33 | 1855 | 0 | 0 | 5 | 0 |
| frmtmb.latent | 13 | 700 | 0 | 0 | 2 | 0 |
| frmtmb.learn | 16 | 474 | 0 | 0 | 13 | 0 |
| frmtmb.ode | 11 | 549 | 0 | 0 | 1 | 0 |
| frmtmb.sample | 92 | 4286 | 0 | 0 | 18 | 0 |
| frmtmb.spatial | 8 | 551 | 0 | 0 | 6 | 0 |
| frmtmb.survival | 16 | 575 | 0 | 0 | 0 | 0 |

Every suite in one session, three ways
(`bash dev/release/run-sessions.sh cumse-suite-r2sess 2`, log
`dev/release/cumse-suite-r2sess.log`): CUMSE-SUITE-R2SESS ran 27 of
27, fail 0, err 0, warn 0 in every session, no untagged LEAK line.
Core: forward 27224, reverse 27392, preload 27498 passes (340 of 353
files, as before); frmtmb.sample 87 of 92 files in each order.

OpenBLAS with LAPACK (`bash dev/cumse-openblas.sh` after
`dev/ciharden-openblas.sh <0.3.26|0.3.32> lapack`; logs
`dev/cumse-out/openblas/`; 24 of 24 `lib:` lines name the lane's core),
the ten SE test files and two prediction files, identical on both
versions:

| file | pass | fail | err | skip | warn |
|---|---|---|---|---|---|
| test-se-check.R | 135 | 0 | 0 | 0 | 0 |
| test-se-conv.R | 55 | 0 | 0 | 0 | 0 |
| test-se-exact-hessian.R | 35 | 0 | 0 | 0 | 0 |
| test-se-flags.R | 68 | 0 | 0 | 0 | 0 |
| test-se-limit.R | 380 | 0 | 0 | 0 | 0 |
| test-se-lost-re-predict.R | 20 | 0 | 0 | 0 | 0 |
| test-se-reparam-inv.R | 13 | 0 | 0 | 0 | 0 |
| test-se-reparam-reml.R | 648 | 0 | 0 | 0 | 0 |
| test-se-reparam.R | 79 | 0 | 0 | 0 | 0 |
| test-se-tier.R | 114 | 0 | 0 | 0 | 0 |
| test-ordinal-fitted.R | 129 | 0 | 0 | 0 | 0 |
| test-predict-lp-basis.R | 30 | 0 | 0 | 0 | 0 |

test-se-reparam-reml.R passes fewer assertions under OpenBLAS (648
against 683) because of the OpenBLAS draw k = 15 that the new test skips
(no finite reference) and because the mocked lift test asks fewer
draws there.

### R CMD check --as-cran: blocked on 2026-11-29 (run later, below)

The check of this build was in flight when the machine was shut down on
the user's request (2026-11-24); that run is void and its tree
(`dev/cumse-check/`) is deleted. On resuming (2026-11-29) frmtmb no
longer loads from the lane library: "there is no package called
'generics'". The user library
`C:/Users/adf44/AppData/Local/R/win-library/4.6` has 218 of its 410
package directories empty (generics, Matrix, RTMB, TMB and testthat
among them), every one modified on 2026-11-29 between 05:50:14 and
05:50:23, and unchanged an hour later, so no restore is running. No
process of this lane ran then (the machine had been stopped, and none
of this lane's processes was found on resuming). The lane library holds
frmtmb only and rellib-r23 the frmtmb packages and drmTMB, so nothing
can run until the user library is restored. It is read-only to the
lane, and the lane did not touch it. `dev/ciharden-out/` is deleted too
(rebuilt by `dev/ciharden-openblas.sh` when needed).

Every result above was measured before the shutdown, on the final
build (installed 2026-11-24 07:32 from `R/se-check.R` as it is now). The
check is the one job left.

### Files touched in fix round 2

`R/se-check.R` (cov_from_hessian() as a wrapper of cov_from_hessian0();
se_axis_remeasure() and the constants se_axis_mult, se_axis_rel,
se_axis_agree, se_axis_keep; se_tier3()'s empty-row floor),
`R/methods-fit.R` (par_est_se()'s muffle),
`tests/testthat/test-se-reparam-reml.R`
(cum7_check(), the mocked lift test, the new test),
`NEWS.md` (the
check's bullet; the lift bullet's example moved), `dev/test-backlog.md`
(the HIGH and the MEDIUM of fix round 1 closed; S2 filed LOW). Scripts:
`dev/cumse-r2noise.R`, `dev/cumse-r2trace.R`, `dev/cumse-r2trace.sh`,
`dev/cumse-r2hook.R`, `dev/cumse-r2final.sh`, `dev/cumse-r2sum.R`,
`dev/cumse-equiv.sh`, `dev/cumse-equiv-cmp.R`, `dev/cumse-r2hit.jobs`;
`dev/cumse-f1draws.R` (the "at-noaxis" mode), `dev/cumse-openblas.sh`
(the SE test files).

### R CMD check --as-cran on the restored library (2026-11-29)

`powershell -File dev/cumse-check.ps1`, after the user library was
restored (218 packages reinstalled as CRAN binaries):

    Running 'testthat.R' [51m] ERROR
    -- Failure ('test-curve-gratia.R:64:3'): the max-deviation simulation is
       gratia's, on gratia's own inputs --
    Expected `abs(mine$crit - theirs)` < `3 * mine$mcse`.
    Actual comparison: 0.23 >= 0.01
    [ FAIL 1 | WARN 0 | SKIP 279 | PASS 26960 ]
    * checking HTML version of manual ... [32s] NOTE
    Skipping checking math rendering: package 'V8' unavailable
    Status: 1 ERROR, 1 NOTE

The ERROR is the restored library's, not this lane's: the file fails the
same way on base rellib-r23 now (`dev/release/run-tests.R`,
`dev/cumse-out/gratia-{base,lane}.txt`: both pass=12 fail=1, "0.23 >=
0.01"), and it passed on the lane on 2026-11-24 before the shutdown
(`dev/release/cumse-suite-r2b.log`, fail 0 in core). The test compares
frmtmb's simulation with gratia's confint(type = "simultaneous") on
gratia's own inputs; neither reads the standard-error check. gratia now
reads 0.12.1 in the user library. The NOTE is the expected V8 note.

The re-review of fix round 2 (`dev/reviews/2026-11-29-cumse-rereview.md`)
is SHIP. Its R1 to R6 are filed in the lane's backlog section, R1 to R3
as loud (NaN with a warning, where 0.84.0 held finite SEs 0.05 to 0.45
of the marginal) with the gate change each needs. R4 is noted in the
comment of se_axis_remeasure(), a comment-only edit of `R/se-check.R`
made after this check's tarball was built (the build, the installed
library and the check carry the code without that comment).
`dev/cumse-check/` is deleted.
