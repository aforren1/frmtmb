### From the consolidation

Runs on the merged build (rellib-r30), scripts `dev/rel089-ms*.R`,
outputs in `dev/rel089-log/ms/` (not tracked); the record is
`dev/round-20261209.md`.

- HIGH. **The flat test's "undetermined" fires on identified but
  ill-conditioned fits, and folds edge verdicts into it.** Wired into
  frm() on the merged build, `cert_flat_check()` read ratios of 1e-11
  to 1e-17 at unit diagonal on fits whose standard errors the SE check
  resolves and the tests pin as right (a covariate far from zero, ratio
  2.29e-12; raw polynomials; shifted columns), and folded edge verdicts
  on the same direction into "undetermined" (a gp() field at its
  basis's white limit, Frechet nu at 1, separation, `1 | id`). The
  whole-suite scan: 11 core files, 87 failed expectations, every
  extension clean.
  CLOSED in round R1 (consolidation, flat fix): the parameters another
  verdict names are held out of the test (one direction, one verdict);
  a natural flat reading is cleared only by a re-read at or above
  cert_flat_tol (the SE check's tier-4 spectrum, the design re-read, or
  the tier-3/4 spectrum). The 11 files pass; test-se-reparam.R's identified
  body fit keeps a false "undetermined" under its allowance (see the
  MEDIUM below). Record: `dev/rel089-log.md`, "Flat fix".
- MEDIUM. **An "undetermined" flat verdict left the named parameters'
  standard errors finite.** `?frmtmb-certificate` says they are not
  finite. On the merged build before the fix, d-alias-ri-reml (sd_g,
  sd_g2) and d-nl-ridge-weakprior (c0, a, k) kept finite SEs.
  CLOSED in round R1 (consolidation, flat fix): the named SEs are NaN
  (sdr_flat_lost()), and the other parameters take the inverse without
  the flat directions (flat_kept_cov()): d-nl-ridge-weakprior draw 0
  theta_1 0.3048 (15.77 before), d-alias-ri-reml sigma 0.04311.
- LOW. **A non-zero code beside a held separation reads
  "undetermined" alone.** d-sep-linear-prior's data with
  `normal(0, 1e7)` on z: every one of 20 draws stops at "singular
  convergence (7)" with z at 776.01 and the largest gradient 1.26e-8.
  se_boundary_stop() takes the stop as one whose lost directions a
  boundary explains, so the code verdict does not run and no
  `frmtmb_cert_short` fires. Lane cert's review expected "short" there;
  the reading here is that the objective is at its maximum to rounding
  along a direction of curvature 1e-14, which "undetermined" says.
- LOW, for R2. **`cert_prior_concave()` takes a "vec" prior (one
  density per threshold) as not log-concave.** Conservative: the fit's
  tier is T2 where it may be T1. A density of kind "flat" is now
  log-concave (test-cert.R).
- LOW. **`hmm_starts_scale()` reads the original fit's `confint()`
  inside `suppressWarnings()`.** Where the original's SE check waits
  for the first SE use (more than 10 outer parameters), that call may
  be the one that runs it, and its warning is then lost. Not measured
  (lane hmmst's question).
- LOW, record. **A coefficient at the end of its range where the
  maximum likelihood estimate does not exist is level "SE".** The class
  table maps that warning to `frmtmb_cert_se`; the design's section 4
  lists "a coefficient at the end of its range" under edge (lane cert's
  review).

### From the flat fix of the consolidation

Record: `dev/rel089-log.md`, sections "Flat fix" to "V1 to V3"; review
`dev/reviews/2026-12-10-flatfix.md`.

- MEDIUM. **A short gp() fit reads, at its point, as a field at its
  basis's white limit.** d-gp-hbypois and d-gp-hsgp-sigz (40 silent
  draws, short of a maximum 1.6 and 35.5 higher elsewhere) give the
  gp_basis edge and the boundary (gpwhite) on exactly the sdgp and lscale
  that the flat test reads at 1.35e-8 and 1.08e-9; test-gp-white-limit.R
  pins the same reading as a correct edge. Nothing at the point separates
  them; a search from other starts would. R2, its first lane (the
  user's decision of 2026-12-11, shipping 0.89.0 with these 40 draws
  silent).
- MEDIUM. **Where a nonlinear body's design reading is too asymmetric to
  trust, the flat test cannot tell ill-conditioning from a ridge.**
  test-se-reparam.R's identified body beside a degree-6 raw polynomial
  (seed 2, A = 0.05) reads 6.1e-14 in its coefficients' coordinates, and
  its design re-read is refused (asymmetry 6.6e-3); it is called
  undetermined, and its correct SEs (within 0.6 percent of lm()'s with A
  and k held) become NaN. The test's allowance takes the warning, by
  main's decision. The same refusal on d-nl-ridge-weakprior's ridge is
  right. A probe along the asymmetric reading's weakest eigenvectors
  confirmed the body and also cleared the ridge (review V1: directions 1
  to 9 degrees off the flat subspace). R2.
  This is a known exception to the user's rule that a check must not warn
  on a correct fit. Main decided it; it is to be reported to the user.
- MEDIUM, R2. **A ridge fit stops 267 below its maximum and no check
  says "short".** test-fit-restart.R's `off` fit ("a fit beyond a band is
  restarted past its other end on any ridge") stops where only
  a / sinh(b) is determined (b -16.2; the objective moves by 3.3e-5 to
  5.4e-4 for b moved by 0.5 to 2 with a / sinh(b) held). The flat
  verdict (natural 6.18e-8) is its only signal, and it is right; the
  stop is also 267 below the maximum, which nothing reports. On 0.87.1
  the stop raised no condition. Outside the flat fix's scope.
- LOW. **A poisson fit whose coefficients run off together along a ray
  level to 1e-6 reads undetermined.** test-se-limit.R's `y ~ x`, two
  counts 1e-3 apart at x = 15: a finite maximum, 1.22e-8 in the design's
  coordinates, (Intercept) and x NaN; at 1e-4 and 1e-5 apart the SE check
  loses the same two as "flat" and the level is "SE". Defensible; the two
  verdicts should agree.
- LOW. **nl_limit carries no parameters, so the flat test names its
  direction again.** test-fit-restart.R's binomial Michaelis-Menten fit
  (Vm 3.1e7, K 1.1e8, code 1): one condition with nl_limit (pars empty)
  and the flat verdict on Vm and K (1.22e-9). nl_limit should name its
  parameters so the flat test holds them (review F8).
- LOW. **The verdict on an exact alias depends on the start.**
  d-alias-ri-reml from log sd_g2 starts of -4, -8, -12 reaches the same
  objective (281.72031059) and ends "certified" (sd_g2 0.018, ratio
  3.06e-4, theta_2 SE 5583), "edge" and "edge" (sd_g2 3e-4 and 6e-6)
  (review question 1, `review/out/probe1.log`). A limit of the 1e-6
  reading near a boundary (R2).
- LOW. **The flat text opens "At the optimum" on a stop the certificate
  calls short** (test-fit-restart.R's pole carried by one row). Say "At
  the reported point".
- LOW. **The natural reading misses the same nonlinear ridge on other
  data.** d-nl-ridge-weakprior's construction at data seeds 78 and 79,
  stopped at k = 20 to 80 (review probe7 (b)): 31 fits "certified",
  natural ratios 2.1e-6 to 8.9e-5, the same as the function before the
  fix. The corpus case is one point of a family the 1e-6 reading covers
  only in part. R2.
- LOW. **Two Newton thresholds for one quantity.** quad_settle()
  settles a failure-code stop at a Newton gain up to 1e-5, with no
  allowance for flat directions; the fit-end check calls a point a
  maximum up to 2e-5 plus that allowance. For a gain between the two,
  the unsettled warning says "not the maximum" while the certificate
  says certified. Use one threshold (flat-fix review 4, P4). R2.
- MEDIUM. **On OpenBLAS, vcov()'s ordinal-threshold block sets NaN on
  rows no verdict names.** It marks a row lost when it leans slightly on
  a flat verdict's directions; on OpenBLAS the flat eigenvectors carry
  small components of other parameters (the mixture's mu2_Intercept[1]
  and mu2_x, whose outer variances with the flat directions removed,
  0.8137 and 1.155, match the SE check's). Affects every flat verdict
  (flat-fix review 4, Q2). R2.
- LOW. **On fits with random effects, the natural reading misses exact
  variance aliases.** An exact alias of two group sds: 75 of 80 fits read
  outside the flat band (flat-fix review 4, Q3). R2.
- HIGH, silent wrong value. **A lost ordinal threshold showed a standard
  error of 0 and an interval of zero width.** On the reference BLAS, a
  three-component ordinal mixture's mu3_Intercept[1], which the SE check
  lost ("flat"), read 0 in vcov(), and fixef() and summary() gave the
  interval [-735.74, -735.74]. The same on 0.88.0 (flat-fix review 4, Q1).
  CLOSED in round R1 (flat-fix review 4): in `brms_fixef_extra_vcov()`, a
  row with a nonzero design row and a variance not above 0 is NaN, as
  `sdr_nan_nonpos()` treats `cov.fixed`; no other number moved. NEWS says
  so.

### From the release review

Review `dev/reviews/2026-12-12-rel089.md`, items L10 and L11; the final
runs are in `dev/rel089-log.md`, "Final runs".

- HIGH, R2. **The run-off cutpoints of ordbeta() and of thres() with an
  empty category keep finite standard errors under the "se" verdict.**
  The release review's F1 fix made both fit-end warnings records of
  level SE (reasons ordbeta_no_max and thres_unplaced), but the
  cutpoints they name keep finite numbers in vcov(), fixef(), summary()
  and confint(): 8870 for a thres() Intercept[3]. Every other verdict
  that says a standard error does not exist shows NaN (separation, a
  boundary, the flat test, a degenerate mixture component). Set the
  named cutpoints' SEs to NaN with their reason, as `sdr_sep_lost()` does
  for separation; the level can then be edge (`dev/rel089-log.md`,
  "Release review F1").
- LOW. **A Stan low-BFMI warning escapes a frmtmb.sample test.**
  test-gev-tmp-xi.R:106 (`frm_sample()` on a mixture of two GEV
  components, one chain, 300 iterations, seed 1) gives Stan's warning
  "the estimated Bayesian Fraction of Missing Information was low", which
  its allowance does not list. Both final scans (plain and gated) show it,
  and so did the scans after the user-library restore; the scans before
  it did not. Most likely the RcppEigen 0.5 (Eigen 5) build of
  tmbstan, which also moved test-stan-control.R's divergences. CI will
  likely show it. Not measured: whether Eigen 3.4 removes it.
- LOW, record. **The level of the 17 fits that now carry an
  `ord_degenerate` record was not measured before the change.** Review 5
  made a degenerate ordinal mixture component a record on every path; 17
  records in 7 test files (test-mixture-starts 7, test-ordinal-mixture
  5, test-family-fitend 2, test-cert-flat, test-linpred-layers,
  test-optima and test-ordinal-mixture-draws 1 each) used to get only the
  plain warning. No test asserts a level that changed, but the earlier
  levels are not known, so NEWS cannot say what moved.
- LOW. **`frm_bootstrap()` counts a replicate as converged only at code
  0.** `R/bootstrap.R` sets `converged` to `ft$opt$convergence == 0`.
  Since 0.89.0 a non-zero optimizer code at a measured maximum is
  certified (D2), so a replicate that the certificate certifies can count
  as not converged (flat-fix review 4). Read the replicate's certificate
  instead.
- LOW. **`cert_tier()` keeps censored and truncated responses in T1.**
  A T1 family and link with `cens()` or `trunc()` in the response reads
  "the maximum is the global one". No comment cites a theorem for, for
  example, an interval-censored poisson log-likelihood, and no test pins
  T1 for `cens()`. Exclude `cens()` and `trunc()` from T1, or cite why
  they keep one maximum.
- LOW, R2. **`frm_warning(cert =)` has gaps as an extension API.** The
  release review's F1 fix lets an extension's `fit_check` give a
  certificate verdict through `frm_warning(cert =, pars =)`. The help
  does not list which reasons an extension may use. An unknown reason
  reads as an internal error of frmtmb, not of the caller. An extension
  cannot add a reason of its own. `call.` is ignored under `cert`
  (the release review's re-check).
- LOW, R2. **`frmtmb_discrete_loglik` may be a short verdict.** The
  warning says that digits were lost in a sum of the log-likelihood. The
  F1 fix left it plain, as a statement about the sum and not the
  estimate. Where the lost digits are large enough to move the optimum,
  the point may not be the maximum; measure whether that happens.
- LOW, R2. **`sar_warn_repeated()` warns on a sar() fit that has a
  maximum.** `y ~ 0 + x + sar(K)` on test-sar.R's complete graph reads
  "certified" with rho's SE 0.845, but frmtmb.spatial's repeated
  eigenvalue warning fires. The warning holds only beside an intercept,
  and the code that raises it cannot see the formula. A warning on a
  correct fit, the same on 0.88.0 (the release review's re-check;
  `dev/rel089-log.md`, "Release review G1").
- LOW, R2. **student() is no longer in the observation-level check.**
  The re-check's G1 fix dropped it because its tails separate the
  observation-level sd from sigma (a probe: nu SE 0.312, sigma SE 0.073,
  the sd at its boundary). When nu runs large, student() approaches the
  gaussian and the two are nearly confounded; then only the boundary
  check and the flat-direction test can see it, and no olre verdict is
  given.
- LOW, R2. **The observation-level check does not look at mo() terms on
  sigma.** A mo() term alone on sigma is a factor with an order
  constraint: saturated over its levels, it trades with the
  observation-level sd, and the likelihood is flat inside the
  constraint. That is the same confounding as `sigma ~ g` (the release
  review's H1), but the check treats any term of sigma's own as not
  confounded, so no olre verdict is given.
- LOW, R2. **The one-level check (nlev_1) tests one predictor at a
  time.** It fires where the term's one column lies in the span of its
  own predictor's fixed design. In a nonlinear model with the one-level
  term in one nlpar and the constant in another, the two are confounded
  through the body, and the check does not fire; the boundary check
  still flags the sd at 0.
- LOW, R2. **The observation-level check does not look at random
  effects on sigma.** With `sigma ~ 1 + (1 | h)`, the observation-level
  sd and sigma's group effects are told apart only through the normal
  law of the u_h, so identification is weak, as with student(); no olre
  verdict is given there.
- LOW, R2. **The observation-level check runs its cell test on every
  grouped block before its cheap tests.** In `check_re_structure()`
  (R/fit.R, near line 4085), `olre_confounded()` is called for every
  grouped block of every response with a sigma, before the
  `n_levels == n_obs`, family and dimension tests. Its `as.matrix()`,
  `paste()` and `qr()` cost 0.08 s per block at 1e5 rows and 0.81 s at
  1e6. Move the call inside the `if` that already holds those tests.
- LOW, R2. **NEWS and `?frmtmb_control` state the cell rule too
  strictly.** They say the weights and the sigma offset "must not
  differ" inside a cell. The rule is that `w * exp(-2 * o)` is constant
  in a cell, so a weight and an offset that cancel also fire.
- LOW, R2. **`?frmtmb_control` says that a numeric predictor of sigma
  separates the two variances.** A numeric predictor with two values is
  in effect a factor, and the check fires on it, as it should.
- LOW, R2. **`?frmtmb_control` overstates student()'s case.** "Its
  tails tell the two apart" is true only where nu is small; see the
  student() item above.
- LOW, R2. **Two roxygen lines of the check_olre block of
  `?frmtmb_control` are over 80 characters.**
- LOW, R2. **A fit at a correlation limit with a non-positive-definite
  Hessian and a wrong standard error reads edge with no warning.** The
  final corpus run's d-cs-slope-corlim (gaussian, `cs()` slope,
  correlation at its limit), ulp draw 2: gap 2.4e-7, the Hessian is not
  positive definite, theta_3's SE is NaN (right at the limit), theta_2's
  SE is 13 percent off, and the fit raises `frmtmb_cert_edge` as a
  message only. The other 19 draws warn `frmtmb_cert_short`. 0.88.0
  gives the same draw on the current library; on an RTMB built against
  TMB 1.9.25's headers the draw warns like the others. So the class is
  in both releases, and the RTMB build moves the draw into it
  (`dev/rel089-log.md`, 'Corpus: "worse: 11" is the library').
