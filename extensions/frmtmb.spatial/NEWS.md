# frmtmb.spatial (development version)

* BREAKING: `sar()` warns that rho runs to an end of its interval only
  where the likelihood has no maximum there: where the model's residuals
  can be 0 in every direction that `I - rho M` keeps at that end. The
  test reads the model's design, so it runs once the model is built
  (the warning comes after the frame is made, not while the term is
  built), and its text changes: it says the likelihood "has no maximum
  there", and names a repeated eigenvalue only as the cause where there
  is one. On a complete graph, the lag type `y ~ 0 + x + sar(K)` has a
  maximum and no longer warns; the error type
  `y ~ 0 + x + sar(K, type = "error")` has none where the column of `x`
  does not sum to 0, and still warns. The warning was given on every
  `sar()` term whose extreme eigenvalue is repeated. The test is exact
  for an identity-link mean of fixed effects; with random effects, or a
  mean that is not linear, it is a heuristic.

# frmtmb.spatial 0.5.3

Needs frmtmb 0.89.0: the tests catch the condition classes of the
certificate of a fit (`frmtmb_cert_edge`), which replace the classes
they caught before. The package code is unchanged.

# frmtmb.spatial 0.5.2

* The help of `sar()` names brms 2.24.0, whose `sar()` it describes;
  brms 2.24.0 does not change it. No change to the package's code.

# frmtmb.spatial 0.5.1

Needs frmtmb 0.85.0, whose `ranef()` reads the conditional
standard deviations of a `car()` field through its centering map and
no longer reads the slot that `car()` registered.

* `car()` no longer registers a `condsd` slot with its centering map.
  `ranef()` of frmtmb reads the conditional standard deviations of the
  centered field through the map's Jacobian, `diag(P V P')`, which is
  the value the slot computed in closed form. It shows them in the
  `Est.Error` column of brms's array, where `ranef(condVar = TRUE)`
  gave a `"condSD"` attribute.

# frmtmb.spatial 0.5.0

Needs frmtmb 0.83.0: `sar()` gives core the margin of the observed rows
through `frmtmb_register_autocor(margin = )`.

* BREAKING: `sar()` with `mi()` on the response: a missing value no other
  density reads leaves the fit and `fit$estimates$miss`. The fit takes
  the exact marginal density of the observed rows under the model over
  every location, which is not `sar()` of `W` cut to the observed rows.
  `sar()` gives core that margin's `K_m'K_m` from three products of `W`
  (`margin` slot). On `student()` with a random effect beside it the
  log-likelihood was too low by 0.6 to 0.9 nats on a 7 x 7 lattice, and
  by 45.17 nats with 300 of 400 values missing, and no warning said so.

* BREAKING: `summary()` and `confint_varcorr()` hold the ends of the
  interval of `lagsar` and `errorsar` inside rho's interval (type
  `"clamped"`, was `"raw"`). The delta-method interval passed 1 on a
  row-standardized `W` in 133 of 200 fits of a 5 x 5 lattice at
  rho = 0.9; its coverage, 0.935, is unchanged.

# frmtmb.spatial 0.4.0

Needs frmtmb 0.82.0, which takes `mi()` beside a registered
residual correlation term.

## New features

* `sar()` takes a weights matrix with complex eigenvalues, as a directed
  graph gives (an asymmetric k-nearest-neighbor graph, for one). Each
  complex pair adds `log|1 - rho lambda|^2` to `log|I - rho W|`, and rho's
  interval is read off the real eigenvalues alone, as spatialreg reads it;
  each complex pair is positive on it, so the determinant stays positive.
  The log-likelihood equals the dense normal density with
  `log|I - rho W|` from `determinant()` to 1e-10, lag and error. Before,
  `frm()` refused such a matrix; brms 2.23.0 refuses it too.

* `mi()` on the response beside `sar()` now fits, as in brms 2.23.0. A
  missing value is a coordinate of the joint draw, integrated out under
  the Laplace approximation, which is exact on `gaussian()`: the
  log-likelihood equals brms's Stan program integrated over its `Ymi` to
  6.4e-11 at three points, lag and error. On `student()` frmtmb takes the
  Laplace error, a function of `nu` and the numbers of rows and of
  missing values alone, off the objective, so the fit is exact there too
  when nothing else reads the values and no other random effect is
  integrated.

# frmtmb.spatial 0.3.0

Needs frmtmb 0.76.0, which takes `frmtmb_register_autocor(jacobian =)`
and accepts a bound at an end of a residual correlation parameter's
interval.

## New features

* `sar()` gives its whitening map's Jacobian, `(I - rho W) / sigma`, as
  a sparse matrix. So frmtmb.sample's `log_lik()` returns brms 2.23.0's
  leave-one-out conditional density for both types, gaussian and
  student. It equals brms's `log_lik()` at the same parameters to
  6.3e-16 relative. One draw on a 40 x 40 lattice (1600 rows) takes 1.9
  ms; brms's dense algorithm takes 4.1 s for the same draw.

## Bug fixes

* The `default_prior()` table of a `sar()` model passes back as
  `prior =`. Its `lagsar` or `errorsar` row lists the ends of the
  interval as `lb` and `ub`, as brms's does. `frm()` refused them as
  outside the interval. The fix is in frmtmb, which now accepts a bound
  at an end of the interval as no bound. Under `frm_sample()`, a
  bounds-only prior on `lagsar` keeps the flat default density; see
  frmtmb.sample's NEWS.

# frmtmb.spatial 0.2.0

Needs frmtmb 0.75.0, which exports `frmtmb_register_autocor()`, the
seam through which this package registers `sar()`.

## New features

* `sar(M, type = )`, brms's spatial simultaneous autoregressive term, in
  its lag and error forms. As in brms 2.23.0, it is for `gaussian()` and
  `student()` with a constant `sigma` and `nu`. It is registered through
  `frmtmb::frmtmb_register_autocor()`. brms leaves out `-N/2 log(2 pi)`
  (`-N/2 log(pi)` for student). Less that constant, the log-likelihood
  equals brms's Stan program to 1.4e-14 (gaussian, at frmtmb's
  estimates) and 4e-15 (student, at set parameter values with `nu = 5`).
  brms fits of 64 rows agree with the maximum likelihood fits to within
  0.44 standard errors in every parameter. `fitted()` reports brms's
  `posterior_epred()`, `(I - rho W)^-1 mu` for the lag form. `summary()`
  and `confint_varcorr()` report `lagsar` or `errorsar`, and
  `set_prior()` takes them as classes: a density on `rho`, carried to
  the internal parameter.

* `fitted()`, `predict()` and `simulate()` take `newdata` with one row
  per row of `M`, read as the locations in their order, as brms reads
  it. When the fit dropped rows for missing values, `newdata` covers
  them too, and `I - rho M` is then over every row of `M`. A
  counterfactual such as `x + 1` everywhere then gives the lag model's
  spillover, `(I - rho W)^-1 mu_new`. That equals brms's
  `posterior_epred()` on the same `newdata` at the same parameter
  values. Other `newdata` is refused, as brms refuses it without
  `newdata2`.

* `rho` is estimated on `(1 / min eigenvalue, 1 / max eigenvalue)` of
  `M`, where `I - rho M` has a positive determinant. brms bounds it by
  `(min eigenvalue, max eigenvalue)`. For a row-standardized `M` that
  cuts off negative values below the smallest eigenvalue. So frmtmb can
  estimate `rho` beyond brms's bound, and the two are then different
  models. An example is a row-standardized 8 x 8 queen lattice
  (eigenvalues -0.5006 to 1) with data drawn at `rho = -0.8`. frmtmb's
  estimate is -1.103, with a logLik 3.74 above the best inside brms's
  interval. brms's posterior median is -0.443, with a fifth of its draws
  within 0.02 of its bound. For a matrix that is not row-standardized,
  brms's interval reaches past `1 / max eigenvalue`, where its
  log-determinant is not a number and Stan rejects the proposal. So
  brms's support there is frmtmb's interval, at the cost of rejected
  proposals.

* A matrix whose smallest or largest eigenvalue repeats for all rows but
  one, such as a complete graph, gives a warning. At that end of the
  interval `I - rho M` keeps one direction only. With an intercept the
  likelihood has no maximum there, so `rho` runs to the end. The model
  is not refused, because without an intercept it has its maximum.

* A row-standardized `M` of an irregular graph, spdep's default, has
  real eigenvalues that `eigen()` returns with a rounding imaginary
  part. brms 2.23.0 passes them to Stan as they come and its fit fails
  ("variable does not exist; ... eigenMsar"); frmtmb takes the real part
  when the imaginary part is below 1e-8 of the largest modulus, and
  refuses a matrix with complex eigenvalues.

* spdep's `nb` and `listw` objects are read as brms reads them
  (`nb2mat()` row-standardized, `listw2mat()`) without needing spdep.

# frmtmb.spatial 0.1.0

The first release. Load it with `library(frmtmb.spatial)`, which
attaches frmtmb as well. Needs frmtmb 0.74.0, which exports
`frmtmb_register_covstruct()`.

## New features

* New package. Two fields moved here from frmtmb.
  `car(M, gr = g, type = )` is brms's conditional autoregressive field
  in its four types (`"escar"`, `"esicar"`, `"icar"`, `"bym2"`).
  `spde(fem, gr = node)` is a Matern field over a finite-element mesh.
  Both are registered through `frmtmb::frmtmb_register_covstruct()`, and
  the package reads no frmtmb internal. Fits are unchanged. On the moved
  tests' models, these are identical to frmtmb 0.73.0's: the
  log-likelihood, every estimate and standard error, `fitted()` with and
  without an unseen location, `ranef()` conditional standard deviations,
  `confint_varcorr()` and `simulate()`. `frmtmb.sample::frm_sample()`
  gives the same draws from the same seed. `frm_compat()` gives `car`
  and `spde` the statuses frmtmb gave them.
