# cert_flat_check(): the flat-direction test at a fit's reported point.
# Every verdict is asserted on 20 draws of the response a few ulps apart
# (y * (1 + 2e-15 k)), so none rests on one rounding.

cf_ns <- asNamespace("frmtmb")
cf_draws <- 0:19
cf_ulp <- function(d, k) {
  d$y <- d$y * (1 + 2e-15 * k)
  d
}

# Two grouping factors that are one factor under two labels: only the sum
# of their variances enters the likelihood, so the two log sds lie on a
# line along which the likelihood does not change.
cf_alias_data <- function() {
  set.seed(1)
  n <- 300L
  ng <- 30L
  d <- data.frame(x = stats::rnorm(n),
                  g = factor(rep(seq_len(ng), length.out = n)))
  d$g2 <- factor(paste0("h", d$g))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(ng, 0, 0.7)[d$g] +
    stats::rnorm(n, 0, 0.5)
  d
}

cf_fields <- c("run", "ratio", "flat", "pars", "source", "seconds")

test_that("an aliased pair of variances is flat and both are named", {
  skip_on_cran()
  # REML on purpose: an exact alias reads at the first-order error of the
  # stop, and REML stops tightly here (ratio about 4e-9 on every draw).
  # The same model under ML stops looser and reads above 1e-6 on some
  # data sets, which the test then misses.
  d0 <- cf_alias_data()
  for (k in cf_draws) {
    fit <- frm(y ~ x + (1 | g) + (1 | g2), data = cf_ulp(d0, k),
               REML = TRUE)
    r <- cf_ns$cert_flat_check(fit)
    expect_identical(names(r), cf_fields)
    expect_true(r$run, info = k)
    expect_identical(r$source, "richardson", info = k)
    expect_true(r$flat, info = k)
    expect_true(r$ratio >= -cf_ns$cert_flat_tol &&
                  r$ratio < cf_ns$cert_flat_tol, info = k)
    expect_setequal(r$pars, c("sd_g__Intercept", "sd_g2__Intercept"))
    expect_true(r$seconds >= 0)
  }
})

test_that("the same model with one grouping term is not flat", {
  skip_on_cran()
  d0 <- cf_alias_data()
  for (k in cf_draws) {
    fit <- frm(y ~ x + (1 | g), data = cf_ulp(d0, k), REML = TRUE)
    r <- cf_ns$cert_flat_check(fit)
    expect_true(r$run, info = k)
    expect_identical(r$source, "richardson", info = k)
    expect_false(r$flat, info = k)
    expect_identical(r$pars, character(0))
    # far from the threshold, not just past it
    expect_true(r$ratio > 1e3 * cf_ns$cert_flat_tol, info = k)
  }
})

test_that("a well-determined model without random effects reads the AD Hessian", {
  set.seed(2)
  d0 <- data.frame(x = stats::rnorm(200), z = stats::rnorm(200))
  d0$y <- 1 + 0.5 * d0$x - 0.3 * d0$z + stats::rnorm(200)
  for (k in cf_draws) {
    fit <- frm(y ~ x + z, data = cf_ulp(d0, k))
    r <- cf_ns$cert_flat_check(fit)
    expect_true(r$run, info = k)
    expect_identical(r$source, "ad", info = k)
    expect_false(r$flat, info = k)
    expect_true(r$ratio > 1e3 * cf_ns$cert_flat_tol, info = k)
    # the AD Hessian scaled to unit diagonal, read directly
    H <- fit$obj$he(fit$opt$par)
    H <- (H + t(H)) / 2
    S <- H / sqrt(outer(diag(H), diag(H)))
    ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
    expect_equal(r$ratio, min(ev) / max(abs(ev)),
                 tolerance = 64 * .Machine$double.eps)
  }
})

test_that("Richardson differences match the AD Hessian where both exist", {
  set.seed(4)
  d <- data.frame(x = stats::rnorm(150))
  d$y <- stats::rpois(150, exp(0.5 + 0.4 * d$x))
  fit <- frm(y ~ x, data = d, family = poisson())
  p <- as.numeric(fit$opt$par)
  Had <- fit$obj$he(p)
  Hr <- cf_ns$cert_flat_jacobian(function(q) as.numeric(fit$obj$gr(q)), p)
  expect_true(max(abs(Hr - Had)) < 1e-8 * max(abs(Had)))
})

test_that("one outer parameter is never flat", {
  set.seed(5)
  d0 <- data.frame(y = stats::rexp(50, 0.5))
  for (k in cf_draws) {
    fit <- frm(y ~ 1, data = cf_ulp(d0, k), family = exponential())
    expect_length(fit$opt$par, 1L)
    r <- cf_ns$cert_flat_check(fit)
    expect_true(r$run, info = k)
    expect_identical(r$ratio, 1)
    expect_false(r$flat)
    expect_identical(r$pars, character(0))
  }
})

test_that("a fit with no outer parameters does not run", {
  set.seed(6)
  d <- data.frame(e = stats::runif(40, 1, 2))
  d$y <- stats::rpois(40, d$e)
  fit <- frm(y ~ 0 + offset(log(e)), data = d, family = poisson())
  expect_length(fit$opt$par, 0L)
  r <- cf_ns$cert_flat_check(fit)
  expect_identical(names(r), cf_fields)
  expect_false(r$run)
  expect_identical(r$ratio, NA_real_)
  expect_false(r$flat)
  expect_identical(r$pars, character(0))
})

test_that("a supplied Hessian is read in place of the test's own", {
  set.seed(2)
  d <- data.frame(x = stats::rnorm(100))
  d$y <- 1 + d$x + stats::rnorm(100)
  fit <- frm(y ~ x, data = d)
  np <- length(fit$opt$par)
  own <- cf_ns$cert_flat_check(fit)
  H <- fit$obj$he(fit$opt$par)
  same <- cf_ns$cert_flat_check(fit, hess = H)
  expect_identical(same$source, "supplied")
  expect_identical(same$ratio, own$ratio)
  # a matrix with an exactly flat pair: rows 1 and 2 equal
  A <- diag(np)
  A[1, 2] <- A[2, 1] <- 1
  fl <- cf_ns$cert_flat_check(fit, hess = A)
  expect_true(fl$run)
  expect_true(fl$flat)
  expect_setequal(fl$pars, cf_ns$cert_flat_names(fit)[1:2])
  # not finite, or not the fit's size: not computable
  for (bad in list(replace(H, 1, NaN), H[-1, -1, drop = FALSE], "H")) {
    b <- cf_ns$cert_flat_check(fit, hess = bad)
    expect_false(b$run)
    expect_identical(b$ratio, NA_real_)
    expect_false(b$flat)
    expect_identical(b$source, "supplied")
  }
  # a diagonal entry that is not positive leaves the scaling undefined:
  # the test reads nothing there
  N <- diag(np)
  N[np, np] <- 0
  z <- cf_ns$cert_flat_check(fit, hess = N)
  expect_true(z$run)
  expect_identical(z$ratio, -Inf)
  expect_false(z$flat)
  # a matrix whose asymmetry at unit diagonal is above the bound is not
  # read; one well within it is
  for (f in c(4, 1 / 4)) {
    Q <- diag(np)
    Q[2, 1] <- 2 * f * cf_ns$cert_flat_asym
    q <- cf_ns$cert_flat_check(fit, hess = Q)
    expect_identical(q$run, f < 1)
    expect_false(q$flat)
    if (f > 1) expect_identical(q$ratio, NA_real_)
  }
})

test_that("a gp() block's parameters are named as summary() prints them", {
  set.seed(7)
  d <- data.frame(x = sort(stats::runif(40, 0, 10)))
  d$y <- sin(d$x) + stats::rnorm(40, 0, 0.3)
  fit <- frm(y ~ gp(x), data = d)
  nm <- cf_ns$cert_flat_names(fit)
  expect_length(nm, length(fit$opt$par))
  gp_rows <- rownames(summary(fit)$gp)
  expect_true(length(gp_rows) >= 2L)
  expect_setequal(nm[names(fit$opt$par) == "theta"], gp_rows)
})

test_that("the check leaves the objective's state as it found it", {
  skip_on_cran()
  d0 <- cf_alias_data()
  fit <- frm(y ~ x + (1 | g), data = d0)
  # every value the objective's environment and the fit's cache hold,
  # not only the fields obj_state_save() restores, so a field the restore
  # misses fails here
  snap <- function(env) {
    nm <- setdiff(ls(env, all.names = TRUE), "...")
    keep <- nm[!vapply(nm, function(n) {
      v <- get(n, envir = env)
      is.function(v) || is.environment(v) || typeof(v) == "externalptr"
    }, NA)]
    mget(keep, envir = env)
  }
  env0 <- snap(fit$obj$env)
  cache0 <- snap(fit$cache)
  opt0 <- fit$opt
  expect_true(all(c("last.par", "last.par.best") %in% names(env0)))
  r <- cf_ns$cert_flat_check(fit)
  expect_identical(r$source, "richardson")
  expect_identical(snap(fit$obj$env), env0)
  expect_identical(snap(fit$cache), cache0)
  expect_identical(fit$opt, opt0)
})
