# The separation verdict is about the objective the fit maximized: a
# proper prior on a coefficient the separating direction moves gives that
# objective a maximum, and the verdict must not fire; where no prior
# stops the direction it still does. Each draw perturbs z and x by a few
# ulps.

# bernoulli data that z separates: y = 1 for z > 0, 100 rows (seed 801)
sepp_data <- function(k) {
  set.seed(801)
  x <- runif(100, 0, 4)
  d <- data.frame(x = x, y = as.integer(x > 2), z = x - 2)
  d$z <- d$z * (1 + 2e-15 * k)
  d$x <- d$x * (1 + 2e-15 * k)
  set.seed(1801)
  d$w <- rnorm(100)
  d
}
sepp_conds <- function(expr) {
  w <- list()
  val <- withCallingHandlers(expr,
    warning = function(x) {
      w[[length(w) + 1L]] <<- x
      invokeRestart("muffleWarning")
    },
    message = function(m) invokeRestart("muffleMessage"))
  list(value = val, w = w)
}
sepp_has <- function(conds, cls) {
  any(vapply(conds, function(x) inherits(x, cls), NA))
}
# the separation edge, no prior holding it, so its maximum is at infinity:
# said on its own, or inside the warning of a level that is not certified
sepp_sep <- function(conds) {
  any(vapply(conds, function(x) "separation" %in% cert_reason(x), NA))
}

test_that("a proper prior on the separating slope keeps its standard errors", {
  pr <- prior(normal(0, 2), class = "b")
  for (k in 0:19) {
    d <- sepp_data(k)
    got <- sepp_conds(frm(bf(y ~ z), data = d, family = bernoulli(),
                          prior = pr))
    fit <- got$value
    # the penalized fit converges, with nothing to warn about
    expect_length(got$w, 0L)
    expect_identical(as.integer(fit$opt$convergence), 0L)
    # its standard errors are those of the penalized logistic Hessian,
    # X'WX plus the prior's 1 / 4 on the slope, at the fit's estimates
    fe <- fixef(fit)
    X <- cbind(1, d$z)
    p <- plogis(as.numeric(X %*% fe[, "Estimate"]))
    H <- crossprod(X, X * (p * (1 - p))) + diag(c(0, 1 / 4))
    se_ref <- sqrt(diag(solve(H)))
    se <- fe[, "Est.Error"]
    expect_true(all(is.finite(se)))
    expect_lt(max(abs(se / se_ref - 1)), 1e-6)
  }
})

test_that("separation is still named where no prior stops the direction", {
  skip_on_cran()
  for (k in 0:19) {
    d <- sepp_data(k)
    # no prior: the slope's prior is flat
    got <- sepp_conds(frm(bf(y ~ z), data = d, family = bernoulli()))
    expect_true(sepp_sep(got$w))
    # a proper prior on w, which the separating direction does not move
    got <- sepp_conds(frm(bf(y ~ z + w), data = d, family = bernoulli(),
                          prior = prior(normal(0, 2), class = "b",
                                        coef = "w")))
    expect_true(sepp_sep(got$w))
    expect_true("z" %in% got$value$cache$se_sep_named)
    # a prior on the centered intercept alone: the direction that holds
    # the intercept at the mean of x still separates
    got <- sepp_conds(frm(bf(y ~ x), data = d, family = bernoulli(),
                          prior = prior(normal(0, 5), class = "Intercept")))
    expect_true(sepp_sep(got$w))
  }
})

test_that("a prior too weak to measure holds nothing the fit can report", {
  skip_on_cran()
  # normal(0, s) on the separating slope: the penalized maximum exists at
  # every s, but from s = 1e5 the likelihood is flat to rounding there and
  # the check finds no curvature along the slope. The intercept's standard
  # error, kept, was 89 percent low at s = 1e7. Those fits are
  # "undetermined": a separation the prior holds, which drops both standard
  # errors and is no edge. The stop's own checks still run: at s = 1e7 the
  # fit stops at "singular convergence (7)" with its gradient at 1e-8, a
  # stop whose lost directions the boundary rule of check_convergence()
  # explains, so it says nothing more. At s = 1e3 the fit is quiet and its
  # standard errors are the penalized logistic Hessian's
  reasons <- function(conds, cls) {
    unlist(lapply(Filter(function(x) inherits(x, cls), conds),
                  cert_reason))
  }
  for (s in c(1e3, 1e5, 1e7)) {
    pr <- set_prior(sprintf("normal(0, %g)", s), class = "b")
    for (k in 0:19) {
      d <- sepp_data(k)
      got <- sepp_conds(frm(bf(y ~ z), data = d, family = bernoulli(),
                            prior = pr))
      fe <- fixef(got$value)
      if (s == 1e3) {
        expect_length(got$w, 0L)
        X <- cbind(1, d$z)
        p <- plogis(as.numeric(X %*% fe[, "Estimate"]))
        H <- crossprod(X, X * (p * (1 - p))) + diag(c(0, 1 / s^2))
        se_ref <- sqrt(diag(solve(H)))
        expect_lt(max(abs(fe[, "Est.Error"] / se_ref - 1)), 1e-6)
      } else {
        # the held separation, as "undetermined", and no edge: the lost
        # slope is not warned about again
        und <- Filter(function(x) inherits(x, "frmtmb_cert_undetermined"),
                      got$w)
        expect_length(und, 1L)
        expect_identical(reasons(got$w, "frmtmb_cert_undetermined"),
                         "separation_held")
        expect_true(grepl("Only the prior", conditionMessage(und[[1L]]),
                          fixed = TRUE))
        expect_false(sepp_has(got$w, "frmtmb_cert_edge"))
        expect_setequal(got$value$cache$se_sep_named, c("(Intercept)", "z"))
        expect_true(all(is.nan(fe[, "Est.Error"])))
        expect_length(got$w, 1L)
        expect_identical(got$value$cert$level, "undetermined")
      }
    }
  }
})

test_that("a prior infinite at an end of its support holds no separation", {
  skip_on_cran()
  # gamma(0.5, 1) on the separating slope is infinite at 0, so the
  # objective has no maximum: it is unbounded as the slope nears 0, and
  # the fit stopped quietly at a local mode (slope 6.19). The prior is
  # not one that stops the direction, and the separation verdict stays.
  # gamma(2, 1) is zero at 0 and bounded: the fit is at its maximum and
  # its standard errors are the penalized logistic Hessian's
  unb <- "frmtmb_prior_unbounded"
  for (k in 0:19) {
    d <- sepp_data(k)
    got <- sepp_conds(frm(bf(y ~ z), data = d, family = bernoulli(),
                          prior = set_prior("gamma(0.5, 1)", class = "b")))
    expect_true(sepp_sep(got$w))
    got <- sepp_conds(frm(bf(y ~ z), data = d, family = bernoulli(),
                          prior = set_prior("gamma(2, 1)", class = "b")))
    # the prior's own note on a lower bound, and nothing else
    expect_true(all(vapply(got$w, inherits, NA, unb)))
    expect_identical(as.integer(got$value$opt$convergence), 0L)
    fe <- fixef(got$value)
    X <- cbind(1, d$z)
    b <- fe[, "Estimate"]
    p <- plogis(as.numeric(X %*% b))
    # the log density (2 - 1) log(b) - b has curvature -1 / b^2
    H <- crossprod(X, X * (p * (1 - p))) + diag(c(0, 1 / b[[2L]]^2))
    se_ref <- sqrt(diag(solve(H)))
    expect_lt(max(abs(fe[, "Est.Error"] / se_ref - 1)), 1e-6)
  }
  dg <- list(dist = list(kind = "gamma", shape = 0.5, rate = 1),
             scale = "internal")
  expect_false(sep_prior_stops(dg))
  dg$dist$shape <- 2
  expect_true(sep_prior_stops(dg))
  db <- list(dist = list(kind = "beta", shape1 = 2, shape2 = 0.5),
             scale = "internal")
  expect_false(sep_prior_stops(db))
  # normal(0, 2), the prior of the first test, does
  expect_true(sep_prior_stops(list(dist = list(kind = "normal",
                                               location = 0, scale = 2),
                                   scale = "internal")))
})

test_that("priors on every coefficient leave no direction to certify", {
  d <- sepp_data(0)
  got <- sepp_conds(frm(bf(y ~ z), data = d, family = bernoulli(),
                        prior = prior(normal(0, 2), class = "b") +
                          prior(normal(0, 5), class = "Intercept")))
  expect_length(got$w, 0L)
  fit <- got$value
  lp <- fit$frame[["linpreds"]][[1L]]
  expect_true(sep_prior_free(fit, lp, c(1, 1))$none)
  # the slope's prior alone holds the slope, and leaves the intercept
  fit1 <- frm(bf(y ~ z), data = d, family = bernoulli(),
              prior = prior(normal(0, 2), class = "b"))
  pf <- sep_prior_free(fit1, fit1$frame[["linpreds"]][[1L]], c(1, 1))
  expect_false(pf$none)
  expect_identical(pf$touched, 2L)
  expect_identical(pf$proj(c(3, 5)), c(3, 0))
  expect_null(pf$proj(c(0, 5)))
  # a flat prior is no prior
  expect_false(sep_prior_stops(list(dist = list(kind = "flat"),
                                    scale = "internal")))
})

test_that("a bounded slope on separated data gets the bound's verdict", {
  # a flat prior with bounds and uniform() on them are one model
  e <- data.frame(x = c(-3:-1, 1:3) + 0.1)
  e$y <- as.integer(e$x > 0)
  g <- function(p) {
    suppressWarnings(frm(y ~ x, e, family = bernoulli(), prior = p))
  }
  f1 <- g(set_prior("uniform(-5, 5)", class = "b", lb = -5, ub = 5))
  expect_warning(
    f2 <- frm(y ~ x, e, family = bernoulli(),
              prior = set_prior("", class = "b", lb = -5, ub = 5)),
    "a bound holds it", fixed = TRUE)
  expect_equal(fixef(f2)[, "Estimate"], fixef(f1)[, "Estimate"],
               tolerance = 1e-6)
  expect_equal(fixef(f2)[["Intercept", "Est.Error"]],
               fixef(f1)[["Intercept", "Est.Error"]], tolerance = 1e-4)
  expect_true(is.na(fixef(f2)[["x", "Est.Error"]]))
  # without the bound the data do separate
  expect_warning(frm(y ~ x, e, family = bernoulli()), "separate the outcomes")
})
