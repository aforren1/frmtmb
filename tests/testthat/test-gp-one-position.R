# gp(x, by = g, scale = FALSE) where a level of g has one distinct value
# of x. Every distance in that level is 0, so the likelihood does not
# read its length scale. brms 2.24.0 fits the model from the length
# scale's prior (its standata() has Nsubgp_1 = 15 15 1). The start ran
# that length scale to -Inf once, and the fit stopped after one iteration
# with every sdgp at its start value.

gp1_data <- function(xc, k = 0) {
  set.seed(1)
  d <- data.frame(x = c(stats::runif(30, 0, 10), xc),
                  g = factor(c(rep(c("a", "b"), 15), rep("c", length(xc)))))
  d$y <- sin(d$x) + 0.05 * stats::rnorm(nrow(d))
  d$y <- d$y * (1 + 2e-15 * k)
  d
}

# the highest marginal likelihood of the model, written from its covariance
# with no frmtmb code: level c's field is one normal value for its rows
gp1_ref <- function(d, X) {
  D2 <- outer(d$x, d$x, "-")^2
  n <- nrow(d)
  nll <- function(p) {
    V <- diag(exp(2 * p[6]), n)
    for (j in 1:3) {
      i <- d$g == levels(d$g)[j]
      K <- if (j < 3L) exp(-D2[i, i] / (2 * exp(2 * p[3 + j]))) else 1
      V[i, i] <- V[i, i] + exp(2 * p[j]) * K
    }
    R <- tryCatch(chol(V), error = function(e) NULL)
    if (is.null(R)) return(1e10)
    z <- backsolve(R, cbind(d$y, X), transpose = TRUE)
    e <- if (ncol(X)) qr.resid(qr(z[, -1, drop = FALSE]), z[, 1]) else z[, 1]
    sum(log(diag(R))) + 0.5 * sum(e^2) + 0.5 * n * log(2 * pi)
  }
  v <- vapply(list(c(0, 0, 0, 0.5, 0.5, -3), c(0, 0, 0, 1, 1, -3),
                   c(0, 0, -1, 0.3, 0.9, -3.4)), function(s) {
    stats::nlminb(s, nll, control = list(iter.max = 2000, eval.max = 4000,
                                         rel.tol = 1e-13))$objective
  }, 0)
  -min(v)
}

test_that("a gp() level with one distinct position is fitted", {
  skip_on_cran()
  forms <- list(
    # level c's mean is its own coefficient, so its field's sd goes to 0
    list(f = y ~ g + gp(x, by = g, scale = FALSE),
         X = function(d) stats::model.matrix(~ g, d), edge = TRUE),
    # its mean is its field's one value, with an sd of its own
    list(f = y ~ 0 + gp(x, by = g, scale = FALSE),
         X = function(d) matrix(0, nrow(d), 0L), edge = FALSE))
  for (xc in list(c(5, 5, 5), 7)) for (fo in forms) for (k in c(0, 3, 11)) {
    d <- gp1_data(xc, k)
    at <- paste(length(xc), fo$edge, k)
    fit <- suppressWarnings(suppressMessages(frm(fo$f, data = d)))
    ref <- gp1_ref(d, fo$X(d))
    expect_lt(abs(as.numeric(logLik(fit)) - ref), 1e-6 * max(1, abs(ref)),
              label = at)
    expect_identical(fit$opt$convergence, 0L, info = at)
    # the length scale the data do not read stays where it started, and
    # has no standard error; the other levels' fields have theirs
    th <- fit$estimates$theta
    expect_identical(th[6L], 0, info = at)
    se <- sqrt(diag(vcov(fit, full = TRUE)))
    se <- se[grepl("^theta", names(se))]
    expect_true(is.nan(se[[6L]]), info = at)
    expect_identical(is.nan(se[[5L]]), fo$edge, info = at)
    expect_true(all(is.finite(se[1:4])), info = at)
  }
})

test_that("one verdict for an unread length scale, whatever its start", {
  skip_on_cran()
  # at a log of 0, the default start, it was "flat", with a warning, and at
  # any other start "boundary", in silence
  f <- y ~ 0 + gp(x, by = g, scale = FALSE)
  nd <- data.frame(g = c("c", "c", "a"), x = c(5, 6, 3))
  for (k in c(0, 3, 11)) {
    d <- gp1_data(c(5, 5, 5), k)
    th <- c(0, 0, -0.5, 0.5, 0.5, 0)
    for (s in c(0, 1, -1, 7)) {
      at <- paste(k, s)
      said <- NULL
      fit <- expect_no_warning(withCallingHandlers(
        frm(f, data = d, start = list(theta = replace(th, 6L, s))),
        frmtmb_cert_edge = function(m) {
          said <<- c(said, conditionMessage(m))
          invokeRestart("muffleMessage")
        }))
      expect_length(said, 1L)
      expect_match(said, "The likelihood does not depend on", fixed = TRUE)
      expect_match(said, "theta_6", fixed = TRUE)
      expect_identical(sdr_of(fit)$se_lost, c(theta_6 = "boundary"), info = at)
      expect_identical(fit$estimates$theta[6L], s, info = at)
      # the draws hold it at its start, so the row that reads it is named
      p <- NULL
      expect_warning(p <- predict(fit, newdata = nd, ndraws = 50),
                     "row 2 of newdata", fixed = TRUE,
                     class = "frmtmb_se_lost_prediction")
      expect_no_warning(predict(fit, newdata = nd[-2L, ], ndraws = 50))
    }
  }
  # where the field's sd is at 0 no prediction reads it: nothing to say
  expect_no_condition(frm(y ~ g + gp(x, by = g, scale = FALSE),
                          data = gp1_data(c(5, 5, 5))),
                      class = "frmtmb_cert_edge")
  expect_error(suppressWarnings(
    frm(f, data = d, control = frmtmb_control(check_se = "stop"))),
    "The likelihood does not depend on", fixed = TRUE)
})

test_that("a prior determines the length scale of a one-position level", {
  skip_on_cran()
  d <- gp1_data(c(5, 5, 5))
  f0 <- suppressWarnings(frm(y ~ 0 + gp(x, by = g, scale = FALSE), data = d))
  fit <- expect_no_warning(
    frm(y ~ 0 + gp(x, by = g, scale = FALSE), data = d,
        prior = set_prior("inv_gamma(3, 2)", class = "lscale",
                          coef = "gpxgc")))
  # the prior is on one parameter the likelihood does not read
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(f0)),
               tolerance = 1e-8)
  expect_equal(fit$estimates$theta[1:5], f0$estimates$theta[1:5],
               tolerance = 1e-5)
  expect_true(is.finite(sqrt(diag(vcov(fit, full = TRUE)))[["theta_6"]]))
})

test_that("every kernel and gr = FALSE take a one-position level", {
  skip_on_cran()
  d <- gp1_data(c(5, 5, 5))
  forms <- list(y ~ 0 + gp(x, by = g, scale = FALSE, cov = "matern32"),
                y ~ 0 + gp(x, by = g, scale = FALSE, cov = "matern52"),
                y ~ 0 + gp(x, by = g, scale = FALSE, cov = "exponential"),
                y ~ 0 + gp(x, by = g, scale = FALSE, gr = FALSE))
  for (f in forms) {
    fit <- suppressWarnings(suppressMessages(frm(f, data = d)))
    at <- deparse1(f)
    expect_identical(fit$opt$convergence, 0L, info = at)
    expect_true(all(is.finite(fit$estimates$theta)), info = at)
    # one value for the level: its fitted mean is near the rows' mean at
    # each kernel, and the prediction at the position is the fitted value
    i <- d$g == "c"
    m <- fitted(fit)[i, "Estimate"]
    expect_lt(max(abs(m - mean(d$y[i]))), 0.01, label = at)
    p <- frm_linpred(fit, newdata = data.frame(x = 5, g = "c"))
    expect_equal(as.numeric(p), as.numeric(m[1L]), tolerance = 1e-6, info = at)
    # and a new position has no standard error
    p <- suppressWarnings(fitted(fit, newdata = data.frame(x = c(5, 6),
                                                           g = "c")))
    expect_identical(is.nan(p[, "Est.Error"]), c(FALSE, TRUE), info = at)
  }
})

# The value and the spread of a prediction at a position level c has no rows
# at both depend on its length scale, which the likelihood does not read:
# at one likelihood, a start of 1 and of 3 gave 0.90 with a standard error of
# 1.18 and 1.40 with 0.49.
test_that("a new position in a one-position level has no standard error", {
  skip_on_cran()
  nd <- data.frame(g = c("c", "c", "c", "a", "b"), x = c(5, 6, 40, 3, 20))
  bad <- c(FALSE, TRUE, TRUE, FALSE, FALSE)
  f <- y ~ 0 + gp(x, by = g, scale = FALSE)
  for (k in c(0, 3, 11)) {
    at <- paste("draw", k)
    d <- gp1_data(c(5, 5, 5), k)
    fit <- suppressWarnings(frm(f, data = d))
    th <- fit$estimates$theta
    moved <- suppressWarnings(
      frm(f, data = d, start = list(theta = replace(th, 6L, log(3)))))
    expect_equal(as.numeric(logLik(moved)), as.numeric(logLik(fit)),
                 tolerance = 1e-8, info = at)
    expect_equal(moved$estimates$theta[6L], log(3), info = at)
    for (m in list(fit, moved)) {
      expect_warning(p <- fitted(m, newdata = nd), "does not determine")
      expect_identical(unname(is.nan(p[, "Est.Error"])), bad, info = at)
      expect_identical(unname(is.na(p[, "Q2.5"])), bad, info = at)
      lp <- suppressWarnings(frm_linpred(m, newdata = nd, se.fit = TRUE))
      expect_identical(unname(is.nan(lp$se.fit)), bad, info = at)
      ce <- suppressWarnings(
        conditional_effects(m, "g", conditions = data.frame(x = 6)))[[1L]]
      expect_identical(is.nan(ce$se__), as.character(ce$g) == "c", info = at)
    }
    # the rows that keep an error do not read the length scale
    a <- suppressWarnings(fitted(fit, newdata = nd))[!bad, ]
    b <- suppressWarnings(fitted(moved, newdata = nd))[!bad, ]
    expect_equal(a, b, tolerance = 1e-4, info = at)

    # a prior determines it
    pri <- frm(f, data = d, prior = set_prior("normal(0, 0.5)",
                                              class = "lscale",
                                              coef = "gpxgc"))
    p <- expect_no_warning(fitted(pri, newdata = nd))
    expect_true(all(is.finite(p[, "Est.Error"])), info = at)

    # the field's sd is at 0: the prediction is 0 at every length scale
    d0 <- d
    i <- d$g == "c"
    d0$y[i] <- d$y[i] - mean(d$y[i])
    zero <- suppressMessages(frm(f, data = d0))
    p <- expect_no_warning(fitted(zero, newdata = nd))
    expect_true(all(is.finite(p[, "Est.Error"])), info = at)
    expect_lt(max(abs(p[1:3, ])), 0.01)
  }
})

# iso = FALSE: a coordinate that is constant in a level leaves that
# coordinate's length scale undetermined, however many positions there are
test_that("a new value of a coordinate constant in a level has none either", {
  skip_on_cran()
  for (k in c(0, 3, 11)) {
    at <- paste("draw", k)
    d <- gp1_data(seq(1, 9, length.out = 12), k)
    d$z <- ifelse(d$g == "c", 1, rep_len(c(0.2, 1.4, 0.7, 2.1, 1.1), 42))
    fit <- suppressWarnings(suppressMessages(
      frm(y ~ 0 + gp(x, z, by = g, scale = FALSE, iso = FALSE), data = d)))
    # the last row is off the data in x by so much that its law is the
    # prior's at every length scale of z
    far <- 5 + 60 * exp(fit$estimates$theta[8L])
    nd <- data.frame(g = c("c", "c", "c", "a", "c"),
                     x = c(1, 4.2, 4.2, 4.2, far), z = c(1, 1, 1.3, 1.3, 2))
    p <- suppressWarnings(fitted(fit, newdata = nd))
    expect_identical(unname(is.nan(p[, "Est.Error"])),
                     c(FALSE, FALSE, TRUE, FALSE, FALSE), info = at)
  }
})

test_that("each prediction route finds the undetermined length scale", {
  skip_on_cran()
  set.seed(4)
  n <- c(80, 80, 40)
  d <- data.frame(g = rep(c("a", "b", "c"), n),
                  x = c(sample(seq(0, 5, 0.25), 160, TRUE), rep(2, 40)))
  eta <- 2 * sin(d$x) * c(a = 1, b = -1, c = 0)[d$g] + (d$g == "c") * 2.5
  d$o <- cut(eta + stats::rlogis(200), c(-Inf, -1, 1, Inf), labels = FALSE)
  d$y <- eta + stats::rnorm(200, 0, 0.3)
  d$w <- exp(d$y / 2)
  nd <- data.frame(g = c("c", "c", "a"), x = c(2, 3, 3))
  bad <- c(FALSE, TRUE, FALSE)
  fit_q <- function(...) suppressWarnings(suppressMessages(frm(...)))
  # category probabilities are differenced and not read from a design
  o <- fit_q(o ~ gp(x, by = g, scale = FALSE), data = d,
             family = cumulative())
  expect_warning(p <- fitted(o, newdata = nd), "does not determine")
  for (cat in 1:3) {
    expect_identical(unname(is.nan(p[, "Est.Error", cat])), bad)
  }
  # a mean that is not mu, a nonlinear body
  m <- fit_q(w ~ 0 + gp(x, by = g, scale = FALSE), data = d,
             family = lognormal())
  p <- suppressWarnings(fitted(m, newdata = nd))
  expect_identical(unname(is.nan(p[, "Est.Error"])), bad)
  b <- fit_q(bf(y ~ a + b * x, a ~ 0 + gp(x, by = g, scale = FALSE), b ~ 1,
                nl = TRUE), data = d)
  expect_identical(frm_lp_basis(b, newdata = nd)$se_nonest, bad)
  # and the curve and its derivative
  y1 <- fit_q(y ~ 0 + gp(x, by = g, scale = FALSE), data = d)
  cv <- suppressWarnings(frm_curve(y1, newdata = nd))
  expect_identical(is.nan(cv$.se), bad)
  dv <- suppressWarnings(frm_curve_deriv(y1, "x", newdata = nd[-1L, ]))
  expect_identical(is.nan(dv$.se), bad[-1L])
})

test_that("a level with one position still stops under scale = TRUE", {
  # brms's own stop: the coordinates cannot be scaled
  expect_error(frm(y ~ g + gp(x, by = g), data = gp1_data(c(5, 5, 5)),
                   dry_run = "frame"), "cannot be scaled", fixed = TRUE)
})

test_that("a level with three distinct positions still fits", {
  d <- gp1_data(c(4, 5, 6))
  fit <- suppressMessages(frm(bf(y ~ g + gp(x, by = g, scale = FALSE)),
                              data = d))
  expect_identical(fit$opt$convergence, 0L)
  # the value 0.87.1, which refused no level, reaches on these data too
  expect_equal(as.numeric(logLik(fit)), 11.9095504466, tolerance = 1e-8)
})
