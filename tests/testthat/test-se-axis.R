# The standard-error check measures a row again by the objective where
# the finite-difference outer Hessian does not resolve its diagonal
# (se_axis_remeasure()), and the readers that follow it say what they
# cannot give.

# A cumulative REML design of x..x^7 without an intercept column, x in
# [1, 2], so the first threshold trades off with the coefficients and its
# curvature, about 1.5e-9, is below the noise of the differences. `k`
# moves the covariate by a few ulps
axis_data <- function(K, grp, seed, k = 0L) {
  set.seed(seed)
  d <- data.frame(x = stats::runif(300, 1, 2),
                  g = factor(rep(seq_len(30), length.out = 300)))
  u <- stats::rnorm(30, 0, 0.5)[d$g]
  cuts <- if (K == 2) c(-Inf, 0.4, Inf) else c(-Inf, 0, 0.8, Inf)
  d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u) + stats::rlogis(300), cuts,
                     labels = c("lo", "mid", "hi")[seq_len(K)]),
                 ordered = TRUE)
  d$x <- d$x * (1 + 2e-15 * k)
  for (j in 1:7) d[[paste0("x", j)]] <- d$x^j
  d
}

axis_formula <- function(grp) {
  stats::as.formula(paste("yc ~", paste(paste0("x", 1:7), collapse = " + "),
                          if (grp) "+ (1 | g)"))
}

# The same REML fit in RTMB, the coefficients inner on an orthonormal
# basis of the design and the group effects inner, at the package's outer
# estimates `at` (thresholds, then the log sd): the marginal SE of every
# coefficient, from solve() of sdreport()'s joint precision. The outer
# Hessian is differenced over `step`, a share of each outer parameter's
# standard error: sdreport()'s own step of 1e-3 against a threshold whose
# standard error is 2.8e4 read the curvature up to 1.5 percent off, and
# the reference with it
axis_reference <- function(d, K, grp, at, step) {
  X <- as.matrix(d[, paste0("x", 1:7)])
  qx <- qr(X)
  Qx <- qr.Q(qx)
  y <- as.integer(d$yc)
  gi <- as.integer(d$g)
  I1 <- as.numeric(y == 1)
  I2 <- as.numeric(y == 2)
  I3 <- as.numeric(y == 3)
  pars <- list(a1 = 0)
  if (K == 3) pars$a2 <- 0
  if (grp) pars$theta <- log(0.4)
  pars$gamma <- rep(0, 7)
  if (grp) pars$b <- rep(0, 30)
  nll <- function(p) {
    RTMB::getAll(p)
    eta <- drop(Qx %*% gamma)
    if (grp) eta <- eta + b[gi]
    # In log space: the raw threshold is -1.5e3 to 4.4e4, so from the
    # inner start (gamma = 0) a probability rounds to 0 and its log is not
    # finite
    z <- a1 - eta
    lo <- function(x) RTMB::logspace_add(0 * x, -x)
    out <- if (K == 2) {
      sum(I1 * lo(z) + (1 - I1) * lo(-z))
    } else {
      z2 <- z + exp(a2)
      sum(I1 * lo(z) + I2 * (lo(z2) + lo(-z) - log(1 - exp(-exp(a2)))) +
            I3 * lo(-z2))
    }
    if (grp) out <- out - sum(RTMB::dnorm(b, 0, exp(theta), log = TRUE))
    out
  }
  obj <- RTMB::MakeADFun(nll, pars, random = c("gamma", if (grp) "b"),
                         silent = TRUE)
  slope <- function(i, h) {
    e <- replace(numeric(length(at)), i, h)
    (as.numeric(obj$gr(at + e)) - as.numeric(obj$gr(at - e))) / (2 * h)
  }
  H <- vapply(seq_along(at), function(i) {
    (4 * slope(i, step[i] / 2) - slope(i, step[i])) / 3
  }, numeric(length(at)))
  H <- matrix(H, length(at))
  obj$fn(at)
  rp <- RTMB::sdreport(obj, par.fixed = at, hessian.fixed = (H + t(H)) / 2,
                       getJointPrecision = TRUE)
  V <- as.matrix(solve(rp$jointPrecision))
  ig <- which(names(obj$env$last.par) == "gamma")
  Ri <- backsolve(qr.R(qx), diag(7))
  Vb <- matrix(0, 7, 7)
  Vb[qx$pivot, qx$pivot] <- Ri %*% V[ig, ig] %*% t(Ri)
  sqrt(diag(Vb))
}

# Over 20 ulp draws: nothing is lost and every coefficient SE is within
# 1e-3 of the reference's marginal one at the package's estimates
axis_check <- function(K, grp, seed) {
  for (k in 0:19) {
    d <- axis_data(K, grp, seed, k)
    fit <- frm(axis_formula(grp), data = d, family = cumulative(),
               REML = TRUE)
    expect_length(sdr_of(fit)$se_lost, 0L)
    th <- fit$opt$par
    o <- c(which(names(th) == "tau_raw"), which(names(th) == "theta"))
    V <- suppressWarnings(vcov(fit, full = TRUE))
    ref <- axis_reference(d, K, grp, unname(th[o]),
                          0.04 * sqrt(unname(diag(V))[o]))
    se <- unname(summary(fit)$fixed[paste0("x", 1:7), "Est.Error"])
    expect_lt(max(abs(se / ref - 1)), 1e-3)
  }
}

test_that("a threshold that is the only outer parameter is measured", {
  skip_on_cran()
  # The threshold's row has no off-diagonal entry to measure its noise
  # by, and its diagonal is below tier 3's floor for an empty row: it was
  # lost "flat" on every draw, and every coefficient's SE with it
  axis_check(2, FALSE, 1)
})

test_that("a threshold beside a log sd is measured on every draw", {
  skip_on_cran()
  # Judged against the largest diagonal (the log sd's, 2.8e-2) the
  # threshold's noise was too large a share to ask, so rounding decided
  # whether it was lost: 14 of these 20 draws were
  axis_check(2, TRUE, 2)
})

test_that("a cross term judged on its own scale keeps a good diagonal", {
  skip_on_cran()
  # The row's largest entry is its cross term with the second threshold,
  # which moved by 1.2 percent between the step and its half while the
  # diagonal agreed within 1e-4; judged against the row's largest entry
  # the measurement was refused and the threshold lost on every draw
  axis_check(3, FALSE, 3)
})

# A mock fit whose objective along its first axis is `fn` and along the
# second is 25 x^2, with a finite-difference Hessian that does not
# resolve the first diagonal
axis_mock <- function(fn, gr) {
  env <- new.env()
  env$last.par <- c(0, 0)
  list(opt = list(par = c(a = 0, b = 0)),
       obj = list(fn = fn, gr = gr, env = env),
       control = list(grad_tol = 1e-3))
}

test_that("a secant that agrees at the step and its half is not taken", {
  H <- matrix(c(1e-9, 0, 0, 50), 2)
  E <- matrix(c(0, 1e-7, 1e-7, 0), 2)
  C <- 3e-9
  # C x^2 / 2 - A (1 - cos(kappa x)) with period 2048: the probe's step
  # (4096) and half step land on whole periods and read C, twice the
  # curvature at the estimate; the quarter step lands on a half period
  kap <- 2 * pi / 2048
  A <- C / (2 * kap^2)
  f1 <- function(x) C * x[1]^2 / 2 - A * (1 - cos(kap * x[1])) + 25 * x[2]^2
  g1 <- function(x) c(C * x[1] - A * kap * sin(kap * x[1]), 50 * x[2])
  expect_null(se_axis_remeasure(axis_mock(f1, g1), H, E))
  # the absent case: a quadratic is measured, to rounding
  f2 <- function(x) C * x[1]^2 / 2 + 25 * x[2]^2
  g2 <- function(x) c(C * x[1], 50 * x[2])
  ax <- se_axis_remeasure(axis_mock(f2, g2), H, E)
  expect_lt(abs(ax$H[1, 1] / C - 1), 1e-6)
})

# A mock fit of three parameters at 0 whose objective is `fn`
axis_mock3 <- function(fn, gr) {
  list(obj = list(fn = fn, gr = gr, env = new.env()),
       opt = list(par = c(p1 = 0, p2 = 0, p3 = 0)),
       control = list(grad_tol = 1e-3))
}

axis_se <- function(H) sqrt(diag(solve(H)))

test_that("measured rows are taken only where their SEs hold", {
  # Row 1 has a curvature of 1e-8 and correlations of 0.7 with each of
  # rows 2 and 3 (-0.01 between them), so it is 0.99 correlated with the
  # two jointly. A term c x1^3 (x2 + x3), zero at the estimate, adds
  # c s^2 to each secant cross term at the step. Judged pair by pair the
  # row was taken, and every SE came out 1.94 times the true one
  R <- matrix(c(1, 0.7, 0.7, 0.7, 1, -0.01, 0.7, -0.01, 1), 3)
  D <- diag(c(1e-4, 1, 1))
  A <- D %*% R %*% D
  cc <- 2.5e-13
  fn <- function(x) 0.5 * sum(x * (A %*% x)) + cc * x[1]^3 * (x[2] + x[3])
  gr <- function(x) {
    g <- drop(A %*% x)
    g[1] <- g[1] + 3 * cc * x[1]^2 * (x[2] + x[3])
    g[2:3] <- g[2:3] + cc * x[1]^3
    g
  }
  H <- A
  H[1, 1] <- 3e-8
  E <- matrix(1e-9, 3, 3)
  diag(E) <- 0
  ax <- se_axis_remeasure(axis_mock3(fn, gr), H, E)
  ok <- is.null(ax) || max(abs(axis_se(ax$H) / axis_se(A) - 1)) < 1e-2
  expect_true(ok)
  # the absent case: the same rows without the cubic term are taken, and
  # give the true SEs
  fq <- function(x) 0.5 * sum(x * (A %*% x))
  gq <- function(x) drop(A %*% x)
  ax <- se_axis_remeasure(axis_mock3(fq, gq), H, E)
  expect_identical(attr(ax$H, "remeasured"), 1L)
  expect_lt(max(abs(axis_se(ax$H) / axis_se(A) - 1)), 1e-6)
})

test_that("two weak rows that see each other are both measured", {
  # Rows 1 and 2 have a curvature of 1e-8 each and a correlation of 0.3;
  # the objective is quadratic, so every secant is exact. Judged against
  # the other row's noisy diagonal, row 1 was refused and the SEs came out
  # 0.69 of the true ones
  R <- matrix(c(1, 0.3, 0, 0.3, 1, 0, 0, 0, 1), 3)
  D <- diag(c(1e-4, 1e-4, 1))
  A <- D %*% R %*% D
  fn <- function(x) 0.5 * sum(x * (A %*% x))
  gr <- function(x) drop(A %*% x)
  H <- A
  H[1, 1] <- 2e-8
  H[2, 2] <- 1e-11
  E <- matrix(1e-9, 3, 3)
  diag(E) <- 0
  ax <- se_axis_remeasure(axis_mock3(fn, gr), H, E)
  expect_identical(attr(ax$H, "remeasured"), 1:2)
  expect_lt(max(abs(axis_se(ax$H) / axis_se(A) - 1)), 1e-6)
})

test_that("a Hessian rough throughout is not asked", {
  # no row resolved to 1e4 times its noise: the objective is not called
  calls <- new.env()
  calls$n <- 0L
  f <- function(x) {
    calls$n <- calls$n + 1L
    sum(x^2)
  }
  g <- function(x) {
    calls$n <- calls$n + 1L
    2 * x
  }
  H <- matrix(c(1e-3, 0, 0, 2), 2)
  E <- matrix(c(0, 0.01, 0.01, 0), 2)
  expect_null(se_axis_remeasure(axis_mock(f, g), H, E))
  expect_identical(calls$n, 0L)
  # the absent case: the same rows with the second resolved are asked
  E2 <- E * 1e-3
  ax <- se_axis_remeasure(axis_mock(f, g), H, E2)
  expect_gt(calls$n, 0L)
  expect_lt(abs(ax$H[1, 1] / 2 - 1), 1e-6)
})

test_that("diagnose() reports the Hessian the standard errors read", {
  skip_on_cran()
  # The first threshold is measured again by the objective. sdreport()'s
  # pdHess is of the differences it replaced, and diagnose() printed
  # "Hessian positive definite: FALSE" beside finite standard errors
  for (k in 0:19) {
    fit <- frm(axis_formula(TRUE), data = axis_data(3, TRUE, 1, k),
               family = cumulative(), REML = TRUE)
    out <- utils::capture.output(dg <- diagnose(fit))
    expect_identical(dg$remeasured, "tau_raw_1")
    expect_true(dg$pdHess)
    expect_true(any(grepl("row of tau_raw_1 measured again", out,
                          fixed = TRUE)))
  }
})

test_that("a repair that cannot reach the inner block says so", {
  skip_on_cran()
  # The check measured the threshold again, so the joint precision's
  # inverse holds the Hessian it replaced. Where joint_cov_repair() cannot
  # invert the inner block, summary(), vcov() and fitted() read that
  # inverse in silence (coefficient SEs 0.85 to 0.96 relative off on this
  # design); they give NaN and say why
  fit <- frm(axis_formula(TRUE), data = axis_data(3, TRUE, 1),
             family = cumulative(), REML = TRUE)
  expect_false(is.null(sdr_of(fit)$cov_fixed_prop))
  local_mocked_bindings(joint_cov_repair = function(...) NULL,
                        .package = "frmtmb")
  why <- "inner block of the joint precision does not invert"
  quiet <- "a product such as a' V a"
  sm <- allow_warnings(summary(fit), c(why, quiet), require = why)
  expect_true(all(is.nan(sm$fixed[paste0("x", 1:7), "Est.Error"])))
  v <- allow_warnings(vcov(fit), c(why, quiet))
  expect_true(all(is.nan(diag(v))))
  fi <- allow_warnings(fitted(fit), why, require = why)
  expect_true(all(is.na(fi[, "Est.Error", ])))
})

# A cumulative REML design of x..x^5 with (1 | g) whose group log sd runs
# to -354.9, where its Hessian row overflows
cum5_data <- function(seed, k, f_effect) {
  set.seed(seed)
  d <- data.frame(x = stats::runif(300, 1, 2),
                  g = factor(rep(1:30, length.out = 300)))
  if (f_effect) {
    d$f <- factor(rep(c("a", "b"), length.out = 300))
    eta <- sin(3 * d$x) + stats::rnorm(30, 0, 0.5)[d$g] +
      0.3 * (d$f == "b")
    # a draw for a gaussian response this design does not model, kept so
    # that the categories, and so the log sd's run to -354.9, are these
    invisible(stats::rnorm(300, 0, 0.3))
  } else {
    eta <- sin(3 * d$x)
  }
  d$yc <- factor(cut(0.8 * eta + stats::rlogis(300), c(-Inf, 0, 0.8, Inf),
                     labels = c("lo", "mid", "hi")), ordered = TRUE)
  d$x <- d$x * (1 + 2e-15 * k)
  for (j in 1:5) d[[paste0("x", j)]] <- d$x^j
  d
}

test_that("a group sd whose row overflows at zero is a boundary", {
  skip_on_cran()
  # The log sd runs to -354.9, its row is not finite, and the check
  # called it "nonfinite": predict() then drew at the estimates alone,
  # where a boundary holds the sd at zero and draws the rest
  for (k in 0:19) {
    fit <- allow_boundary(frm(yc ~ x1 + x2 + x3 + x4 + x5 + (1 | g),
                              data = cum5_data(2, k, TRUE),
                              family = cumulative(), REML = TRUE))
    lost <- sdr_of(fit)$se_lost
    expect_identical(names(lost), "theta_1")
    expect_identical(unname(lost), "boundary")
    set.seed(9)
    pr <- predict(fit, newdata = fit$data[1:6, ], ndraws = 100)
    expect_true(all(is.finite(pr)))
  }
})

test_that("fitted() says why every standard error of a short stop is NaN", {
  skip_on_cran()
  # The fit stops at the evaluation limit with its log sd at -354.9 and
  # a Newton step still to gain; every outer parameter is lost
  # ("nocurv"), and fitted() gave NaN in every entry with no warning of
  # its own. Whether a draw stops short is rounding's choice, so each draw
  # is asked only that a missing standard error is said; the next test
  # builds the missing covariance outright
  conv <- "Optimizer did not report convergence"
  why <- "read a parameter whose variance the curvature where the fit"
  for (k in 0:19) {
    fit <- allow_warnings(frm(yc ~ x1 + x2 + x3 + x4 + x5 + (1 | g),
                              data = cum5_data(1, k, FALSE),
                              family = cumulative(), REML = TRUE), conv)
    w <- new.env()
    fi <- withCallingHandlers(fitted(fit), warning = function(x) {
      w$all <- c(w$all, conditionMessage(x))
      invokeRestart("muffleWarning")
    })
    if (anyNA(fi[, "Est.Error", ])) {
      expect_true(any(grepl(why, w$all, fixed = TRUE)))
    } else {
      expect_length(w$all, 0L)
    }
  }
})

test_that("fitted() warns where the covariance it propagates is not finite", {
  # The ordinal fitted() route (fit_fd_se()) returned no standard error
  # in silence where the covariance was not finite. Here it is made so
  # outright, on a fit with nothing lost
  set.seed(4)
  d <- data.frame(x = stats::rnorm(120))
  d$yc <- factor(cut(d$x + stats::rlogis(120), c(-Inf, -0.5, 0.5, Inf),
                     labels = c("lo", "mid", "hi")), ordered = TRUE)
  fit <- frm(yc ~ x, data = d, family = cumulative())
  orig <- fit_draw_space
  local_mocked_bindings(fit_draw_space = function(fit) {
    ds <- orig(fit)
    ds$V[] <- NaN
    ds
  }, .package = "frmtmb")
  w <- new.env()
  fi <- withCallingHandlers(fitted(fit),
                            frmtmb_se_lost_prediction = function(x) {
                              w$n <- (w$n %||% 0L) + 1L
                              invokeRestart("muffleWarning")
                            })
  expect_true(all(is.na(fi[, "Est.Error", ])))
  expect_gte(w$n, 1L)
})

# Bernoulli responses with a latent ar(t, g, cov = TRUE) that runs to its
# limit: ar[1] at 1, where the latent is one value per group and the data
# read as (1 | g)
ar_limit_data <- function(which) {
  if (which == "osa") {
    set.seed(1)
    d <- data.frame(x = stats::rnorm(200),
                    g = factor(rep(1:20, each = 10)))
    d$t <- rep(1:10, 20)
    d$bin <- stats::rbinom(200, 1, stats::plogis(
      0.2 + 0.4 * d$x + stats::rnorm(20, 0, 0.6)[d$g]))
    return(d)
  }
  set.seed(167)
  d <- expand.grid(t = 1:5, g = factor(1:30))
  d <- d[order(d$g, d$t), ]
  d$x <- stats::rnorm(nrow(d))
  e <- as.vector(replicate(30, stats::arima.sim(list(ar = 0.5), 5,
                                                sd = 0.5)))
  eta <- 0.8 + 0.4 * d$x + e
  # a draw for a count response this design does not model, kept so that
  # the binary response, and so the run to the limit, are these
  invisible(stats::rpois(nrow(d), exp(eta)))
  d$bin <- stats::rbinom(nrow(d), 1, stats::plogis(eta - 0.8))
  d
}

test_that("a latent ar at its limit keeps the fitted values' SEs", {
  skip_on_cran()
  # The one flat direction trades sderr against ar[1] at a fixed marginal
  # sd, which no fitted value reads. Lost as a direction through both
  # parameters, it took every in-sample fitted() standard error (200 of
  # 200 rows); held at the limit, as the boundary message says, they are
  # the (1 | g) model's
  said <- c("did not report convergence", "is biased on this response")
  for (which in c("osa", "lrb")) {
    d <- ar_limit_data(which)
    fa <- allow_warnings(frm(bin ~ x + ar(t, g, cov = TRUE),
                             family = bernoulli(), data = d), said)
    fg <- frm(bin ~ x + (1 | g), family = bernoulli(), data = d)
    a <- fitted(fa)[, "Est.Error"]
    b <- fitted(fg)[, "Est.Error"]
    expect_lt(max(abs(a / b - 1)), 1e-2)
    nd <- data.frame(t = 1:5, g = factor(rep("new", 5L)), x = 0)
    an <- fitted(fa, newdata = nd, allow_new_levels = TRUE)[, "Est.Error"]
    bn <- fitted(fg, newdata = nd, allow_new_levels = TRUE)[, "Est.Error"]
    expect_lt(max(abs(an / bn - 1)), 1e-2)
  }
})
