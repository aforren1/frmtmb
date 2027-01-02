# A `us()` block of three terms whose covariance is singular at the
# maximum. The optimizer used to stop up to 1e-3 short in log-likelihood
# there, and the fit warned that standard errors were not available
# instead of naming the boundary.

singular3 <- function(seed, family = "gaussian") {
  set.seed(seed)
  g <- factor(rep(1:25, each = 12))
  z <- rnorm(300)
  z2 <- rnorm(300)
  b0 <- rnorm(25)
  b1 <- rnorm(25)
  eta <- if (family == "poisson") {
    b0[g] * (0.7 + 0.5 * z + 0.4 * z2)
  } else {
    0.7 * b0[g] + 0.5 * b1[g] * z + 0.3 * (b0[g] + b1[g]) * z2
  }
  y <- if (family == "poisson") {
    rpois(300, exp(0.5 + 0.6 * eta))
  } else {
    1 + eta + rnorm(300)
  }
  data.frame(g, z, z2, y)
}

conditions_of <- function(expr) {
  w <- m <- character()
  value <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, conditionMessage(c))
    invokeRestart("muffleWarning")
  }, message = function(c) {
    m <<- c(m, conditionMessage(c))
    invokeRestart("muffleMessage")
  })
  list(value = value, warnings = w, messages = m)
}

# the fixed effects' covariance given the variances, and their derivative
# in the outer parameters, from the marginal Gaussian model
gls3 <- function(d, p) {
  L <- diag(3)
  L[lower.tri(L)] <- p[5:7]
  L <- L / sqrt(rowSums(L^2)) * exp(p[2:4])
  S <- tcrossprod(L)
  A <- matrix(0, 3, 3)
  B <- numeric(3)
  for (i in split(seq_len(nrow(d)), d$g)) {
    Z <- cbind(1, d$z[i], d$z2[i])
    W <- solve(diag(exp(2 * p[1]), length(i)) + Z %*% S %*% t(Z))
    A <- A + t(Z) %*% W %*% Z
    B <- B + drop(t(Z) %*% W %*% d$y[i])
  }
  V <- solve(A)
  list(V = V, b = drop(V %*% B))
}

test_that("a singular three-term covariance is fitted and named", {
  skip_if_not_installed("lme4")
  # seed 2 is the one whose standard errors read rounding along the row
  for (seed in c(2, 5)) {
    d <- singular3(seed)
    r <- conditions_of(
      frm(y ~ z + z2 + (1 + z + z2 | g), data = d, REML = TRUE))
    expect_identical(r$warnings, character(0))
    expect_true(any(grepl("Boundary (singular) fit", r$messages,
                          fixed = TRUE)))
    f <- r$value
    m <- suppressMessages(suppressWarnings(lme4::lmer(
      y ~ z + z2 + (1 + z + z2 | g), d, REML = TRUE,
      control = lme4::lmerControl(
        calc.derivs = FALSE,
        optCtrl = list(xtol_abs = 1e-10, ftol_abs = 1e-12, maxeval = 5e4)))))
    expect_lt(as.numeric(logLik(m)) - as.numeric(logLik(f)), 2e-5)
    expect_gt(f$opt$us_edge[["gain"]], 0)

    p <- unname(f$opt$par)
    # row 3 is at its limit and adds nothing to the fixed effects'
    # variances; the other five outer parameters add their part
    J <- vapply(1:5, function(k) {
      h <- replace(numeric(7), k, 1e-4)
      (gls3(d, p + h)$b - gls3(d, p - h)$b) / 2e-4
    }, numeric(3))
    Vt <- sdr_of(f)$cov.fixed[1:5, 1:5]
    exact <- sqrt(diag(gls3(d, p)$V + J %*% Vt %*% t(J)))
    expect_equal(unname(sqrt(diag(as.matrix(vcov(f))))), exact,
                 tolerance = 5e-4)
  }
})

test_that("predictions of a singular three-term fit have standard errors", {
  r <- conditions_of(
    frm(y ~ z + z2 + (1 + z + z2 | g), data = singular3(2)))
  expect_identical(r$warnings, character(0))
  se <- as.numeric(frm_linpred(r$value, se.fit = TRUE)$se.fit)
  expect_true(all(is.finite(se) & se > 0))
})

test_that("a singular three-term covariance of counts is fitted", {
  skip_if_not_installed("lme4")
  d <- singular3(2, "poisson")
  r <- conditions_of(
    frm(y ~ z + z2 + (1 + z + z2 | g), data = d, family = poisson()))
  expect_identical(r$warnings, character(0))
  expect_true(any(grepl("Boundary (singular) fit", r$messages,
                        fixed = TRUE)))
  m <- suppressMessages(suppressWarnings(lme4::glmer(
    y ~ z + z2 + (1 + z + z2 | g), d, poisson())))
  expect_lt(as.numeric(logLik(m)) - as.numeric(logLik(r$value)), 2e-5)
})

test_that("an sd of 0 beside a singular covariance can be left", {
  # the maximum has the sd of `z` at exp(-5.3), 1.7e-3 above an sd of 0
  set.seed(1014)
  G <- sample(c(12, 20, 40), 1)
  g <- factor(rep(seq_len(G), each = 10))
  n <- length(g)
  z <- rnorm(n)
  z2 <- rnorm(n)
  z3 <- rnorm(n)
  r <- sample(1:2, 1)
  B <- matrix(rnorm(G * r), G) %*% matrix(rnorm(r * 4, 0, 0.6), r)
  y <- rpois(n, exp(0.5 + 0.5 * (B[g, 1] + B[g, 2] * z + B[g, 3] * z2)))
  r <- conditions_of(
    frm(y ~ z + z2 + (1 + z + z2 | g), data = data.frame(g, z, z2, y),
        family = poisson(), control = frmtmb_control(starts = 0)))
  expect_identical(r$warnings, character(0))
  expect_lt(r$value$opt$objective, 191.27935)
  expect_gt(r$value$opt$par[[5]], -7)
})

test_that("a stop far out along its rows is climbed from inside", {
  # At rows of 1200 and 1e4 the objective is rounding: 0.024 below the
  # minimum with one BLAS, 1.6e-3 above it with another. At 300 and 1000 it
  # repeats, 0.012 short, and a run that starts there has both rows on its
  # bound and does not move.
  f <- suppressMessages(
    frm(y ~ z + z2 + (1 + z + z2 | g), data = singular3(2, "poisson"),
        family = poisson(), control = frmtmb_control(starts = 0)))
  fn <- function(p) as.numeric(f$obj$fn(p))
  best <- f$opt$objective
  rows <- list(c(1200, 1e4), c(300, 1000))
  for (k in 1:2) {
    far <- f
    far$opt$us_edge <- NULL
    far$opt$par[7:9] <- c(rows[[k]][1], rows[[k]][2] * f$opt$par[8:9] /
                            max(abs(f$opt$par[8:9])))
    far$opt$objective <- fn(far$opt$par)
    if (k == 1L) {
      expect_gt(us_edge_spread(fn, far$opt$par), conv_at_max_tol)
      far$opt$objective <- fn(far$opt$par)
    }
    o <- us_edge_refit(far, frmtmb_control(), list(lower = -Inf, upper = Inf))
    expect_lt(abs(o$objective - best), 2e-5)
    # a stop of the user's own stays, and is not trusted
    o <- us_edge_refit(far, frmtmb_control(optimizer = "optim"),
                       list(lower = -Inf, upper = Inf))
    expect_identical(o$par, far$opt$par)
    expect_gt(o$us_edge[["left"]], 1e-3)
  }
})

test_that("a column far from zero does not change the fit", {
  # a shift of `z` is the same model. Beside a year the rows are far out
  # at an ordinary maximum and the objective in these units is rounding:
  # refitted there, the fit ended 1e-3 to 6e-3 short
  d <- singular3(2)
  fit <- function(d) {
    conditions_of(frm(y ~ z + z2 + (1 + z + z2 | g), data = d, REML = TRUE))
  }
  at0 <- fit(d)$value
  near <- fit(transform(d, z = z + 3))
  expect_identical(near$warnings, character(0))
  expect_true(any(grepl("Boundary (singular) fit", near$messages,
                        fixed = TRUE)))
  expect_lt(abs(near$value$opt$objective - at0$opt$objective), 2e-5)
  year <- fit(transform(d, z = z + 2000))$value
  expect_null(year$opt$us_edge)
  sds <- function(f) {
    exp(unname(f$opt$par[names(f$opt$par) == "theta"][2:3]))
  }
  expect_equal(sds(year), sds(at0), tolerance = 2e-3)
})

test_that("an ordinary three-term covariance is not refitted", {
  set.seed(1)
  g <- factor(rep(1:30, each = 12))
  z <- rnorm(360)
  z2 <- rnorm(360)
  y <- 1 + rnorm(30)[g] + rnorm(30)[g] * z + rnorm(30)[g] * z2 + rnorm(360)
  r <- conditions_of(frm(y ~ z + z2 + (1 + z + z2 | g),
                         data = data.frame(g, z, z2, y)))
  expect_identical(r$warnings, character(0))
  expect_null(r$value$opt$us_edge)
  expect_length(us_edge_blocks(r$value, list()), 0)
})

test_that("a stop of the user's own is measured, not moved", {
  # 9e-5 short: the boundary alone would hide it
  r <- conditions_of(
    frm(y ~ z + z2 + (1 + z + z2 | g), data = singular3(5), REML = TRUE,
        control = frmtmb_control(optCtrl = list(iter.max = 45))))
  e <- r$value$opt$us_edge
  expect_identical(e[["gain"]], 0)
  expect_gt(e[["left"]], 2e-5)
  expect_gt(length(r$warnings), 0)
  expect_false(us_edge_at_max(r$value))
})

test_that("a collapsed component's leftover is cut, and only that", {
  # rows 2 and 3 near their limit, with 1.9 left in column 2
  par <- c(0, 0, 0, 200, 200, 1.9)
  bk <- list(list(pos = 1:6, d = 3L))
  expect_equal(us_edge_collapse(par, bk), c(0, 0, 0, 200, 200, 0))
  far <- us_edge_collapse(par, bk, share = 1 / 2000)
  expect_equal(diag(us_chol_L(far[4:6], 3L))[2:3], rep(1 / 2000, 2))
  inside <- c(0, 0, 0, 0.5, 200, 1.9)
  expect_identical(us_edge_collapse(inside, bk), inside)
})
