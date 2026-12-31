# frm_bootstrap(type = "rows"): rows sampled with replacement and refitted
# (R/boot-rows.R).

boot_rows_data <- function(n = 60) {
  set.seed(8)
  d <- data.frame(x = stats::rnorm(n), z = stats::runif(n),
                  f = factor(sample(c("a", "b", "c"), n, TRUE)),
                  g = factor(rep(1:6, length.out = n)), t = seq_len(n))
  d$y <- 1 + d$x + stats::rnorm(n) * exp(d$x / 2)
  d
}

# the rows the bootstrap draws from `seed`
boot_rows_index <- function(n, nsim, seed) {
  set.seed(seed)
  lapply(seq_len(nsim), function(i) sample.int(n, n, replace = TRUE))
}

test_that("each draw is the fit to its rows", {
  d <- boot_rows_data()
  for (fo in list(y ~ x + f, y ~ x * f, y ~ stats::poly(x, 2) + f)) {
    fit <- frm(fo, data = d)
    b <- frm_bootstrap(fit, nsim = 6, seed = 2, type = "rows")
    X <- stats::model.matrix(stats::lm(fo, data = d))
    want <- t(vapply(boot_rows_index(60, 6, 2), function(i) {
      stats::lm.fit(X[i, , drop = FALSE], d$y[i])$coefficients
    }, numeric(ncol(X))))
    expect_true(all(b$converged))
    expect_equal(unname(b$t[, seq_len(ncol(X))]), unname(want),
                 tolerance = 1e-4)
  }
  expect_identical(b$type, "rows")
  expect_output(print(b), "Bootstrap of the rows: 6 refits")
})

test_that("the draws of a quantile regression are quantreg's", {
  skip_if_not_installed("quantreg")
  d <- boot_rows_data()
  fit <- suppressWarnings(frm(bf(y ~ x, quantile = 0.8), data = d,
                              family = asym_laplace()))
  b <- frm_bootstrap(fit, nsim = 8, seed = 3, type = "rows")
  want <- t(vapply(boot_rows_index(60, 8, 3), function(i) {
    suppressWarnings(stats::coef(quantreg::rq(y ~ x, 0.8, data = d[i, ])))
  }, numeric(2)))
  expect_true(all(b$converged))
  # the check sum, not the coefficients: a resample can have a segment of
  # solutions
  rho <- function(cf, i) {
    r <- d$y[i] - cf[1L] - cf[2L] * d$x[i]
    sum(r * (0.8 - (r < 0)))
  }
  idx <- boot_rows_index(60, 8, 3)
  expect_equal(vapply(1:8, function(k) rho(b$t[k, ], idx[[k]]), 0),
               vapply(1:8, function(k) rho(want[k, ], idx[[k]]), 0),
               tolerance = 1e-8)
})

test_that("the rows keep their spread where the model's sd is wrong", {
  skip_on_cran()
  # the errors' sd grows with x, so the model's own standard error of the
  # slope is too small; White's sandwich is the reference
  set.seed(1)
  n <- 200
  d <- data.frame(x = stats::rnorm(n))
  d$y <- stats::rnorm(n) * exp(0.8 * d$x)
  fit <- frm(y ~ x, data = d)
  r <- stats::resid(stats::lm(y ~ x, data = d))
  xc <- d$x - mean(d$x)
  hc0 <- sqrt(sum(xc^2 * r^2)) / sum(xc^2)
  se <- stats::sd(frm_bootstrap(fit, nsim = 200, seed = 21,
                                type = "rows")$t[, "x"])
  expect_lt(abs(se / hc0 - 1), 0.25)
  wald <- sqrt(vcov(fit)["x", "x"])
  expect_gt(se, 1.3 * wald)
  par <- stats::sd(frm_bootstrap(fit, nsim = 200, seed = 21)$t[, "x"])
  expect_lt(abs(par / wald - 1), 0.25)
})

test_that("a resample without a level is an NA draw", {
  d <- boot_rows_data(40)
  # two rows of the reference level, whose loss would leave coefficients
  # of the same names and another meaning
  d$f <- factor(c("a", "a", rep(c("b", "c"), 19)))
  fit <- frm(y ~ f, data = d)
  b <- frm_bootstrap(fit, nsim = 30, seed = 1, type = "rows")
  gone <- !vapply(boot_rows_index(40, 30, 1), function(i) any(i <= 2), NA)
  expect_true(any(gone) && !all(gone))
  expect_identical(!stats::complete.cases(b$t), gone)
  expect_identical(b$converged, !gone)
})

test_that("confint() and hypothesis() pass the type on", {
  d <- boot_rows_data()
  fit <- frm(y ~ x, data = d)
  b <- frm_bootstrap(fit, nsim = 20, seed = 5, type = "rows")
  ci <- confint(fit, method = "boot", nsim = 20, seed = 5, type = "rows")
  expect_equal(ci["x", ], confint(b)["x", ])
  h <- hypothesis(fit, "x = 0", method = "boot", nsim = 20, seed = 5,
                  type = "rows")
  expect_equal(h$hypothesis$Est.Error, stats::sd(b$t[, "x"]))
  expect_error(frm_bootstrap(fit, nsim = 2, type = "cases"), "`type`")
  expect_error(frm_bootstrap(fit, nsim = 2, type = "rows", re_formula = NA),
               "re_formula")
})

test_that("rows that are not independent are refused", {
  d <- boot_rows_data()
  no <- function(fo, what, ...) {
    fit <- suppressMessages(suppressWarnings(frm(fo, data = d, ...)))
    expect_error(frm_bootstrap(fit, nsim = 2, type = "rows"), what,
                 fixed = TRUE, class = "frmtmb_boot_rows")
  }
  no(bf(y ~ x + (1 | g)), "the rows of one level of 1 | g")
  no(bf(y ~ x, sigma ~ (1 | g)), "the rows of one level of sigma: 1 | g")
  no(bf(y ~ s(g, bs = "re")), "the rows of one level of s(g)")
  no(bf(y ~ gp(x, k = 5)), "the field gp(x, k = 5)")
  no(bf(y ~ x + ar(t)), "the term ar(t)")
  no(bf(y ~ x + cosy(gr = g)), "the term cosy(gr = g)")
  no(bf(y ~ me(x, z)), "a me() or mi() term")
  d$y <- d$y + 6 * (as.integer(d$g) > 3)
  no(bf(y ~ x), "joint over groups of rows",
     family = mixture(gaussian, gaussian, groups = ~g))
  mv <- frm(bf(y ~ x) + bf(z ~ x) + set_rescor(FALSE), data = d)
  expect_error(frm_bootstrap(mv, nsim = 2, type = "rows"), "univariate")
})

test_that("the addition terms and the bases go with their rows", {
  skip_on_cran()
  d <- boot_rows_data()
  d$w <- rep(1:3, 20)
  d$cn <- ifelse(d$y > 2, "right", "none")
  d$o <- ordered(findInterval(d$y, c(0, 1, 2)))
  b <- frm_bootstrap(frm(y | weights(w) ~ x, data = d), nsim = 4, seed = 6,
                     type = "rows")
  want <- vapply(boot_rows_index(60, 4, 6), function(i) {
    stats::lm.wfit(cbind(1, d$x[i]), d$y[i], d$w[i])$coefficients[2L]
  }, 0)
  expect_equal(unname(b$t[, "x"]), want, tolerance = 1e-4)
  for (a in list(list(bf(y | cens(cn) ~ x)),
                 list(bf(o ~ x), family = cumulative()),
                 list(bf(y ~ s(x, k = 5))))) {
    fit <- suppressWarnings(suppressMessages(
      do.call(frm, c(a, list(data = d)))))
    b <- frm_bootstrap(fit, nsim = 4, seed = 6, type = "rows")
    expect_true(all(b$converged) && !anyNA(b$t))
  }
})
