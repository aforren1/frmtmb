# brmsfamily("com_poisson") is brms 2.24.0's com_poisson (brms#1927,
# #1938): the mass of a count y is proportional to (mu^y / y!)^shape, so
# mu is a location near the mode and not the mean. frmtmb 0.86.0 had no
# such family: brmsfamily("com_poisson") gave its compois(), the mean
# form of RTMB::dcompois2(), with dispersion nu; brms 2.23.0's Stan side
# fitted a third parameterization. The references here are sums over a
# support far longer than the mass reaches, which share nothing with the
# code under test.

cmp_ref <- function(mu, shape, K = 4000L) {
  y <- 0:K
  lw <- shape * (y * log(mu) - lgamma(y + 1))
  m <- max(lw)
  lz <- m + log(sum(exp(lw - m)))
  lp <- lw - lz
  list(y = y, lp = lp, logZ = lz, mean = sum(y * exp(lp)),
       var = sum((y - sum(y * exp(lp)))^2 * exp(lp)))
}
cmp_lse <- function(v) max(v) + log(sum(exp(v - max(v))))
cmp_dp <- function(mu, shape) list(mu = mu, shape = shape)

test_that("com_poisson has brms's dpars and the mode parameterization", {
  fam <- brmsfamily("com_poisson")
  expect_identical(fam$dpars, c("mu", "shape"))
  # outside RTMB's Laplace region (mu > 100, mu * shape > 200), where
  # its normalizing constant is a series
  for (mu in c(0.5, 2, 20, 90)) for (s in c(0.3, 1, 3)) {
    r <- cmp_ref(mu, s)
    y <- unique(round(c(0, 1, mu, 2 * mu + 5)))
    expect_equal(fam$lpdf(y, cmp_dp(mu, s), list()), r$lp[y + 1],
                 tolerance = 1e-10, info = paste(mu, s))
  }
  # inside it the constant is RTMB's Laplace approximation, too large by
  # up to 2e-6 on the log scale (dev/compois-findings.md)
  r <- cmp_ref(150, 3)
  d <- fam$lpdf(150, cmp_dp(150, 3), list()) - r$lp[151]
  expect_lt(abs(d), 1e-5 * abs(r$logZ))
})

test_that("com_poisson's mean is the mean of its own mass function", {
  fam <- brmsfamily("com_poisson")
  # mu = 3, shape = 2 has mean 2.737, which 0.86.0 reported as 3; the
  # last three pairs are in brms's asymptotic region
  for (p in list(c(3, 2), c(3, 0.3), c(0.5, 0.3), c(20, 3), c(90, 1.5),
                 c(700, 0.3), c(1000, 3), c(200, 1))) {
    r <- cmp_ref(p[1], p[2])
    expect_equal(fam$post$mean_fn(cmp_dp(p[1], p[2]), list()), r$mean,
                 tolerance = 1e-10, info = paste(p, collapse = " "))
  }
  # vectorized over draws and rows, dimensions kept, and no mean outside
  # the support
  m <- matrix(c(0.5, 2, 1000, 500), 2)
  s <- matrix(c(0.2, 30, 0.6, 10), 2)
  got <- frmtmb:::com_poisson_mean(m, s)
  expect_identical(dim(got), dim(m))
  expect_equal(as.vector(got),
               mapply(function(a, b) cmp_ref(a, b)$mean, m, s),
               tolerance = 1e-10)
  expect_true(all(is.nan(
    frmtmb:::com_poisson_mean(c(-1, 2, 2), c(1, 0, Inf)))))
})

test_that("com_poisson's draws follow its mass function", {
  fam <- brmsfamily("com_poisson")
  set.seed(1927)
  for (p in list(c(3, 2), c(3, 0.3), c(20, 3))) {
    r <- cmp_ref(p[1], p[2])
    y <- fam$sim(cmp_dp(p[1], p[2]), list(), 40000)
    # the mean of the draws within 5 of its own standard errors
    expect_lt(abs(mean(y) - r$mean) / sqrt(r$var / length(y)), 5,
              label = paste(p, collapse = " "))
  }
})

test_that("com_poisson's CDF and survivor are the sums of its masses", {
  # brms 2.24.0's cases (tests.com_poisson.R, brms#1938): broad,
  # concentrated, Poisson and asymptotic, with q from below the mode to
  # above it
  cases <- list(c(0.05, 0.05), c(0.5, 0.2), c(1.5, 1), c(2, 30),
                c(2.5, 100), c(10, 0.6), c(1000, 0.6), c(1000, 5))
  for (p in cases) {
    r <- cmp_ref(p[1], p[2], K = 20000L)
    q <- seq.int(max(0, floor(p[1]) - 2), floor(p[1]) + 5)
    got <- frmtmb:::com_poisson_cdf_log(q, p[1], p[2])
    lF <- vapply(q, function(k) cmp_lse(r$lp[seq_len(k + 1)]), 0)
    lS <- vapply(q, function(k) cmp_lse(r$lp[-seq_len(k + 1)]), 0)
    # at mu = 1000 the CDF is normalized by RTMB's Laplace constant
    tol <- if (p[1] > 100) 1e-7 else 1e-10
    expect_equal(got$lF, lF, tolerance = tol,
                 info = paste(p, collapse = " "))
    expect_equal(got$lS, lS, tolerance = tol,
                 info = paste(p, collapse = " "))
  }
  # below the support, and recycled parameters against one row at a time
  expect_identical(frmtmb:::com_poisson_cdf_log(c(-1, -3), 3, 2),
                   list(lF = c(-Inf, -Inf), lS = c(0, 0)))
  q <- c(0, 3, 7, 40)
  mu <- rep_len(c(2, 5), 4)
  s <- c(0.3, 1, 3, 2)
  v <- frmtmb:::com_poisson_cdf_log(q, mu, s)
  one <- vapply(1:4, function(i) {
    unlist(frmtmb:::com_poisson_cdf_log(q[i], mu[i], s[i]))
  }, numeric(2))
  expect_identical(v$lF, one["lF", ])
  expect_identical(v$lS, one["lS", ])
})

test_that("com_poisson censored and truncated rows are brms 2.24.0's", {
  # brms's tests.com_poisson.R, 'log_lik applies censoring, truncation,
  # and weights', at mu = 0.8, shape = 2, y = 1, an interval to 3. A
  # right-censored row under an upper bound is frmtmb's composition, not
  # brms's (frm_compat("cens()", "trunc()")), so it is left out.
  fam <- brmsfamily("com_poisson")
  r <- cmp_ref(0.8, 2)
  p <- exp(r$lp)
  for (b in list(c(-Inf, Inf), c(0, Inf), c(0, 5), c(2, 6))) {
    for (cc in c(0, -1, 1, 2)) {
      if (cc == 1 && is.finite(b[2])) next
      if (b[1] > 1 && cc != 2) next
      av <- list(cens = cc, cens_y2 = 3)
      if (is.finite(b[1])) av$trunc_lb <- b[1]
      if (is.finite(b[2])) av$trunc_ub <- b[2]
      mass <- switch(as.character(cc), "0" = p[2], "-1" = sum(p[1:2]),
                     "1" = sum(p[-(1:2)]), "2" = sum(p[3:4]))
      if (b[1] > 1) mass <- sum(p[3:4])
      norm <- sum(p[r$y >= b[1] & r$y <= b[2]])
      expect_equal(
        frmtmb::row_lpdf(fam, 1, 1, cmp_dp(0.8, 2), av, NULL, exact = TRUE),
        log(mass) - log(norm), tolerance = 1e-10,
        info = paste(c(b, cc), collapse = " "))
    }
  }
  # the far tail: trunc(lb = 6, ub = 8) at mu = 2, shape = 30 holds a
  # mass of e^-94, and the row's log density is 0
  lp <- 30 * ((6:8) * log(2) - lgamma(7:9))
  expect_equal(
    frmtmb::row_lpdf(fam, 6, 6, cmp_dp(2, 30),
                     list(trunc_lb = 6, trunc_ub = 8), NULL, exact = TRUE),
    lp[1] - cmp_lse(lp), tolerance = 1e-10)
})

test_that("a brms com_poisson family and a shape formula carry over", {
  skip_if_not_installed("brms")
  # brms names the dispersion shape; 0.86.0 dropped link_shape here and
  # refused shape ~ x
  f <- frmtmb:::as_frmtmb_family(
    brms::brmsfamily("com_poisson", link_shape = "identity"))
  expect_identical(f$links$shape$name, "identity")
  set.seed(1)
  dd <- data.frame(y = stats::rpois(60, 3), x = stats::rnorm(60))
  fit <- frm(bf(y ~ x, shape ~ x), family = brmsfamily("com_poisson"),
             data = dd)
  expect_identical(rownames(fixef(fit)),
                   c("Intercept", "shape_Intercept", "x", "shape_x"))
})

test_that("com_poisson recovers mu and shape regressions on their scales", {
  skip_on_cran()
  # mu and shape both move with x, so the mean is not log-linear in x and
  # a mean-parameterized fit puts its slope elsewhere
  set.seed(1938)
  n <- 1500
  x <- stats::rnorm(n)
  mu <- exp(1.5 + 0.3 * x)
  s <- exp(0.4 - 0.5 * x)
  y <- vapply(seq_len(n), function(i) {
    k <- 0:200
    lw <- s[i] * (k * log(mu[i]) - lgamma(k + 1))
    sample(k, 1, prob = exp(lw - max(lw)))
  }, 0)
  fit <- frm(bf(y ~ x, shape ~ x), family = brmsfamily("com_poisson"),
             data = data.frame(x, y))
  fe <- fixef(fit)
  z <- (fe[, "Estimate"] - c(1.5, 0.4, 0.3, -0.5)) / fe[, "Est.Error"]
  expect_lt(max(abs(z)), 4)
})

test_that("com_poisson's lower-tail windows keep their digits", {
  # as for compois(): a window of small mass below the mode was -690.78
  fam <- brmsfamily("com_poisson")
  lse <- function(v) max(v) + log(sum(exp(v - max(v))))
  row <- function(y, av, mu, s) {
    frmtmb::row_lpdf(fam, y, y, list(mu = mu, shape = s), av, NULL,
                     exact = TRUE)
  }
  r <- cmp_ref(5, 50)
  expect_equal(row(0, list(cens = 2, cens_y2 = 1), 5, 50), r$lp[2],
               tolerance = 1e-10)
  expect_equal(row(1, list(cens = -1, trunc_lb = 1, trunc_ub = 16), 5, 50),
               r$lp[2] - lse(r$lp[2:17]), tolerance = 1e-10)
  r <- cmp_ref(150, 10)
  expect_equal(row(110, list(cens = 2, cens_y2 = 111), 150, 10), r$lp[112],
               tolerance = 1e-10)
})

test_that("com_poisson's survivor of a broad distribution is brms's", {
  # mu 3000, shape 0.05 (sd 245), outside RTMB's Laplace region: log S
  # was 9.9e-3 off with a 100-term window; brms 2.24.0 is within 1e-12
  r <- cmp_ref(3000, 0.05, K = 25000L)
  lse <- function(v) max(v) + log(sum(exp(v - max(v))))
  q <- c(3500, 4000, 4225)
  got <- frmtmb:::com_poisson_cdf_log(q, 3000, 0.05)
  lS <- vapply(q, function(k) lse(r$lp[-seq_len(k + 1)]), 0)
  expect_equal(exp(got$lS), exp(lS), tolerance = 1e-10)
})

test_that("com_poisson has the variance of its mass function", {
  fam <- brmsfamily("com_poisson")
  for (p in list(c(3, 2), c(3, 0.3), c(20, 3))) {
    r <- cmp_ref(p[1], p[2])
    expect_equal(fam$post$var_fn(cmp_dp(p[1], p[2]), list()), r$var,
                 tolerance = 1e-10, info = paste(p, collapse = " "))
  }
  # the support stops at its cap with a warning, not silently
  allow_warnings(
    g <- frmtmb:::com_poisson_probs(900, 0.05),
    character())
  expect_gt(length(g$y), 1000)
  allow_warnings(frmtmb:::com_poisson_support(0.05 * log(900), 0.05, 900,
                                              cap = 1000L),
                 "The COM-Poisson support stops at 1000 counts",
                 require = "The COM-Poisson support stops at 1000 counts")
})
