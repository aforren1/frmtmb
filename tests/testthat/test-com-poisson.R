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
  for (mu in c(0.5, 2, 20, 90)) for (s in c(0.3, 1, 3)) {
    r <- cmp_ref(mu, s)
    y <- unique(round(c(0, 1, mu, 2 * mu + 5)))
    expect_equal(fam$lpdf(y, cmp_dp(mu, s), list()), r$lp[y + 1],
                 tolerance = 1e-10, info = paste(mu, s))
  }
})

test_that("com_poisson's normalizing constant is the sum to rounding", {
  fam <- brmsfamily("com_poisson")
  eps <- .Machine$double.eps
  # where mu > 100, mu * shape > 200 and shape < 2 mu, RTMB's constant is
  # a Laplace approximation, too large by up to 1.05e-4 on the log scale
  # (1.0e-4 at mu 101, shape 201; 3.9e-10 of log Z at mu 100.5, shape 50)
  for (p in list(c(150, 3), c(100.5, 50), c(1000, 5), c(101, 201))) {
    r <- cmp_ref(p[1], p[2])
    y <- unique(round(p[1] + c(-3, 0, 3) * sqrt(p[1] / p[2])))
    d <- fam$lpdf(y, cmp_dp(p[1], p[2]), list()) - r$lp[y + 1]
    expect_lt(max(abs(d)), 64 * eps * abs(r$logZ),
              label = paste(p, collapse = " "))
  }
  # and it stepped by 9.2e-7 where mu crosses 100 at shape 3. The log
  # mass of y = 100 on either side, at 20 points a few ulps apart,
  # against the reference's own change
  for (s in c(3, 50)) {
    for (k in 1:20) {
      m <- 100 * (1 + c(-1, 1) * 1e-11) * (1 + 2e-15 * k)
      got <- vapply(m, function(v) fam$lpdf(100, cmp_dp(v, s), list()), 0)
      want <- vapply(m, function(v) cmp_ref(v, s)$lp[101], 0)
      expect_lt(abs(diff(got) - diff(want)),
                64 * eps * abs(cmp_ref(m[2], s)$logZ),
                label = paste(s, k))
    }
  }
  # RTMB's series stopped at 1e4 terms on each side of the mode, 1.9e-4
  # short at mu 1, shape 1e-4 (brms 2.24.0's "broad distributions beyond
  # the old work limit"), where the mass reaches past 4e4
  r <- cmp_ref(1, 1e-4, K = 200000L)
  expect_lt(abs(-fam$lpdf(0, cmp_dp(1, 1e-4), list()) - r$logZ),
            64 * eps * abs(r$logZ))
})

test_that("com_poisson's derivatives are the cumulants of its sums", {
  # In (log lambda, shape) the log mass is linear in the statistic
  # (y, -lgamma(y + 1)), so its gradient is that statistic less its mean
  # and its Hessian minus the covariance; the third derivatives against
  # central differences of the Hessian. Inside RTMB's Laplace region, at
  # brms's Gaunt boundary and for a broad distribution.
  fam <- brmsfamily("com_poisson")
  for (p in list(c(150, 3), c(1000, 0.2), c(3, 0.3), c(1, 0.01))) {
    y <- c(0, round(p[1]), round(2 * p[1] + 3))
    f <- function(v) {
      sum(fam$lpdf(y, list(mu = exp(v[1] / v[2]), shape = v[2]), list()))
    }
    v0 <- c(p[2] * log(p[1]), p[2])
    tp <- RTMB::MakeTape(f, v0)
    J <- tp$jacfun()
    H <- J$jacfun()
    T3 <- H$jacfun()
    r <- cmp_ref(p[1], p[2], K = if (p[2] < 0.1) 60000L else 8000L)
    w <- exp(r$lp)
    t2 <- -lgamma(r$y + 1)
    e <- c(sum(w * r$y), sum(w * t2))
    cv <- matrix(c(sum(w * (r$y - e[1])^2),
                   rep(sum(w * (r$y - e[1]) * (t2 - e[2])), 2),
                   sum(w * (t2 - e[2])^2)), 2)
    lab <- paste(p, collapse = " ")
    expect_equal(as.vector(J(v0)),
                 c(sum(y) - 3 * e[1], sum(-lgamma(y + 1)) - 3 * e[2]),
                 tolerance = 1e-10, info = lab)
    expect_equal(H(v0), -3 * cv, tolerance = 1e-9, info = lab)
    h <- 1e-5 * pmax(abs(v0), 1)
    fd <- vapply(1:2, function(k) {
      d <- c(0, 0)
      d[k] <- h[k]
      (as.vector(H(v0 + d)) - as.vector(H(v0 - d))) / (2 * h[k])
    }, numeric(4))
    t3 <- T3(v0)
    expect_true(all(is.finite(t3)), info = lab)
    expect_equal(t3, fd, tolerance = 1e-5, info = lab)
  }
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
    # absolute below 1: the reference sums logs near 0 to rounding only
    expect_lt(max(abs(got$lF - lF) / pmax(1, abs(lF))), 1e-10,
              label = paste(p, collapse = " "))
    expect_lt(max(abs(got$lS - lS) / pmax(1, abs(lS))), 1e-10,
              label = paste(p, collapse = " "))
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
  # mu 3000, shape 0.05 (sd 245): log S was 9.9e-3 off with a 100-term
  # window; brms 2.24.0 is within 1e-12
  r <- cmp_ref(3000, 0.05, K = 25000L)
  lse <- function(v) max(v) + log(sum(exp(v - max(v))))
  q <- c(3500, 4000, 4225)
  got <- frmtmb:::com_poisson_cdf_log(q, 3000, 0.05)
  lS <- vapply(q, function(k) lse(r$lp[-seq_len(k + 1)]), 0)
  expect_equal(exp(got$lS), exp(lS), tolerance = 1e-10)
})

test_that("com_poisson's survivor has no window of a fixed length", {
  # mu 1e5, shape 0.002 (sd 7071): the upper mass past q reaches tens of
  # thousands of counts, where the survivor's window stopped at 4000
  # terms and a geometric bound at a ratio near 1 took the rest. Each
  # row is summed to its own bound, in one call with a narrow row
  mu <- 1e5
  s <- 0.002
  r <- cmp_ref(mu, s, K = 250000L)
  lse <- function(v) max(v) + log(sum(exp(v - max(v))))
  q <- round(mu + c(1, 2, 3) * sqrt(mu / s))
  got <- frmtmb:::com_poisson_cdf_log(c(q, 4), c(rep(mu, 3), 3),
                                      c(rep(s, 3), 2))
  lS <- vapply(q, function(k) lse(r$lp[-seq_len(k + 1)]), 0)
  expect_equal(got$lS[1:3], lS, tolerance = 1e-10)
  r3 <- cmp_ref(3, 2)
  expect_equal(got$lS[4], lse(r3$lp[-(1:5)]), tolerance = 1e-10)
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

test_that("the COM-Poisson sums skip terms without losing digits", {
  # a wide sum is read at every h-th count where the weights die out
  # before 0, and on Gauss panels where they do not or where the range is
  # cut. Each case against the sum over every count: the log of the sum
  # and its cumulants to order 4, scaled by the spreads. The first two put
  # the spread just over the least multiple of the step allowed, 1.6; the
  # last two are a broad sum that starts at 0
  row <- function(...) frmtmb:::cmp_row(...)
  cumulants <- function(lw, y) {
    p <- exp(lw - cmp_lse(lw))
    b <- -lgamma(y + 1)
    x <- y - sum(p * y)
    z <- b - sum(p * b)
    m <- function(i, j) sum(p * x^i * z^j)
    v <- c(m(2, 0), m(1, 1), m(0, 2))
    list(c(sum(p * y), sum(p * b)), v,
         c(m(3, 0), m(2, 1), m(1, 2), m(0, 3)),
         c(m(4, 0) - 3 * v[1]^2, m(3, 1) - 3 * v[1] * v[2],
           m(2, 2) - v[1] * v[3] - 2 * v[2]^2, m(1, 3) - 3 * v[3] * v[2],
           m(0, 4) - 3 * v[3]^2))
  }
  scaled <- function(got, want, v, k) {
    s <- sqrt(v[1])^(k - 0:k) * sqrt(v[3])^(0:k)
    max(abs(got - want) / s)
  }
  for (p in list(c(3.2^2 * 11, 11), c(1024.1, 0.25), c(3000, 0.05),
                 c(300, 1e-3), c(0.5, 1e-4))) {
    y <- 0:(if (p[2] < 0.01) 4e5 else 2e4)
    ll <- p[2] * log(p[1])
    lw <- y * ll - p[2] * lgamma(y + 1)
    want <- cumulants(lw, y)
    got <- row(ll, p[2], 0, -1, 1, 4L)
    lab <- paste(p, collapse = " ")
    expect_lt(abs(got$val - cmp_lse(lw)), 1e-11 * max(1, abs(got$val)),
              label = lab)
    for (k in 1:4) {
      expect_lt(scaled(got$der[[k]], want[[k]], want[[2]], k), 1e-9,
                label = paste(lab, "order", k))
    }
    # a range that starts past the mode, less the whole distribution
    lo <- ceiling(sum(want[[1]][1]) + sqrt(want[[2]][1]))
    up <- y >= lo
    tail <- cumulants(lw[up], y[up])
    got <- row(ll, p[2], lo, -1, 0, 4L)
    expect_lt(abs(got$val - cmp_lse(lw[up]) + cmp_lse(lw)), 1e-10,
              label = paste(lab, "tail"))
    for (k in 1:4) {
      expect_lt(scaled(got$der[[k]], tail[[k]] - want[[k]], want[[2]], k),
                1e-9, label = paste(lab, "tail, order", k))
    }
  }
  # the number of terms grows with the log of the number of counts
  top <- frmtmb:::cmp_support(1e-6 * log(1e8), log(1e8), 1e8, 1e-6)[2]
  expect_gt(top, 2e8)
  g <- frmtmb:::cmp_grid(0, top, log(1e8), 1e-6)
  expect_lt(length(g$j), 1000)
  expect_equal(sum(g$w), top + 1, tolerance = 1e-12)
})

test_that("com_poisson is NaN past the sums' limit, and says so", {
  fam <- brmsfamily("com_poisson")
  # a mode above 1e9
  got <- allow_warnings(fam$lpdf(3, cmp_dp(2e9, 1), list()),
                        "past the limit of the sums",
                        require = "past the limit of the sums")
  expect_true(is.nan(got))
  # a small dispersion is no limit: the sum was NaN past 2^24 terms
  expect_true(is.finite(fam$lpdf(3, cmp_dp(1e4, 1e-8), list())))
  # counts past the limit stop the fit at once, by name
  d <- data.frame(y = c(2e9, 2e9 + 5, 2e9 - 3))
  expect_error(frm(y ~ 1, family = "com_poisson", data = d),
               "counts must be below 1e9")
})

test_that("com_poisson's random effects keep a sparse Hessian", {
  skip_on_cran()
  # each row is its own node on the tape, so a random intercept couples
  # only with itself; over all rows in one node the Hessian of q levels
  # had q (q + 1) / 2 nonzeros
  set.seed(707)
  q <- 30
  n <- 90
  g <- factor(rep(seq_len(q), length.out = n))
  y <- stats::rpois(n, exp(1.5 + stats::rnorm(q, 0, 0.3)[g]))
  ob <- frm(bf(y ~ 1 + (1 | g)), family = "com_poisson",
            data = data.frame(y, g), dry_run = "objective")$obj
  ob$fn(ob$par)
  H <- ob$env$spHess(ob$env$last.par.best, random = TRUE)
  expect_identical(length(H@x), as.integer(q))
})

test_that("a mode that runs to 0 is named as a boundary", {
  # counts that fall more slowly over the window than any mode form does:
  # the likelihood rises as shape goes to 0 with shape * log(mu) held, and
  # mu underflows on the way. log(mu) then had no gradient, and the fit
  # said only that its gradient was not finite
  fam <- brmsfamily("com_poisson")
  f <- function(p) {
    fam$lpdf(4, list(mu = exp(p[1]), .eta_mu = p[1], shape = exp(p[2])),
             list())
  }
  tape <- RTMB::MakeTape(f, c(1, 0))
  p <- c(-2000, log(1e-5))
  # the weights are exp(-0.02 y) to order 1e-5, a geometric distribution
  expect_equal(tape(p), -0.08 + log(-expm1(-0.02)), tolerance = 1e-3)
  expect_true(all(is.finite(tape$jacobian(p))))
  d <- data.frame(y = rep(1:8, c(8, 3, 7, 4, 4, 5, 3, 6)))
  w <- character(0)
  fit <- withCallingHandlers(
    frm(bf(y | trunc(lb = 1, ub = 8) ~ 1), family = fam, data = d),
    warning = function(c) {
      w <<- c(w, conditionMessage(c))
      invokeRestart("muffleWarning")
    }, message = function(c) invokeRestart("muffleMessage"))
  expect_false(any(grepl("not finite", w)))
  expect_true(any(grepl("(Intercept)", w, fixed = TRUE)))
  # the limit is the geometric distribution on the window
  g <- function(r) sum(r * d$y) - nrow(d) * log(sum(exp(r * 1:8)))
  best <- stats::optimize(g, c(-1, 1), maximum = TRUE, tol = 1e-8)$objective
  expect_lt(abs(as.numeric(logLik(fit)) - best), 1e-3)
})
