# A truncation window or a censoring interval with both edges far in one
# tail (brms 2.24.0, #1956 and #1899). The window's mass is a difference
# of two tails, and it is formed on the log scale in the small tail at
# its lower edge (log_window_two()). Through frmtmb 0.86.0 it was formed
# in the large tail, whose log rounds to 0 once the small one passes
# below about 1e-308 (sooner for student), so the log mass was the floor
# -690.8 with a zero gradient; and exponential(), weibull(), frechet(),
# gen_extreme_value() and discrete_weibull() had no log pair at all, so
# their window was log(F(hi) - F(lo)) on the probability scale, -Inf
# past F = 1 - 1e-16 (dev/trunc-findings.md, item 1).
#
# The references are independent of the code under test: stats' own log
# tails, and the closed forms of the extreme-value families' tails.

tt_fam <- function(f) as_frmtmb_family(f)

# log P(lo < Y <= hi) from the two log tails at the edges, in the small
# tail at lo
tt_mass_S <- function(lS_lo, lS_hi) lS_lo + log(-expm1(lS_hi - lS_lo))
tt_mass_F <- function(lF_lo, lF_hi) lF_hi + log(-expm1(lF_lo - lF_hi))

# the interval-censored row (lo, hi], one row
tt_int <- function(fam, dp, lo, hi, av = list()) {
  row_lpdf(tt_fam(fam), lo, lo, dp,
           c(list(cens = 2, cens_y2 = hi), av), NULL)
}

tt_cases <- function() {
  wsc <- 1 / gamma(1 + 1 / 2)
  fsc <- 2 / gamma(1 - 1 / 3)
  gev_lt <- function(q) -log1p(0.2 * q) / 0.2
  dwS <- function(q) log(0.5) * (q + 1)^1.5
  list(
    list("gaussian, upper", gaussian(), list(mu = 0, sigma = 1), 40, 41,
         tt_mass_S(stats::pnorm(40, lower.tail = FALSE, log.p = TRUE),
                   stats::pnorm(41, lower.tail = FALSE, log.p = TRUE))),
    list("gaussian, lower", gaussian(), list(mu = 0, sigma = 1), -41, -40,
         tt_mass_F(stats::pnorm(-41, log.p = TRUE),
                   stats::pnorm(-40, log.p = TRUE))),
    # nu = 4 at |t| = 1e6: the tail is 1e-24, long before the doubles end
    list("student, upper", student(), list(mu = 0, sigma = 1, nu = 4),
         1e6, 2e6,
         tt_mass_S(stats::pt(1e6, 4, lower.tail = FALSE, log.p = TRUE),
                   stats::pt(2e6, 4, lower.tail = FALSE, log.p = TRUE))),
    list("lognormal, upper", lognormal(), list(mu = 0, sigma = 1),
         exp(40), exp(41),
         tt_mass_S(stats::plnorm(exp(40), lower.tail = FALSE, log.p = TRUE),
                   stats::plnorm(exp(41), lower.tail = FALSE, log.p = TRUE))),
    list("poisson, upper", poisson(), list(mu = 3), 250, 260,
         tt_mass_S(stats::ppois(250, 3, lower.tail = FALSE, log.p = TRUE),
                   stats::ppois(260, 3, lower.tail = FALSE, log.p = TRUE))),
    list("exponential, upper", exponential(), list(mu = 1), 900, 905,
         tt_mass_S(-900, -905)),
    # log F is log(q / mu) to the doubles where q / mu is below 1e-16
    list("exponential, lower", exponential(), list(mu = 1), 1e-300, 2e-300,
         tt_mass_F(log(1e-300), log(2e-300))),
    list("weibull, upper", weibull(), list(mu = 1, shape = 2), 34, 35,
         tt_mass_S(-(34 / wsc)^2, -(35 / wsc)^2)),
    list("weibull, lower", weibull(), list(mu = 1, shape = 2), 1e-170,
         2e-170, tt_mass_F(2 * log(1e-170 / wsc), 2 * log(2e-170 / wsc))),
    list("frechet, upper", frechet(), list(mu = 2, nu = 3), 1e107, 2e107,
         tt_mass_S(-3 * log(1e107 / fsc), -3 * log(2e107 / fsc))),
    list("frechet, lower", frechet(), list(mu = 2, nu = 3), 0.150, 0.155,
         tt_mass_F(-(0.150 / fsc)^-3, -(0.155 / fsc)^-3)),
    list("gen_extreme_value, upper", gen_extreme_value(),
         list(mu = 0, sigma = 1, xi = 0.2), 5e64, 1e65,
         tt_mass_S(gev_lt(5e64), gev_lt(1e65))),
    list("gen_extreme_value, lower", gen_extreme_value(),
         list(mu = 0, sigma = 1, xi = 0.2), -3.72, -3.71,
         tt_mass_F(-exp(gev_lt(-3.72)), -exp(gev_lt(-3.71)))),
    list("discrete_weibull, upper", discrete_weibull(),
         list(mu = 0.5, shape = 1.5), 119, 125, tt_mass_S(dwS(119), dwS(125))),
    list("asym_laplace, upper", asym_laplace(),
         list(mu = 0, sigma = 1, quantile = 0.3), 3000, 3010,
         tt_mass_S(log(0.7) - 0.3 * 3000, log(0.7) - 0.3 * 3010)))
}

test_that("a window far in one tail keeps its digits, every family", {
  for (k in tt_cases()) {
    got <- tt_int(k[[2]], k[[3]], k[[4]], k[[5]])
    expect_equal(got, k[[6]], tolerance = 1e-12, info = k[[1]])
  }
})

test_that("trunc() divides by the same far window", {
  # y | trunc(lb = 34, ub = 35) at weibull(mu = 1, shape = 2): the
  # density minus the window's log mass, both closed form
  k <- 2
  sc <- 1 / gamma(1 + 1 / k)
  y <- 34.5
  ld <- stats::dweibull(y, k, sc, log = TRUE)
  ref <- ld - tt_mass_S(-(34 / sc)^k, -(35 / sc)^k)
  got <- row_lpdf(tt_fam(weibull()), y, y, list(mu = 1, shape = k),
                  list(trunc_lb = 34, trunc_ub = 35), NULL)
  expect_equal(got, ref, tolerance = 1e-12)
  # a discrete window: the lower edge is lb - 1 (brms #1903)
  y <- 255
  ld <- stats::dpois(y, 3, log = TRUE)
  ref <- ld - tt_mass_S(stats::ppois(249, 3, lower.tail = FALSE, log.p = TRUE),
                        stats::ppois(260, 3, lower.tail = FALSE, log.p = TRUE))
  got <- row_lpdf(tt_fam(poisson()), y, y, list(mu = 3),
                  list(trunc_lb = 250, trunc_ub = 260), NULL)
  expect_equal(got, ref, tolerance = 1e-12)
})

test_that("the far window's gradient is its derivative, not zero", {
  grad_at <- function(fam, dp, lo, hi) {
    nm <- names(dp)
    tp <- RTMB::MakeTape(function(p) {
      d <- dp
      for (j in seq_along(nm)) d[[nm[j]]] <- p[j]
      sum(tt_int(fam, d, lo, hi))
    }, unlist(dp))
    as.numeric(tp$jacobian(unlist(dp)))
  }
  # gaussian (40, 41]: d/d mu of log(S(40) - S(41)) is
  # (phi(40) - phi(41)) / (S(40) - S(41)), taken in logs
  lm <- tt_mass_S(stats::pnorm(40, lower.tail = FALSE, log.p = TRUE),
                  stats::pnorm(41, lower.tail = FALSE, log.p = TRUE))
  ref <- exp(stats::dnorm(40, log = TRUE) - lm) -
    exp(stats::dnorm(41, log = TRUE) - lm)
  g <- grad_at(gaussian(), list(mu = 0, sigma = 1), 40, 41)
  expect_equal(g[1], ref, tolerance = 1e-10)
  # weibull (34, 35] in mu: log S = -(q / sc)^k with sc = mu / gamma(1 +
  # 1 / k), so d log S / d mu = k (q / sc)^k / mu at mu = 1
  k <- 2
  sc <- 1 / gamma(1 + 1 / k)
  a <- -(34 / sc)^k
  b <- -(35 / sc)^k
  r <- exp(b - a)
  ref <- (-k * a - r * (-k * b)) / (1 - r)
  g <- grad_at(weibull(), list(mu = 1, shape = k), 34, 35)
  expect_equal(g[1], ref, tolerance = 1e-10)
})

test_that("a mixture's censored window is the mixture of its parts' windows", {
  fam <- tt_fam(mixture(gaussian(), gaussian()))
  expect_false(is.null(fam[["cdf_log"]]))
  # the first component's log weight is theta1, the second is the
  # reference: weights e / (1 + e) and 1 / (1 + e) at theta1 = 1
  dp <- list(mu1 = 0, sigma1 = 1, mu2 = 1, sigma2 = 1, theta1 = 1)
  lw <- c(1 - log1p(exp(1)), -log1p(exp(1)))
  m1 <- tt_mass_S(stats::pnorm(40, lower.tail = FALSE, log.p = TRUE),
                  stats::pnorm(41, lower.tail = FALSE, log.p = TRUE))
  m2 <- tt_mass_S(stats::pnorm(39, lower.tail = FALSE, log.p = TRUE),
                  stats::pnorm(40, lower.tail = FALSE, log.p = TRUE))
  ref <- max(lw + c(m1, m2)) + log(sum(exp(lw + c(m1, m2) -
                                             max(lw + c(m1, m2)))))
  got <- row_lpdf(fam, 40, 40, dp, list(cens = 2, cens_y2 = 41), NULL)
  expect_equal(got, ref, tolerance = 1e-12)
  # at the edge of every component's support F is 0 in each, and their
  # log-sum is -Inf on doubles; on the tape, where logspace_add() of two
  # -Inf is NaN, it is -1e300 with a zero gradient, which a window reads
  # as zero mass
  lfam <- tt_fam(mixture(lognormal(), lognormal()))
  ldp <- list(mu1 = 0, sigma1 = 1, mu2 = 1, sigma2 = 1, theta1 = 0)
  expect_identical(lfam$cdf_log(0, ldp, list())$lF, -Inf)
  tp <- RTMB::MakeTape(function(p) {
    d <- ldp
    d$mu1 <- p[1]
    lfam$cdf_log(c(0, 2), d, list())$lF
  }, 0)
  v <- tp(0)
  expect_identical(v[1], -1e300)
  expect_equal(v[2], log(0.5 * stats::plnorm(2, 0, 1) +
                           0.5 * stats::plnorm(2, 1, 1)), tolerance = 1e-12)
  J <- tp$jacobian(0)
  expect_true(all(is.finite(J)))
  expect_identical(J[1, 1], 0)
})
