# A mixture whose formula gives every theta<k> a value: brms reads the
# values as proportions, scaled to sum to 1 (its Stan program takes
# log(theta<k>) with theta<k> as data).

mfw_data <- function() {
  set.seed(1)
  n <- 300
  x <- stats::rnorm(n)
  data.frame(x = x, y = ifelse(stats::runif(n) < 0.3, -2, 2) + stats::rnorm(n))
}

test_that("a value for every theta holds the mixing proportions", {
  d <- mfw_data()
  mix <- mixture(gaussian(), gaussian())
  f <- frm(bf(y ~ 1, theta1 = 0.3, theta2 = 0.7), family = mix, data = d)
  nll <- function(p) {
    -sum(log(0.3 * stats::dnorm(d$y, p[1], exp(p[2])) +
               0.7 * stats::dnorm(d$y, p[3], exp(p[4]))))
  }
  o <- stats::optim(c(-2, 0, 2, 0), nll, method = "BFGS",
                    control = list(reltol = 1e-14))
  expect_lt(abs(as.numeric(logLik(f)) + o$value), 1e-6)
  expect_identical(attr(logLik(f), "df"), 4L)
  # the proportions are shown, not the scale they are held on
  expect_equal(summary(f)$fixed_dpars, c(theta1 = 0.3, theta2 = 0.7),
               tolerance = 1e-12)
  expect_equal(unname(fitted(f, dpar = "theta2")[1, "Estimate"]), 0.7,
               tolerance = 1e-12)
  # values that do not sum to 1 are scaled, and refcat does nothing
  g <- frm(bf(y ~ 1, theta1 = 3, theta2 = 7), data = d,
           family = mixture(gaussian(), gaussian(), refcat = NA))
  expect_equal(as.numeric(logLik(g)), as.numeric(logLik(f)),
               tolerance = 1e-10)
})

test_that("a simulation draws at the held proportions", {
  d <- data.frame(y = rep(0, 4000))
  s <- frm_simulate(bf(y ~ 1, theta1 = 0.1, theta2 = 0.6, theta3 = 0.3) +
                      mixture(gaussian(), gaussian(), gaussian()), d,
                    newparams = list(b_mu1_Intercept = -9, b_mu2_Intercept = 0,
                                     b_mu3_Intercept = 9, sigma1 = 1,
                                     sigma2 = 1, sigma3 = 1),
                    nsim = 1, seed = 1)[[1]]
  p <- c(mean(s < -4.5), mean(abs(s) < 4.5), mean(s > 4.5))
  expect_lt(max(abs(p - c(0.1, 0.6, 0.3))), 0.03)
})

test_that("a value for some proportions only is refused, as in brms", {
  d <- mfw_data()
  m2 <- mixture(gaussian(), gaussian())
  m3 <- mixture(gaussian(), gaussian(), gaussian())
  na2 <- mixture(gaussian(), gaussian(), refcat = NA)
  bad <- list(list(bf(y ~ 1, theta1 = 0.3), m2),
              list(bf(y ~ 1, theta2 = 0.3), m2),
              list(bf(y ~ 1, theta1 = 0.3), na2),
              list(bf(y ~ 1, theta1 = 0.3), m3),
              list(bf(y ~ 1, theta1 = 0.3, theta3 = 0.3), m3))
  for (b in bad) {
    expect_error(frm(b[[1L]], data = d, family = b[[2L]]),
                 "Can only fix no or all mixing proportions",
                 class = "frmtmb_error")
  }
  # the message's own formula fits
  expect_error(frm(bf(y ~ 1, theta1 = 0.3), data = d, family = m2),
               "theta1 = 0.3, theta2 = 0.7", fixed = TRUE)
  # a formula for all proportions but one is not a fixed value
  expect_identical(attr(logLik(frm(bf(y ~ 1, theta1 ~ x), data = d,
                                   family = m2)), "df"), 6L)
})

test_that("a held proportion must be positive", {
  d <- mfw_data()
  for (v in c(0, -1)) {
    expect_error(frm(bf(y ~ 1, theta1 = v, theta2 = 1), data = d,
                     family = mixture(gaussian(), gaussian())),
                 "'theta1' must be positive", class = "frmtmb_error")
  }
})
