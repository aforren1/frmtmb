# The beta families' log density keeps its digits as phi grows. R's
# dbeta(), which takes the saddle-point form, is the reference.

beta_tape_terms <- function(phi, p = c(1e-4, 0.3, 0.9)) {
  set.seed(1)
  mu <- rep(p, each = 40)
  y <- stats::rbeta(length(mu), mu * phi, (1 - mu) * phi)
  ok <- y > 1e-10 & y < 1
  list(y = y[ok], mu = mu[ok])
}

test_that("the beta densities hold their digits at a large phi", {
  aterms <- list()
  for (phi in c(0.5, 20, 1e3, 1e6, 1e8)) {
    d <- beta_tape_terms(phi)
    want <- stats::dbeta(d$y, d$mu * phi, (1 - d$mu) * phi, log = TRUE)
    # RTMB::dbeta() was off by 4e-8 at phi = 1e8
    tol <- if (phi > 1e7) 5e-10 else 5e-12
    for (fam in list(Beta(), zero_inflated_beta(),
                     zero_one_inflated_beta())) {
      dp <- list(mu = d$mu, phi = phi)
      extra <- 0
      if ("zi" %in% fam$dpars) {
        dp$zi <- 0.2
        extra <- log(0.8)
      }
      if ("zoi" %in% fam$dpars) {
        dp$zoi <- 0.2
        dp$coi <- 0.5
        extra <- log(0.8)
      }
      tape <- RTMB::MakeTape(function(h) {
        dp$phi <- exp(h)
        fam$lpdf(d$y, dp, aterms)
      }, log(phi))
      expect_lt(max(abs(tape(log(phi)) - want - extra) / pmax(1, abs(want))),
                tol + phi * 1e-15 * (phi < 1e7))
    }
  }
})

test_that("a precise beta response fits with no warning", {
  # the objective was rounding noise here, and a fit at its maximum warned
  # that it stopped short
  for (s in 1:3) {
    set.seed(s)
    x <- stats::rnorm(200)
    m <- stats::plogis(0.3 + 0.5 * x)
    d <- data.frame(x, y = stats::rbeta(200, m * 1e8, (1 - m) * 1e8))
    expect_no_warning(f <- frm(bf(y ~ x), family = Beta(), data = d))
    expect_identical(f$opt$convergence, 0L)
    phi <- unname(exp(f$opt$par[3]))
    mh <- unname(stats::plogis(f$opt$par[1] + f$opt$par[2] * x))
    expect_equal(as.numeric(logLik(f)),
                 sum(stats::dbeta(d$y, mh * phi, (1 - mh) * phi, log = TRUE)),
                 tolerance = 1e-10)
  }
})

test_that("a mean that underflows leaves the density finite", {
  # plogis(-745) and 1 - plogis(40) are 0, where the density was -Inf
  lpdf <- function(eta) {
    RTMB::MakeTape(function(h) {
      Beta()$lpdf(0.3, list(mu = RTMB::plogis(h), .eta_mu = h, phi = 2),
                  list())
    }, eta)(eta)
  }
  expect_true(is.finite(lpdf(-800)))
  expect_true(is.finite(lpdf(800)))
  expect_equal(lpdf(-800), lpdf(-700) - 100, tolerance = 1e-13)
  expect_equal(lpdf(-2), stats::dbeta(0.3, 2 * stats::plogis(-2),
                                      2 * stats::plogis(2), log = TRUE),
               tolerance = 1e-14)
})
