# predict(output = ) on a fit: brms 2.24.0's posterior_predict() outputs
# (brms#1857, #1923), computed from each family's own distribution
# functions (R/pp-output.R). The draws methods and the comparison with
# brms itself are frmtmb.sample's (test-pp-output.R there); here every
# reference is built from stats' own functions, at the estimates
# (propagate_error = FALSE), so no sampler and no brms is needed.

ppo_gauss <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      set.seed(20261203)
      d <- data.frame(x = stats::runif(30, -1, 1))
      d$y <- stats::rnorm(30, 1 + d$x, 0.8)
      fit <- frm(bf(y ~ x), family = gaussian(), data = d)
      cache <<- list(d = d, fit = fit, mu = fitted(fit)[, "Estimate"],
                     sigma = sigma(fit))
    }
    cache
  }
})

# one replicate at the estimates, as draws x rows
ppo_at_est <- function(fit, ...) {
  predict(fit, summary = FALSE, ndraws = 1, propagate_error = FALSE, ...)
}

test_that("predict() takes brms 2.24.0's output in brms's position", {
  f <- names(formals(predict.frmtmb_fit))
  expect_identical(f[15L], "output")
  expect_identical(formals(predict.frmtmb_fit)$output, "random")
  skip_if_not_installed("brms")
  skip_if(utils::packageVersion("brms") < "2.24.0")
  b <- names(formals(utils::getFromNamespace("predict.brmsfit", "brms")))
  # every slot before the dots in brms's order, `output` included
  k <- match("...", b) - 1L
  expect_identical(f[seq_len(k)], b[seq_len(k)])
})

test_that("a gaussian's outputs are stats' functions at the estimates", {
  cs <- ppo_gauss()
  y <- cs$d$y
  m <- cs$mu
  s <- cs$sigma
  ratio <- function(a, b) max(abs(a - b) / abs(b))
  eps <- .Machine$double.eps
  p0 <- as.numeric(ppo_at_est(cs$fit, output = "probability"))
  expect_lt(ratio(p0, stats::pnorm(y, m, s)), 64 * eps)
  # pit is the CDF on a continuous response, as in brms
  expect_identical(as.numeric(ppo_at_est(cs$fit, output = "pit")), p0)
  lu <- as.numeric(ppo_at_est(cs$fit, output = "probability",
                              lower.tail = FALSE, log.p = TRUE))
  expect_lt(ratio(lu, stats::pnorm(y, m, s, lower.tail = FALSE,
                                   log.p = TRUE)), 1e3 * eps)
  d0 <- as.numeric(ppo_at_est(cs$fit, output = "density", q = 0.3,
                              log = TRUE))
  expect_lt(ratio(d0, stats::dnorm(0.3, m, s, log = TRUE)), 64 * eps)
  q0 <- as.numeric(ppo_at_est(cs$fit, output = "quantile", p = 0.3))
  expect_lt(ratio(q0, stats::qnorm(0.3, m, s)), 1e3 * eps)
  qu <- as.numeric(ppo_at_est(cs$fit, output = "quantile", p = -40,
                              log.p = TRUE, lower.tail = FALSE))
  expect_lt(ratio(qu, stats::qnorm(-40, m, s, lower.tail = FALSE,
                                   log.p = TRUE)), 1e3 * eps)
  # the support's ends, as qnorm() gives them
  expect_identical(unique(as.numeric(ppo_at_est(cs$fit, output = "quantile",
                                                p = 0))), -Inf)
  expect_identical(unique(as.numeric(ppo_at_est(cs$fit, output = "quantile",
                                                p = 1))), Inf)
  # far in the upper tail the log survivor keeps its digits, where
  # log(1 - F) is -Inf, which is what brms 2.24.0 returns
  far <- as.numeric(ppo_at_est(cs$fit, output = "probability",
                               q = 1e3 * s, lower.tail = FALSE,
                               log.p = TRUE))
  expect_true(all(is.finite(far)))
  expect_lt(ratio(far, stats::pnorm(1e3 * s, m, s, lower.tail = FALSE,
                                    log.p = TRUE)), 1e3 * eps)
})

test_that("a vector q or p is one value per row", {
  cs <- ppo_gauss()
  n <- nrow(cs$d)
  qv <- seq(-1, 2, length.out = n)
  a <- as.numeric(ppo_at_est(cs$fit, output = "probability", q = qv))
  expect_equal(a, stats::pnorm(qv, cs$mu, cs$sigma), tolerance = 1e-12)
  b <- vapply(c(1L, n), function(i) {
    ppo_at_est(cs$fit, output = "probability", q = qv[i])[1L, i]
  }, 0)
  expect_identical(a[c(1L, n)], b)
  expect_error(ppo_at_est(cs$fit, output = "probability", q = 1:3),
               "one value per predicted row")
})

test_that("a truncated count's lower bound is inclusive (brms#1923)", {
  set.seed(20261203)
  d <- data.frame(x = stats::runif(40, -1, 1))
  y <- stats::rpois(400, exp(1.3))
  d$y <- y[y >= 2 & y <= 6][1:40]
  fit <- frm(bf(y | trunc(lb = 2, ub = 6) ~ x), family = poisson(),
             data = d)
  lam <- exp(as.numeric(frm_linpred(fit, type = "link")))
  Z <- stats::ppois(6, lam) - stats::ppois(1, lam)
  for (k in 1:7) {
    pr <- as.numeric(ppo_at_est(fit, output = "probability", q = k))
    de <- as.numeric(ppo_at_est(fit, output = "density", q = k))
    ref_p <- if (k < 2) 0 else if (k >= 6) 1 else
      (stats::ppois(k, lam) - stats::ppois(1, lam)) / Z
    ref_d <- if (k < 2 || k > 6) 0 else stats::dpois(k, lam) / Z
    expect_equal(pr, rep_len(ref_p, 40), tolerance = 1e-12, info = k)
    expect_equal(de, rep_len(ref_d, 40), tolerance = 1e-12, info = k)
  }
  # the mass of the window is one, lb included
  tot <- Reduce(`+`, lapply(2:6, function(k) {
    as.numeric(ppo_at_est(fit, output = "density", q = k))
  }))
  expect_equal(tot, rep(1, 40), tolerance = 1e-12)
  # p = 0 is lb, which the exclusive convention cannot reach
  expect_identical(unique(as.numeric(ppo_at_est(fit, output = "quantile",
                                                p = 0))), 2)
  # a PIT at y = lb is in [0, F(lb)], never below 0
  set.seed(5)
  pit <- as.numeric(ppo_at_est(fit, output = "pit", q = 2))
  expect_true(all(pit >= 0 & pit <= stats::dpois(2, lam) / Z))
  # outside the window the CDF is 0 and 1, where brms 2.24.0's
  # difference of CDFs leaves the unit interval
  expect_identical(unique(as.numeric(ppo_at_est(fit, output = "probability",
                                                q = 0))), 0)
  expect_identical(unique(as.numeric(ppo_at_est(fit, output = "probability",
                                                q = 9))), 1)
})

test_that("a discrete quantile is the first value whose CDF reaches p", {
  set.seed(20261203)
  d <- data.frame(x = stats::runif(60, -1, 1))
  d$y <- stats::rnbinom(60, mu = exp(1 + d$x), size = 1.5)
  fit <- frm(bf(y ~ x), family = negbinomial(), data = d)
  for (p in c(0.01, 0.3, 0.5, 0.97)) {
    qv <- as.numeric(ppo_at_est(fit, output = "quantile", p = p))
    hi <- as.numeric(ppo_at_est(fit, output = "probability", q = qv))
    lo <- as.numeric(ppo_at_est(fit, output = "probability", q = qv - 1))
    expect_true(all(lo < p & hi >= p), info = p)
  }
  # qnbinom(1) is Inf: the count has no largest value
  expect_identical(unique(as.numeric(ppo_at_est(fit, output = "quantile",
                                                p = 1))), Inf)
})

test_that("a continuous quantile inverts the CDF on every core family", {
  set.seed(20261203)
  n <- 20
  d <- data.frame(x = stats::runif(n, -1, 1))
  cases <- list(
    list(Gamma(link = "log"), stats::rgamma(n, 3, 3 / exp(0.5 + d$x))),
    list(lognormal(), stats::rlnorm(n, 0.5 + d$x, 0.6)),
    list(student(), 1 + d$x + stats::rt(n, 5)),
    list(Beta(), stats::rbeta(n, 3, 4)),
    list(weibull(), stats::rweibull(n, 2, exp(0.5 + d$x))),
    list(hurdle_gamma(), ifelse(stats::runif(n) < 0.3, 0,
                                stats::rgamma(n, 3, 1)))
  )
  for (cs in cases) {
    d$y <- cs[[2L]]
    fit <- suppressMessages(suppressWarnings(
      frm(bf(y ~ x), family = cs[[1L]], data = d)))
    nm <- fit$spec$responses[[1L]]$family[["family"]]
    # a CDF formed as 1 - S has steps near 0 of about 1e-16 absolute, so
    # a p much below 1e-4 cannot be reached in ratio there; weibull() and
    # exponential(), whose slots had that form, now give R's pweibull()
    # and pexp() to these outputs, and their slots a log-scale pair
    for (p in c(1e-4, 0.2, 0.7)) {
      qv <- as.numeric(ppo_at_est(fit, output = "quantile", p = p))
      back <- as.numeric(ppo_at_est(fit, output = "probability", q = qv))
      # a point mass (the hurdle at 0) holds every p below its weight
      at0 <- qv == 0
      expect_true(all(abs(back[!at0] - p) / p < 1e-9), info = paste(nm, p))
      expect_true(all(back[at0] >= p), info = paste(nm, p))
    }
  }
})

test_that("an argument the output does not read is refused", {
  cs <- ppo_gauss()
  expect_error(predict(cs$fit, q = 1), "read only when output is")
  expect_error(predict(cs$fit, output = "density", p = 0.2),
               "read only when output is")
  expect_error(predict(cs$fit, output = "density", log.p = TRUE),
               "read only when output is")
  expect_error(predict(cs$fit, output = "quantile"),
               "Argument 'p' must be specified when output = 'quantile'.",
               fixed = TRUE)
  expect_error(predict(cs$fit, output = "quantile", p = 1.2),
               "probabilities in \\[0, 1\\]")
  expect_error(predict(cs$fit, output = "means"), "must be one of")
  # brms's p matched its probs partially; here it is its own argument
  s <- predict(cs$fit, output = "quantile", p = 0.5, ndraws = 20)
  expect_identical(colnames(s), c("Estimate", "Est.Error", "Q2.5", "Q97.5"))
})

test_that("an output is refused where the family lacks it, and only there", {
  set.seed(20261203)
  d <- data.frame(x = stats::runif(40, -1, 1))
  d$y <- ifelse(stats::runif(40) < 0.3, 0, stats::rgamma(40, 2, 2))
  fx <- suppressWarnings(frm(bf(y ~ x), family = tweedie(), data = d))
  expect_error(ppo_at_est(fx, output = "probability"),
               paste0("frmtmb has no CDF for it. Only output = ",
                      "\"density\" and \"random\" are available"),
               fixed = TRUE)
  dx <- ppo_at_est(fx, output = "density")
  expect_true(all(is.finite(dx) & dx > 0))
  # an extension's family is refused by its package, as brms refuses
  # wiener and cox; the same family carried by core is answered
  rs <- fx$spec$responses[[1L]]
  rs$family <- frmtmb_family("tfam_ppo", dpars = c("mu", "sigma"),
                             links = list(mu = "identity", sigma = "log"),
                             lpdf = function(y, dpars, aterms) {
                               stats::dnorm(y, dpars[["mu"]],
                                            dpars[["sigma"]], log = TRUE)
                             },
                             cdf = function(q, dpars, aterms) {
                               stats::pnorm(q, dpars[["mu"]],
                                            dpars[["sigma"]])
                             })
  expect_null(frmtmb:::pp_output_support(fx, rs, "probability", "t()"))
  attr(rs$family, "frmtmb_package") <- "frmtmb.tpkg"
  expect_error(frmtmb:::pp_output_support(fx, rs, "density", "t()"),
               "family of frmtmb.tpkg")
  expect_null(frmtmb:::pp_output_support(fx, rs, "random", "t()"))
})

test_that("a correlated residual is refused and brms's cov = FALSE is not", {
  set.seed(20261203)
  d <- data.frame(x = stats::rnorm(40), g = factor(rep(1:4, each = 10)),
                  t = rep(1:10, 4))
  d$y <- stats::rnorm(40, d$x)
  f1 <- suppressWarnings(frm(bf(y ~ x + ar(time = t, gr = g, cov = TRUE)),
                             family = gaussian(), data = d))
  expect_error(ppo_at_est(f1, output = "probability"),
               "correlated across rows")
  f0 <- suppressWarnings(frm(bf(y ~ x + ar(time = t, gr = g)),
                             family = gaussian(), data = d))
  p0 <- ppo_at_est(f0, output = "probability")
  expect_true(all(p0 > 0 & p0 < 1))
})

test_that("a category response sums its probabilities and is summarized", {
  set.seed(20261203)
  d <- data.frame(x = stats::rnorm(50))
  d$y <- ordered(cut(d$x + stats::rlogis(50), c(-Inf, -1, 0.5, Inf),
                     labels = c("lo", "mid", "hi")))
  fit <- frm(bf(y ~ x), family = cumulative(), data = d)
  P <- frm_linpred(fit, type = "response")
  yi <- as.integer(d$y)
  pr <- as.numeric(ppo_at_est(fit, output = "probability"))
  ref <- vapply(seq_len(50), function(i) sum(P[i, seq_len(yi[i])]), 0)
  expect_equal(pr, ref, tolerance = 1e-12)
  de <- as.numeric(ppo_at_est(fit, output = "density", q = 2))
  expect_equal(de, unname(P[, 2L]), tolerance = 1e-12)
  # a summary of numbers, not of category shares
  s <- predict(fit, output = "probability", ndraws = 20)
  expect_identical(colnames(s), c("Estimate", "Est.Error", "Q2.5", "Q97.5"))
})

# the quantile at an attained CDF value is that value: R's qpois() rule,
# 64 ulps of relative fuzz on a count and a category
ppo_round_trip <- function(fit, ks) {
  for (k in ks) {
    pk <- as.numeric(ppo_at_est(fit, output = "probability", q = k))
    qk <- as.numeric(ppo_at_est(fit, output = "quantile", p = pk))
    expect_identical(qk, rep(k, length(qk)), label = paste("k =", k))
  }
}

test_that("quantile(probability(k)) is k on a count and a category", {
  set.seed(20261203)
  n <- 200
  d <- data.frame(x = stats::rnorm(n), tr = sample(5:12, n, TRUE))
  d$yp <- stats::rpois(n, exp(1 + 0.5 * d$x))
  d$yb <- stats::rbinom(n, d$tr, stats::plogis(0.3 * d$x))
  d$yn <- stats::rnbinom(n, mu = exp(1 + 0.5 * d$x), size = 2)
  d$yo <- ordered(cut(d$x + stats::rlogis(n), c(-Inf, -1, 0, 1, Inf),
                      labels = c("a", "b", "c", "d")))
  fp <- frm(bf(yp ~ x), family = poisson(), data = d)
  ppo_round_trip(fp, c(0, 1, 2, 3, 5, 8))
  ppo_round_trip(frm(bf(yb | trials(tr) ~ x), family = binomial(),
                     data = d), c(0, 2, 4))
  ppo_round_trip(suppressWarnings(frm(bf(yn ~ x), family = negbinomial(),
                                      data = d)), c(0, 1, 3, 6))
  fo <- frm(bf(yo ~ x), family = cumulative(), data = d)
  ppo_round_trip(fo, c(1, 2, 3))
  # p from stats' own CDF, one per row, as qpois() reads it
  lam <- as.numeric(fitted(fp)[, "Estimate"])
  for (k in c(1, 2, 3, 5, 8)) {
    qk <- as.numeric(ppo_at_est(fp, output = "quantile",
                                p = stats::ppois(k, lam)))
    expect_identical(qk, stats::qpois(stats::ppois(k, lam), lam))
    expect_identical(qk, rep(k, n))
  }
  # and from the category probabilities frm_linpred() reports
  P <- frm_linpred(fo, type = "response")
  q2 <- as.numeric(ppo_at_est(fo, output = "quantile",
                              p = P[, 1L] + P[, 2L]))
  expect_identical(q2, rep(2, n))
})

test_that("R's own distribution functions give the slots' values", {
  # the doubles path (pp_fast()) against the family's slots on the same
  # parameters, over the body and both tails
  set.seed(20261203)
  n <- 60
  d <- data.frame(x = stats::runif(n, -1, 1), tr = sample(5:12, n, TRUE))
  cases <- list(
    list(gaussian(), stats::rnorm(n, 1 + d$x)),
    list(student(), 1 + d$x + stats::rt(n, 5)),
    list(lognormal(), stats::rlnorm(n, 0.5 + d$x, 0.6)),
    list(Gamma(link = "log"), stats::rgamma(n, 3, 3 / exp(0.5 + d$x))),
    list(weibull(), stats::rweibull(n, 2, exp(0.5 + d$x))),
    list(Beta(), stats::rbeta(n, 3, 4)),
    list(poisson(), stats::rpois(n, exp(1 + d$x))),
    list(negbinomial(), stats::rnbinom(n, mu = exp(1 + d$x), size = 2)),
    list(geometric(), stats::rnbinom(n, mu = exp(1 + d$x), size = 1)),
    list(binomial(), stats::rbinom(n, d$tr, 0.4))
  )
  for (cs in cases) {
    d$y <- cs[[2L]]
    form <- if (identical(cs[[1L]]$family, "binomial")) {
      y | trials(tr) ~ x
    } else y ~ x
    fit <- suppressMessages(suppressWarnings(
      frm(bf(form), family = cs[[1L]], data = d)))
    fam <- fit$spec$responses[[1L]]$family
    dp <- eval_dpars(fit)[[1L]]
    av <- fit$frame[["aterm_values"]][[1L]]
    fast <- frmtmb:::pp_fast(fam, dp, av, n)
    expect_false(is.null(fast), label = fam[["family"]])
    for (pr in c(1e-6, 0.3, 0.9, 1 - 1e-6)) {
      x <- fast$quant(rep(pr, n), TRUE, FALSE)
      a <- fast$pair(x)
      b <- frmtmb:::pp_pair(fam, x, dp, av, NULL, n)
      for (tl in c("lF", "lS")) {
        ok <- is.finite(b[[tl]])
        expect_identical(is.finite(a[[tl]]), ok)
        if (!any(ok)) next
        expect_lt(max(abs(a[[tl]][ok] - b[[tl]][ok]) /
                        pmax(abs(b[[tl]][ok]), 1e-300)), 1e-10,
                  label = paste(fam[["family"]], tl, pr))
      }
    }
  }
})

test_that("zero_one_inflated_beta() and xbeta() take their closed forms", {
  set.seed(20261203)
  n <- 50
  d <- data.frame(x = stats::runif(n, -1, 1))
  u <- stats::runif(n)
  d$y <- ifelse(u < 0.1, 0, ifelse(u > 0.85, 1, stats::rbeta(n, 2, 3)))
  fz <- suppressWarnings(frm(bf(y ~ x), family = zero_one_inflated_beta(),
                             data = d))
  dp <- eval_dpars(fz)[[1L]]
  r <- function(v) rep_len(as.numeric(v), n)
  a <- r(dp[["mu"]]) * r(dp[["phi"]])
  b <- (1 - r(dp[["mu"]])) * r(dp[["phi"]])
  zoi <- r(dp[["zoi"]])
  coi <- r(dp[["coi"]])
  for (q in c(-0.5, 0, 0.3, 0.8, 1)) {
    ref <- if (q < 0) 0 else if (q >= 1) 1 else
      zoi * (1 - coi) + (1 - zoi) * stats::pbeta(q, a, b)
    expect_equal(as.numeric(ppo_at_est(fz, output = "probability", q = q)),
                 r(ref), tolerance = 1e-12)
  }
  # a p inside the point mass at 0 is 0, past the mass at 1 is 1
  expect_identical(unique(as.numeric(ppo_at_est(
    fz, output = "quantile", p = min(zoi * (1 - coi)) / 2))), 0)
  pm <- as.numeric(ppo_at_est(fz, output = "probability", q = 0.5))
  expect_equal(as.numeric(ppo_at_est(fz, output = "quantile", p = pm)),
               rep(0.5, n), tolerance = 1e-12)
  # xbeta data, so that the fit has an interior maximum: a beta with
  # point masses added is not xbeta data, and its fit ran out along a
  # flat ridge (phi and kappa growing together) to an end that rounding
  # decided, with a warning on some platforms
  set.seed(20261203)
  n <- 200
  dx <- data.frame(x = stats::runif(n, -1, 1))
  mx <- stats::plogis(0.2 + 0.6 * dx$x)
  z <- stats::rbeta(n, mx * 6, (1 - mx) * 6)
  dx$y <- pmin(pmax(1.3 * z - 0.15, 0), 1)
  fx <- frm(bf(y ~ x), family = xbeta(), data = dx)
  dp <- eval_dpars(fx)[[1L]]
  a <- r(dp[["mu"]]) * r(dp[["phi"]])
  b <- (1 - r(dp[["mu"]])) * r(dp[["phi"]])
  k <- r(dp[["kappa"]])
  expect_equal(as.numeric(ppo_at_est(fx, output = "probability", q = 0.3)),
               stats::pbeta((0.3 + k) / (1 + 2 * k), a, b),
               tolerance = 1e-12)
  expect_equal(as.numeric(ppo_at_est(fx, output = "quantile", p = 0.4)),
               pmin(pmax(stats::qbeta(0.4, a, b) * (1 + 2 * k) - k, 0), 1),
               tolerance = 1e-12)
})

test_that("a bisected count's quantile compares in the tail p names", {
  # the families with no R quantile function: the bisection of
  # pp_quantile_out(), which once compared 1 - p, formed from a
  # lower-tail p, in the upper tail
  set.seed(20261203)
  n <- 200
  d <- data.frame(x = stats::runif(n, -1, 1), tr = sample(5:12, n, TRUE))
  d$yh <- ifelse(stats::runif(n) < 0.3, 0,
                 stats::rpois(n, exp(1 + d$x)) + 1)
  d$yz <- ifelse(stats::runif(n) < 0.3, 0, stats::rpois(n, exp(1 + d$x)))
  d$yb <- stats::rbinom(n, d$tr, stats::rbeta(n, 3, 3))
  d$yd <- floor(stats::rweibull(n, 1.5, exp(1 + 0.5 * d$x)))
  fits <- list(
    frm(bf(yh ~ x), family = hurdle_poisson(), data = d),
    frm(bf(yz ~ x), family = zero_inflated_poisson(), data = d),
    suppressWarnings(frm(bf(yd ~ x), family = discrete_weibull(),
                         data = d)))
  for (f in fits) ppo_round_trip(f, c(0, 1, 2, 4, 7))
  fb <- frm(bf(yb | trials(tr) ~ x), family = beta_binomial(), data = d)
  ppo_round_trip(fb, c(0, 1, 2, 4))
  for (k in c(0, 1, 2, 4)) {
    sk <- as.numeric(ppo_at_est(fb, output = "probability", q = k,
                                lower.tail = FALSE))
    qk <- as.numeric(ppo_at_est(fb, output = "quantile", p = sk,
                                lower.tail = FALSE))
    expect_identical(qk, rep(k, n), label = paste("upper, k =", k))
  }
  # p = 1, and p = 0 in the upper tail, are the top of a bounded count,
  # as qbinom(1) is
  expect_identical(as.numeric(ppo_at_est(fb, output = "quantile", p = 1)),
                   as.numeric(d$tr))
  expect_identical(as.numeric(ppo_at_est(fb, output = "quantile", p = 0,
                                         lower.tail = FALSE)),
                   as.numeric(d$tr))
})

test_that("cdf_root() takes few passes and lands on the CDF's own point", {
  set.seed(2)
  n <- 400
  mu <- stats::runif(n, -3, 3)
  s <- exp(stats::runif(n, -3, 2))
  passes <- 0
  for (p in c(1e-300, 1e-5, 0.3, 0.5)) {
    gap <- function(x) {
      passes <<- passes + 1
      stats::pnorm(x, mu, s, log.p = TRUE) - log(p)
    }
    want <- stats::qnorm(p, mu, s)
    got <- frmtmb:::cdf_root(gap, want - stats::runif(n),
                             want + stats::runif(n), rep(TRUE, n))
    expect_lt(max(abs(got - want) / pmax(abs(want), s)), 1e-14)
  }
  # halving to neighboring doubles took about 55 a call
  expect_lt(passes / 4, 25)
  # a jump, the point mass of a hurdle, is the point itself
  step <- function(x) ifelse(x >= 0.3, 1, -1)
  expect_equal(frmtmb:::cdf_root(step, 0, 1, TRUE), 0.3,
               tolerance = 4 * .Machine$double.eps)
  expect_gte(frmtmb:::cdf_root(step, 0, 1, TRUE), 0.3)
  # a row that is off keeps its upper end
  expect_identical(frmtmb:::cdf_root(step, c(0, 0), c(1, 7),
                                     c(TRUE, FALSE))[2], 7)
})

test_that("a truncated draw is the window's quantile at its uniform", {
  # one inversion serves both, so a window deep in an upper tail is drawn
  # to its own digits
  n <- 200
  dp <- list(mu = rep(0, n), sigma = rep(1, n))
  lb <- rep(30, n)
  ub <- rep(31, n)
  y <- withr::with_seed(1, frmtmb:::sim_trunc_inverse(
    frmtmb:::brmsfamily("gaussian"), dp,
    list(trunc_lb = lb, trunc_ub = ub), n, seq_len(n), lb, ub))
  u <- withr::with_seed(1, stats::runif(n))
  lS <- function(x) stats::pnorm(x, lower.tail = FALSE, log.p = TRUE)
  got <- -expm1(lS(y) - lS(30)) / -expm1(lS(31) - lS(30))
  expect_equal(got, u, tolerance = 1e-10)
})
