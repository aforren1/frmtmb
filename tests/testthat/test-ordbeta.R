# ordbeta(), the ordered beta of Kubinec (2023) that brms 2.24.0 added
# (brms#1852).
#
# Every reference here is written from stats::plogis(), stats::dbeta()
# and stats::pbeta() after brms's fun_ordbeta.stan and its R-side
# dordbeta(), posterior_epred_ordbeta() and rordbeta(), not from the
# package code. Tolerances are ratios: to the double epsilon for a
# density, to the measured value for a closed form, and to the measured
# standard error for an estimate.

ref_ordbeta <- function(y, mu, phi, xi, kappa) {
  m <- stats::qlogis(mu)
  p0 <- stats::plogis(xi - m)
  p1 <- 1 - stats::plogis(xi + kappa - m)
  pc <- stats::plogis(xi + kappa - m) - stats::plogis(xi - m)
  ifelse(y == 0, log(p0), ifelse(y == 1, log(p1),
         log(pc) + stats::dbeta(y, mu * phi, (1 - mu) * phi, log = TRUE)))
}

ob_rel <- function(a, b) max(abs(a - b) / pmax(abs(b), 1))
OB_ULPS <- 64 * .Machine$double.eps

ob_data <- function(seed, n = 600, ngrp = 0, xi = -2, kappa = 3.5) {
  set.seed(seed)
  x <- rnorm(n)
  g <- factor(if (ngrp > 0) rep(seq_len(ngrp), length.out = n) else 1)
  u <- if (ngrp > 0) rnorm(ngrp, 0, 0.5)[g] else 0
  mu <- stats::plogis(0.2 + 0.7 * x + u)
  phi <- exp(1.8 + 0.4 * x)
  m <- stats::qlogis(mu)
  p0 <- stats::plogis(xi - m)
  p1 <- 1 - stats::plogis(xi + kappa - m)
  v <- runif(n)
  y <- ifelse(v < p0, 0, ifelse(v >= 1 - p1, 1,
              stats::rbeta(n, mu * phi, (1 - mu) * phi)))
  data.frame(y = y, x = x, g = g)
}

test_that("the density is brms's at every mu link", {
  set.seed(101)
  n <- 600
  y <- c(rep(0, 100), rep(1, 100), runif(n - 200))
  for (lk in c("logit", "probit", "probit_approx", "cloglog", "cauchit")) {
    fam <- ordbeta(lk)
    mu <- fam$linkinv(rnorm(n, 0, 1.2))
    dp <- list(mu = mu, phi = exp(rnorm(n, 1.5, 0.5)),
               xi = rnorm(n, -1.5, 1), kappa = exp(rnorm(n, 1, 0.5)))
    ours <- fam$lpdf(y, dp, list())
    ref <- with(dp, ref_ordbeta(y, mu, phi, xi, kappa))
    expect_lt(ob_rel(ours, ref), 1e3 * OB_ULPS, label = lk)
    m1 <- fam$post$mean_fn(dp, list())
    m2 <- with(dp, {
      m <- stats::qlogis(mu)
      pc <- stats::plogis(xi + kappa - m) - stats::plogis(xi - m)
      pc * mu + 1 - stats::plogis(xi + kappa - m)
    })
    expect_lt(max(abs(m1 - m2) / m2), 1e3 * OB_ULPS, label = lk)
  }
})

test_that("the interior probability keeps its digits where the difference
           rounds to 0", {
  # both cutpoints 40 and 43 logits above m = 0: plogis(43) - plogis(40)
  # is exactly 0 in doubles, and the probability is e^-40 (1 - e^-3) to
  # a relative 1e-17
  dp <- list(mu = 0.5, phi = 5, xi = 40, kappa = 3)
  ld <- ordbeta()$lpdf(0.3, dp, list())
  exact <- -40 + log1p(-exp(-3)) +
    stats::dbeta(0.3, 2.5, 2.5, log = TRUE)
  expect_true(is.infinite(ref_ordbeta(0.3, 0.5, 5, 40, 3)))
  expect_lt(abs(ld - exact) / abs(exact), 8 * OB_ULPS)
  # and the atoms there: P(Y = 1) = 1 - plogis(43), P(Y = 0) = plogis(40)
  expect_lt(abs(ordbeta()$lpdf(1, dp, list()) + 43) / 43, 8 * OB_ULPS)
  expect_identical(ordbeta()$lpdf(0, dp, list()),
                   stats::plogis(40, log.p = TRUE))
})

test_that("mu = 1 in doubles gives brms's limits", {
  # 1 - mu rounds to 0 at a cloglog predictor of 3.6; a row at 1 then has
  # probability 1, as brms's dordbeta() says
  fam <- ordbeta("cloglog")
  dp <- list(mu = fam$linkinv(5), phi = 4, xi = -1, kappa = 2)
  expect_identical(dp$mu, 1)
  expect_identical(fam$lpdf(1, dp, list()), 0)
  expect_lt(fam$lpdf(0, dp, list()), -1e299)
  expect_identical(fam$lpdf(0.4, dp, list()), -Inf)
  expect_identical(fam$post$mean_fn(dp, list()), 1)
})

test_that("the mean and variance are the integrals of the density", {
  fam <- ordbeta()
  dp <- list(mu = 0.35, phi = 7, xi = -1.2, kappa = 2.4)
  dens <- function(y) exp(fam$lpdf(y, lapply(dp, rep, length(y)), list()))
  p1 <- exp(fam$lpdf(1, dp, list()))
  p0 <- exp(fam$lpdf(0, dp, list()))
  m1 <- stats::integrate(function(y) y * dens(y), 0, 1,
                         rel.tol = 1e-12)$value + p1
  m2 <- stats::integrate(function(y) y^2 * dens(y), 0, 1,
                         rel.tol = 1e-12)$value + p1
  tot <- stats::integrate(dens, 0, 1, rel.tol = 1e-12)$value + p0 + p1
  expect_lt(abs(tot - 1), 1e-9)
  mf <- fam$post$mean_fn(dp, list())
  expect_lt(abs(mf - m1) / m1, 1e-9)
  expect_lt(abs(fam$post$var_fn(dp, list()) - (m2 - m1^2)) / (m2 - m1^2),
            1e-8)
})

test_that("the CDF is brms's pordbeta()", {
  fam <- ordbeta()
  dp <- list(mu = 0.6, phi = 5, xi = -1.5, kappa = 3)
  m <- stats::qlogis(0.6)
  p0 <- stats::plogis(-1.5 - m)
  pc <- stats::plogis(1.5 - m) - p0
  q <- c(-0.2, 0, 0.25, 0.8, 1, 1.4)
  ref <- c(0, p0, p0 + pc * stats::pbeta(c(0.25, 0.8), 3, 2), 1, 1)
  got <- fam$cdf(q, lapply(dp, rep, length(q)), list())
  expect_lt(max(abs(got - ref)), 8 * OB_ULPS)
})

test_that("a seed gives brms's rordbeta() draws", {
  # rordbeta(): one uniform per row picks the part, then a beta draw for
  # the interior rows alone
  dp <- list(mu = rep(c(0.3, 0.7), 200), phi = rep(6, 400),
             xi = rep(-1.2, 400), kappa = rep(2.5, 400))
  set.seed(7)
  s1 <- ordbeta()$sim(dp, list(), 400)
  set.seed(7)
  u <- runif(400)
  m <- stats::qlogis(dp$mu)
  p0 <- stats::plogis(dp$xi - m)
  p1 <- 1 - stats::plogis(dp$xi + dp$kappa - m)
  s2 <- rep(NA_real_, 400)
  s2[u < p0] <- 0
  s2[u >= 1 - p1] <- 1
  ic <- is.na(s2)
  s2[ic] <- stats::rbeta(sum(ic), dp$mu[ic] * 6, (1 - dp$mu[ic]) * 6)
  expect_identical(s1, s2)
})

test_that("a fit recovers the parameters, with a random intercept", {
  skip_on_cran()
  dd <- ob_data(202, n = 1500, ngrp = 30)
  fit <- frm(bf(y ~ x + (1 | g), phi ~ x), family = ordbeta(), data = dd)
  fe <- fixef(fit)
  truth <- c(Intercept = 0.2, x = 0.7, phi_Intercept = 1.8, phi_x = 0.4)
  z <- (fe[names(truth), "Estimate"] - truth) /
    fe[names(truth), "Est.Error"]
  expect_true(all(abs(z) < 4.5), info = paste(round(z, 2), collapse = " "))
  sp <- summary(fit)$spec_pars
  zs <- (sp[c("xi", "kappa"), "Estimate"] - c(-2, 3.5)) /
    sp[c("xi", "kappa"), "Est.Error"]
  expect_true(all(abs(zs) < 4.5), info = paste(round(zs, 2), collapse = " "))
  # fitted() is the mean of the response, brms's posterior_epred()
  dp <- frmtmb:::eval_dpars(fit)[[1L]]
  ep <- with(dp, {
    m <- stats::qlogis(mu)
    (stats::plogis(xi + kappa - m) - stats::plogis(xi - m)) * mu +
      1 - stats::plogis(xi + kappa - m)
  })
  expect_lt(max(abs(fitted(fit)[, "Estimate"] - ep) / ep), 1e3 * OB_ULPS)
})

test_that("the taped objective is the density, and stays exact where mu
           saturates", {
  dd <- ob_data(303, n = 200)
  for (lk in c("logit", "probit", "cloglog")) {
    fit <- frm(bf(y ~ x), family = ordbeta(lk), data = dd)
    par <- fit$obj$par
    ib <- which(names(par) == "beta")
    id <- which(names(par) == "betad")
    for (shift in c(0, 6)) {
      p2 <- par
      p2[ib[1]] <- p2[ib[1]] + shift
      eta <- p2[ib[1]] + p2[ib[2]] * dd$x
      # 1 - mu from the predictor's own tail, as the reference must be
      # exact where mu rounds to 1
      lq <- switch(lk, logit = stats::plogis(-eta, log.p = TRUE),
                   probit = stats::pnorm(-eta, log.p = TRUE),
                   cloglog = -exp(eta))
      lp <- switch(lk, logit = stats::plogis(eta, log.p = TRUE),
                   probit = stats::pnorm(eta, log.p = TRUE),
                   cloglog = log(-expm1(-exp(eta))))
      a <- p2[id[2]] - (lp - lq)
      b <- a + exp(p2[id[3]])
      ll <- ifelse(dd$y == 0, stats::plogis(a, log.p = TRUE),
                   ifelse(dd$y == 1, stats::plogis(-b, log.p = TRUE),
                          stats::plogis(b, log.p = TRUE) +
                            stats::plogis(-a, log.p = TRUE) +
                            log(-expm1(-exp(p2[id[3]]))) +
                            stats::dbeta(dd$y, exp(lp + p2[id[1]]),
                                         exp(lq + p2[id[1]]), log = TRUE)))
      tape <- -fit$obj$fn(p2)
      expect_lt(abs(tape - sum(ll)) / abs(sum(ll)), 1e3 * OB_ULPS,
                label = paste(lk, shift))
      expect_true(all(is.finite(fit$obj$gr(p2))), label = paste(lk, shift))
    }
  }
})

test_that("an identity-link kappa at or below 0 is NaN on the tape", {
  dd <- ob_data(304, n = 200)
  fit <- frm(bf(y ~ x), family = ordbeta(link_kappa = "identity"), data = dd)
  par <- fit$obj$par
  id <- which(names(par) == "betad")
  expect_true(is.finite(fit$obj$fn(par)))
  p2 <- par
  p2[id[3]] <- -0.1
  expect_true(is.nan(fit$obj$fn(p2)))
  # the absent case: a positive kappa reads the density
  p2[id[3]] <- 0.5
  expect_true(is.finite(fit$obj$fn(p2)))
})

test_that("weights count a row that many times", {
  dd <- ob_data(305, n = 150)
  dd$w <- rep(c(1, 2), 75)
  f1 <- frm(bf(y | weights(w) ~ x), family = ordbeta(), data = dd)
  f2 <- frm(bf(y ~ x), family = ordbeta(), data = dd[rep(seq_len(150),
                                                         dd$w), ])
  expect_lt(abs(as.numeric(logLik(f1)) - as.numeric(logLik(f2))) /
              abs(as.numeric(logLik(f2))), 1e-6)
})

test_that("cens(), trunc() and mi() are refused, as brms 2.24.0 refuses
           them", {
  dd <- ob_data(306, n = 100)
  dd$cen <- 0
  expect_error(frm(bf(y | cens(cen) ~ x), family = ordbeta(), data = dd,
                   dry_run = "frame"), "`cens()` is not supported",
               fixed = TRUE)
  expect_error(frm(bf(y | trunc(lb = 0) ~ x), family = ordbeta(), data = dd,
                   dry_run = "frame"), "`trunc()` is not supported",
               fixed = TRUE)
  dd$y[1:3] <- NA
  expect_error(frm(bf(y | mi() ~ x), family = ordbeta(), data = dd,
                   dry_run = "frame"),
               "Argument 'mi' is not supported for family 'ordbeta'",
               fixed = TRUE)
  st <- frm_compat("cens()", "ordbeta")
  expect_identical(st$status[st$feature_b == "ordbeta"], "refused")
})

test_that("links outside brms's sets are refused by name", {
  expect_error(ordbeta("softit"), "not a supported link for family 'ordbeta'")
  expect_error(ordbeta("identity"),
               "not a supported link for family 'ordbeta'")
  expect_error(ordbeta(link_xi = "log"), "parameter 'xi'")
  expect_identical(ordbeta(link_xi = "log1p")$link_xi, "log1p")
  expect_identical(ordbeta(link_kappa = "softplus")$link_kappa, "softplus")
  expect_identical(ordbeta()$link_xi, "identity")
  expect_error(frm(bf(y ~ x), family = ordbeta(),
                   data = data.frame(y = c(0, 0.5, 1.2), x = 1:3),
                   dry_run = "frame"), "response must be in [0, 1]",
               fixed = TRUE)
})

test_that("a log1p xi starts inside its range", {
  # with few 0s the start from the shares is below -1, where log1p has
  # no value, and frm() would warn about a NaN start
  y <- c(0, rep(0.5, 98), 1)
  expect_lt(ordbeta()$init_dpars$xi(y, list()), -1)
  expect_gt(ordbeta(link_xi = "log1p")$init_dpars$xi(y, list()), -1)
  # a fit whose xi, -0.5, is inside the link's range
  dd <- ob_data(307, n = 300, xi = -0.5, kappa = 2)
  fit <- expect_no_warning(frm(bf(y ~ x),
                               family = ordbeta(link_xi = "log1p"),
                               data = dd))
  sp <- summary(fit)$spec_pars
  expect_lt(abs(sp["xi", "Estimate"] + 0.5) / sp["xi", "Est.Error"], 4.5)
})

test_that("data with no 0 or no 1 warn, and only where the cutpoints run
           away", {
  dd <- ob_data(308, n = 300)
  expect_gt(sum(dd$y == 0), 0)
  expect_gt(sum(dd$y == 1), 0)
  no1 <- dd
  no1$y[no1$y == 1] <- 0.99
  no0 <- dd
  no0$y[no0$y == 0] <- 0.01
  allow_warnings(frm(bf(y ~ x), family = ordbeta(), data = no1),
                 "has no exact 1, so kappa runs to Inf",
                 require = "has no exact 1, so kappa runs to Inf")
  allow_warnings(frm(bf(y ~ x), family = ordbeta(), data = no0),
                 "has no exact 0, so xi runs to -Inf",
                 require = "has no exact 0, so xi runs to -Inf")
  # the absent cases: both ends in the data, or the parameter that would
  # run away held at a value, give a maximum and no warning
  expect_no_warning(frm(bf(y ~ x), family = ordbeta(), data = dd))
  expect_no_warning(frm(bf(y ~ x, kappa = 4), family = ordbeta(),
                        data = no1))
  expect_no_warning(frm(bf(y ~ x, xi = -3), family = ordbeta(),
                        data = no0))
})

test_that("a mixture of two ordered betas fits", {
  skip_on_cran()
  dd <- ob_data(309, n = 400)
  # the second component takes few or no rows at 0 and 1, so its
  # cutpoints run out along a flat direction; whether the SE check calls
  # that direction flat is the platform's rounding (it does under
  # OpenBLAS 0.3.26 and 0.3.32, not under R's reference BLAS), and the
  # certificate's flat-direction test may say it instead
  fit <- allow_warnings(
    frm(bf(y ~ x), family = mixture(ordbeta, ordbeta), data = dd),
    c("Standard errors are not available for",
      "the data do not determine a combination"))
  expect_true(is.finite(as.numeric(logLik(fit))))
  # each component has its own cutpoints, named as brms names them
  sp <- rownames(summary(fit)$spec_pars)
  expect_true(all(c("phi1", "xi1", "kappa1", "phi2", "xi2", "kappa2") %in%
                    sp), info = paste(sp, collapse = " "))
  # the mixture's density is the weighted sum of the components'
  dp <- frmtmb:::eval_dpars(fit)[[1L]]
  # theta1 is the log odds of the first component against the second
  th <- stats::plogis(dp$theta1)
  dens <- function(k) {
    exp(ref_ordbeta(dd$y, dp[[paste0("mu", k)]], dp[[paste0("phi", k)]],
                    dp[[paste0("xi", k)]], dp[[paste0("kappa", k)]]))
  }
  ll <- sum(log(th * dens(1) + (1 - th) * dens(2)))
  expect_lt(abs(as.numeric(logLik(fit)) - ll) / abs(ll), 1e-8)
})

test_that("one-step residuals are refused by name", {
  dd <- ob_data(310, n = 100)
  fit <- frm(bf(y ~ x), family = ordbeta(), data = dd)
  expect_error(residuals(fit, type = "osa"),
               "not available for family 'ordbeta'", fixed = TRUE)
  expect_identical(NROW(residuals(fit, type = "pearson")), 100L)
})

test_that("weights above 1 with a row-level effect in mu are refused", {
  # Beta on the interior rows: the Laplace objective rises without bound
  # in phi (4.40 per unit of log phi, the interior
  # rows' excess times 1/2), while the rows at 0 and 1 do not read phi
  set.seed(20261203)
  n <- 80
  d <- data.frame(x = rnorm(n), obs = factor(seq_len(n)))
  mu <- stats::plogis(0.3 + 0.4 * d$x + rnorm(n, 0, 0.3))
  m <- stats::qlogis(mu)
  v <- runif(n)
  d$y <- ifelse(v < stats::plogis(-1.5 - m), 0,
                ifelse(v >= stats::plogis(1.5 - m), 1,
                       stats::rbeta(n, mu * 8, (1 - mu) * 8)))
  d$w <- 1.2
  err <- expect_error(frm(bf(y | weights(w) ~ x + (1 | obs)),
                          family = ordbeta(), data = d),
                      "has no maximum", fixed = TRUE)
  nb <- sum(d$y == 0 | d$y == 1)
  expect_match(conditionMessage(err),
               paste0("The ", nb, " rows at 0 or 1 sit in the ordbeta ",
                      "point mass"), fixed = TRUE)
  # the absent case: weights below 1 have a maximum
  d$w <- 0.9
  fit <- frm(bf(y | weights(w) ~ x + (1 | obs)), family = ordbeta(),
             data = d)
  expect_true(is.finite(as.numeric(logLik(fit))))
})

test_that("subset() takes the rows it names, as brms's subset() does", {
  dd <- ob_data(311, n = 300)
  dd$z <- dd$x + rnorm(300)
  dd$s <- dd$x > -0.5
  fit <- frm(bf(y | subset(s) ~ x, family = ordbeta()) + bf(z ~ x),
             data = dd)
  one <- frm(bf(y ~ x), family = ordbeta(), data = dd[dd$s, ])
  lin <- frm(bf(z ~ x), data = dd)
  ll <- as.numeric(logLik(one)) + as.numeric(logLik(lin))
  expect_lt(abs(as.numeric(logLik(fit)) - ll) / abs(ll), 1e-6)
})

test_that("the no-1 warning counts only rows with a positive weight", {
  dd <- ob_data(312, n = 300)
  expect_gt(sum(dd$y == 1), 0)
  dd$w <- ifelse(dd$y == 1, 0, 1)
  allow_warnings(frm(bf(y | weights(w) ~ x), family = ordbeta(), data = dd),
                 "has no exact 1, so kappa runs to Inf",
                 require = "has no exact 1, so kappa runs to Inf")
})

test_that("the no-1 warning fires for any design that can raise every
           kappa, and not for one that cannot", {
  dd <- ob_data(313, n = 300)
  dd$y[dd$y == 1] <- 0.99
  dd$g <- factor(rep(c("a", "b", "c"), 100))
  dd$xp <- exp(dd$x)
  for (f in list(bf(y ~ x, kappa ~ 0 + g), bf(y ~ x, kappa ~ 0 + xp))) {
    allow_warnings(frm(f, family = ordbeta(), data = dd),
                   "has no exact 1, so kappa runs to Inf",
                   require = "has no exact 1, so kappa runs to Inf")
  }
  # the absent case: kappa ~ 0 + x with x of both signs cannot raise
  # every row's kappa, and no ordbeta warning is a proof here
  w <- character()
  withCallingHandlers(
    frm(bf(y ~ x, kappa ~ 0 + x), family = ordbeta(), data = dd),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    })
  expect_false(any(grepl("ordbeta: the response", w, fixed = TRUE)))
})

test_that("under a log1p link xi runs to -1, and the warning says so", {
  dd <- ob_data(314, n = 300, xi = -0.5, kappa = 2)
  dd$y[dd$y == 0] <- 0.01
  allow_warnings(frm(bf(y ~ x), family = ordbeta(link_xi = "log1p"),
                     data = dd),
                 "has no exact 0, so xi runs to -1",
                 require = "has no exact 0, so xi runs to -1,")
})

test_that("the variance keeps its digits where it is small next to the
           mean", {
  # kappa near 0 leaves the atoms alone: Y is 0 or 1, a Bernoulli
  # variable with variance p0 (1 - p0)
  mu <- 1 - 1e-12
  p0 <- stats::plogis(-1 - stats::qlogis(mu))
  v <- ordbeta()$post$var_fn(list(mu = mu, phi = 5, xi = -1,
                                  kappa = 1e-300), list())
  expect_lt(abs(v - p0 * (1 - p0)) / (p0 * (1 - p0)), 1e3 * OB_ULPS)
})

test_that("no 0 with a group-level term in a log-link kappa does not warn",
          {
  skip_on_cran()
  # kappa_g = exp(b + v_g) is lognormal across groups, and only a finite
  # xi can express that spread: these fits have a finite maximum (the
  # logLik falls with xi held beyond the estimate), so a warning would be false
  for (seed in c(31, 32)) {
    set.seed(seed)
    G <- 40
    n <- 4000
    g <- factor(rep(seq_len(G), length.out = n))
    x <- rnorm(n)
    v <- rnorm(G, 0, 0.6)
    kap <- exp(log(13) + v)[g]
    mu <- stats::plogis(0.3 + 0.5 * x)
    m <- stats::qlogis(mu)
    u <- runif(n)
    y <- ifelse(u < stats::plogis(-12 - m), 0,
                ifelse(u >= stats::plogis(-12 + kap - m), 1,
                       stats::rbeta(n, mu * 6, (1 - mu) * 6)))
    expect_false(any(y == 0))
    d <- data.frame(y, x, g)
    w <- character()
    withCallingHandlers(
      frm(bf(y ~ x, kappa ~ 1 + (1 | g)), family = ordbeta(), data = d),
      warning = function(cnd) {
        w <<- c(w, conditionMessage(cnd))
        invokeRestart("muffleWarning")
      })
    expect_false(any(grepl("ordbeta: the response", w, fixed = TRUE)),
                 label = paste("seed", seed))
  }
})

test_that("a prior with a density on kappa silences the no-1 warning", {
  dd <- ob_data(315, n = 300)
  dd$y[dd$y == 1] <- 0.99
  # MAP has a maximum: kappa 4.86 and 2.13 on these data
  fit <- expect_no_warning(frm(bf(y ~ x), family = ordbeta(), data = dd,
                               prior = set_prior("normal(1, 0.5)",
                                                 class = "kappa")))
  expect_true(is.finite(summary(fit)$spec_pars["kappa", "Est.Error"]))
  expect_no_warning(frm(bf(y ~ x, kappa ~ 1), family = ordbeta(), data = dd,
                        prior = set_prior("normal(1, 0.5)",
                                          class = "Intercept",
                                          dpar = "kappa")))
  # the absent case: a prior on mu's slope leaves kappa free
  allow_warnings(frm(bf(y ~ x), family = ordbeta(), data = dd,
                     prior = set_prior("normal(0, 1)", class = "b",
                                       coef = "x")),
                 "has no exact 1, so kappa runs to Inf",
                 require = "has no exact 1, so kappa runs to Inf")
})

test_that("a cutpoint run off is a verdict of the certificate", {
  # the warning holds kappa from the standard-error check and the flat
  # test; as a plain warning it left the fit "certified"
  set.seed(3)
  x <- rnorm(200)
  y <- stats::plogis(0.3 + 0.5 * x + rnorm(200, 0, 0.8))
  y[1:20] <- 0
  fit <- suppressWarnings(frm(y ~ x, data = data.frame(y = y, x = x),
                              family = ordbeta()))
  expect_identical(fit$cert$level, "edge")
  expect_identical(names(fit$cert$reasons), "ordbeta_no_max")
  expect_identical(fit$cert$reasons$ordbeta_no_max$pars, "kappa_(Intercept)")
  expect_match(fit$cert$reasons$ordbeta_no_max$text, "has no exact 1",
               fixed = TRUE)
  expect_true(is.nan(summary(fit)$spec_pars["kappa", "Est.Error"]))
})

test_that("cutpoints run off have no standard error on any rounding", {
  skip_on_cran()
  # With no exact 0, xi falls and kappa rises with xi + kappa held, so
  # both run off: the inverse of the Hessian gave them standard errors of
  # 1148 and 53, which read as estimates'. They are NaN wherever shown,
  # with the reason. xi ~ g's contrasts, which the rows at 1 place
  # through xi + kappa, keep theirs, and so does a fitted mean, which
  # reads xi + kappa
  d0 <- ob_data(1, n = 300, xi = -7, kappa = 9)
  stopifnot(!any(d0$y == 0), any(d0$y == 1))
  d0$g <- factor(rep(c("a", "b", "c"), length.out = 300))
  run <- c("xi_(Intercept)", "kappa_(Intercept)")
  kept <- c("(Intercept)", "x", "phi_(Intercept)", "xi_gb", "xi_gc")
  short <- c("code", "gradient", "gradient_nonfinite")
  for (k in 0:19) {
    d <- d0
    d$x <- d0$x * (1 + 2e-15 * k)
    at <- paste("draw", k)
    fit <- allow_warnings(frm(bf(y ~ x, xi ~ g), family = ordbeta(),
                              data = d),
                          "has no exact 0", require = "has no exact 0")
    rs <- fit$cert$reasons
    expect_setequal(rs$ordbeta_no_max$pars, run)
    # a stop that rounding leaves short keeps that level, and the
    # standard errors of the stop: what needs the maximum is asked only
    # there
    is_short <- any(names(rs) %in% short)
    expect_identical(fit$cert$level, if (is_short) "short" else "edge",
                     info = at)
    se <- sqrt(diag(vcov(fit, full = TRUE)))
    expect_true(all(is.nan(se[run])), info = at)
    if (!is_short) expect_true(all(is.finite(se[kept])), info = at)
    lost <- sdr_of(fit)$se_lost
    expect_true(all(lost[run] %in% c("runoff", "limit")), info = at)
    s <- summary(fit)
    expect_true(is.nan(s$spec_pars["kappa", "Est.Error"]), info = at)
    expect_true(is.nan(s$fixed["xi_Intercept", "Est.Error"]), info = at)
    ci <- confint(fit)
    expect_true(all(is.nan(ci[run, 1:2])), info = at)
    if (!is_short) {
      expect_true(all(is.finite(ci[kept, 1:2])), info = at)
      expect_true(all(is.finite(fitted(fit)[, "Est.Error"])), info = at)
      # the Hessian's own direction of the run-off is marked as N's is,
      # also where the flat-subspace test lost it (draw 19 on the
      # reference BLAS), so one test asks it, whichever path lost it
      U <- sdr_of(fit)$se_null
      expect_true(all(attr(U, "limit")), info = at)
      expect_true(all(attr(U, "runoff")), info = at)
    }
  }
})

test_that("the run-off is held in what predictions read on every rounding", {
  skip_on_cran()
  # No exact 0, xi = -7. On some ulp draws the Hessian loses xi and kappa
  # itself before the run-off verdict, and the direction they run along
  # kept a variance of 0.007 (y ~ x, draw 15) and 0.018 (xi ~ g, draw 5)
  # in what predictions read, 1.02 and 0.117 of the largest kept
  # variance. The hold leaves rounding of the run-off's own variance,
  # which is up to 7e7 times the largest kept one: at most 1.4e-7 of it
  # on the other draws. The cut sits three decades from each
  set.seed(11)
  x <- rnorm(300)
  set.seed(201)
  m <- 0.3 + 0.5 * x
  p0 <- stats::plogis(-7 - m)
  p1 <- 1 - stats::plogis(-7 + 9 - m)
  u <- runif(300)
  mu <- stats::plogis(m)
  y <- stats::rbeta(300, mu * 6, (1 - mu) * 6)
  y[u < p0] <- 0
  y[u > 1 - p1] <- 1
  stopifnot(!any(y == 0), any(y == 1))
  g <- factor(rep(c("a", "b", "c"), length.out = 300))
  short <- c("code", "gradient", "gradient_nonfinite")
  for (form in c("y ~ x", "xi ~ g")) {
    f <- if (form == "y ~ x") y ~ x else bf(y ~ x, xi ~ g)
    for (k in 0:19) {
      at <- paste(form, "draw", k)
      d <- data.frame(y = y, x = x * (1 + 2e-15 * k), g = g)
      fit <- allow_warnings(frm(f, family = ordbeta(), data = d),
                            "has no exact 0", require = "has no exact 0")
      if (any(names(fit$cert$reasons) %in% short)) next
      N <- fit$cache$se_runoff_null
      P <- sdr_of(fit)$cov_fixed_prop
      ok <- is.finite(diag(P))
      P[!ok, ] <- 0
      P[, !ok] <- 0
      ro <- outer_par_names(fit) %in% fit$cache$se_runoff_named
      left <- colSums(N * (P %*% N)) / colSums(N^2)
      expect_true(max(left) < 1e-4 * max(diag(P)[ok & !ro]), info = at)
      # and the Hessian's own direction of the run-off asks a prediction
      # as N does
      U <- sdr_of(fit)$se_null
      expect_true(all(attr(U, "limit")), info = at)
      expect_true(all(attr(U, "runoff")), info = at)
    }
  }
})

test_that("an ordbeta() fit with rows at 0 and at 1 is untouched", {
  # the run-off path leaves the inverse of the Hessian as it is
  fit <- expect_no_warning(frm(y ~ x, family = ordbeta(),
                               data = ob_data(301, n = 300)))
  expect_identical(fit$cert$level, "certified")
  sdr <- sdr_of(fit)
  expect_null(fit$cache$se_runoff_named)
  expect_length(sdr$se_lost, 0L)
  expect_null(sdr$cov_fixed_raw)
  expect_true(all(is.finite(sqrt(diag(vcov(fit, full = TRUE))))))
})
