# compois() is glmmTMB's compois(): the COM-Poisson in the MEAN
# parameterization of RTMB::dcompois2(), with mu the mean and nu the
# dispersion (glmmTMB's 1 / sigma). brms's mode form is
# brmsfamily("com_poisson") (test-com-poisson.R). The reference solves for
# the rate that puts the mean at mu over a support far longer than the
# mass reaches, with uniroot(), which shares nothing with TMB's own solve.

cmp2_lse <- function(v) max(v) + log(sum(exp(v - max(v))))
cmp2_ref <- function(mu, nu, K = 4000L) {
  y <- 0:K
  lg <- nu * lgamma(y + 1)
  mean_at <- function(ll) {
    lw <- y * ll - lg
    sum(y * exp(lw - cmp2_lse(lw)))
  }
  ll <- stats::uniroot(function(l) mean_at(l) - mu,
                       nu * log(mu) + c(-30, 30), tol = 1e-14)$root
  lw <- y * ll - lg
  lp <- lw - cmp2_lse(lw)
  list(y = y, lp = lp, var = sum((y - mu)^2 * exp(lp)))
}

test_that("compois() is the mean parameterization of RTMB::dcompois2()", {
  fam <- compois()
  expect_identical(fam$dpars, c("mu", "nu"))
  expect_identical(fam$links$nu$name, "log")
  # outside RTMB's Laplace region; the rate is TMB's solve, to 1e-9
  for (mu in c(0.5, 5, 50)) for (nu in c(0.3, 1, 3)) {
    r <- cmp2_ref(mu, nu)
    y <- unique(round(c(0, 1, mu, 2 * mu + 5)))
    expect_equal(fam$lpdf(y, list(mu = mu, nu = nu), list()), r$lp[y + 1],
                 tolerance = 1e-8, info = paste(mu, nu))
    expect_identical(fam$post$mean_fn(list(mu = mu, nu = nu), list()), mu)
    expect_equal(fam$post$var_fn(list(mu = mu, nu = nu), list()), r$var,
                 tolerance = 1e-10, info = paste(mu, nu))
  }
})

test_that("compois()'s CDF and survivor are the sums of its masses", {
  for (p in list(c(0.5, 0.3), c(3, 2), c(20, 1), c(50, 3))) {
    r <- cmp2_ref(p[1], p[2])
    q <- unique(pmax(0, round(p[1] + c(-3, 0, 3, 10) * sqrt(r$var))))
    got <- frmtmb:::compois_cdf_log(q, p[1], p[2])
    lF <- vapply(q, function(k) cmp2_lse(r$lp[seq_len(k + 1)]), 0)
    lS <- vapply(q, function(k) cmp2_lse(r$lp[-seq_len(k + 1)]), 0)
    expect_equal(exp(got$lF), exp(lF), tolerance = 1e-8,
                 info = paste(p, collapse = " "))
    expect_equal(exp(got$lS), exp(lS), tolerance = 1e-8,
                 info = paste(p, collapse = " "))
  }
  expect_identical(frmtmb:::compois_cdf_log(-1, 3, 2),
                   list(lF = -Inf, lS = 0))
  # a right-censored row and a truncated one through the row density
  fam <- compois()
  r <- cmp2_ref(3, 2)
  expect_equal(frmtmb::row_lpdf(fam, 4, 4, list(mu = 3, nu = 2),
                                list(cens = 1, cens_y2 = 3), NULL,
                                exact = TRUE),
               cmp2_lse(r$lp[-(1:5)]), tolerance = 1e-8)
  expect_equal(frmtmb::row_lpdf(fam, 3, 3, list(mu = 3, nu = 2),
                                list(trunc_lb = 2, trunc_ub = 6), NULL,
                                exact = TRUE),
               r$lp[4] - cmp2_lse(r$lp[3:7]), tolerance = 1e-8)
})

test_that("compois()'s draws have mean mu", {
  fam <- compois()
  set.seed(20261204)
  for (p in list(c(3, 2), c(3, 0.3), c(20, 3))) {
    r <- cmp2_ref(p[1], p[2])
    y <- fam$sim(list(mu = p[1], nu = p[2]), list(), 40000)
    expect_lt(abs(mean(y) - p[1]) / sqrt(r$var / length(y)), 5,
              label = paste(p, collapse = " "))
  }
})

test_that("compois() matches glmmTMB's compois()", {
  skip_if_not_installed("glmmTMB")
  set.seed(11)
  n <- 600
  x <- stats::rnorm(n)
  z <- stats::rnorm(n)
  mu <- exp(1 + 0.4 * x)
  nu <- exp(0.5 - 0.6 * z)
  y <- vapply(seq_len(n), function(i) {
    k <- 0:400
    sample(k, 1, prob = exp(RTMB::dcompois2(k, mu[i], nu[i], log = TRUE)))
  }, 0)
  d <- data.frame(x, z, y)
  g <- glmmTMB::glmmTMB(y ~ x, dispformula = ~ z,
                        family = glmmTMB::compois(), data = d)
  f <- frm(bf(y ~ x, nu ~ z), family = compois(), data = d)
  # glmmTMB's dispersion is sigma = 1 / nu, so its coefficients change sign
  gc <- c(glmmTMB::fixef(g)$cond, -glmmTMB::fixef(g)$disp)
  gs <- sqrt(c(diag(stats::vcov(g)$cond), diag(stats::vcov(g)$disp)))
  fe <- fixef(f)[c("Intercept", "x", "nu_Intercept", "nu_z"), ]
  expect_lt(max(abs(fe[, "Estimate"] - gc) / gs), 1e-3)
  expect_lt(max(abs(fe[, "Est.Error"] / gs - 1)), 1e-3)
  ll <- as.numeric(stats::logLik(g))
  expect_lt(abs(as.numeric(stats::logLik(f)) / ll - 1), 1e-8)
})

test_that("compois has its compat rows", {
  st <- function(a) {
    s <- frm_compat(a, "compois")
    s$status[s$feature_b == "compois"]
  }
  expect_identical(st("cens()"), "works")
  expect_identical(st("trunc()"), "conditional")
  expect_identical(st("nl"), "works")
})

test_that("compois never gives brms's mode form, and com_poisson always does", {
  # 0.86.0's compois() was this mean form; the round of 2026-12-03 first
  # made compois() the mode form and then gave the mode form to
  # brmsfamily("com_poisson") alone. A count whose mean differs from its
  # mode tells the two apart: at mu = 3, nu = 2 the mean form's mean is 3
  # and the mode form's is 2.737
  mean_form <- list(compois(), brmsfamily("compois"),
                    frmtmb:::as_frmtmb_family("compois"),
                    frmtmb:::as_frmtmb_family(compois))
  for (f in mean_form) {
    expect_identical(f$family, "compois")
    expect_identical(f$dpars, c("mu", "nu"))
    expect_identical(f$post$mean_fn(list(mu = 3, nu = 2), list()), 3)
  }
  mode_form <- list(brmsfamily("com_poisson"),
                    frmtmb:::as_frmtmb_family("com_poisson"))
  if (requireNamespace("brms", quietly = TRUE)) {
    mode_form <- c(mode_form, list(frmtmb:::as_frmtmb_family(
      brms::brmsfamily("com_poisson"))))
  }
  for (f in mode_form) {
    expect_identical(f$family, "com_poisson")
    expect_identical(f$dpars, c("mu", "shape"))
    expect_lt(f$post$mean_fn(list(mu = 3, shape = 2), list()), 2.75)
  }
  # no exported constructor answers to the brms name, as in brms
  expect_false("com_poisson" %in% getNamespaceExports("frmtmb"))
  # a fit by name: the mean form's exp(Intercept) is the mean count
  set.seed(5)
  d <- data.frame(y = stats::rpois(300, 4))
  fit <- frm(y ~ 1, family = "compois", data = d)
  expect_identical(family(fit)$family, "compois")
  expect_lt(abs(exp(fixef(fit)["Intercept", "Estimate"]) / mean(d$y) - 1),
            1e-3)
})

test_that("compois's lower-tail windows keep their digits", {
  # a window of small mass below the mode reads log S near 0 to relative
  # accuracy (log S near -F); with the upper-tail sum's share used there
  # these rows were -690.78, the floor, for -100.77
  fam <- compois()
  r <- cmp2_ref(5, 50)
  row <- function(y, av, mu = 5, nu = 50) {
    frmtmb::row_lpdf(fam, y, y, list(mu = mu, nu = nu), av, NULL,
                     exact = TRUE)
  }
  expect_equal(row(0, list(cens = 2, cens_y2 = 1)), r$lp[2],
               tolerance = 1e-10)
  expect_equal(row(1, list(cens = -1, trunc_lb = 1, trunc_ub = 16)),
               r$lp[2] - cmp2_lse(r$lp[2:17]), tolerance = 1e-10)
  # inside RTMB's Laplace region (mean 150, nu 10) the window (110, 111]
  # was -633 off; what remains is TMB's rate solve, which this
  # reference does not share, 4e-7 on the log scale
  r <- cmp2_ref(150, 10)
  got <- row(110, list(cens = 2, cens_y2 = 111), 150, 10)
  expect_equal(got, r$lp[112], tolerance = 1e-7)
})

test_that("compois's survivor of a broad distribution is its upper sum", {
  # mean 3000, nu 0.05 (sd 245): a 100-term window and the geometric
  # bound put log S 1e-2 off; the window is now about 6 sd of it
  r <- cmp2_ref(3000, 0.05, K = 25000L)
  q <- c(3500, 4000, 4225)
  got <- frmtmb:::compois_cdf_log(q, 3000, 0.05)
  lS <- vapply(q, function(k) cmp2_lse(r$lp[-seq_len(k + 1)]), 0)
  expect_equal(exp(got$lS), exp(lS), tolerance = 1e-7)
})
