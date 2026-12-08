# compois() is glmmTMB's compois(): the COM-Poisson in the MEAN
# parameterization of TMB's dcompois2(), with mu the mean and nu the
# dispersion (glmmTMB's 1 / sigma). brms's mode form is
# brmsfamily("com_poisson") (test-com-poisson.R). The reference solves for
# the rate that puts the mean at mu over a support far longer than the
# mass reaches, with uniroot(), which shares nothing with frmtmb's solve.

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

test_that("compois() is the mean parameterization of TMB's dcompois2()", {
  fam <- compois()
  expect_identical(fam$dpars, c("mu", "nu"))
  expect_identical(fam$links$nu$name, "log")
  for (mu in c(0.5, 5, 50)) for (nu in c(0.3, 1, 3)) {
    r <- cmp2_ref(mu, nu)
    y <- unique(round(c(0, 1, mu, 2 * mu + 5)))
    expect_equal(fam$lpdf(y, list(mu = mu, nu = nu), list()), r$lp[y + 1],
                 tolerance = 1e-10, info = paste(mu, nu))
    expect_identical(fam$post$mean_fn(list(mu = mu, nu = nu), list()), mu)
    expect_equal(fam$post$var_fn(list(mu = mu, nu = nu), list()), r$var,
                 tolerance = 1e-10, info = paste(mu, nu))
  }
  # where the solved mode passes 100, RTMB::dcompois2()'s constant was a
  # Laplace approximation and its log mass 1.2e-6 off at mean 150, nu 3;
  # its rate solve stopped at a relative step of 1e-9
  for (p in list(c(150, 3), c(700, 0.3), c(1000, 5))) {
    r <- cmp2_ref(p[1], p[2])
    y <- round(p[1] + c(-3, 0, 3) * sqrt(r$var))
    expect_equal(fam$lpdf(y, list(mu = p[1], nu = p[2]), list()),
                 r$lp[y + 1], tolerance = 1e-10,
                 info = paste(p, collapse = " "))
  }
})

test_that("compois()'s CDF and survivor are the sums of its masses", {
  for (p in list(c(0.5, 0.3), c(3, 2), c(20, 1), c(50, 3))) {
    r <- cmp2_ref(p[1], p[2])
    q <- unique(pmax(0, round(p[1] + c(-3, 0, 3, 10) * sqrt(r$var))))
    got <- frmtmb:::compois_cdf_log(q, p[1], p[2])
    lF <- vapply(q, function(k) cmp2_lse(r$lp[seq_len(k + 1)]), 0)
    lS <- vapply(q, function(k) cmp2_lse(r$lp[-seq_len(k + 1)]), 0)
    expect_equal(exp(got$lF), exp(lF), tolerance = 1e-10,
                 info = paste(p, collapse = " "))
    expect_equal(exp(got$lS), exp(lS), tolerance = 1e-10,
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
               cmp2_lse(r$lp[-(1:5)]), tolerance = 1e-10)
  expect_equal(frmtmb::row_lpdf(fam, 3, 3, list(mu = 3, nu = 2),
                                list(trunc_lb = 2, trunc_ub = 6), NULL,
                                exact = TRUE),
               r$lp[4] - cmp2_lse(r$lp[3:7]), tolerance = 1e-10)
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
  # 0.86.0's compois() was this mean form; 0.87.0 first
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
  # at mean 150, nu 10 the window (110, 111] was -633 off when the
  # survivor was the complement of a CDF read through RTMB's Laplace
  # constant
  r <- cmp2_ref(150, 10)
  got <- row(110, list(cens = 2, cens_y2 = 111), 150, 10)
  expect_equal(got, r$lp[112], tolerance = 1e-10)
})

test_that("compois's survivor of a broad distribution is its upper sum", {
  # mean 3000, nu 0.05 (sd 245): a 100-term window and the geometric
  # bound put log S 1e-2 off
  r <- cmp2_ref(3000, 0.05, K = 25000L)
  q <- c(3500, 4000, 4225)
  got <- frmtmb:::compois_cdf_log(q, 3000, 0.05)
  lS <- vapply(q, function(k) cmp2_lse(r$lp[-seq_len(k + 1)]), 0)
  expect_equal(exp(got$lS), exp(lS), tolerance = 1e-10)
})

test_that("compois() solves its rate at a tiny or a large dispersion", {
  fam <- compois()
  ref_small <- function(mu, nu, K = 4000L) {
    y <- 0:K
    lg <- nu * lgamma(y + 1)
    mean_at <- function(ll) {
      lw <- y * ll - lg
      sum(y * exp(lw - cmp2_lse(lw)))
    }
    ll <- stats::uniroot(function(l) mean_at(l) - mu, c(-50, -1e-8),
                         tol = 1e-14)$root
    lw <- y * ll - lg
    lw - cmp2_lse(lw)
  }
  # mean 0.1 at nu 1e-4: the solved mode is exp(-745.1), which underflows
  # to 0, where dpois(j, 0) is a point mass at 0 and the mean read 0
  r <- ref_small(0.1, 1e-4)
  expect_equal(fam$lpdf(0:3, list(mu = 0.1, nu = 1e-4), list()), r[1:4],
               tolerance = 1e-10)
  # mean 0.001 at nu 200: RTMB's solve stopped after its iteration limit,
  # with the log mass 199 off
  r <- ref_small(0.001, 200, K = 50L)
  allow_warnings(
    got <- fam$lpdf(0:1, list(mu = 0.001, nu = 200), list()),
    "Maximum number of iterations")
  expect_equal(got, r[1:2], tolerance = 1e-10)
})

test_that("compois() is NaN past the sums' limit, and says so", {
  fam <- compois()
  got <- allow_warnings(fam$lpdf(3, list(mu = 2e9, nu = 1), list()),
                        c("past the limit of the sums",
                          "Maximum number of iterations"),
                        require = "past the limit of the sums")
  expect_true(is.nan(got))
  d <- data.frame(y = c(2e9, 2e9 + 5, 2e9 - 3))
  expect_error(frm(y ~ 1, family = compois(), data = d),
               "counts must be below 1e9")
})

test_that("compois()'s objective does not depend on earlier evaluations", {
  # the rate solve starts from the same guess at every call, so the
  # objective and gradient at a point are the same whatever came before;
  # with the solve started from the last solution they moved by up to
  # 7.6e-11 at the maximum, and by 100 nats where the mean is flat in
  # the rate (counts near 3 at nu near 400)
  set.seed(77)
  for (nu0 in c(2, 400)) {
    y <- if (nu0 > 100) sample(2:5, 200, TRUE) else stats::rpois(200, 3)
    ob <- frm(bf(y ~ 1, nu ~ 1), family = compois(), data = data.frame(y),
              dry_run = "objective")$obj
    p <- c(log(3), log(nu0))
    f0 <- ob$fn(p)
    g0 <- ob$gr(p)
    ob$fn(p + c(0.01, 0.05))
    ob$gr(p + c(0.01, 0.05))
    expect_identical(ob$fn(p), f0, label = paste("fn, nu", nu0))
    ob$fn(p - c(0.01, 0.05))
    expect_identical(ob$gr(p), g0, label = paste("gr, nu", nu0))
  }
})
