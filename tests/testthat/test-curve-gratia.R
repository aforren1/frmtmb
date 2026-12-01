## Against mgcv and gratia, which is where the claims about this
## package's method are settled.
##
## Two different comparisons live here and they must not be confused.
## The MODEL comparison asks whether frmtmb's ML fit is mgcv's, which
## the core case-studies vignette already establishes and which is
## re-checked here because everything else rests on it. The ALGORITHM
## comparison asks whether this package's max-deviation simulation is
## gratia's, and it is run on gratia's own inputs so that a difference
## in the fitted covariance cannot be mistaken for a difference in the
## method.

sp_gratia_data <- function(n = 300, seed = 7) {
  set.seed(seed)
  d <- data.frame(x = sort(stats::runif(n)))
  d$y <- 2 * sin(pi * d$x) + 0.6 * d$x + stats::rnorm(n, 0, 0.4)
  d
}

test_that("frmtmb reproduces the mgcv ML fit this package reads curves off", {
  skip_if_not_installed("mgcv")
  d <- sp_gratia_data()
  fit <- frmtmb::frm(frmtmb::bf(y ~ s(x, k = 10)),
                     family = stats::gaussian(), data = d)
  gm <- mgcv::gam(y ~ s(x, k = 10), data = d, method = "ML")
  # frmtmb's marginal log likelihood IS mgcv's ML score
  expect_equal(as.numeric(stats::logLik(fit)),
               as.numeric(-gm$gcv.ubre), tolerance = 1e-6)
  g <- data.frame(x = seq(0, 1, length.out = 40))
  cv <- frm_curve(fit, newdata = g, simultaneous = FALSE)
  expect_equal(cv$.estimate,
               as.numeric(mgcv::predict.gam(gm, newdata = g)),
               tolerance = 1e-4)
})

test_that("the max-deviation simulation is gratia's, on gratia's own inputs", {
  skip_if_not_installed("mgcv")
  skip_if_not_installed("gratia")
  skip_on_cran()
  d <- sp_gratia_data()
  gm <- mgcv::gam(y ~ s(x, k = 10), data = d, method = "ML")
  g <- data.frame(x = seq(0, 1, length.out = 60))
  sm <- gm$smooth[[1L]]
  cs <- sm$first.para:sm$last.para
  Cg <- mgcv::PredictMat(sm, g)
  Xp <- mgcv::predict.gam(gm, newdata = g, type = "lpmatrix")
  # From 0.12.1 gratia draws the smooth plus the uncertainty in the
  # overall mean, every other column at its column mean (its default
  # overall_uncertainty = TRUE), and divides it by its own standard
  # error, smooth_estimates()'s .se. With only an intercept beside the
  # smooth that is the whole predictor, frm_curve()'s curve; the next
  # test has a fit where it is not.
  Sfull <- Xp %*% gm$Vp %*% t(Xp)
  div <- sqrt(diag(Sfull))
  nsim <- 100000L
  mine <- curve_sim_crit(Sfull, div, nsim, 0.95, seed = 11)
  ci <- stats::confint(gm, parm = "s(x)", type = "simultaneous", data = g,
                       nsim = nsim, level = 0.95)
  theirs <- unique(round((ci$.upper_ci - ci$.estimate) / ci$.se, 8))
  expect_length(theirs, 1L)
  expect_true(is.finite(mine$mcse) && mine$mcse > 0)
  # Two independent estimates of one quantile, each with standard error
  # mcse, differ with standard error sqrt(2) mcse; allow four of those.
  # The eigenvectors behind this package's draws differ by BLAS, so on
  # another platform this is another draw, not the same number.
  tol <- 4 * sqrt(2) * mine$mcse
  # expect_lt() takes no info argument; the label carries the version
  expect_lt(abs(mine$crit - theirs), tol,
            label = "|whole - gratia| (needs gratia >= 0.12.1)")
  # gratia 0.11.2 and earlier divided the SMOOTH-ONLY deviation by the
  # same whole-predictor standard error, a critical value 7 percent
  # smaller on this fit and about 50 mcse from this one. Both assertions
  # fail there, so the test tells THAT construction from the whole
  # predictor's. It cannot tell the whole predictor from the smooth-only
  # deviation over its OWN standard error, which is about 3 mcse away
  # here; gratia's code, not this simulation, rules that one out.
  Ssm <- Cg %*% gm$Vp[cs, cs] %*% t(Cg)
  old <- curve_sim_crit(Ssm, div, nsim, 0.95, seed = 11)
  expect_gt(abs(old$crit - theirs), tol,
            label = "|smooth-only - gratia| (needs gratia >= 0.12.1)")
})

test_that("beside another term gratia holds it at its column mean", {
  skip_if_not_installed("mgcv")
  skip_if_not_installed("gratia")
  skip_on_cran()
  set.seed(3)
  n <- 400
  d <- data.frame(x = stats::runif(n),
                  fac = factor(sample(c("a", "b"), n, TRUE,
                                      prob = c(0.8, 0.2))))
  d$y <- sin(2 * pi * d$x) + 2 * (d$fac == "b") + stats::rnorm(n, 0, 0.5)
  gm <- mgcv::gam(y ~ fac + s(x, k = 10), data = d, method = "ML")
  g <- data.frame(x = seq(0, 1, length.out = 60))
  sm <- gm$smooth[[1L]]
  nsim <- 100000L
  # fac is in gratia's data only so that 0.11.2 runs and fails on the
  # assertions instead of stopping; 0.12.1 reads x alone
  gf <- data.frame(x = g$x, fac = factor("a", levels = c("a", "b")))
  ci <- stats::confint(gm, parm = "s(x)", type = "simultaneous", data = gf,
                       nsim = nsim, level = 0.95)
  theirs <- unique(round((ci$.upper_ci - ci$.estimate) / ci$.se, 8))
  expect_length(theirs, 1L)
  # gratia 0.12.1's design: the column means (1 for the intercept, the
  # share of level b for fac), the smooth's columns in place of theirs
  Xcm <- matrix(gm$cmX, nrow(g), length(stats::coef(gm)), byrow = TRUE)
  Xcm[, sm$first.para:sm$last.para] <- mgcv::PredictMat(sm, g)
  Scm <- Xcm %*% gm$Vp %*% t(Xcm)
  cm <- curve_sim_crit(Scm, sqrt(diag(Scm)), nsim, 0.95, seed = 11)
  tol <- 4 * sqrt(2) * cm$mcse
  expect_lt(abs(cm$crit - theirs), tol,
            label = "|column-mean - gratia| (needs gratia >= 0.12.1)")
  # frm_curve()'s curve at fac = "b", the whole predictor at a level.
  # The rare level carries the most uncertainty in fac's coefficient, a
  # shift shared by every grid point, so its deviations move together
  # and its critical value is SMALLER than gratia's: 11 to 14 sqrt(2)
  # mcse over 20 seeds. No level gives gratia's column mean of about
  # 0.2. Both assertions target gratia 0.12.1 and fail on 0.11.2.
  nd <- data.frame(x = g$x, fac = factor("b", levels = c("a", "b")))
  Xb <- mgcv::predict.gam(gm, newdata = nd, type = "lpmatrix")
  Sb <- Xb %*% gm$Vp %*% t(Xb)
  at_b <- curve_sim_crit(Sb, sqrt(diag(Sb)), nsim, 0.95, seed = 11)
  expect_gt(theirs - at_b$crit, tol,
            label = "gratia - level b (needs gratia >= 0.12.1)")
})

test_that("gratia's .se is the full predictor's, the divisor of its band", {
  skip_if_not_installed("mgcv")
  skip_if_not_installed("gratia")
  d <- sp_gratia_data()
  gm <- mgcv::gam(y ~ s(x, k = 10), data = d, method = "ML")
  g <- data.frame(x = seq(0, 1, length.out = 30))
  se_g <- gratia::smooth_estimates(gm, select = "s(x)", data = g)$.se
  Xp <- mgcv::predict.gam(gm, newdata = g, type = "lpmatrix")
  full <- sqrt(rowSums((Xp %*% gm$Vp) * Xp))
  sm <- gm$smooth[[1L]]
  cs <- sm$first.para:sm$last.para
  Cg <- mgcv::PredictMat(sm, g)
  only <- sqrt(rowSums((Cg %*% gm$Vp[cs, cs]) * Cg))
  expect_equal(unname(se_g), unname(full), tolerance = 1e-8)
  expect_gt(max(abs(se_g / only - 1)), 0.05)
})

test_that("first derivatives agree with gratia's to the fit difference", {
  skip_if_not_installed("mgcv")
  skip_if_not_installed("gratia")
  d <- sp_gratia_data()
  fit <- frmtmb::frm(frmtmb::bf(y ~ s(x, k = 10)),
                     family = stats::gaussian(), data = d)
  gm <- mgcv::gam(y ~ s(x, k = 10), data = d, method = "ML")
  g <- data.frame(x = seq(0.05, 0.95, length.out = 25))
  d1 <- frm_curve_deriv(fit, var = "x", order = 1, newdata = g,
                        simultaneous = FALSE)
  gd <- gratia::derivatives(gm, select = "s(x)", data = g, order = 1,
                            type = "central", eps = 1e-7)
  # the two fitted curves themselves differ by about 6e-07, and
  # differentiating divides a difference of that size by 2 eps
  expect_lt(max(abs(d1$.estimate - gd$.derivative)), 1e-4)
  # the standard errors differ by a few percent, and for a stated
  # reason: mgcv's Vp is conditional on the smoothing parameter and the
  # joint precision this package inverts is not
  expect_lt(max(abs(d1$.se / gd$.se - 1)), 0.15)
  expect_gt(max(abs(d1$.se / gd$.se - 1)), 0.005)
})

test_that("the second derivative is the one a fixed eps of 1e-7 gets wrong", {
  skip_if_not_installed("mgcv")
  d <- sp_gratia_data()
  fit <- frmtmb::frm(frmtmb::bf(y ~ s(x, k = 10)),
                     family = stats::gaussian(), data = d)
  gm <- mgcv::gam(y ~ s(x, k = 10), data = d, method = "ML")
  g <- data.frame(x = seq(0.05, 0.95, length.out = 25))
  d2 <- frm_curve_deriv(fit, var = "x", order = 2, newdata = g,
                        simultaneous = FALSE)
  # mgcv's own lpmatrix at the same stencil is the reference: it uses a
  # different package's basis code and the same step size
  stencil <- function(e) {
    gl <- g; gl$x <- g$x - e
    gh <- g; gh$x <- g$x + e
    (mgcv::predict.gam(gm, newdata = gh, type = "lpmatrix") -
       2 * mgcv::predict.gam(gm, newdata = g, type = "lpmatrix") +
       mgcv::predict.gam(gm, newdata = gl, type = "lpmatrix")) / e^2
  }
  ref <- as.numeric(stencil(1e-4 * diff(range(g$x))) %*% stats::coef(gm))
  good_err <- max(abs(d2$.estimate - ref))
  expect_lt(good_err, 1e-3)
  # and the same calculation at 1e-7, gratia's fixed default up to
  # 0.11.2 (0.12.1 scales its step by the range), is wrong by two
  # orders of magnitude more. The SIZE of that error is roundoff and
  # so is platform-dependent, measured 1.76 here against 0.42 on the
  # Linux runner, which is why neither number is asserted: what is
  # asserted is that it dwarfs the adaptive step's error and is a
  # visible fraction of the second derivative's own scale.
  bad <- as.numeric(stencil(1e-7) %*% stats::coef(gm))
  bad_err <- max(abs(bad - ref))
  expect_gt(bad_err, 100 * good_err)
  expect_gt(bad_err / max(abs(ref)), 0.005)
})
