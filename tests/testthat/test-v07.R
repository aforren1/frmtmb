# Heavy reference-validation file: full runs happen locally and in CI
# (NOT_CRAN=true). CRAN only needs to see the package work, not the
# validation program re-derived, and this file is a main contributor
# to CRAN-condition check time.
skip_on_cran()

# v0.7: OSA residuals, interval censoring, discrete truncation,
# sampling bridge, natural-scale varcorr CIs, smooth edf.

test_that("OSA residuals are standard normal for correct models", {
  data(sleepstudy, package = "lme4", envir = environment())
  fit <- frm(bf(Reaction ~ Days + (Days | Subject)) + gaussian(),
             data = sleepstudy)
  r <- residuals(fit, type = "osa")[, "Estimate"]
  expect_length(r, 180)
  expect_gt(stats::ks.test(r, "pnorm")$p.value, 0.01)

  set.seed(201)
  dp <- data.frame(x = rnorm(300), g = factor(rep(1:15, 20)))
  dp$y <- rpois(300, exp(0.4 + 0.3 * dp$x + rnorm(15, 0, 0.4)[dp$g]))
  fitp <- frm(bf(y ~ x + (1 | g)) + poisson(), data = dp)
  rp <- residuals(fitp, type = "osa")[, "Estimate"]
  expect_gt(stats::ks.test(rp, "pnorm")$p.value, 0.01)
})

test_that("interval censoring matches a hand-rolled reference (brms#1070)", {
  set.seed(202)
  n <- 400
  x <- rnorm(n)
  ystar <- 1 + 0.6 * x + rnorm(n)
  # interval-censor a third of the observations into unit bins
  cen <- ifelse(seq_len(n) %% 3 == 0, 2, 0)
  ylo <- ifelse(cen == 2, floor(ystar), ystar)
  yhi <- ifelse(cen == 2, floor(ystar) + 1, NA)   # NA on non-interval rows
  dd <- data.frame(y = ylo, y2 = yhi, x = x, cen = cen)

  fit <- frm(bf(y | cens(cen, y2) ~ x) + gaussian(), data = dd)

  nll_ref <- function(p) {
    "[<-" <- RTMB::ADoverload("[<-")
    mu <- p$b[1] + p$b[2] * dd$x
    s <- exp(p$ls)
    ll <- RTMB::dnorm(dd$y, mu, s, log = TRUE)
    i2 <- which(dd$cen == 2)
    ll[i2] <- log(RTMB::pnorm((dd$y[i2] + 1 - mu[i2]) / s) -
                    RTMB::pnorm((dd$y[i2] - mu[i2]) / s))
    -sum(ll)
  }
  obj <- RTMB::MakeADFun(nll_ref, list(b = c(0, 0), ls = 0),
                         silent = TRUE)
  opt <- nlminb(obj$par, obj$fn, obj$gr)
  expect_lt(abs(as.numeric(logLik(fit)) - (-opt$objective)), 1e-6)

  # validations
  dd_bad <- dd; dd_bad$y2[dd_bad$cen == 2][1] <- NA
  expect_error(frm(bf(y | cens(cen, y2) ~ x) + gaussian(), data = dd_bad),
               "must not be NA")
  expect_error(frm(bf(y | cens(cen) ~ x) + gaussian(), data = dd),
               "needs upper bounds")
})

test_that("zero-truncated poisson matches glmmTMB truncated_poisson", {
  skip_if_not_installed("glmmTMB")
  set.seed(203)
  n <- 2000
  x <- rnorm(n)
  y <- rpois(n, exp(0.6 + 0.4 * x))
  keep <- y > 0
  dd <- data.frame(y = y[keep], x = x[keep])
  fit <- suppressWarnings(
    frm(bf(y | trunc(lb = 1) ~ x) + poisson(), data = dd)
  )
  ref <- glmmTMB::glmmTMB(y ~ x, family = glmmTMB::truncated_poisson,
                          data = dd)
  expect_loglik_equal(fit, ref, tol = 1e-6)
  expect_vector_equal(fixef_by_dpar(fit)$mu, unname(glmmTMB::fixef(ref)$cond),
                      tol = 1e-4)
  # trunc(lb = 0) on a count is no truncation, which brms accepts
  zero <- frm(bf(y | trunc(lb = 0) ~ x) + poisson(), data = dd)
  plain <- frm(bf(y ~ x) + poisson(), data = dd)
  expect_equal(as.numeric(logLik(zero)), as.numeric(logLik(plain)),
               tolerance = 1e-10)
})


test_that("confint_varcorr matches glmmTMB's natural-scale intervals", {
  skip_if_not_installed("glmmTMB")
  data(sleepstudy, package = "lme4", envir = environment())
  fit <- frm(bf(Reaction ~ Days + (Days | Subject)) + gaussian(),
             data = sleepstudy)
  cv <- confint_varcorr(fit)
  expect_identical(cv$type, c("sd", "sd", "cor"))
  expect_true(all(cv$lwr < cv$estimate & cv$estimate < cv$upr))

  ref <- glmmTMB::glmmTMB(Reaction ~ Days + (Days | Subject),
                          sleepstudy, REML = FALSE)
  ci_g <- confint(ref)   # wald, natural scale for sds
  sd_rows <- grep("Std\\.Dev", rownames(ci_g))
  expect_vector_equal(cv$estimate[1:2], unname(ci_g[sd_rows, "Estimate"]),
                      tol = 1e-3)
  expect_vector_equal(cv$lwr[1:2], unname(ci_g[sd_rows, "2.5 %"]),
                      tol = 0.05)
  expect_vector_equal(cv$upr[1:2], unname(ci_g[sd_rows, "97.5 %"]),
                      tol = 0.05)
})

test_that("the smooth edf is mgcv's", {
  set.seed(205)
  n <- 300
  dd <- data.frame(x = runif(n), z = runif(n))
  dd$y <- sin(3 * dd$x) + rnorm(n, 0, 0.3)
  # few rows, where the uncertainty of the standard deviation is large:
  # an edf that counts it gave 0.28 for mgcv's 0.90 on such data
  small <- dd[1:40, ]
  # mgcv's edf over the penalized coefficients, which are the first ones
  pen <- function(g) {
    vapply(g$smooth, function(s) {
      sum(g$edf[s$first.para:s$last.para]) - s$null.space.dim
    }, 0)
  }
  for (d in list(dd, small)) {
    for (reml in c(FALSE, TRUE)) {
      fit <- frm(y ~ s(x, k = 8), data = d, REML = reml)
      ref <- mgcv::gam(y ~ s(x, k = 8), data = d,
                       method = if (reml) "REML" else "ML")
      expect_lt(abs(unname(summary(fit)$smooth_edf) - pen(ref)), 1e-2)
    }
  }
  # a standard deviation at 0 is an edf of 0; -0.12 to -40 were printed
  flat <- dd
  y0 <- 2 * dd$x + rnorm(n)
  for (k in 0:4) {
    flat$y <- y0 * (1 + 2e-15 * k)
    e <- unname(summary(frm(y ~ s(z), data = flat))$smooth_edf)
    expect_lt(abs(e), 1e-3)
  }
})

test_that("marginaleffects works through the extension generics", {
  skip_if_not_installed("marginaleffects")
  skip_if_not_installed("glmmTMB")
  set.seed(206)
  dd <- data.frame(x = rnorm(300),
                   f = factor(sample(c("a", "b"), 300, replace = TRUE)),
                   g = factor(rep(1:15, 20)))
  dd$y <- rpois(300, exp(0.3 + 0.4 * dd$x + 0.5 * (dd$f == "b") +
                           rnorm(15, 0, 0.4)[dd$g]))
  fit <- frm(bf(y ~ x + f + (1 | g)) + poisson(), data = dd)
  ref <- glmmTMB::glmmTMB(y ~ x + f + (1 | g), family = poisson,
                          data = dd)

  # variables= keeps marginaleffects off the grouping factor (it has no
  # way to know g is a random-effect group for an external class)
  sl_f <- marginaleffects::avg_slopes(fit, newdata = dd,
                                      variables = c("x", "f"))
  sl_g <- suppressWarnings(
    marginaleffects::avg_slopes(ref, newdata = dd,
                                variables = c("x", "f"))
  )
  of <- order(sl_f$term); og <- order(sl_g$term)
  expect_vector_equal(sl_f$estimate[of], sl_g$estimate[og], tol = 1e-4)
  # glmmTMB holds the group-level effects at their modes; with the
  # coefficient block alone as vcov, so does frmtmb, and the standard
  # errors agree. The default holds the effects' uncertainty as well
  # (test-marginaleffects-re.R)
  nm <- interop_coef_names(fit)
  w <- "covers the coefficients of get_coef() alone"
  sl_h <- allow_warnings(marginaleffects::avg_slopes(
    fit, newdata = dd, variables = c("x", "f"),
    vcov = marginaleffects::get_vcov(fit)[nm, nm]), w, require = w)
  oh <- order(sl_h$term)
  expect_vector_equal(sl_h$std.error[oh], sl_g$std.error[og], tol = 1e-3)
  expect_false(isTRUE(all.equal(sl_f$std.error[of], sl_h$std.error[oh])))

  cm_f <- allow_warnings(marginaleffects::avg_comparisons(fit, newdata = dd,
                                                          variables = "f"),
                         mfx_se_part)
  expect_true(is.finite(cm_f$estimate))
})
