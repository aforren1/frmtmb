# mixture(refcat = NA), brms 2.24.0 (#1450): every theta<k> has a
# formula and none is held at 0, so the weights are the softmax of all
# K predictors. Adding one constant to every theta<k> changes nothing,
# so the coefficients the theta formulas share lie on a flat direction.
# brms identifies it only through priors; a fit here stops on it and
# the standard-error check names it. The identified functions (the
# log-likelihood, the weights, the fitted values) are those of the
# reference-category fit of the same model.

rcna_data <- function() {
  set.seed(1450)
  n <- 400
  x <- stats::rnorm(n)
  cls <- stats::rbinom(n, 1, stats::plogis(-0.3 + 0.8 * x))
  data.frame(x = x, y = ifelse(cls == 1, stats::rnorm(n, 4, 1),
                               stats::rnorm(n, 0, 1)))
}

rcna_flat <- "Standard errors are not available"

rcna_fit <- function(d) {
  allow_warnings(
    frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x),
        family = mixture(gaussian(), gaussian(), refcat = NA), data = d),
    rcna_flat, require = rcna_flat)
}

test_that("refcat takes NULL or NA, in brms's words", {
  expect_error(mixture(gaussian(), gaussian(), refcat = "a"),
               "'refcat' can only be NULL or NA", class = "frmtmb_error")
  expect_error(mixture(gaussian(), gaussian(), refcat = 1),
               "'refcat' can only be NULL or NA", class = "frmtmb_error")
  expect_error(mixture(gaussian(), gaussian(), refcat = c(NA, NA)),
               "'refcat' can only be NULL or NA", class = "frmtmb_error")
  d <- rcna_data()
  expect_error(frm(bf(y ~ 1, theta2 ~ x),
                   family = mixture(gaussian(), gaussian(), refcat = NA),
                   data = d),
               "all mixing proportions must be predicted",
               class = "frmtmb_error")
  # with no theta formula refcat does nothing, as in brms
  a <- frm(bf(y ~ 1), family = mixture(gaussian(), gaussian(), refcat = NA),
           data = d)
  b <- frm(bf(y ~ 1), family = mixture(gaussian(), gaussian()), data = d)
  expect_identical(as.numeric(logLik(a)), as.numeric(logLik(b)))
})

test_that("refcat = NA has brms's names and the reference fit's model", {
  d <- rcna_data()
  f <- rcna_fit(d)
  f0 <- frm(bf(y ~ 1, theta2 ~ x),
            family = mixture(gaussian(), gaussian()), data = d)
  expect_setequal(rownames(fixef(f)),
                  c("mu1_Intercept", "mu2_Intercept", "theta1_Intercept",
                    "theta1_x", "theta2_Intercept", "theta2_x"))
  ll <- as.numeric(logLik(f))
  expect_lt(abs(ll - as.numeric(logLik(f0))) / abs(ll), 1e-8)
  # theta2 - theta1 is the reference fit's theta2 (component 1 held at
  # 0 there); measured in that fit's standard errors
  b <- fixef(f)[, "Estimate"]
  r0 <- fixef(f0)
  for (cf in c("Intercept", "x")) {
    nm <- paste0("theta2_", cf)
    dif <- b[[nm]] - b[[paste0("theta1_", cf)]]
    expect_lt(abs(dif - r0[nm, "Estimate"]) / r0[nm, "Est.Error"], 1e-2)
  }
  # the weights and the fitted values, against the spread of the
  # reference fit's weights
  p <- mixture_probs(f)
  p0 <- mixture_probs(f0)
  expect_lt(max(abs(p - p0)) / stats::sd(p0[, 2]), 1e-3)
  e <- fitted(f)[, "Estimate"]
  e0 <- fitted(f0)[, "Estimate"]
  expect_lt(max(abs(e - e0)) / stats::sd(e0), 1e-3)
  w1 <- as.numeric(frm_linpred(f, dpar = "theta1", type = "response"))
  w2 <- as.numeric(frm_linpred(f0, dpar = "theta2", type = "response"))
  expect_lt(max(abs(w1 - (1 - w2))) / stats::sd(w2), 1e-3)
})

test_that("the flat direction is not a degree of freedom", {
  d <- rcna_data()
  f0 <- frm(bf(y ~ 1, theta2 ~ x),
            family = mixture(gaussian(), gaussian()), data = d)
  expect_identical(attr(logLik(rcna_fit(d)), "df"), attr(logLik(f0), "df"))
  expect_lt(abs(AIC(rcna_fit(d)) - AIC(f0)), 1e-3)
  # only the intercept is shared: x is in theta1's formula alone
  f1 <- allow_warnings(
    frm(bf(y ~ 1, theta1 ~ x, theta2 ~ 1),
        family = mixture(gaussian(), gaussian(), refcat = NA), data = d),
    rcna_flat, require = rcna_flat)
  expect_identical(attr(logLik(f1), "df"), attr(logLik(f0), "df"))
  # the designs of two thetas share columns that the third does not
  f3 <- allow_warnings(
    frm(bf(y ~ 1, theta1 ~ x, theta2 ~ I(2 * x + 1), theta3 ~ 1),
        family = mixture(gaussian(), gaussian(), gaussian(), refcat = NA),
        data = d), rcna_flat, require = rcna_flat)
  expect_identical(mixture_shift_df(f3), 1L)
  f4 <- allow_warnings(
    frm(bf(y ~ 1, theta1 ~ x, theta2 ~ I(2 * x + 1)),
        family = mixture(gaussian(), gaussian(), refcat = NA), data = d),
    rcna_flat, require = rcna_flat)
  expect_identical(mixture_shift_df(f4), 2L)
})

test_that("the standard-error check names the flat direction", {
  d <- rcna_data()
  msg <- NULL
  f <- withCallingHandlers(
    frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x),
        family = mixture(gaussian(), gaussian(), refcat = NA), data = d),
    warning = function(w) {
      msg <<- c(msg, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_length(msg, 1L)
  for (nm in c("theta1_(Intercept)", "theta1_x", "theta2_(Intercept)",
               "theta2_x")) {
    expect_true(grepl(nm, msg, fixed = TRUE), label = nm)
  }
  # the component parameters keep theirs
  se <- fixef(f)[, "Est.Error"]
  expect_true(all(is.nan(se[grepl("^theta", names(se))])))
  expect_true(all(is.finite(se[grepl("^mu", names(se))])))
  # a prior with a density on one theta's coefficients holds the
  # direction, and the fit is silent
  pr <- c(set_prior("normal(0, 1)", class = "Intercept", dpar = "theta1"),
          set_prior("normal(0, 1)", class = "b", dpar = "theta1"))
  expect_no_warning(fp <- frm(bf(y ~ 1, theta1 ~ x, theta2 ~ x),
                              family = mixture(gaussian(), gaussian(),
                                               refcat = NA),
                              data = d, prior = pr))
  expect_true(all(is.finite(fixef(fp)[, "Est.Error"])))
})

test_that("predict() draws as it does with a reference component", {
  d <- rcna_data()
  f <- rcna_fit(d)
  f0 <- frm(bf(y ~ 1, theta2 ~ x), family = mixture(gaussian(), gaussian()),
            data = d)
  nd <- data.frame(x = c(-2, 0, 2))
  set.seed(1)
  p <- expect_no_warning(predict(f, newdata = nd, ndraws = 4000))
  set.seed(1)
  p0 <- predict(f0, newdata = nd, ndraws = 4000)
  # the shift both weights share is held, so the draws are of one model;
  # 4000 draws give Est.Error to about 0.04
  expect_equal(p[, "Est.Error"], p0[, "Est.Error"], tolerance = 0.05)
  expect_equal(p[, "Estimate"], p0[, "Estimate"], tolerance = 0.1)
})

test_that("ordinal components and latent classes take refcat = NA", {
  set.seed(5)
  do <- data.frame(x = stats::rnorm(300))
  cls <- stats::rbinom(300, 1, stats::plogis(0.3 + 0.6 * do$x))
  lat <- ifelse(cls == 1, 1.5 * do$x + 1, -do$x - 1) + stats::rlogis(300)
  do$y <- findInterval(lat, c(-1.5, 0, 1.5)) + 1
  fo <- allow_warnings(
    frm(bf(y ~ x, theta1 ~ x, theta2 ~ x),
        family = mixture(cumulative(), cumulative(), refcat = NA),
        data = do), rcna_flat, require = rcna_flat)
  fo0 <- frm(bf(y ~ x, theta2 ~ x),
             family = mixture(cumulative(), cumulative()), data = do)
  ll <- as.numeric(logLik(fo))
  expect_lt(abs(ll - as.numeric(logLik(fo0))) / abs(ll), 1e-8)

  set.seed(4)
  cg <- stats::rbinom(60, 1, 0.4) + 1
  dg <- data.frame(g = factor(rep(seq_len(60), each = 5)),
                   z = rep(stats::rnorm(60), each = 5))
  dg$y <- stats::rnorm(nrow(dg), c(0, 4)[cg[as.integer(dg$g)]], 1)
  fg <- allow_warnings(
    frm(bf(y ~ 1, theta1 ~ z, theta2 ~ z),
        family = mixture(gaussian(), gaussian(), groups = ~g, refcat = NA),
        data = dg), rcna_flat, require = rcna_flat)
  fg0 <- frm(bf(y ~ 1, theta2 ~ z),
             family = mixture(gaussian(), gaussian(), groups = ~g),
             data = dg)
  ll <- as.numeric(logLik(fg))
  expect_lt(abs(ll - as.numeric(logLik(fg0))) / abs(ll), 1e-8)
})

test_that("refcat = NA is brms 2.24.0's model", {
  skip_unless_brms_fit()
  skip_if_not_installed("brms", minimum_version = "2.24.0")
  d <- rcna_data()
  f <- rcna_fit(d)
  brms_lp_check(brms::bf(y ~ 1, theta1 ~ x, theta2 ~ x),
                brms::mixture(gaussian(), gaussian(), refcat = NA), d, f)
})
