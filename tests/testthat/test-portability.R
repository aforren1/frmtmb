# brms portability: the spellings a ported vignette uses. Every block
# names the finding of the vignette port it closes.

port_data <- function(seed = 1, n = 60) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), z = rnorm(n), g = gl(n / 10, 10), y = 0)
  # portability is about argument spellings reaching the same model, so
  # the response is drawn from the model itself
  # The draw takes its own seed, away from the fixture's: reusing
  # the fixture seed restarts the same random stream that made the
  # covariates, and the residuals come out equal to x.
  d$y <- frm_simulate(bf(y ~ x) + gaussian(), d,
                      newparams = list(b_Intercept = 1, b_x = 2, sigma = 1),
                      nsim = 1, seed = seed + 1000L)[[1]]
  d$k <- as.integer(cut(d$y, 3))
  d
}

test_that("FN-1: an unnamed family is gaussian, as in brms", {
  d <- port_data()
  f_def <- frm(y ~ x, data = d)
  f_exp <- frm(bf(y ~ x), family = gaussian(), data = d)
  expect_identical(as.numeric(logLik(f_def)), as.numeric(logLik(f_exp)))
  expect_identical(attr(logLik(f_def), "df"), attr(logLik(f_exp), "df"))
  expect_identical(f_def$spec$responses[[1]]$family$family, "gaussian")
  # silent: a message here would fire on every linear mixed model
  expect_silent(as_bform(y ~ x))
})

test_that("FN-1: an attached family still wins over the default", {
  d <- port_data()
  d$cnt <- rpois(nrow(d), 3)
  b <- as_bform(bf(cnt ~ x) + poisson())
  expect_identical(b$family$family, "poisson")
  # the family argument overrides a univariate attachment, and fills
  # the empty slots of a multivariate one
  b2 <- as_bform(bf(cnt ~ x) + poisson(), family = gaussian())
  expect_identical(b2$family$family, "gaussian")
  mv <- as_bform(mvbf(bf(cnt ~ x) + poisson(), bf(y ~ x)))
  expect_identical(vapply(mv$forms, function(f) f$family$family, ""),
                   c("poisson", "gaussian"))
  mv2 <- as_bform(mvbf(bf(cnt ~ x) + poisson(), bf(y ~ x)),
                  family = Gamma())
  expect_identical(vapply(mv2$forms, function(f) f$family$family, ""),
                   c("poisson", "Gamma"))
})

test_that("FN-6: a family given as a bare constructor is accepted", {
  d <- port_data()
  fit <- frm(bf(k ~ x), data = d, family = cumulative)
  expect_identical(fit$spec$responses[[1]]$family$family, "cumulative")
  expect_identical(as_frmtmb_family(gaussian)$family, "gaussian")
  expect_identical(as_frmtmb_family(poisson)$family, "poisson")
  expect_error(as_frmtmb_family(1:3), "Cannot interpret")
})

test_that("FN-5: hypothesis() takes brms's directional form", {
  d <- port_data()
  fit <- frm(bf(y ~ x), family = gaussian(), data = d)
  two <- hypothesis(fit, "x = 0")
  gt <- hypothesis(fit, "x > 0")
  lt <- hypothesis(fit, "x < 0")
  hs <- function(h) h$hypothesis
  p <- function(h) attr(h, "test")$p
  expect_identical(hs(gt)$Estimate, hs(two)$Estimate)
  # one-sided p is exactly half the two-sided one, on the right side
  expect_equal(p(gt), p(two) / 2, tolerance = 1e-10)
  expect_equal(p(lt), 1 - p(two) / 2, tolerance = 1e-10)
  # brms's interval for a directional row: central at 1 - 2 alpha, so
  # its relevant end IS the one-sided bound and both ends are finite
  z <- qnorm(0.95)
  expect_equal(hs(gt)$CI.Lower, hs(two)$Estimate - z * hs(two)$Est.Error,
               tolerance = 1e-10)
  expect_equal(hs(gt)$CI.Upper, hs(two)$Estimate + z * hs(two)$Est.Error,
               tolerance = 1e-10)
  expect_identical(hs(lt)$CI.Lower, hs(gt)$CI.Lower)
  expect_identical(attr(gt, "direction"), "greater")
  # brms's labels, and brms's star: the one-sided test at alpha
  expect_identical(hs(gt)$Hypothesis, "(x) > 0")
  expect_identical(hs(gt)$Star, if (p(gt) < 0.05) "*" else "")
  # "lhs > rhs" is the difference of the two sides
  expect_equal(hs(hypothesis(fit, "x > Intercept"))$Estimate,
               hs(hypothesis(fit, "x - Intercept = 0"))$Estimate,
               tolerance = 1e-10)
  expect_output(print(gt), "one-sided")
  expect_error(hypothesis(fit, "x > 0 > 1"), "at most one")
  expect_error(hypothesis(fit, "x > 0 = 1"), "not both")
})

test_that("FN-5: class/group name the natural-scale summaries", {
  d <- port_data()
  # the correlated-slope block is singular on this data, which is
  # irrelevant here: the test is about how the names are built
  fit <- suppressWarnings(
    frm(bf(y ~ x + (1 + x | g)), family = gaussian(), data = d)
  )
  est <- function(h) h$hypothesis$Estimate
  # the flat block takes the SEs of these hypotheses, which warn so
  lost <- "hypotheses move along a direction"
  a <- allow_warnings(
    hypothesis(fit, "Intercept - x > 0", class = "sd", group = "g"), lost)
  b <- allow_warnings(
    hypothesis(fit, "sd_g__Intercept - sd_g__x > 0", class = NULL), lost)
  expect_equal(est(a), est(b), tolerance = 1e-10)
  expect_equal(attr(a, "test")$p, attr(b, "test")$p, tolerance = 1e-10)
  expect_identical(a$class, "sd_g")
  # brms's default class "b" prefixes b_; NULL takes names as written
  expect_equal(est(hypothesis(fit, "x = 0", class = "b")),
               est(hypothesis(fit, "b_x = 0", class = NULL)), tolerance = 1e-10)
  # a natural-scale name under the default class is refused, as in brms
  expect_error(hypothesis(fit, "sd_g__x > 0"), "class = NULL")
  # a class without a group is brms's `b_sigma` prefix spelled out
  fd <- frm(bf(y ~ x, sigma ~ x), family = gaussian(), data = d)
  expect_equal(est(hypothesis(fd, "Intercept = 0", class = "b_sigma")),
               est(hypothesis(fd, "sigma_Intercept = 0")),
               tolerance = 1e-10)
  # a class/group that names nothing is refused, not silently dropped
  flin <- frm(bf(y ~ x), family = gaussian(), data = d)
  expect_error(hypothesis(flin, "x > 0", class = "sd", group = "g"),
               "cannot be found in the model: 
'sd_g__x'", fixed = TRUE)
  expect_error(hypothesis(fit, "x > 0", class = "sd", group = "typo"),
               "cannot be found in the model: 
'sd_typo__x'", fixed = TRUE)
  # brms prefixes a name already written in full too, and refuses it
  expect_error(
    hypothesis(fit, "sd_g__Intercept > 0", class = "sd", group = "g"),
    "'sd_g__sd_g__Intercept'", fixed = TRUE)
})

test_that("FN-5: the bootstrap and profile bounds are one-sided too", {
  d <- port_data()
  fit <- frm(bf(y ~ x), family = gaussian(), data = d)
  bo <- hypothesis(fit, c("x > 0", "x = 0"), method = "boot", nsim = 40,
                   seed = 3)
  hb <- bo$hypothesis
  # the directional row's interval is central at 1 - 2 alpha, so its
  # lower end sits above the two-sided row's
  expect_true(hb$CI.Lower[1] > hb$CI.Lower[2])
  expect_true(hb$CI.Upper[1] < hb$CI.Upper[2])
  # tail proportion with the (1 + k) / (1 + n) correction
  dr <- attr(bo, "draws")[, 1]
  expect_equal(attr(bo, "test")$p[1], (1 + sum(dr <= 0)) / (1 + length(dr)),
               tolerance = 1e-10)
  # brms's samples frame carries the same replicates
  expect_identical(bo$samples$H1, unname(dr))
  pr <- hypothesis(fit, c("x > 0", "x = 0"), method = "profile")
  expect_true(pr$hypothesis$CI.Lower[1] > pr$hypothesis$CI.Lower[2])
})

test_that("FN-9: update() takes the brms argument spellings", {
  d <- port_data()
  fit <- frm(bf(y ~ x), family = gaussian(), data = d)
  u1 <- update(fit, formula. = ~ . + z)
  expect_identical(deparse1(formula(u1)), "y ~ x + z")
  u2 <- update(fit, formula = y ~ x, newdata = d[1:40, ])
  expect_identical(nobs(u2), 40L)
  u3 <- update(fit, ~ . - x)
  expect_identical(deparse1(formula(u3)), "y ~ 1")
  # the stats::update() spelling with a dotted left-hand side
  u3b <- update(fit, . ~ . + z)
  expect_identical(deparse1(formula(u3b)), "y ~ x + z")
  expect_equal(as.numeric(logLik(u3b)),
               as.numeric(logLik(update(fit, ~ . + z))),
               tolerance = 1e-10)
  # a delta may change the response as well
  d$w <- d$y + 1
  u3c <- update(fit, w ~ . + z, data = d)
  expect_identical(deparse1(formula(u3c)), "w ~ x + z")
  # a two-sided formula with no dot replaces the stored one
  u3d <- update(fit, y ~ z)
  expect_identical(deparse1(formula(u3d)), "y ~ z")
  # the delta keeps the dpar formulas and the family
  fd <- frm(bf(y ~ x, sigma ~ x), family = gaussian(), data = d)
  u4 <- update(fd, ~ . + z)
  expect_identical(deparse1(formula(u4)), "y ~ x + z")
  expect_named(u4$bform$pforms, "sigma")
  u5 <- update(fd, . ~ . + z)
  expect_identical(deparse1(formula(u5)), "y ~ x + z")
  expect_named(u5$bform$pforms, "sigma")
  expect_error(update(fit, ~ . + z, data = d, newdata = d), "not both")
  # a delta is refused where it would be ambiguous
  fnl <- frm(bf(y ~ a * x + b, a ~ 1, b ~ 1, nl = TRUE), data = d,
             family = gaussian(), start = list(beta = c(1, 1)))
  expect_error(update(fnl, . ~ . + z), "nonlinear formula")
  fmv <- frm(bf(y ~ x) + bf(z ~ x), family = gaussian(), data = d)
  expect_error(update(fmv, . ~ . + x), "which response")
})

test_that("FN-10: lf() adds parameter formulas to a bf()", {
  d <- port_data()
  a <- frm(bf(y ~ x) + lf(sigma ~ x), family = gaussian(), data = d)
  b <- frm(bf(y ~ x, sigma ~ x), family = gaussian(), data = d)
  expect_equal(as.numeric(logLik(a)), as.numeric(logLik(b)),
               tolerance = 1e-6)
  expect_s3_class(lf(sigma ~ x), "frmtmb_lf")
  expect_error(lf(~x), "two-sided")
  expect_error(lf(), "at least one")
  expect_error(lf(sigma ~ x, sigma ~ z), "Duplicated")
  # a later lf() replaces the earlier formula, as brms 2.23.0 does
  f <- NULL
  expect_message(f <- bf(y ~ x, sigma ~ z) + lf(sigma ~ x), "Replacing")
  expect_identical(deparse1(f$pforms$sigma), "sigma ~ x")
  expect_error(mvbf(bf(y ~ x), bf(z ~ x)) + lf(sigma ~ x),
               "which response")
})

test_that("FN-8: one formula can name several parameters", {
  d <- port_data()
  a <- frm(bf(y ~ a * x + b, a + b ~ 1, nl = TRUE), data = d,
           family = gaussian(), start = list(beta = c(1, 1)))
  b <- frm(bf(y ~ a * x + b, a ~ 1, b ~ 1, nl = TRUE), data = d,
           family = gaussian(), start = list(beta = c(1, 1)))
  expect_equal(as.numeric(logLik(a)), as.numeric(logLik(b)),
               tolerance = 1e-8)
  # the right-hand side is copied to each name, dpars included
  f <- bf(y ~ x, sigma + nu ~ x)
  expect_named(f$pforms, c("sigma", "nu"))
  expect_identical(deparse1(f$pforms$nu), "nu ~ x")
  # a name repeated on one left side is one name, as brms reads it with
  # all.vars(): no message, no refusal
  expect_silent(f2 <- bf(y ~ x, sigma + sigma ~ x))
  expect_named(f2$pforms, "sigma")
  expect_error(bf(y ~ x, sigma + a.b ~ x), "Invalid parameter name")
})

test_that("parameter names: one vocabulary across the methods", {
  set.seed(4)
  ng <- 24
  n <- ng * 10
  d <- data.frame(x = rnorm(n), fosternest = factor(rep(1:ng, 10)))
  z1 <- rnorm(ng)
  z2 <- rnorm(ng)
  u1 <- 0.7 * z1
  u2 <- 0.5 * (0.6 * z1 + sqrt(0.64) * z2)
  d$tarsus <- 1 + 0.5 * d$x + u1[d$fosternest] + rnorm(n)
  d$back <- -1 + 0.3 * d$x + u2[d$fosternest] + rnorm(n)
  # the user's repro: an mvbf fit, where the two vocabularies differ
  fit <- frm(bf(mvbind(tarsus, back) ~ x + (1 | p | fosternest)),
             family = gaussian(), data = d)
  expect_true("tarsus_(Intercept)" %in% rownames(confint(fit)))
  # variables() is brms's spelling: b_, then the response
  expect_true("b_tarsus_Intercept" %in% variables(fit))
  # each entry point takes the other spellings too
  expect_identical(profile(fit, "tarsus_Intercept"),
                   profile(fit, "tarsus_(Intercept)"))
  expect_identical(confint(fit, "tarsus_Intercept"),
                   confint(fit, "tarsus_(Intercept)"))
  expect_identical(confint(fit, "b_tarsus_Intercept"),
                   confint(fit, "tarsus_(Intercept)"))
  # hypothesis() reads brms's names only, as brms does: the internal
  # spelling is refused, not aliased
  expect_error(hypothesis(fit, "`tarsus_(Intercept)` = 0"),
               "cannot be found in the model")
  # variables() still lists one spelling only
  expect_false(any(grepl("[()]", variables(fit))))
  # an sd_ alias resolves to the theta it names, and says so
  al <- frmtmb:::par_alias_index(fit)
  sd_nm <- "sd_fosternest__tarsus_Intercept"
  expect_true(sd_nm %in% names(al))
  th <- outer_par_names(fit)[al[[sd_nm]]]
  expect_message(a <- confint(fit, sd_nm), "internal")
  expect_identical(a, suppressMessages(confint(fit, th)))
  expect_identical(rownames(a), th)
  # a 2x2 us block carries one internal correlation parameter, so its
  # cor name is one-to-one
  expect_true(paste0("cor_fosternest__tarsus_Intercept__",
                     "back_Intercept") %in% names(al))
  # unknown names advertise both vocabularies
  expect_error(confint(fit, "nope"), "Parentheses may be dropped")
  expect_error(profile(fit, "nope"), "natural-scale")
  # bounds take the parenthesis-free spelling too
  expect_identical(
    frmtmb:::resolve_bounds(fit, c(tarsus_Intercept = 0), NULL)$lower,
    frmtmb:::resolve_bounds(fit, c(`tarsus_(Intercept)` = 0),
                            NULL)$lower)
})

test_that("an autocorrelation parameter is addressable by its name", {
  set.seed(11)
  ns <- 20
  nt <- 6
  d <- expand.grid(t = 1:nt, subj = factor(1:ns))
  d$x <- rnorm(nrow(d))
  e <- unlist(lapply(seq_len(ns), function(i) {
    as.numeric(stats::arima.sim(list(ar = 0.6), nt, sd = 0.8))
  }))
  d$y <- 1 + 0.5 * d$x + e
  fit <- frm(bf(y ~ x + ar(t, subj, cov = TRUE)), family = gaussian(),
             data = d)
  al <- frmtmb:::par_alias_index(fit)
  # one thetaac entry, so brms's name for it addresses it
  expect_true("ar[1]" %in% names(al))
  th <- outer_par_names(fit)[al[["ar[1]"]]]
  expect_identical(th, "thetaac_1")
  expect_message(a <- confint(fit, "ar[1]"), "internal")
  expect_identical(a, suppressMessages(confint(fit, th)))
})

test_that("a name that is not one internal parameter is refused", {
  set.seed(6)
  n <- 200
  d <- data.frame(x = rnorm(n), z = rnorm(n), g = factor(rep(1:20, 10)))
  b <- matrix(rnorm(60, 0, 0.6), 20, 3)
  d$y <- 1 + b[d$g, 1] + (0.5 + b[d$g, 2]) * d$x +
    (0.2 + b[d$g, 3]) * d$z + rnorm(n)
  fit <- suppressWarnings(
    frm(bf(y ~ x + z + (1 + x + z | g)), family = gaussian(), data = d)
  )
  al <- frmtmb:::par_alias_index(fit)
  # a 3x3 us block: the sds are one-to-one
  expect_true("sd_g__Intercept" %in% names(al))
  # its correlations are Cholesky mixtures, so they are not
  expect_false("cor_g__Intercept__x" %in% names(al))
  expect_error(profile(fit, "cor_g__Intercept__x"),
               "does not stand for a single internal one")
  expect_error(confint(fit, "cor_g__Intercept__x", method = "profile"),
               "class = NULL) for its delta-method interval")
  # hypothesis() is the route named, and it handles the combination
  expect_true(is.finite(hypothesis(fit, "cor_g__Intercept__x = 0",
                                   class = NULL)$hypothesis$Estimate))
})

test_that("FN-11: frm_multiple refuses what it cannot pool", {
  d <- port_data()
  imps <- lapply(1:3, function(i) {
    z <- d
    z$y <- z$y + rnorm(nrow(d), 0, 0.1)
    z
  })
  fm <- frm_multiple(y ~ x, data = imps, family = gaussian())
  expect_error(plot(fm), "no pooled display")
  # conditional_effects() pools by Rubin's rules since 0.69.0
  # (test-multiple-methods.R); the bands it cannot pool are refused
  expect_s3_class(conditional_effects(fm, "x"), "frmtmb_conditional_effects")
  expect_error(conditional_effects(fm, "x", band = "boot"),
               "cannot honor band")
  skip_if_not_installed("posterior")
  expect_error(posterior::as_draws_array(fm), "needs draws")
  expect_error(posterior::nchains(fm), "needs draws")
  # pooled hypothesis tests keep working, directionally too
  h <- hypothesis(fm, "x > 0")
  expect_named(h$hypothesis, c("Hypothesis", "Estimate", "Est.Error",
                               "CI.Lower", "CI.Upper", "Evid.Ratio",
                               "Post.Prob", "Star"))
  expect_equal(attr(h, "test")$p, attr(hypothesis(fm, "x = 0"), "test")$p / 2,
               tolerance = 1e-10)
})
