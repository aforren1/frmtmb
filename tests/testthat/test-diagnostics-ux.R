# The diagnostics / UX cluster of the test backlog: the papercuts a
# user porting from glm, lme4, glmmTMB or brms meets before anything
# statistical goes wrong. Where a test comes from an upstream report,
# its description names that report.

# --- cbind(successes, failures) responses [glmmTMB#1319, #1325] -------

make_binom <- function(n = 60, seed = 1) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), g = factor(rep(seq_len(n / 5), each = 5)))
  d$trials <- rep(10L, n)
  d$succ <- rbinom(n, 10, plogis(0.3 + 0.5 * d$x))
  d$fail <- d$trials - d$succ
  d
}

test_that("cbind(successes, failures) matches glm() exactly (glmmTMB#1319)", {
  d <- make_binom()
  f <- frm(cbind(succ, fail) ~ x, data = d, family = binomial())
  g <- glm(cbind(succ, fail) ~ x, data = d, family = binomial())
  expect_equal(unname(fixef_by_dpar(f)$mu), unname(coef(g)), tolerance = 1e-5)
  expect_equal(as.numeric(logLik(f)), as.numeric(logLik(g)),
               tolerance = 1e-8)
  expect_equal(unname(sqrt(diag(vcov(f)))[1:2]),
               unname(summary(g)$coefficients[, 2]), tolerance = 1e-5)
})

test_that("cbind() is exactly the trials() spelling (glmmTMB#1325)", {
  d <- make_binom()
  f1 <- frm(cbind(succ, fail) ~ x + (1 | g), data = d, family = binomial())
  f2 <- frm(succ | trials(trials) ~ x + (1 | g), data = d,
            family = binomial())
  expect_equal(as.numeric(logLik(f1)), as.numeric(logLik(f2)))
  expect_equal(fixef_by_dpar(f1)$mu, fixef_by_dpar(f2)$mu)
  # the response really is the success count, and the aterm the total
  expect_equal(f1$frame$y[[1]], d$succ)
  expect_equal(f1$frame$aterm_values[[1]]$trials, as.numeric(d$trials))
  expect_equal(fitted(f1)[, "Estimate"], fitted(f2)[, "Estimate"])
})

test_that("cbind() responses are refused where they are ambiguous", {
  d <- make_binom()
  expect_error(
    frm(cbind(succ, fail) | trials(trials) ~ x, data = d,
        family = binomial()),
    "already carries the number of trials"
  )
  expect_error(
    frm(cbind(succ, fail, x) ~ x, data = d, family = binomial()),
    "exactly two unnamed columns"
  )
  d2 <- d
  d2$fail <- d2$fail + 0.5
  expect_error(
    frm(cbind(succ, fail) ~ x, data = d2, family = binomial()),
    "non-negative integer counts"
  )
})

# --- degenerate fits: no free outer parameters [glmmTMB#1325, #1317] --

test_that("a model with no free parameters fits degenerately (glmmTMB#1317)", {
  d <- make_binom()
  f <- frm(succ | trials(trials) ~ 0, data = d, family = binomial())
  expect_length(f$opt$par, 0L)
  expect_equal(f$opt$convergence, 0L)
  expect_match(f$opt$message, "no free parameters")
  # the likelihood is the template's, evaluated once: mu = 0.5 on the
  # logit scale with no coefficients to move it
  expect_equal(as.numeric(logLik(f)),
               sum(dbinom(d$succ, d$trials, 0.5, log = TRUE)))
  expect_equal(attr(logLik(f), "df"), 0L)
  # the post-fit surface still answers rather than dying in nlminb
  expect_equal(unname(fitted(f)[, "Estimate"]), rep(5, nrow(d)))
  expect_s3_class(summary(f), "summary.frmtmb_fit")
  expect_type(diagnose(f, quiet = TRUE), "list")
})

# --- grouping-factor structure checks [lme4 lmerControl] --------------

make_gauss <- function(n = 120, seed = 4) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), g = factor(rep(seq_len(n / 6), each = 6)))
  d$y <- 1 + d$x + rnorm(n)
  d$one <- factor(rep("a", n))
  d$obs <- factor(seq_len(n))
  d$cnt <- rpois(n, 3)
  d
}

test_that("a one-level grouping factor is reported (lme4 lmerControl)", {
  d <- make_gauss()
  expect_warning(frm(y ~ x + (1 | one), data = d, family = gaussian()),
                 "single level")
  expect_error(
    frm(y ~ x + (1 | one), data = d, family = gaussian(),
        control = frmtmb_control(check_nlev_1 = "stop")),
    "single level"
  )
  # "ignore" drops the structural warning only; the variance it would
  # have explained sits at zero, which the standard-error check reports
  # as a boundary fit, with a message
  expect_no_warning(allow_boundary(
    f <- frm(y ~ x + (1 | one), data = d, family = gaussian(),
             control = frmtmb_control(check_nlev_1 = "ignore")),
    require = TRUE))
  # ignoring it still fits: the variance simply collapses to zero
  expect_lt(as.data.frame(varcorr_matrices(f))$sdcor[1], 1e-3)
})

test_that("gaussian OLRE warns about confounding with sigma (lme4)", {
  d <- make_gauss()
  expect_warning(frm(y ~ x + (1 | obs), data = d, family = gaussian()),
                 "confounded with the residual sd")
  # "ignore" drops the OLRE warning only; the standard errors it would
  # have explained are still lost, so the SE check names them
  expect_no_warning(allow_warnings(
    frm(y ~ x + (1 | obs), data = d, family = gaussian(),
        control = frmtmb_control(check_olre = "ignore")),
    "Standard errors are not available"), message = "confounded")
  # overdispersion for a discrete family is the legitimate use
  expect_silent(frm(cnt ~ x + (1 | obs), data = d, family = poisson()))
  # se() pins the residual sd row by row, so the split is identified:
  # this is the random-effects meta-analysis
  dm <- data.frame(yi = rnorm(12), sei = runif(12, 0.2, 0.6),
                   obs = factor(1:12))
  expect_silent(
    frm(bf(yi | se(sei) ~ 1 + (1 | obs)) + gaussian(), data = dm)
  )
  # and an ordinary grouping factor is never flagged (g has no variance
  # in these data, so the boundary message is due)
  expect_no_warning(allow_boundary(
    frm(y ~ x + (1 | g), data = d, family = gaussian())))
})

test_that("the structure checks name a multivariate term as written", {
  # the frame labels a block of response y "y 1 | obs", which no formula
  # holds; through 0.82.0 both checks quoted that label
  d <- make_gauss()
  d$y2 <- d$y + rnorm(nrow(d))
  stop_on <- frmtmb_control(check_olre = "stop", check_nlev_1 = "stop")
  err <- tryCatch(frm(mvbf(bf(y ~ x + (1 | obs)), bf(y2 ~ x + (1 | g))),
                      data = d, family = gaussian(), control = stop_on),
                  error = conditionMessage)
  expect_match(err, "`1 | obs` of response y gives every observation",
               fixed = TRUE)
  expect_no_match(err, "`y 1 | obs`", fixed = TRUE)
  err <- tryCatch(frm(mvbf(bf(y ~ x + (1 | g)), bf(y2 ~ x + (1 | one))),
                      data = d, family = gaussian(), control = stop_on),
                  error = conditionMessage)
  expect_match(err, "in `1 | one` of response y2 has a single level",
               fixed = TRUE)
  # one response: the term alone, as before
  err <- tryCatch(frm(y ~ x + (1 | obs), data = d, family = gaussian(),
                      control = stop_on), error = conditionMessage)
  expect_match(err, "^`1 \\| obs` gives every observation")
})

# --- diagnose() upgrades [glmmTMB diagnose(), lme4 isSingular] --------

test_that("diagnose() names complete separation (glmmTMB diagnose())", {
  set.seed(7)
  ds <- data.frame(z = rep(0:1, each = 25))
  ds$xx <- c(rnorm(25, -3), rnorm(25, 3))
  f <- suppressWarnings(frm(z ~ xx, data = ds, family = bernoulli()))
  dg <- diagnose(f, quiet = TRUE)
  expect_s3_class(dg$separation, "data.frame")
  expect_true(any(grepl("xx", dg$separation$parameter)))
  expect_gt(abs(dg$separation$estimate[1]), 10)
  expect_output(diagnose(f), "complete separation")
  # a well-behaved binomial fit is not flagged
  d <- make_binom()
  expect_null(diagnose(frm(cbind(succ, fail) ~ x, data = d,
                           family = binomial()),
                       quiet = TRUE)$separation)
})

test_that("diagnose() names a dpar whose maximum is outside its range", {
  set.seed(41)
  n <- 120
  # uniform errors have lighter tails than any student-t, so nu has no
  # maximum: the likelihood rises all the way to the gaussian limit
  du <- data.frame(x = stats::rnorm(n))
  du$y <- 1 + 0.5 * du$x + (stats::runif(n) - 0.5) * 3.4
  f <- suppressWarnings(frm(bf(y ~ x) + student(), data = du))
  dg <- diagnose(f, quiet = TRUE)
  expect_s3_class(dg$unbounded_dpar, "data.frame")
  expect_true(any(grepl("^nu", dg$unbounded_dpar$parameter)))
  # the pair is the evidence: an estimate far out on the link AND a
  # standard error bigger than the estimate, or none: the
  # standard-error check finds nu at the end of its range and gives it
  # NaN (se_edge_limit())
  expect_gt(abs(dg$unbounded_dpar$estimate[1]), 10)
  expect_true(is.nan(dg$unbounded_dpar$std.error[1]))
  expect_output(diagnose(f), "end of its link")
  # the same model on data that does pin nu down is not flagged
  set.seed(42)
  dt3 <- data.frame(x = stats::rnorm(n))
  dt3$y <- 1 + 0.5 * dt3$x + stats::rt(n, df = 3)
  expect_null(diagnose(suppressWarnings(frm(bf(y ~ x) + student(),
                                            data = dt3)),
                       quiet = TRUE)$unbounded_dpar)
  # nor is a gaussian fit, whose sigma the data does pin down
  expect_null(diagnose(frm(bf(y ~ x) + gaussian(), data = du),
                       quiet = TRUE)$unbounded_dpar)
})

test_that("the same check reads the LOWER end of logm1 correctly", {
  # nu runs off both ways. Cauchy errors are heavier than any
  # identified nu can hold, so nu goes to its floor and the estimate is
  # large and NEGATIVE. The check fires on |estimate|, so it sees this
  # too, and the advice it prints must not be "the fit is the gaussian
  # one" on the heaviest-tailed data there is.
  set.seed(77101)
  dc <- data.frame(x = stats::rnorm(200))
  dc$y <- 1 + 0.5 * dc$x + stats::rcauchy(200)
  fc <- suppressWarnings(frm(bf(y ~ x) + student(), data = dc))
  dgc <- diagnose(fc, quiet = TRUE)
  expect_s3_class(dgc$unbounded_dpar, "data.frame")
  expect_lt(dgc$unbounded_dpar$estimate[1], -10)
  expect_true(is.nan(dgc$unbounded_dpar$std.error[1]))
  out <- utils::capture.output(diagnose(fc))
  expect_true(any(grepl("runs DOWN to one", out)))
})

test_that("diagnose() points badly scaled predictors at autoscale", {
  set.seed(8)
  dp <- data.frame(y = rnorm(60))
  dp$xbig <- rnorm(60) * 1e5
  dg <- diagnose(frm(y ~ xbig, data = dp, family = gaussian()),
                 quiet = TRUE)
  expect_s3_class(dg$predictor_scale, "data.frame")
  expect_true(any(grepl("xbig", dg$predictor_scale$column)))
  expect_output(diagnose(frm(y ~ xbig, data = dp, family = gaussian())),
                "autoscale")
  dp$xok <- rnorm(60)
  expect_null(diagnose(frm(y ~ xok, data = dp, family = gaussian()),
                       quiet = TRUE)$predictor_scale)
})

test_that("diagnose() gives an isSingular verdict (lme4 isSingular)", {
  d <- make_gauss()
  f <- frm(y ~ x + (1 | one), data = d, family = gaussian(),
           control = frmtmb_control(check_nlev_1 = "ignore"))
  dg <- diagnose(f, quiet = TRUE)
  # the verdict is read off the estimates, so it stands even though the
  # Hessian is positive definite and the gradient is tiny
  expect_true(dg$pdHess)
  expect_s3_class(dg$singular, "data.frame")
  expect_lt(dg$singular$value[1], 1e-4)
  expect_output(diagnose(f), "Singular fit")
})

test_that("diagnose() works on a fit with no random effects", {
  # theta is NULL there, and abs(NULL) is an error, not an empty result
  d <- make_gauss()
  expect_type(diagnose(frm(y ~ x, data = d, family = gaussian()),
                       quiet = TRUE), "list")
  expect_output(diagnose(frm(y ~ x, data = d, family = gaussian())),
                "Certificate: Certified (global", fixed = TRUE)
})

# --- simulate() return types [glmmTMB test-simulate.R; lme4#737] ------

make_ordinal <- function(n = 300, seed = 5) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n))
  eta <- 1.2 * d$x
  P <- cbind(plogis(-0.5 - eta),
             plogis(1.0 - eta) - plogis(-0.5 - eta),
             1 - plogis(1.0 - eta))
  k <- 1L + rowSums(t(apply(P, 1, cumsum)) < runif(n))
  d$o <- factor(c("lo", "mid", "hi")[k], levels = c("lo", "mid", "hi"),
                ordered = TRUE)
  d
}

test_that("ordinal simulate() returns ordered factors (lme4#737)", {
  d <- make_ordinal()
  for (fam in list(cumulative(), sratio(), cratio(), acat())) {
    f <- frm(o ~ x, data = d, family = fam)
    s <- simulate(f, nsim = 2)
    expect_true(is.ordered(s[[1]]), info = fam$family)
    expect_equal(levels(s[[1]]), levels(d$o), info = fam$family)
    expect_equal(nrow(s), nrow(d), info = fam$family)
  }
})

test_that("ordinal category probabilities reproduce the lpdf exactly", {
  # the simulator needs the whole category distribution; the lpdf only
  # scores the observed one, so pin them against each other
  d <- make_ordinal()
  n <- nrow(d)
  for (fam in c("cumulative", "sratio", "cratio", "acat")) {
    f <- frm(o ~ x, data = d, family = get(fam, envir = asNamespace(
      "frmtmb"))())
    ordered <- identical(fam, "cumulative")
    tau <- frmtmb:::ord_tau_from_raw(f$estimates$tau_raw, ordered)
    eta <- as.numeric(model.matrix(~ x - 1, d) %*% fixef_by_dpar(f)$mu)
    P <- frmtmb:::ord_cat_probs(fam, eta, tau, NULL, "logit")
    expect_equal(unname(rowSums(P)), rep(1, n), tolerance = 1e-12,
                 info = fam)
    yv <- f$frame$y[[1]]
    lp <- f$spec$responses[[1]]$family$lpdf(
      yv, list(mu = eta), list(), list(tau_raw = f$estimates$tau_raw))
    expect_equal(log(P[cbind(seq_len(n), yv)]), as.numeric(lp),
                 tolerance = 1e-10, info = fam)
  }
})

test_that("multinomial simulate() returns matrices (glmmTMB test-simulate.R)", {
  set.seed(6)
  m <- data.frame(x = rnorm(150))
  m$tr <- rep(6L, 150)
  mm <- t(sapply(seq_len(150), function(i) rmultinom(1, 6, c(.3, .4, .3))))
  colnames(mm) <- c("c1", "c2", "c3")
  m$Y <- mm
  f <- frm(Y | trials(tr) ~ x, data = m, family = multinomial(K = 3))
  s <- simulate(f, nsim = 2)
  expect_true(is.matrix(s[[1]]))
  expect_equal(dim(s[[1]]), c(150L, 3L))
  expect_equal(colnames(s[[1]]), c("c1", "c2", "c3"))
  expect_equal(unique(rowSums(s[[1]])), 6)
})

test_that("simulate() respects na.exclude padding (glmmTMB test-simulate.R)", {
  d <- make_ordinal(n = 200)
  d$x[c(3, 9)] <- NA
  f <- frm(o ~ x, data = d, family = cumulative(), na.action = na.exclude)
  s <- simulate(f, nsim = 2)
  expect_equal(nrow(s), nrow(d))
  expect_true(all(is.na(s[[1]][c(3, 9)])))
  expect_false(anyNA(s[[1]][-c(3, 9)]))
  # na.omit keeps the old fitted-row shape
  f2 <- frm(o ~ x, data = d, family = cumulative())
  expect_equal(nrow(simulate(f2, nsim = 1)), nrow(d) - 2L)
  # the internal consumers work in fitted-row space and must unpad
  d$yg <- rnorm(nrow(d))
  fg <- frm(yg ~ x, data = d, family = gaussian(), na.action = na.exclude)
  expect_equal(nrow(simulate(fg, nsim = 1)), nrow(d))
  # 3 draws x (mu intercept, mu slope, sigma intercept)
  expect_equal(dim(frm_bootstrap(fg, nsim = 3, seed = 1)$t), c(3L, 3L))
})

# --- nl parameter names and starting values [brms#391, #734] ----------

test_that("an nlpar colliding with a data column is refused (brms#391)", {
  set.seed(9)
  d <- data.frame(x = rnorm(80), a = rnorm(80), b = rnorm(80))
  d$yn <- 2 * exp(0.5 * d$x) + rnorm(80, sd = 0.1)
  # the nonlinear body resolved 'a' and 'b' to the PARAMETERS and
  # silently ignored the identically named columns
  expect_error(
    frm(bf(yn ~ a * exp(b * x), a ~ 1, b ~ 1, nl = TRUE), data = d,
        family = gaussian()),
    "also name columns of the data"
  )
  # renaming them fits
  f <- frm(bf(yn ~ A * exp(B * x), A ~ 1, B ~ 1, nl = TRUE), data = d,
           family = gaussian())
  expect_equal(unname(fixef_by_dpar(f)$A), 2, tolerance = 0.1)
  expect_equal(unname(fixef_by_dpar(f)$B), 0.5, tolerance = 0.1)
})

test_that("a failed nl fit names start= (brms#734)", {
  set.seed(10)
  dd <- data.frame(t = seq(0.5, 5, length.out = 40))
  dd$y <- 3 * exp(dd$t / 2) + rnorm(40, sd = 0.1)
  # B = 0 is the default start and t / 0 is not finite there
  expect_error(
    frm(bf(y ~ A * exp(t / B), A ~ 1, B ~ 1, nl = TRUE), data = dd,
        family = gaussian()),
    "start"
  )
  # with a start in the right region the same model fits
  f <- frm(bf(y ~ A * exp(t / B), A ~ 1, B ~ 1, nl = TRUE), data = dd,
           family = gaussian(), start = list(beta = c(3, 2)))
  expect_equal(unname(fixef_by_dpar(f)$A), 3, tolerance = 0.2)
  expect_equal(unname(fixef_by_dpar(f)$B), 2, tolerance = 0.2)
})

# --- REML anova() [glmmTMB#776] ---------------------------------------

test_that("REML anova() allows equal fixed-effect designs (glmmTMB#776)", {
  d <- make_gauss()
  d$z <- rnorm(nrow(d))
  f1 <- frm(y ~ x + (1 | g), data = d, family = gaussian(), REML = TRUE)
  f2 <- frm(y ~ x, data = d, family = gaussian(), REML = TRUE)
  # same X, different random-effect structure: the REML likelihoods are
  # for the same error contrasts, so the LRT is meaningful
  tab <- anova(f1, f2)
  expect_s3_class(tab, "anova")
  expect_equal(nrow(tab), 2L)
  expect_true(is.finite(tab$Chisq[2]))
  # a reordered but equivalent design spans the same column space
  g1 <- frm(y ~ x + z + (1 | g), data = d, family = gaussian(),
            REML = TRUE)
  g2 <- frm(y ~ z + x + (1 | g), data = d, family = gaussian(),
            REML = TRUE)
  expect_s3_class(anova(g1, g2), "anova")
  expect_equal(as.numeric(logLik(g1)), as.numeric(logLik(g2)),
               tolerance = 1e-6)
})

test_that("REML anova() still refuses different fixed effects (glmmTMB#776)", {
  d <- make_gauss()
  f1 <- frm(y ~ x + (1 | g), data = d, family = gaussian(), REML = TRUE)
  f2 <- frm(y ~ 1 + (1 | g), data = d, family = gaussian(), REML = TRUE)
  expect_error(anova(f1, f2), "same column space")
  # and refuses to mix the two methods
  f3 <- frm(y ~ x + (1 | g), data = d, family = gaussian())
  expect_error(anova(f1, f3), "cannot mix REML and ML")
  # ML comparisons are untouched
  f4 <- frm(y ~ 1 + (1 | g), data = d, family = gaussian())
  expect_s3_class(anova(f3, f4), "anova")
})

# --- offset() in dpar formulas [glmmTMB test-offset.R] -----------------

test_that("offset() in a dpar formula reaches the likelihood", {
  # this already worked; the test pins it down so it cannot regress into
  # a silent drop, which is the failure mode glmmTMB#625 describes
  set.seed(11)
  n <- 120
  d <- data.frame(x = rnorm(n), off = runif(n, 0.5, 1.5))
  d$y <- rnorm(n, 1 + d$x, sd = exp(0.2 + 0.3 * d$x))
  f <- frm(bf(y ~ x, sigma ~ x + offset(off)), data = d,
           family = gaussian())
  mu <- as.numeric(model.matrix(~x, d) %*% fixef_by_dpar(f)$mu)
  sg <- exp(as.numeric(model.matrix(~x, d) %*% fixef_by_dpar(f)$sigma) + d$off)
  expect_equal(as.numeric(logLik(f)),
               sum(dnorm(d$y, mu, sg, log = TRUE)), tolerance = 1e-8)
  # the offset moves the estimate: dropping it is not a no-op
  f0 <- frm(bf(y ~ x, sigma ~ x), data = d, family = gaussian())
  expect_gt(abs(fixef_by_dpar(f)$sigma[1] - fixef_by_dpar(f0)$sigma[1]), 0.5)
  # and it follows through to prediction, in sample and on newdata
  expect_equal(as.numeric(frm_linpred(f, dpar = "sigma", type = "link")),
               log(sg))
  nd <- data.frame(x = c(-1, 0, 1), off = c(0, 1, 2))
  expect_equal(
    as.numeric(frm_linpred(f, newdata = nd, dpar = "sigma", type = "link")),
    as.numeric(model.matrix(~x, nd) %*% fixef_by_dpar(f)$sigma) + nd$off
  )
})

# --- a flat nonlinear term is named, not called overparameterized -----
# A Gaussian peak whose centre starts far from the data underflows to
# zero everywhere. Its amplitude, centre and width then have no
# gradient, the Hessian is singular and every standard error is NaN.
# diagnose() used to name all nine parameters as having a bad standard
# error, which names none of them, and the warning asserted
# overparameterization. Three parameters and one variance component are
# UNIDENTIFIED AT THAT POINT instead.

# 10 subjects and w by 0.25 is the smallest grid measured to collapse
# the way the reported model does (1770 rows, 0.1 s a fit); on a coarser
# grid the optimizer sometimes keeps a foothold on the bump and the
# Hessian fails for the ordinary reason instead.
flat_peak_data <- function(n_id = 10, seed = 5) {
  set.seed(seed)
  w <- seq(1, 45, by = 0.25)
  d <- do.call(rbind, lapply(seq_len(n_id), function(i) {
    mu_i <- stats::rnorm(1, 10, 1.1)
    logf <- stats::rnorm(1, 1.2, 0.3) - 1.5 * log(w) +
      1.1 * exp(-0.5 * ((w - mu_i) / 1.6)^2)
    data.frame(id = i, w = w, logw = log(w),
               I = stats::rexp(length(w), rate = 1 / exp(logf)))
  }))
  d$id <- factor(d$id)
  d
}

test_that("diagnose() names the flat directions instead of every parameter", {
  # the fixture is a default fit stopped where the bump is zero; the sign
  # probe leaves that point (test-nl-start.R), so it is held off here, and
  # so does the start check (starts = 0)
  withr::local_options(frmtmb.nl_sign_probe = FALSE)
  d <- flat_peak_data()
  # `pk` starts at 0 while w runs from 1 to 45: the bump is numerically
  # zero everywhere, so it never had a gradient to follow
  wn <- character()
  fit <- withCallingHandlers(frm(
    bf(I ~ apo - chi * logw + exp(lamp) * exp(-0.5 * ((w - pk) / exp(lsig))^2),
       apo ~ 1 + (1 | id), chi ~ 1, pk ~ 1, lamp ~ 1, lsig ~ 1,
       nl = TRUE),
    family = exponential(link = "log"), data = d,
    control = frmtmb_control(starts = 0)),
    warning = function(x) {
      wn <<- c(wn, conditionMessage(x))
      invokeRestart("muffleWarning")
    })
  dg <- diagnose(fit, quiet = TRUE)
  expect_false(dg$pdHess)
  expect_setequal(dg$flat, c("pk_(Intercept)", "lamp_(Intercept)",
                             "lsig_(Intercept)"))
  # Every standard error used to be NaN, because one unusable direction
  # spoils the plain inverse; now the flat set is exactly
  # what is lost and the other parameters keep theirs
  expect_setequal(dg$bad_se, dg$flat)
  expect_output(print(diagnose(fit)), "Flat directions")
  # and the fit-time warning says so rather than guessing at size
  wn <- grep("Standard errors are not available", wn, value = TRUE)
  expect_length(wn, 1L)
  expect_match(wn, "flat along them")
  expect_match(wn, "pk_(Intercept), lamp_(Intercept), lsig_(Intercept)",
               fixed = TRUE)
  expect_false(grepl("overparameterized", wn, fixed = TRUE))
})

test_that("the same model with the centre on the data has no flat direction", {
  d <- flat_peak_data()
  fit <- suppressWarnings(frm(
    bf(I ~ apo - chi * logw +
         exp(lamp) * exp(-0.5 * ((w - (10 + pk)) / exp(lsig))^2),
       apo ~ 1 + (1 | id), chi ~ 1, pk ~ 1, lamp ~ 1, lsig ~ 1,
       nl = TRUE),
    family = exponential(link = "log"), data = d))
  dg <- diagnose(fit, quiet = TRUE)
  expect_length(dg$flat, 0L)
  expect_true(all(is.finite(sqrt(diag(vcov(fit))))))
})

test_that("a healthy fit pays nothing for the flat check", {
  set.seed(1)
  dd <- data.frame(x = stats::rnorm(100), g = factor(rep(1:10, 10)))
  dd$y <- stats::rnorm(100, 1 + 0.5 * dd$x +
                         stats::rnorm(10, 0, 0.8)[dd$g], 1)
  fit <- frm(bf(y ~ x + (1 | g)) + gaussian(), data = dd)
  dg <- diagnose(fit, quiet = TRUE)
  # gated on a covariance that already failed, so no gradient
  # evaluations are spent on a fit with nothing to find
  expect_length(dg$flat, 0L)
  expect_true(dg$pdHess)
  expect_null(fit$cache$flat_pars)
})

# The flat-direction check measures flatness and nothing else, so it
# reaches models with no nonlinear term: a monotonic simplex that has
# saturated is flat in its last zeta. The DIAGNOSIS is right there; the
# nonlinear EXPLANATION must not follow it, or the report asserts a
# cause it never measured - the same defect this check was added to
# remove, relocated to another model class.

# A monotonic simplex whose coordinate does not enter the likelihood
# (helper-mo-flat.R): its Hessian row is exactly zero. It replaced seed
# 71 of brms_monotonic's data code, whose softmax coordinate had run to
# -1293 on a plateau the current simplex chart no longer has.
# The fixture before that (seed 6 of `y ~ mo(mo) + x`) no longer
# reaches the flat path either: every parameter keeps a finite
# standard error, which the first assertion below pins.
flat_mo_fit <- function(seed = 6, n = 300) {
  set.seed(seed)
  d <- data.frame(x = stats::rnorm(n), g = factor(rep(1:15, n / 15)),
                  mo = factor(sample(0:3, n, TRUE), ordered = TRUE))
  d$y <- 1 + 0.6 * d$x + stats::rnorm(n, 0, 0.5)
  suppressWarnings(frm(y ~ mo(mo) + x, data = d))
}

flat_mo_fit_zero <- function(capture = FALSE) {
  d <- mo_flat_data()
  wn <- character()
  fit <- withCallingHandlers(frm(ls ~ mo(inc) + age, data = d),
                             warning = function(x) {
                               wn <<- c(wn, conditionMessage(x))
                               invokeRestart("muffleWarning")
                             })
  if (capture) list(fit = fit, warnings = wn) else fit
}

test_that("a flat direction with no nonlinear term is named without a nonlinear cause", {
  # the old fixture: a saturated simplex coordinate that is not exactly
  # flat now keeps every standard error
  expect_true(all(is.finite(sqrt(diag(vcov(flat_mo_fit(), full = TRUE))))))
  r <- flat_mo_fit_zero(capture = TRUE)
  fit <- r$fit
  # the fixture is only useful while it stays degenerate in this one way
  expect_length(unlist(lapply(fit$frame[["spec"]]$responses,
                              function(r) r$nlpars)), 0L)
  dg <- diagnose(fit, quiet = TRUE)
  expect_true("zeta1_1" %in% dg$flat)

  # the detector is right: the objective does not move when it moves
  p <- fit$opt$par
  j <- match("zeta1_1", frmtmb:::outer_par_names(fit))
  p1 <- p
  p1[j] <- p1[j] + 1
  expect_equal(fit$obj$fn(p1), fit$obj$fn(p), tolerance = 1e-12)

  # ... and the explanation does not invent a bump
  txt <- paste(utils::capture.output(print(diagnose(fit))), collapse = " ")
  expect_match(txt, "Flat directions")
  expect_false(grepl("nonlinear", txt, fixed = TRUE))
  expect_false(grepl("bump", txt, fixed = TRUE))

  w <- grep("Standard errors are not available", r$warnings, value = TRUE)
  expect_length(w, 1L)
  expect_match(w, "flat along it")
  expect_false(grepl("nonlinear", w, fixed = TRUE))
  expect_false(grepl("overparameterized", w, fixed = TRUE))
})

test_that("the nonlinear explanation still fires on a nonlinear fit", {
  # the fixture is a default fit stopped where the bump is zero; the sign
  # probe leaves that point (test-nl-start.R), so it is held off here, and
  # so does the start check (starts = 0)
  withr::local_options(frmtmb.nl_sign_probe = FALSE)
  d <- flat_peak_data()
  wn <- character()
  fit <- withCallingHandlers(frm(
    bf(I ~ apo - chi * logw + exp(lamp) * exp(-0.5 * ((w - pk) / exp(lsig))^2),
       apo ~ 1 + (1 | id), chi ~ 1, pk ~ 1, lamp ~ 1, lsig ~ 1,
       nl = TRUE),
    family = exponential(link = "log"), data = d,
    control = frmtmb_control(starts = 0)),
    warning = function(x) {
      wn <<- c(wn, conditionMessage(x))
      invokeRestart("muffleWarning")
    })
  txt <- paste(utils::capture.output(print(diagnose(fit))), collapse = " ")
  expect_match(txt, "nonlinear term evaluated outside its own support")
  # the fit-time warning carries the remedy; vcov() no longer repeats it
  wn <- grep("Standard errors are not available", wn, value = TRUE)
  expect_match(wn, "nonlinear term that has left its own support")
})

test_that("a theta in the flat set says which block's standard deviation it is",
          {
  # the fixture is a default fit stopped where the bump is zero; the sign
  # probe leaves that point (test-nl-start.R), so it is held off here, and
  # so does the start check (starts = 0)
  withr::local_options(frmtmb.nl_sign_probe = FALSE)
  d <- flat_peak_data()
  # pk carries the random effect here, so its group sd goes flat with it
  fit <- suppressWarnings(frm(
    bf(I ~ apo - chi * logw + exp(lamp) * exp(-0.5 * ((w - pk) / exp(lsig))^2),
       apo ~ 1 + (1 | id), chi ~ 1, pk ~ 1 + (1 | id), lamp ~ 1, lsig ~ 1,
       nl = TRUE),
    family = exponential(link = "log"), data = d,
    control = frmtmb_control(starts = 0)))
  dg <- diagnose(fit, quiet = TRUE)
  th <- grep("^theta_", dg$flat, value = TRUE)
  skip_if(!length(th), "this fixture did not drive the group sd flat")
  txt <- paste(utils::capture.output(print(diagnose(fit))), collapse = " ")
  expect_match(txt, paste0(th[1], " \\(sd of pk: 1 \\| id"))
})
