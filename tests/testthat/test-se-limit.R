# Fits whose likelihood has no maximum at finite values, and the edge of
# a family parameter's range: the standard-error check's limit rule
# (R/se-check.R, se_edge_limit()). And a covariance interval of zero
# width (R/confint.R, varcorr_trans_rows()).

# starts = 0 on every fit (frm_no_starts()): the standard-error check at the
# fit's own end is the subject, which the start check's refit would replace
frm <- frm_no_starts

limit_conds <- function(expr) {
  w <- character()
  m <- list()
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  }, message = function(x) {
    m[[length(m) + 1L]] <<- x
    invokeRestart("muffleMessage")
  })
  list(value = v, warnings = w, messages = m)
}

limit_se <- function(fit) {
  suppressWarnings(sqrt(diag(vcov(fit, full = TRUE))))
}

test_that("an all-zero poisson response has no maximum, and says so", {
  # 0.81.0 stopped at an intercept of -636.8 with standard errors of
  # 2.7e137 and 2.4e137, under only the optimizer's code 9, whose own
  # text said the stop was at the maximum. glm() reports 44231 in
  # silence. Every rounding of the covariate must end the same way
  set.seed(2)
  x <- stats::rnorm(50)
  for (k in 0:19) {
    d <- data.frame(x = x * (1 + 2e-15 * k), y = 0L)
    r <- limit_conds(frm(y ~ x, family = poisson(), data = d))
    expect_length(r$warnings, 1L)
    expect_match(r$warnings, "maximum likelihood estimate does not exist",
                 fixed = TRUE)
    expect_match(r$warnings, "(Intercept) (at ", fixed = TRUE)
    expect_match(r$warnings, "toward -Inf", fixed = TRUE)
    expect_false(any(grepl("Optimizer did not report", r$warnings,
                           fixed = TRUE)))
    lost <- sdr_of(r$value)$se_lost
    expect_identical(unname(lost), c("limit", "limit"))
    expect_true(all(is.nan(limit_se(r$value))))
  }
})

test_that("a coefficient run off where no maximum exists is an edge", {
  # its standard error is NaN and the others are those of the model at
  # the limit, as under separation, so the verdict is an edge and stays a
  # warning; under check_se = "stop" it is an error of that class. Group
  # a's level runs to -Inf beside a covariate; group b's stays placed
  set.seed(5)
  d <- data.frame(g = factor(rep(c("a", "b"), each = 50)),
                  x = stats::rnorm(100))
  d$y <- ifelse(d$g == "a", 0L, stats::rpois(100, 3))
  for (k in 0:19) {
    at <- paste("draw", k)
    dk <- d
    dk$x <- d$x * (1 + 2e-15 * k)
    w <- list()
    fit <- withCallingHandlers(
      frm(y ~ 0 + g + x, family = poisson(), data = dk),
      warning = function(c) {
        w[[length(w) + 1L]] <<- c
        invokeRestart("muffleWarning")
      })
    expect_length(w, 1L)
    expect_s3_class(w[[1L]], "frmtmb_cert_edge")
    expect_identical(cert_reason(w[[1L]]), "runoff")
    expect_identical(fit$cert$level, "edge", info = at)
    expect_identical(names(sdr_of(fit)$se_lost), "ga")
    se <- limit_se(fit)
    expect_true(is.nan(se[["ga"]]), info = at)
    expect_true(all(is.finite(se[c("gb", "x")])), info = at)
  }
  e <- tryCatch(frm(y ~ 0 + g + x, family = poisson(), data = d,
                    control = frmtmb_control(check_se = "stop")),
                error = function(e) e)
  expect_s3_class(e, "frmtmb_cert_edge")
  expect_identical(cert_reason(e), "runoff")
})

test_that("a treatment-coded end that runs off jointly is an edge", {
  skip_on_cran()
  # the data above under y ~ g and y ~ g + x: the intercept (group a)
  # runs to -Inf and gb to +Inf, their sum placed by group b, one joint
  # end. A ray that still gains more than the gradient tolerance would be
  # se (limit_rise); this one does not, on any draw
  set.seed(5)
  d <- data.frame(g = factor(rep(c("a", "b"), each = 50)),
                  x = stats::rnorm(100))
  d$y <- ifelse(d$g == "a", 0L, stats::rpois(100, 3))
  short <- c("code", "gradient", "gradient_nonfinite")
  for (form in c("y ~ g", "y ~ g + x")) {
    for (k in 0:19) {
      at <- paste(form, "draw", k)
      dk <- d
      dk$x <- d$x * (1 + 2e-15 * k)
      w <- list()
      fit <- withCallingHandlers(
        frm(stats::as.formula(form), family = poisson(), data = dk),
        warning = function(c) {
          w[[length(w) + 1L]] <<- c
          invokeRestart("muffleWarning")
        })
      rs <- names(fit$cert$reasons)
      is_short <- any(rs %in% short)
      expect_identical(fit$cert$level, if (is_short) "short" else "edge",
                       info = at)
      # a stop that rounding leaves short ends the standard-error check
      # there: the run-off is asked only at the maximum
      if (!is_short) {
        expect_true("runoff" %in% rs, info = at)
        expect_true(any(vapply(w, inherits, NA, "frmtmb_cert_edge")),
                    info = at)
        lost <- sdr_of(fit)$se_lost
        expect_setequal(names(lost), c("(Intercept)", "gb"))
        se <- limit_se(fit)
        expect_true(all(is.nan(se[c("(Intercept)", "gb")])), info = at)
      }
    }
  }
})

test_that("a response censored on every row has no maximum", {
  # seed 3: code 0 and no warning at all on 0.81.0, with standard errors
  # of 6.4e8, 1.3e8 and 2.1e8. survreg() runs out of iterations there
  for (s in c(1L, 3L)) {
    set.seed(s)
    d <- data.frame(x = stats::rnorm(60))
    d$y <- 1 + d$x + stats::rnorm(60)
    d$cen <- "right"
    r <- limit_conds(frm(y | cens(cen) ~ x, data = d))
    expect_length(r$warnings, 1L)
    expect_match(r$warnings, "maximum likelihood estimate does not exist",
                 fixed = TRUE)
    expect_true(all(is.nan(limit_se(r$value))))
  }
})

test_that("one poisson count where a maximum exists is untouched", {
  # the guard-absent case: one count at the median covariate value keeps
  # an interior maximum, glm()'s
  set.seed(2)
  d <- data.frame(x = stats::rnorm(50), y = 0L)
  d$y[order(d$x)[25]] <- 1L
  r <- limit_conds(frm(y ~ x, family = poisson(), data = d))
  expect_length(r$warnings, 0L)
  expect_length(r$messages, 0L)
  g <- stats::glm(y ~ x, family = stats::poisson(), data = d)
  se_glm <- sqrt(diag(stats::vcov(g)))
  expect_equal(unname(limit_se(r$value) / se_glm), c(1, 1),
               tolerance = 1e-3)
})

test_that("a negbinomial shape at its poisson limit is a boundary fit", {
  # Seed 2 of poisson data runs the log shape to 15.9, where 0.81.0 kept
  # a standard error of 1218 in silence and MASS::glm.nb() warns that
  # its iteration limit was reached. The coefficients' standard errors
  # are the poisson model's
  set.seed(2)
  d <- data.frame(x = stats::rnorm(200))
  d$y <- stats::rpois(200, exp(1 + 0.4 * d$x))
  r <- limit_conds(frm(y ~ x, family = negbinomial(), data = d))
  expect_length(r$warnings, 0L)
  expect_length(r$messages, 1L)
  expect_s3_class(r$messages[[1L]], "frmtmb_cert_edge")
  expect_match(conditionMessage(r$messages[[1L]]),
               "shape_(Intercept) is at the end of its range", fixed = TRUE)
  se <- limit_se(r$value)
  expect_true(is.nan(se[["shape_(Intercept)"]]))
  g <- stats::glm(y ~ x, family = stats::poisson(), data = d)
  expect_equal(unname(se[1:2] / sqrt(diag(stats::vcov(g)))), c(1, 1),
               tolerance = 1e-3)
  # check_se = "ignore" says nothing of the limit, "stop" stops, as for a
  # variance at zero. At the supremum nlminb's code is rounding's choice:
  # "relative convergence (4)" or "false convergence (8)", the latter on
  # 4 of 40 ulp-perturbed fits and on the ubuntu runner for these data.
  # The check that reads a code-8 stop as a
  # limit is the one "ignore" turns off, so that stop keeps its
  # convergence warning (test-se-conv.R) and is the other valid ending,
  # but only at the maximum: a stop short of it, or one whose curvature
  # is unusable, is the defect the warning exists for. Both fits run the
  # same optimizer path, so the coefficients agree to rounding
  ri <- limit_conds(frm(y ~ x, family = negbinomial(), data = d,
                        control = frmtmb_control(check_se = "ignore")))
  expect_length(ri$messages, 0L)
  if (isTRUE(ri$value$opt$convergence == 0)) {
    expect_length(ri$warnings, 0L)
  } else {
    expect_length(ri$warnings, 1L)
    expect_match(ri$warnings, "Optimizer did not report convergence: ",
                 fixed = TRUE)
    expect_match(ri$warnings, "false convergence (8)", fixed = TRUE)
    expect_match(ri$warnings, "judged as for a converged fit",
                 fixed = TRUE)
    expect_equal(unname(ri$value$opt$par[1:2] / r$value$opt$par[1:2]),
                 c(1, 1), tolerance = 1e-6)
  }
  expect_error(frm(y ~ x, family = negbinomial(), data = d,
                   control = frmtmb_control(check_se = "stop")),
               "end of its range", fixed = TRUE)
})

test_that("a negbinomial shape with a maximum keeps its standard error", {
  # the guard-absent case: seed 1 of the same design has its maximum at a
  # log shape of 4.04 (glm.nb(): theta 56.7, standard error 100)
  set.seed(1)
  d <- data.frame(x = stats::rnorm(200))
  d$y <- stats::rpois(200, exp(1 + 0.4 * d$x))
  r <- limit_conds(frm(y ~ x, family = negbinomial(), data = d))
  expect_length(r$warnings, 0L)
  expect_length(r$messages, 0L)
  expect_true(all(is.finite(limit_se(r$value))))
})

test_that("a stop on the plateau past a maximum is not a limit", {
  # started far out, the shape stays there: the likelihood is level on
  # both sides, lower at log shape 0, and 6.9 higher at 1.6
  set.seed(2)
  d <- data.frame(x = stats::rnorm(200))
  d$y <- stats::rpois(200, exp(1 + 0.4 * d$x))
  d$cc <- ifelse(d$y >= 5, "right", "none")
  d$yc <- pmin(d$y, 5)
  for (at in c(30, 40)) {
    r <- limit_conds(frm(yc | cens(cc) ~ x, family = negbinomial(), data = d,
                         start = list(betad = at)))
    expect_false("limit" %in% sdr_of(r$value)$se_lost)
    expect_match(r$warnings, "Standard errors are not available",
                 fixed = TRUE, all = FALSE)
  }
  # the way back is read at most every 2 units, and the end is kept where
  # nothing on it is higher
  f <- function(peak) {
    function(t) {
      z <- 30 + t
      0.5 * exp(-0.5 * z) - peak * exp(-(z - 5)^2)
    }
  }
  expect_identical(as.numeric(se_limit_dir(f(1), 30)), 0)
  expect_identical(as.numeric(se_limit_dir(f(0), 30)), 1)
})

test_that("a mixture precision at the binomial limit is a boundary fit", {
  # test-bcm-latent-mixtures.R's Malingering_2: log phi2 at 23.4, with a
  # standard error of 1.3e4 and no word on 0.81.0
  d <- data.frame(k = c(45, 45, 44, 45, 44, 45, 45, 45, 45, 45, 30, 20, 6,
                        44, 44, 27, 25, 17, 14, 27, 35, 30), n = 45L)
  r <- limit_conds(frm(bf(k | trials(n) ~ 1),
                       family = mixture(beta_binomial, beta_binomial),
                       data = d,
                       start = list(beta = stats::qlogis(c(0.55, 0.95)),
                                    betad = c(log(c(15, 15)), 0))))
  expect_length(r$warnings, 0L)
  expect_length(r$messages, 1L)
  expect_s3_class(r$messages[[1L]], "frmtmb_cert_edge")
  expect_match(conditionMessage(r$messages[[1L]]),
               "phi2_(Intercept) is at the end of its range", fixed = TRUE)
  se <- limit_se(r$value)
  expect_true(is.nan(se[["phi2_(Intercept)"]]))
  expect_true(all(is.finite(se[names(se) != "phi2_(Intercept)"])))
})

test_that("a family parameter held at its limit keeps fitted() SEs", {
  # zi's intercept runs to its limit and the fit is
  # the binomial model. fitted() moves by at most 2.7e-9 per logit unit
  # along zi, and its standard errors are the binomial model's (0.81.0
  # to 2.8e-10); with zi's direction kept as lost, every row was NaN
  set.seed(7)
  d <- data.frame(x = stats::rnorm(200), N = sample(5:15, 200, TRUE))
  d$y <- stats::rbinom(200, d$N, stats::plogis(0.3 + 0.5 * d$x))
  r <- limit_conds(frm(bf(y | trials(N) ~ x),
                       family = zero_inflated_binomial(), data = d))
  expect_identical(unname(sdr_of(r$value)$se_lost), "limit")
  fb <- frm(bf(y | trials(N) ~ x), family = binomial(), data = d)
  fe <- limit_conds(stats::fitted(r$value))
  expect_length(fe$warnings, 0L)
  eb <- stats::fitted(fb)[, "Est.Error"]
  expect_equal(fe$value[, "Est.Error"] / eb, rep(1, nrow(d)),
               tolerance = 1e-6)
  # the absent case: an undetermined mean coefficient keeps its lost
  # direction, so a fitted value that reads it has no standard error
  set.seed(2)
  de <- data.frame(x = stats::rnorm(50), y = 0L)
  f0 <- limit_conds(frm(y ~ x, family = poisson(), data = de))$value
  fp <- limit_conds(stats::fitted(f0, newdata = data.frame(x = c(-1, 1))))
  expect_true(all(is.nan(fp$value[, "Est.Error"])))
  expect_match(fp$warnings, "move along a direction the fit does not",
               fixed = TRUE)
})

test_that("a fitted value that barely moves along a limit keeps its SE", {
  # zi ~ x (or hu ~ x) at the probability's end: the intercept is at its
  # end and the slope undetermined there, and the rows move by about
  # 1e-9 per unit along them. The cosine test called 195 of 200 (297 of
  # 300) fitted values NaN; 0.81.0 gave finite values, which the fix
  # keeps to 1.7e-8 relative
  set.seed(1)
  d <- data.frame(x = stats::rnorm(200), N = 10L)
  p <- stats::plogis(-0.5 + 0.8 * d$x)
  d$y <- ifelse(stats::runif(200) < 0, 0L, stats::rbinom(200, d$N, p))
  f1 <- limit_conds(frm(bf(y | trials(N) ~ x, zi ~ x),
                        family = zero_inflated_binomial(), data = d))$value
  expect_identical(unname(sdr_of(f1)$se_lost), c("limit", "limit"))
  r1 <- limit_conds(stats::fitted(f1))
  expect_length(r1$warnings, 0L)
  fb <- frm(bf(y | trials(N) ~ x), family = binomial(), data = d)
  expect_equal(r1$value[, "Est.Error"] / stats::fitted(fb)[, "Est.Error"],
               rep(1, nrow(d)), tolerance = 1e-6)
  set.seed(12)
  dh <- data.frame(x = stats::rnorm(300))
  dh$y <- stats::rpois(300, exp(2.5 + 0.2 * dh$x))
  f4 <- limit_conds(frm(bf(y ~ x, hu ~ x), family = hurdle_poisson(),
                        data = dh))$value
  expect_identical(unname(sdr_of(f4)$se_lost), c("limit", "limit"))
  r4 <- limit_conds(stats::fitted(f4))
  expect_length(r4$warnings, 0L)
  expect_true(all(is.finite(r4$value[, "Est.Error"])))
  # the absent case: a separated bernoulli's fitted values read their
  # runaway direction, and stay NaN with the warning
  set.seed(514)
  ds <- data.frame(x = stats::rnorm(240) * 1e-4, z = stats::rnorm(240))
  ds$yb <- as.integer(ds$z > 0)
  fs <- limit_conds(frm(yb ~ z + x, family = bernoulli(), data = ds))$value
  rs <- limit_conds(stats::fitted(fs))
  expect_gt(sum(is.nan(rs$value[, "Est.Error"])), 0.9 * nrow(ds))
  expect_match(rs$warnings, "move along a direction the fit does not",
               fixed = TRUE)
})

test_that("a quantity reading a NaN variance is non-estimable on any route", {
  # Where the check keeps sdreport()'s inverse (a stop short, or a
  # separation that explained it) there is no null basis, and a lost
  # parameter's variance is NaN in V. Under OpenBLAS 0.3.26 the
  # separated bernoulli above takes that route (code 1), and its 240 NaN
  # fitted values came with no warning. jc_nonest() reads V itself
  V <- diag(c(1, NaN, 1))
  G <- rbind(c(1, 0, 1), c(1, 2, 0), c(0, 0, 0))
  jc <- list(V = V, null = NULL, lost_pos = 2L)
  expect_identical(jc_nonest(jc, G, 1:3), c(FALSE, TRUE, FALSE))
  # the absent case: a lost parameter held at zero variance (a family
  # limit, or the propagation covariance's zero row) is not one
  jc$V[2, 2] <- 0
  expect_identical(jc_nonest(jc, G, 1:3), c(FALSE, FALSE, FALSE))
  jc$lost_pos <- integer(0)
  jc$V[2, 2] <- NaN
  expect_identical(jc_nonest(jc, G, 1:3), c(FALSE, FALSE, FALSE))
})

test_that("a family limit on a nonlinear fit still triggers the restart", {
  skip_on_cran()
  # sweep row pow_a_student_n120_s2: from the default start
  # a student() nu runs to exp(22.7) at a log-likelihood of -4.95. 0.81.0
  # called nu flat, and that warning sent frm() to restart, which
  # reaches a maximum at 55.67. The quiet limit message must do the same
  n <- 120L
  set.seed(81100 + 1000 * 4 + 100 * 2 + n + 10 * 6)
  x <- sort(round(stats::runif(n, 0, 10), 3))
  z <- round(stats::rnorm(n), 3)
  w <- round(stats::runif(n, 0.2, 5), 3)
  f <- 2 * sin(3 * x) + x
  fs <- f / max(abs(f))
  y <- (2 + fs) * w^0.5 + 0.1 * stats::rt(n, 3)
  d <- data.frame(x, z, w, y)
  r <- limit_conds(frm(bf(y ~ a * w^b, a ~ gp(x), b ~ 1, nl = TRUE),
                       data = d, family = student()))
  cls <- unlist(lapply(r$messages, cond_names))
  expect_true("nl_restart" %in% cls)
  # the replaced fit's limit message is not released
  expect_false("limit" %in% cls)
  expect_gt(as.numeric(stats::logLik(r$value)), 0)
})

test_that("a raw-unit column beside a smooth keeps its SE at the maximum", {
  skip_on_cran()
  # A smooth gives the fit par_units under autoscale = FALSE, and the
  # first limit rule then probed xs in raw units: at scale 1e-5 and 1e-6
  # a step of 2 read level both ways, and xs got NaN and the "does not
  # exist" warning at the maximum the autoscaled fit finds. The rule
  # now steps each coefficient in its natural unit
  for (k in list(c("poisson", 1e-6), c("bernoulli", 1e-5),
                 c("bernoulli", 1e-6))) {
    fam <- k[1]
    sc <- as.numeric(k[2])
    set.seed(9)
    n <- 300
    d <- data.frame(x = stats::rnorm(n), z = stats::runif(n))
    eta <- 0.5 * (fam == "poisson") + 0.3 * d$x + sin(2 * pi * d$z)
    d$y <- if (fam == "poisson") stats::rpois(n, exp(eta)) else
      stats::rbinom(n, 1, stats::plogis(eta))
    d$xs <- d$x * sc
    famf <- if (fam == "poisson") poisson() else bernoulli()
    f1 <- suppressWarnings(suppressMessages(
      frm(y ~ xs + s(z), family = famf, data = d)))
    st <- list(beta = f1$estimates$beta, theta = f1$estimates$theta)
    r <- limit_conds(frm(y ~ xs + s(z), family = famf, data = d,
                         start = st,
                         control = frmtmb_control(autoscale = FALSE)))
    expect_length(r$warnings, 0L)
    expect_length(r$messages, 0L)
    expect_true(all(is.finite(limit_se(r$value))))
    expect_false("limit" %in% sdr_of(r$value)$se_lost)
  }
})

test_that("a zero-inflation or hurdle slope that separates warns", {
  # zi (or hu) is 1 below x = 0 and 0 above: a separation of that
  # probability's model, not the family's limit. The first limit rule
  # called it quiet, removed the code-7 warning, and left the intercept
  # a standard error of 1063
  for (s in 1:2) {
    set.seed(s)
    d <- data.frame(x = stats::rnorm(200))
    d$y <- ifelse(d$x < 0, 0L, stats::rpois(200, exp(2)))
    r <- limit_conds(frm(bf(y ~ 1, zi ~ x),
                         family = zero_inflated_poisson(), data = d))
    expect_length(r$messages, 0L)
    expect_true(any(grepl("separate the rows of its probability",
                          r$warnings, fixed = TRUE)))
    se <- limit_se(r$value)
    expect_true(all(is.nan(se[c("zi_(Intercept)", "zi_x")])))
    expect_true(is.finite(se[["(Intercept)"]]))
    set.seed(s)
    d <- data.frame(x = stats::rnorm(200))
    d$y <- ifelse(d$x < 0, 0L, 1L + stats::rpois(200, 2))
    r <- limit_conds(frm(bf(y ~ 1, hu ~ x), family = hurdle_poisson(),
                         data = d))
    expect_length(r$messages, 0L)
    expect_true(any(grepl("separate the rows of its probability",
                          r$warnings, fixed = TRUE)))
    se <- limit_se(r$value)
    expect_true(all(is.nan(se[c("hu_(Intercept)", "hu_x")])))
  }
})

test_that("a probability intercept or one group at its limit stays quiet", {
  skip_if_not_installed("MASS")
  # the controls of the separation rule: zi's intercept run to zero on
  # poisson data (seed 2: logit -19.6), and a negbinomial shape ~ g whose
  # group b is poisson
  set.seed(2)
  d <- data.frame(x = stats::rnorm(300))
  d$y <- stats::rpois(300, exp(1 + 0.3 * d$x))
  r <- limit_conds(frm(bf(y ~ x, zi ~ 1), family = zero_inflated_poisson(),
                       data = d))
  expect_length(r$warnings, 0L)
  expect_length(r$messages, 1L)
  expect_s3_class(r$messages[[1L]], "frmtmb_cert_edge")
  expect_true(is.nan(limit_se(r$value)[["zi_(Intercept)"]]))
  set.seed(2)
  d <- data.frame(g = factor(rep(c("a", "b"), each = 200)))
  d$y <- ifelse(d$g == "a", MASS::rnegbin(400, 4, 2), stats::rpois(400, 4))
  r <- limit_conds(frm(bf(y ~ 1, shape ~ g), family = negbinomial(),
                       data = d))
  expect_length(r$warnings, 0L)
  expect_length(r$messages, 1L)
  expect_match(conditionMessage(r$messages[[1L]]),
               "shape_gb is at the end of its range", fixed = TRUE)
  se <- limit_se(r$value)
  expect_true(is.nan(se[["shape_gb"]]))
  expect_true(is.finite(se[["shape_(Intercept)"]]))
})

test_that("a zero standard error gives no interval", {
  # The delta method gives a zero standard error where the jacobian row
  # is flat or the quadratic form rounds to zero or below. 0.72.0 to
  # 0.81.0 reported such a correlation as an interval of zero width,
  # [-0.122416, -0.122416] on seed 7. Here the
  # covariance of the theta block is set to zero, so every row's
  # standard error is zero
  set.seed(62)
  n_g <- 30
  g <- factor(rep(seq_len(n_g), each = 8))
  U <- matrix(stats::rnorm(n_g * 2), n_g) %*%
    chol(matrix(c(0.64, 0.2, 0.2, 0.25), 2))
  dd <- data.frame(g = g, x = stats::rnorm(n_g * 8))
  dd$y <- 1 + 0.5 * dd$x + U[g, 1] + U[g, 2] * dd$x +
    stats::rnorm(n_g * 8, 0, 0.6)
  fit <- frm(bf(y ~ x + (x | g)) + gaussian(), data = dd)
  real <- sdr_of
  zero_theta <- function(fit, ...) {
    s <- real(fit, ...)
    th <- rownames(s$cov.fixed) == "theta"
    s$cov.fixed[th, ] <- 0
    s$cov.fixed[, th] <- 0
    if (!is.null(s$cov_fixed_prop)) {
      s$cov_fixed_prop[th, ] <- 0
      s$cov_fixed_prop[, th] <- 0
    }
    s
  }
  # the absent case first: the real covariance gives a positive se
  tr <- varcorr_trans_rows(fit)
  expect_true(all(tr$se_t > 0))
  local_mocked_bindings(sdr_of = zero_theta, .package = "frmtmb")
  tr <- varcorr_trans_rows(fit)
  expect_true(all(is.na(tr$se_t)))
  ci <- allow_warnings(confint_varcorr(fit), "No interval for",
                       require = "No interval for")
  expect_true(all(is.na(ci$lwr) & is.na(ci$upr)))
})

test_that("a us() row combining the rows before it has no interval", {
  # the multiple correlation of a term with the terms before it, from
  # the unit-diagonal Cholesky row, against the clamp; in dimension 2
  # it is the one correlation's own test
  tc <- varcorr_cor_clamp / sqrt(1 - varcorr_cor_clamp^2)
  th <- c(0, 0, 0, 0.3, 0.6 * tc, 0.81 * tc)
  expect_identical(varcorr_us_row_edge(th, 3L), c(FALSE, TRUE, TRUE))
  th[5:6] <- 0.6 * tc
  expect_identical(varcorr_us_row_edge(th, 3L), c(FALSE, FALSE, FALSE))
  r2 <- c(0, 0, tc * (1 + 1e-9))
  expect_identical(varcorr_us_row_edge(r2, 2L),
                   abs(r2[3] / sqrt(1 + r2[3]^2)) >= varcorr_cor_clamp)
})

test_that("confint_varcorr() gives a singular three-term block no interval", {
  skip_on_cran()
  # The z slope is a combination of the intercept and the x slope, so
  # the block has rank 2 and the third Cholesky row runs off with no
  # correlation near +/-1: seed 6 stops at (1771, -2271), where 0.81.0
  # gave cor(z,(Intercept)) a Fisher-z standard error of 9.2e-4. Over
  # ulp-moved responses the row's correlations get NA bounds wherever
  # the row is past the clamp, and the first row keeps its interval
  set.seed(6)
  ng <- 30
  d <- data.frame(x = stats::rnorm(ng * 10), z = stats::rnorm(ng * 10),
                  g = factor(rep(seq_len(ng), each = 10)))
  u0 <- stats::rnorm(ng, 0, 0.8)
  u1 <- stats::rnorm(ng, 0, 0.5)
  u2 <- 0.4 * u0 - 0.6 * u1
  y0 <- 1 + 0.5 * d$x - 0.3 * d$z + u0[d$g] + u1[d$g] * d$x +
    u2[d$g] * d$z + stats::rnorm(ng * 10, 0, 0.5)
  past <- 0L
  tc <- varcorr_cor_clamp / sqrt(1 - varcorr_cor_clamp^2)
  for (k in 0:5) {
    d$y <- y0 * (1 + 2e-15 * k)
    fit <- suppressWarnings(frm(y ~ x + z + (1 + x + z | g), data = d))
    th <- fit$estimates$theta
    # rows 2 and 3 of the unit-diagonal Cholesky factor: theta 4, and
    # theta 5 and 6; correlations in lower.tri() order (2,1), (3,1), (3,2)
    r2 <- th[4]^2 >= tc^2
    r3 <- th[5]^2 + th[6]^2 >= tc^2
    edge <- c(r2, r3, r3)
    tr <- suppressWarnings(varcorr_trans_rows(fit))
    se_cor <- tr$se_t[tr$type == "cor"]
    expect_true(all(is.na(se_cor[edge])))
    expect_true(all(is.na(se_cor) | se_cor > 0))
    past <- past + any(edge)
  }
  expect_gt(past, 0L)
})

test_that("coefficients that run off together are a limit in any coding", {
  # With group a all zero, `y ~ g` runs the intercept
  # to -22.3 and gb to 23.5 together; each alone moves group b, so the
  # one-coefficient probe read no end and 0.82.0 called both "flat",
  # while `y ~ 0 + g` called ga a limit. The one count at the largest x
  # does the same to `y ~ x` (intercept -436.5, slope 208.8), under a
  # code-7 warning that said the stop was at the maximum
  set.seed(5)
  d <- data.frame(g = factor(rep(c("a", "b"), each = 50)))
  d$y <- ifelse(d$g == "a", 0L, stats::rpois(100, 3))
  for (fm in list(y ~ g, y ~ 0 + g)) {
    r <- limit_conds(frm(fm, family = poisson(), data = d))
    expect_length(r$warnings, 1L)
    expect_match(r$warnings, "maximum likelihood estimate does not exist",
                 fixed = TRUE)
    lost <- sdr_of(r$value)$se_lost
    expect_true(all(lost == "limit"))
  }
  # group b's mean is determined either way: the run moves group a only
  r <- limit_conds(frm(y ~ g, family = poisson(), data = d))
  expect_match(r$warnings, "move together further", fixed = TRUE)
  fp <- limit_conds(stats::fitted(r$value,
                                  newdata = data.frame(g = c("a", "b"))))
  expect_true(is.nan(fp$value[1L, "Est.Error"]))
  gb <- stats::glm(y ~ 1, family = stats::poisson(), data = d[d$g == "b", ])
  eb <- stats::predict(gb, newdata = data.frame(x = 1), type = "response",
                       se.fit = TRUE)$se.fit
  expect_equal(unname(fp$value[2L, "Est.Error"] / eb), 1, tolerance = 1e-3)
  # the absent case: one count in group a leaves an interior maximum
  d$y[1L] <- 1L
  r <- limit_conds(frm(y ~ g, family = poisson(), data = d))
  expect_length(r$warnings, 0L)
  g1 <- stats::glm(y ~ g, family = stats::poisson(), data = d)
  expect_equal(unname(limit_se(r$value) / sqrt(diag(stats::vcov(g1)))),
               c(1, 1), tolerance = 1e-3)
  # the one count at the largest x, on every rounding of x
  set.seed(2)
  x <- stats::rnorm(50)
  for (k in 0:19) {
    de <- data.frame(x = x * (1 + 2e-15 * k), y = 0L)
    de$y[which.max(de$x)] <- 1L
    r <- limit_conds(frm(y ~ x, family = poisson(), data = de))
    expect_length(r$warnings, 1L)
    expect_match(r$warnings, "maximum likelihood estimate does not exist",
                 fixed = TRUE)
    expect_identical(unname(sdr_of(r$value)$se_lost), c("limit", "limit"))
  }
  # the absent case the joint search reaches: two counts delta apart at
  # the top cannot both be matched as the slope grows, so the MLE is
  # finite, though the ray is level to 1e-6 two and fourteen units out;
  # a first build of the fix called it a limit. The ray is one verdict
  # at every delta: the flat test read it "undetermined" at 1e-3 and the
  # standard-error check "se" at 1e-4 and 1e-5, by how flat it was
  for (delta in c(1e-3, 1e-4, 1e-5)) {
    x0 <- c(seq(0, 10, length.out = 30), 15 - delta, 15)
    for (k in 0:19) {
      dp <- data.frame(x = x0 * (1 + 2e-15 * k), y = c(rep(0L, 30), 1L, 1L))
      r <- limit_conds(frm(y ~ x, family = poisson(), data = dp))
      said <- c(r$warnings, vapply(r$messages, conditionMessage, ""))
      info <- paste(delta, k)
      expect_false(any(grepl("does not exist", said, fixed = TRUE)),
                   info = info)
      expect_false(any(sdr_of(r$value)$se_lost == "limit"), info = info)
      expect_identical(r$value$cert$level, "undetermined", info = info)
    }
  }
})

test_that("a stop short across a joint end keeps its convergence warnings", {
  # Started far along the joint end of
  # `y ~ g` (group a all zero) with one iteration, the fit stops with a
  # gradient of 94.2 on each coefficient, all of it along (1, 1), across
  # the end (-1, 1), and group b's mean 85 percent off. Dropping the
  # whole gradient of the end's coefficients gave the limit words alone
  set.seed(1)
  d <- data.frame(g = factor(rep(c("a", "b"), each = 20)),
                  y = c(rep(0, 20), stats::rpois(20, 5)))
  r <- limit_conds(frm(y ~ g, data = d, family = poisson(),
                       start = list(beta = c(-25, 24.5)),
                       control = frmtmb_control(
                         optCtrl = list(iter.max = 1, eval.max = 3))))
  expect_true(any(grepl("Optimizer did not report convergence",
                        r$warnings, fixed = TRUE)))
  expect_true(any(grepl("Large maximum absolute gradient", r$warnings,
                        fixed = TRUE)))
})

test_that("a zero-inflation probability sent to 1 on a level separates", {
  # With level a all zero, `zi ~ 0 + f` runs
  # zi_fa to 21.9, which sends zi to 1 on a's rows: 0.82.0 called it the
  # family's limit in the quiet message ("drops that part of the model").
  # Treatment-coded, `zi ~ f` runs both coefficients off together and
  # 0.82.0 kept standard errors of 5374 with no word. Each is the
  # bernoulli's quasi-complete separation of those rows. In the second
  # draw group b has no excess zeros either, so its zi runs to 0 at the
  # same time, through zi_fb alone
  n <- 300
  for (b_end in c(FALSE, TRUE)) {
    set.seed(21)
    d <- data.frame(f = factor(rep(c("a", "b"), each = n / 2)))
    if (!b_end) d$x <- stats::rnorm(n)
    d$y <- ifelse(d$f == "a", 0L, stats::rpois(n, 4))
    r <- limit_conds(frm(bf(y ~ 1, zi ~ 0 + f),
                         family = zero_inflated_poisson(), data = d))
    expect_length(r$messages, 0L)
    expect_length(r$warnings, 1L)
    expect_match(r$warnings, "the probability goes to 1 on some rows",
                 fixed = TRUE)
    se <- limit_se(r$value)
    expect_true(is.nan(se[["zi_fa"]]))
    expect_true(is.finite(se[["(Intercept)"]]))
    expect_identical(is.nan(se[["zi_fb"]]), b_end)
    for (fam in list(zero_inflated_poisson(), hurdle_poisson())) {
      dp <- if (identical(fam$family, "hurdle_poisson")) "hu" else "zi"
      fm <- stats::as.formula(paste(dp, "~ f"))
      r <- limit_conds(frm(bf(y ~ 1, fm), family = fam, data = d))
      expect_length(r$messages, 0L)
      expect_length(r$warnings, 1L)
      expect_match(r$warnings, "the probability goes to 1 on some rows",
                   fixed = TRUE)
      se <- limit_se(r$value)
      expect_true(all(is.nan(se[paste0(dp, c("_(Intercept)", "_fb"))])))
      expect_true(is.finite(se[["(Intercept)"]]))
    }
  }
  # the absent case: zeros in level a beyond the poisson's leave zi_fa a
  # maximum, and zi_fb's run to 0 is the family's limit on b's rows
  set.seed(21)
  d$y2 <- ifelse(d$f == "a" & stats::runif(n) < 0.4, 0L, stats::rpois(n, 4))
  r <- limit_conds(frm(bf(y2 ~ 1, zi ~ 0 + f),
                       family = zero_inflated_poisson(), data = d))
  said <- c(r$warnings, vapply(r$messages, conditionMessage, ""))
  expect_false(any(grepl("goes to 1", said, fixed = TRUE)))
  expect_true(is.finite(limit_se(r$value)[["zi_fa"]]))
})

test_that("a prediction a limit moves away from the data has no SE", {
  # zi ran to its end and zi_x (-0.32) is
  # undetermined: any slope in about (-3, 3) fits as well, which leaves
  # every fitted row where it is but sends zi to 1 at x = -10 or 10.
  # 0.82.0 read x = -10 as 0.099 with a standard error of 0.049, from
  # the derivative at the estimate alone
  set.seed(7)
  d <- data.frame(x = stats::rnorm(200), N = sample(5:15, 200, TRUE))
  d$y <- stats::rbinom(200, d$N, stats::plogis(0.3 + 0.5 * d$x))
  f <- limit_conds(frm(bf(y | trials(N) ~ x, zi ~ x),
                       family = zero_inflated_binomial(), data = d))$value
  expect_identical(unname(sdr_of(f)$se_lost), c("limit", "limit"))
  nd <- data.frame(x = c(-10, 10), N = 10)
  r <- limit_conds(stats::fitted(f, newdata = nd))
  expect_true(all(is.nan(r$value[, "Est.Error"])))
  expect_match(r$warnings, "move along a direction the fit does not",
               fixed = TRUE)
  # the absent case: rows inside the data, and one just outside it where
  # zi stays below 2e-6 over the whole range, keep their standard errors
  nd <- data.frame(x = c(-1, 0, 3), N = 10)
  r <- limit_conds(stats::fitted(f, newdata = nd))
  expect_length(r$warnings, 0L)
  expect_true(all(is.finite(r$value[, "Est.Error"])))
  r <- limit_conds(stats::fitted(f))
  expect_length(r$warnings, 0L)
  expect_true(all(is.finite(r$value[, "Est.Error"])))
})

test_that("a row inside the data that the limit moves has no SE", {
  # zi ~ x + z: rows at x = 0 fix zi's
  # intercept and z slope, rows at z = 0 have no zeros, so zi_x runs to
  # -Inf. A new row at (1, 1) lies inside every column's range and reads
  # 0.22 at the stop, while zi_x at its limit, which fits as well, gives
  # 4.06, 8.3 standard errors away; the first build kept its SE because
  # its move lay within the fitted rows'
  set.seed(31)
  zA <- stats::runif(200)
  yA <- ifelse(stats::runif(200) < stats::plogis(-9 + 18 * zA), 0L,
               stats::rpois(200, 4))
  xB <- stats::runif(100, 1, 2)
  d <- data.frame(x = c(rep(0, 200), xB), z = c(zA, rep(0, 100)),
                  y = c(yA, 1L + stats::rpois(100, 3)))
  f <- limit_conds(frm(bf(y ~ 1, zi ~ x + z), data = d,
                       family = zero_inflated_poisson()))$value
  expect_identical(names(sdr_of(f)$se_lost), "zi_x")
  r <- limit_conds(stats::fitted(f, newdata = data.frame(
    x = c(1, 1, 1.5), z = c(1, 0.8, 0.9))))
  expect_true(all(is.nan(r$value[, "Est.Error"])))
  expect_match(r$warnings, "move along a direction the fit does not",
               fixed = TRUE)
  # predict() holds zi_x at its estimate, and says so: its Est.Error was
  # 1.4 to 2.5 there with no warning
  set.seed(1)
  r <- limit_conds(stats::predict(f, newdata = data.frame(
    x = c(0, 1, 1), z = c(0.5, 1, 0.8)), ndraws = 50))
  expect_match(r$warnings, "rows 2, 3 of newdata move with a parameter",
               fixed = TRUE)
  r <- limit_conds(stats::predict(f, newdata = data.frame(
    x = c(0, 3), z = c(0.5, 0)), ndraws = 50))
  expect_length(r$warnings, 0L)
  # the absent case: rows zi_x does not reach, and the fitted rows
  r <- limit_conds(stats::fitted(f, newdata = data.frame(x = c(0, 3),
                                                         z = c(0.5, 0))))
  expect_length(r$warnings, 0L)
  expect_true(all(is.finite(r$value[, "Est.Error"])))
  r <- limit_conds(stats::fitted(f))
  expect_length(r$warnings, 0L)
  expect_true(all(is.finite(r$value[, "Est.Error"])))
})

test_that("a limit takes the SE of a dpar and a hypothesis it moves", {
  # The fit of the test above. Over zi_x's level range zi at (1, 1) goes
  # from about 0.9 to 0, and zi_Intercept + zi_x + zi_z to -Inf;
  # fitted(dpar = "zi") and frm_linpred() kept SEs of 0.05 to 0.20 there
  # and the hypothesis 2.37, from the derivative at the estimate alone
  set.seed(31)
  zA <- stats::runif(200)
  yA <- ifelse(stats::runif(200) < stats::plogis(-9 + 18 * zA), 0L,
               stats::rpois(200, 4))
  xB <- stats::runif(100, 1, 2)
  d <- data.frame(x = c(rep(0, 200), xB), z = c(zA, rep(0, 100)),
                  y = c(yA, 1L + stats::rpois(100, 3)))
  f <- limit_conds(frm(bf(y ~ 1, zi ~ x + z), data = d,
                       family = zero_inflated_poisson()))$value
  expect_identical(names(sdr_of(f)$se_lost), "zi_x")
  why <- "move along a direction the fit does not"
  far <- data.frame(x = c(1, 1, 1.5), z = c(1, 0.8, 0.9))
  for (ty in c("response", "link")) {
    r <- limit_conds(frm_linpred(f, newdata = far, dpar = "zi", type = ty,
                                 se.fit = TRUE))
    expect_true(all(is.nan(r$value$se.fit)))
    expect_match(r$warnings, why, fixed = TRUE)
  }
  r <- limit_conds(stats::fitted(f, newdata = far, dpar = "zi"))
  expect_true(all(is.nan(r$value[, "Est.Error"])))
  expect_match(r$warnings, why, fixed = TRUE)
  r <- limit_conds(hypothesis(f, "zi_Intercept + zi_x + zi_z = 0"))
  expect_true(is.nan(r$value$hypothesis$Est.Error))
  expect_match(r$warnings, why, fixed = TRUE)
  # the absent case: a row at x = 0, which zi_x does not move, and a
  # hypothesis that does not read zi_x keep their standard errors
  r <- limit_conds(frm_linpred(f, newdata = data.frame(x = 0, z = 0.5),
                               dpar = "zi", type = "response",
                               se.fit = TRUE))
  expect_length(r$warnings, 0L)
  expect_true(is.finite(r$value$se.fit))
  r <- limit_conds(hypothesis(f, "zi_Intercept + zi_z = 0"))
  expect_length(r$warnings, 0L)
  expect_true(is.finite(r$value$hypothesis$Est.Error))
})

test_that("a limit's noisy gradient does not hide the limit", {
  # A negbinomial shape on poisson data (seed 17)
  # stopped at log shape 23.2 with code 8 and a gradient of 1.35e-3 on
  # the shape, above grad_tol, while two units further out the objective
  # moves by 2.1e-9. 0.82.0 gave the false-convergence and gradient
  # warnings and the shape "nocurv"; the limit was not named
  set.seed(17)
  d <- data.frame(x = stats::rnorm(200))
  d$y <- stats::rpois(200, exp(1 + 0.4 * d$x))
  r <- limit_conds(frm(y ~ x, family = negbinomial(), data = d))
  expect_length(r$warnings, 0L)
  expect_length(r$messages, 1L)
  expect_s3_class(r$messages[[1L]], "frmtmb_cert_edge")
  expect_identical(cert_reason(r$messages[[1L]]), "limit")
  expect_identical(unname(sdr_of(r$value)$se_lost), "limit")
  g <- stats::glm(y ~ x, family = stats::poisson(), data = d)
  expect_equal(unname(limit_se(r$value)[1:2] / sqrt(diag(stats::vcov(g)))),
               c(1, 1), tolerance = 1e-3)
})

test_that("a NaN prediction at a stop without curvature says so", {
  # asym_laplace() stops at false convergence on the
  # kinks of its likelihood with every parameter "nocurv"; its fitted
  # values were NaN under the words "move along a direction the fit does
  # not determine", which describe a different case. Now every such
  # parameter is refused by name ("kink"), which reads
  # as "nocurv" does
  set.seed(5)
  d <- data.frame(x = stats::rnorm(100))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(100)
  f <- allow_warnings(frm(y ~ x, data = d, family = asym_laplace()),
                      "no Hessian standard error")
  lost <- sdr_of(f)$se_lost
  expect_true(all(lost == "kink"))
  r <- limit_conds(stats::fitted(f))
  expect_true(all(is.nan(r$value[, "Est.Error"])))
  expect_length(r$warnings, 1L)
  # every row reads the location's coefficients
  expect_match(r$warnings, "the curvature where the fit stopped",
               fixed = TRUE)
  expect_match(r$warnings, "no Hessian standard error by design",
               fixed = TRUE)
  # the unit: a row reading a "nocurv" parameter only, against one that
  # also reads another lost parameter
  V <- diag(c(1, NaN, NaN))
  G <- rbind(c(1, 1, 0), c(1, 1, 1), c(1, 0, 0))
  jc <- list(V = V, null = NULL, lost_pos = 2:3,
             lost_why = c("nocurv", "flat"))
  b <- jc_nonest(jc, G, 1:3)
  expect_identical(as.vector(b), c(TRUE, TRUE, FALSE))
  expect_identical(attr(b, "nocurv"), c(TRUE, FALSE, FALSE))
})
