# Fits that ended at a lower maximum with nothing to mark it
# (R/fit-restart.R): a prior far from the data's value of a coefficient,
# and a nonlinear body on a ridge that runs to a limit. Each defect test
# below was seen to fail on 0.81.0; those from a
# bending ridge on were seen to fail on 0.82.0.
# Then a body's poles among the rows, and in a hole of the data (seen to
# fail on 0.83.0); between adjacent rows of dense
# data, near a row's pole, and a separating body (seen to fail on 0.84.0).
# A fit with nl_starts = FALSE is the fit with no restart, the short stop
# these tests measure a restart against: starts = 0 keeps the start check
# from repairing it.

# A fit's messages, recorded and muffled, and the warnings `allowed`
# names, recorded and muffled by allow_warnings(); any other warning
# reaches testthat
fit_conds <- function(expr, allowed = character()) {
  got <- list()
  val <- allow_warnings(withCallingHandlers(expr,
    warning = function(w) got[[length(got) + 1L]] <<- w,
    message = function(m) {
      got[[length(got) + 1L]] <<- m
      invokeRestart("muffleMessage")
    }), allowed = allowed)
  list(value = val, conds = got)
}
has_class <- function(conds, cls) {
  any(vapply(conds, function(cnd) inherits(cnd, cls), NA))
}

# rows apbx 1e6 1000: the response near 1e6,
# its slope 5e4, a normal(0, 1000) prior on the slope
conflict_data <- function(seed) {
  set.seed(seed)
  n <- 200
  d <- data.frame(x = rnorm(n))
  d$y <- 0.5 * d$x + rnorm(n)
  d$yl <- 1e6 * (1 + 0.05 * d$x) + rnorm(n, 0, 1e3)
  d
}
conflict_prior <- function(psd) {
  c(set_prior(sprintf("normal(0, %g)", psd), class = "b"),
    set_prior("normal(1e6, 1e6)", class = "Intercept"))
}

test_that("a prior far from the data's slope reaches the higher mode", {
  skip_on_cran()
  for (seed in c(6201, 6203)) {
    d <- conflict_data(seed)
    got <- fit_conds(frm(yl ~ x, data = d, prior = conflict_prior(1000)))
    fit <- got$value
    # the body spelling starts at the prior's location (prior_nl_starts())
    body <- fit_conds(frm(bf(yl ~ a + b * x, a + b ~ 1, nl = TRUE),
                          data = d,
                          prior = c(set_prior("normal(0, 1000)", nlpar = "b"),
                                    set_prior("normal(1e6, 1e6)",
                                              nlpar = "a"))))$value
    ll <- as.numeric(logLik_penalized(fit))
    ll_body <- as.numeric(logLik_penalized(body))
    # 0.81.0 stopped at the data's mode, about 470 below, at code 0
    expect_gte(ll, ll_body - 1e-8 * abs(ll_body))
    expect_lt(abs(fixef(fit)["x", "Estimate"]), 1e4)
    expect_true(has_reason(got$conds, "prior_multistart"))
  }
})

test_that("a prior on the centered intercept far from the data moves it", {
  skip_on_cran()
  # the window: normal(0, 1e3) and 3e3 reach the prior's mode
  # from the default start already, from 2e4 the data's mode is the higher;
  # 1e4 is the case 0.81.0 stopped 3613.6 below the mode, at code 0
  d <- conflict_data(6201)
  pr <- set_prior("normal(0, 1e4)", class = "Intercept")
  got <- fit_conds(frm(yl ~ x, data = d, prior = pr))
  ref <- fit_conds(frm(yl ~ x, data = d, prior = pr,
                       start = list(beta = c(0, 5e4),
                                    betad = log(1e6))))$value
  ll <- as.numeric(logLik_penalized(got$value))
  ll_ref <- as.numeric(logLik_penalized(ref))
  expect_gte(ll, ll_ref - 1e-8 * abs(ll_ref))
  expect_true(has_reason(got$conds, "prior_multistart"))
})

test_that("a prior the estimate agrees with takes no restart", {
  d <- conflict_data(6201)
  # the slope 5e4 is 0.05 prior scales from the prior's location
  got <- fit_conds(frm(yl ~ x, data = d, prior = conflict_prior(1e6)))
  expect_false(has_reason(got$conds, "prior_multistart"))
  expect_gt(fixef(got$value)["x", "Estimate"], 4e4)
  # a given start is kept as given
  st <- list(beta = c(1e6, 5e4))
  got2 <- fit_conds(frm(yl ~ x, data = d, prior = conflict_prior(1000),
                        start = st))
  expect_false(has_reason(got2$conds, "prior_multistart"))
  expect_gt(fixef(got2$value)["x", "Estimate"], 4e4)
})

test_that("the restart runs on a cold start with a free scale only", {
  d <- conflict_data(6201)
  fit <- fit_conds(frm(yl ~ x, data = d, prior = conflict_prior(1000)))$value
  calls <- 0L
  orig <- prior_conflict_escape
  local_mocked_bindings(prior_conflict_escape = function(...) {
    calls <<- calls + 1L
    orig(...)
  }, .package = "frmtmb")
  # a refit is handed the fit's mode, as influence() and the bootstraps are
  rf <- fit_conds(refit(fit, d$yl * (1 + 1e-12)))
  expect_identical(calls, 0L)
  expect_false(has_reason(rf$conds, "prior_multistart"))
  # a bernoulli likelihood has no dispersion to inflate: one mode, and the
  # restart is not run (a logistic GLMM paid twice its fit for it)
  set.seed(5)
  db <- data.frame(x = rnorm(300))
  db$y <- rbinom(300, 1, plogis(2 * db$x))
  fb <- fit_conds(frm(y ~ x, family = bernoulli(), data = db,
                      prior = set_prior("normal(0, 0.1)", class = "b")))
  expect_identical(calls, 1L)
  expect_false(has_reason(fb$conds, "prior_multistart"))
  f <- fb$value
  # the slope is shrunk but still far from 0 in prior scales
  expect_gt(abs(fixef(f)["x", "Estimate"]) / 0.1, prior_conflict_z)
  local_mocked_bindings(optimize_obj = function(...) stop("restarted"),
                        .package = "frmtmb")
  expect_identical(orig(f$obj, f$opt, f$frame, f$resolved_prior, f$control,
                        fit_outer_box(f), f$par_units), f$opt)
})

test_that("a zero-inflation probability is not a dispersion: no restart", {
  set.seed(5)
  d <- data.frame(x = rnorm(400))
  d$y <- ifelse(runif(400) < 0.3, 0L, rpois(400, exp(0.5 + d$x)))
  pr <- set_prior("normal(0, 0.05)", class = "b")
  got <- fit_conds(frm(y ~ x, family = zero_inflated_poisson(), data = d,
                       prior = pr))
  f <- got$value
  expect_false(has_reason(got$conds, "prior_multistart"))
  # the slope is in conflict, and zi is the only distributional parameter
  expect_gt(abs(fixef(f)["x", "Estimate"]) / 0.05, prior_conflict_z)
  runs <- 0L
  local_mocked_bindings(optimize_obj = function(...) {
    runs <<- runs + 1L
    stop("restarted")
  }, .package = "frmtmb")
  expect_identical(prior_conflict_escape(f$obj, f$opt, f$frame,
                                         f$resolved_prior, f$control,
                                         fit_outer_box(f), f$par_units),
                   f$opt)
  expect_identical(runs, 0L)
})

test_that("a conflicting prior under a one-mode likelihood keeps the fit", {
  set.seed(5)
  d <- data.frame(x = rnorm(300))
  d$y <- rpois(300, exp(0.5 + 1 * d$x))
  # the slope near 1 is 100 prior scales from 0; the posterior of a
  # log-concave likelihood under a normal prior has one mode
  got <- fit_conds(frm(y ~ x, family = poisson(), data = d,
                       prior = set_prior("normal(0, 0.01)", class = "b")))
  expect_false(has_reason(got$conds, "prior_multistart"))
  ref <- fit_conds(frm(y ~ x, family = poisson(), data = d,
                       prior = set_prior("normal(0, 0.01)", class = "b"),
                       start = list(beta = unname(got$value$opt$par))))$value
  expect_equal(as.numeric(logLik_penalized(got$value)),
               as.numeric(logLik_penalized(ref)), tolerance = 1e-8)
})

# fresh rows (body mm): every
# draw in the order it made them
mm_data <- function(seed, family) {
  set.seed(seed * 1000 + 1)
  n <- 300
  d <- data.frame(x = round(rnorm(n), 3), z = round(rnorm(n), 3),
                  w = round(rnorm(n), 3), xp = round(runif(n, 0.1, 5), 3),
                  xq = round(runif(n, 0, 5), 3),
                  xb = round(runif(n, 0, 3000), 1),
                  g = factor(sample(1:15, n, TRUE)))
  d$ug <- rnorm(15, 0, 0.4)[d$g]
  lat <- 3 * d$xp / (1 + d$xp)
  d$nt <- 10L
  d$y <- switch(family,
                bernoulli = rbinom(n, 1, plogis(lat - 2)),
                binomial = rbinom(n, 10, plogis(lat - 2)),
                gaussian = lat + rnorm(n, 0, 0.5))
  d
}
mm_body <- bf(y ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
# the two warnings a stop on the ridge can give
ridge_warn <- c("The data do not determine the coefficients",
                "Standard errors are not available")

test_that("a body on a ridge to its linear limit says so", {
  skip_on_cran()
  d <- mm_data(55, "bernoulli")
  got <- fit_conds(frm(mm_body, family = bernoulli(), data = d),
                   allowed = ridge_warn)
  fit <- got$value
  # 0.81.0 returned Vm 1.3e4 and K 1.8e5 at code 0 with no warning. The
  # fit ends at one of two stops by rounding: at the linear limit, where
  # the limit warning is given, or 0.0065 below it, where the
  # standard-error check's own warning is (17 and 3 of 20 ulp draws;
  # OpenBLAS 0.3.26 takes the second). Either warns,
  # and the check itself finds the ridge from either
  expect_true(any(vapply(got$conds, inherits, NA, "warning")))
  expect_false(is.null(nl_limit_message(fit)))
  if (has_reason(got$conds, "nl_limit")) {
    lin <- frm(y ~ 0 + xp, family = bernoulli(), data = d)
    ll_lin <- as.numeric(logLik(lin))
    # at the limit: the linear model's value to grad_tol
    expect_lt(abs(as.numeric(logLik(fit)) - ll_lin), fit$control$grad_tol)
  }
  # and so on every rounding of the covariate a few ulps apart. The start
  # past the far end of the poles runs from the ridge and must not keep a
  # run that followed the ridge on: from the second stop it ended at K
  # -229, beyond walls from -5 to -0.1, not a maximum
  expect_false(has_reason(got$conds, "nl_pole_start"))
  for (k in 1:4) {
    dk <- d
    dk$xp <- dk$xp * (1 + 2e-15 * k)
    gk <- fit_conds(frm(mm_body, family = bernoulli(), data = dk),
                    allowed = ridge_warn)
    expect_true(any(vapply(gk$conds, inherits, NA, "warning")))
    expect_false(has_reason(gk$conds, "nl_pole_start"))
    expect_false(is.null(nl_limit_message(gk$value)))
  }
})

test_that("an identified body, or a coefficient near 0, gives no limit", {
  # no warning is allowed: any would reach testthat
  d <- mm_data(55, "gaussian")
  got <- fit_conds(frm(mm_body, data = d))
  expect_false(has_reason(got$conds, "nl_limit"))
  set.seed(3)
  d2 <- data.frame(x = rnorm(300))
  d2$y <- 2 + rnorm(300, 0, 0.5)
  got2 <- fit_conds(frm(bf(y ~ b1 * exp(b2 * x), b1 + b2 ~ 1, nl = TRUE),
                        data = d2))
  expect_false(has_reason(got2$conds, "nl_limit"))
})

test_that("a ridge that bends is read after a step across it", {
  # a * (exp(b * x) - 1) on linear data: 0.82.0 stopped at a 1.40e4, b
  # 1.44e-4, code 0, with no warning, 0.0033 below the ridge's own value at
  # (1000 a, b / 1000)
  set.seed(2)
  d <- data.frame(x = runif(1000, 0, 3))
  d$y <- 2 * d$x + rnorm(1000, 0, 0.5)
  # by rounding the fit ends on the ridge at code 0 with the limit
  # warning, at code 0 with the gradient warning, or further along at code
  # 1 with the optimizer's warnings (design explin); every ending
  # warns, and the check itself finds the
  # ridge from each. On the ridge only a * b is determined, so the flat
  # test names a and b too: inside the limit warning at code 0, and in a
  # warning of its own at code 1, where the stop is short. The subject is
  # the first fit's reading of the ridge, so the start check is off: it
  # finds a point 0.09 higher on the ridge's other branch (b < 0), where
  # the flat test, not the limit, explains the fit
  got <- fit_conds(frm(bf(y ~ a * (exp(b * x) - 1), a + b ~ 1, nl = TRUE),
                       data = d, start = list(beta = c(2, 0.5)),
                       control = frmtmb_control(starts = 0)),
                   allowed = c("The data do not determine the coefficients",
                               "Optimizer did not report convergence",
                               "Large maximum absolute gradient",
                               "the data do not determine a combination"))
  expect_true(any(vapply(got$conds, inherits, NA, "warning")))
  expect_false(is.null(nl_limit_message(got$value)))
})

test_that("a fit between the poles of its body is taken beyond them", {
  skip_on_cran()
  # binomial Vm * xp / (K + xp), xp in 0.1 to 5: 0.82.0 stopped at code 0
  # with no warning at K -0.1825 (seed 11), between the poles of rows
  # inside the data, and at K -0.1103 (seed 44), beside the pole of the
  # smallest xp; a start at K -6 reaches the maxima at K -6.0152 and
  # -6.4531, 4.32 and 0.92 higher
  for (seed in c(11, 44)) {
    d <- mm_data(seed, "binomial")
    fm <- bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
    ref <- frm(fm, family = binomial(), data = d,
               start = list(beta = c(-0.1, -6)))
    tol <- ref$control$grad_tol
    got <- fit_conds(frm(fm, family = binomial(), data = d))
    fit <- got$value
    expect_true(has_reason(got$conds, "nl_pole_start"))
    expect_lt(abs(as.numeric(logLik(fit)) - as.numeric(logLik(ref))), tol)
    expect_lt(fit$estimates$beta[[2L]], -max(d$xp))
    # every rounding of the covariate a few ulps apart
    for (k in 1:4) {
      dk <- d
      dk$xp <- dk$xp * (1 + 2e-15 * k)
      gk <- fit_conds(frm(fm, family = binomial(), data = dk))
      expect_lt(as.numeric(logLik(ref)) - as.numeric(logLik(gk$value)), tol)
    }
  }
})

test_that("a given start between the poles keeps its fit, with a warning", {
  skip_on_cran()
  # bernoulli seed 55 from K -2.5: 0.82.0 stopped at code 0 with no
  # warning at K -1.00, a pole inside the data, 1.38 below the linear
  # limit the start beyond the poles reaches. The fit from the given start
  # is the subject; the start check would leave it for that limit
  d <- mm_data(55, "bernoulli")
  got <- fit_conds(frm(mm_body, family = bernoulli(), data = d,
                       start = list(beta = c(-2, -2.5)),
                       control = frmtmb_control(starts = 0)),
                   allowed = "A start beyond the poles")
  fit <- got$value
  expect_true(has_reason(got$conds, "nl_pole"))
  K <- fit$estimates$beta[[2L]]
  expect_true(K > -max(d$xp) && K < -min(d$xp))
})

test_that("a body clear of its poles takes no start beyond them", {
  # gaussian seed 55: K 0.92, 1.05 from the nearest pole, whose gaps are
  # 0.012; no warning is allowed, so any would reach testthat
  d <- mm_data(55, "gaussian")
  got <- fit_conds(frm(mm_body, data = d))
  fit <- got$value
  expect_false(has_reason(got$conds, "nl_pole_start"))
  lp <- Filter(function(q) !is.null(q$nl_body), fit$frame$linpreds)[[1L]]
  wl <- nl_pole_walls(fit$frame, lp, fit$estimates, "beta", 2L,
                      nl_denoms(lp$nl_body))
  # the walls of K are read, at -xp, and K is clear of them
  expect_length(wl, 1L)
  expect_equal(c(wl[[1L]]$lo, wl[[1L]]$hi), -rev(range(d$xp)),
               tolerance = 1e-8)
  expect_false(nl_pole_pressed(wl[[1L]]))
  expect_null(nl_pole_escape(function(...) stop("no refit"), fit$frame, fit))
  # walls on both sides of the fit, 1 + b * x with x of both signs: the
  # denominator is positive on every row, and the fit is 10.4 median gaps
  # from the nearest wall
  set.seed(1)
  d2 <- data.frame(x = rnorm(300))
  d2$y <- 2 / (1 + 0.1 * d2$x) + rnorm(300, 0, 0.3)
  got2 <- fit_conds(frm(bf(y ~ a / (1 + b * x), a + b ~ 1, nl = TRUE),
                        data = d2))
  f2 <- got2$value
  lp2 <- Filter(function(q) !is.null(q$nl_body), f2$frame$linpreds)[[1L]]
  wl2 <- nl_pole_walls(f2$frame, lp2, f2$estimates, "beta", 2L,
                       nl_denoms(lp2$nl_body))
  expect_true(wl2[[1L]]$lo < f2$estimates$beta[[2L]] &&
                wl2[[1L]]$hi > f2$estimates$beta[[2L]])
  expect_false(nl_pole_pressed(wl2[[1L]]))
  expect_null(nl_pole_escape(function(...) stop("no refit"), f2$frame, f2))
})

# y = 1 / (x - 2) + noise with no rows within 0.3 of 2: the pole of a / (x
# + b) belongs in that gap of the data, at b -2; `inv` = 1 / (x + inv) is the
# truth beyond the data instead
band_data <- function(seed, inv = -2) {
  set.seed(seed)
  x <- runif(400, 0, 4)
  x <- x[abs(x - 2) > 0.3]
  data.frame(x = x, y = 1 / (x + inv) + rnorm(length(x), 0, 0.2))
}
band_body <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
# the walls of b a fit reads, and the hole of the data between them
band_walls <- function(fit) {
  lp <- Filter(function(q) !is.null(q$nl_body), fit$frame$linpreds)[[1L]]
  nl_pole_walls(fit$frame, lp, fit$estimates, "beta", 2L,
                nl_denoms(lp$nl_body))
}

test_that("a fit clear of its poles is started in a hole of the data", {
  # 0.83.0 stopped at b 0.39, 0.48, 0.37 with every denominator positive,
  # code 0 and no warning, 592, 592 and 646 below the fit from b -1.9
  for (seed in 1:3) {
    d <- band_data(seed)
    ref <- frm(band_body, data = d, start = list(beta = c(1, -1.9)))
    tol <- ref$control$grad_tol
    got <- fit_conds(frm(band_body, data = d))
    fit <- got$value
    expect_true(has_reason(got$conds, "nl_pole_start"))
    expect_lt(abs(as.numeric(logLik(fit)) - as.numeric(logLik(ref))), tol)
    b <- fit$estimates$beta[[2L]]
    expect_true(b > -min(d$x[d$x > 2]) && b < -max(d$x[d$x < 2]))
  }
  # every rounding of the response a few ulps apart
  d <- band_data(1)
  ref <- frm(band_body, data = d, start = list(beta = c(1, -1.9)))
  for (k in 1:4) {
    dk <- d
    dk$y <- dk$y * (1 + 2e-15 * k)
    gk <- fit_conds(frm(band_body, data = dk))
    expect_true(has_reason(gk$conds, "nl_pole_start"))
    expect_lt(as.numeric(logLik(ref)) - as.numeric(logLik(gk$value)),
              ref$control$grad_tol)
  }
})

test_that("a given start clear of the poles warns of the hole", {
  d <- band_data(1)
  # the given start's short stop is the subject; the start check, from
  # the default start, would move the fit across the poles
  got <- fit_conds(frm(band_body, data = d,
                       start = list(beta = c(-0.5, 0.4)),
                       control = frmtmb_control(starts = 0)),
                   allowed = "a gap that the rows' poles leave")
  fit <- got$value
  expect_true(has_reason(got$conds, "nl_pole"))
  # the caller's start is kept: the fit is still clear of the poles
  expect_gt(fit$estimates$beta[[2L]], -min(d$x))
})

test_that("a hole whose start is worse, or no hole, keeps the fit", {
  # no warning is allowed: any would reach testthat. The escape catches an
  # error of its refit, so a call is recorded, not only refused
  called <- new.env()
  refit <- function(...) {
    called$refit <- TRUE
    stop("the escape refit a losing start")
  }
  for (seed in 1:2) {
    # the truth beyond the data: the hole start runs and loses
    d <- band_data(seed, inv = 0.5)
    got <- fit_conds(frm(band_body, data = d))
    fit <- got$value
    expect_false(has_reason(got$conds, "nl_pole_start"))
    expect_gt(fit$estimates$beta[[2L]], -min(d$x))
    wl <- band_walls(fit)
    expect_length(wl, 1L)
    expect_identical(nrow(wl[[1L]]$holes), 1L)
    expect_null(nl_pole_escape(refit, fit$frame, fit))
    expect_null(called$refit)
    # every row kept: no hole, so no start
    set.seed(seed)
    d2 <- data.frame(x = runif(400, 0, 4))
    d2$y <- 1 / (d2$x + 0.5) + rnorm(400, 0, 0.2)
    got2 <- fit_conds(frm(band_body, data = d2))
    expect_false(has_reason(got2$conds, "nl_pole_start"))
    wl2 <- band_walls(got2$value)
    expect_length(wl2, 1L)
    expect_null(wl2[[1L]]$holes)
  }
  # nl_starts = FALSE leaves the band data's fit where it stopped, and so
  # does starts = 0: the start check would move it across the poles
  d <- band_data(1)
  off <- fit_conds(frm(band_body, data = d,
                       control = frmtmb_control(nl_starts = FALSE,
                                                starts = 0)))
  expect_false(has_reason(off$conds, "nl_pole_start"))
  expect_gt(off$value$estimates$beta[[2L]], -min(d$x))
  # and from that fit, with the switch on, the hole start wins, so the
  # recorder above can see a refit
  f0 <- off$value
  f0$control$nl_starts <- TRUE
  expect_null(nl_pole_escape(refit, f0$frame, f0))
  expect_true(isTRUE(called$refit))
})

test_that("a hole is a gap much wider than the gaps around it", {
  # two even runs of 50 walls: the gap between them is the one hole
  w <- c(seq(0, 1, length.out = 50), seq(2, 3, length.out = 50))
  h <- nl_pole_holes(w)
  expect_identical(nrow(h), 1L)
  expect_equal(unname(h[1L, ]), c(1, 2))
  # an even run has none, and neither has a wide gap with fewer than
  # nl_hole_side walls on one side of it
  expect_null(nl_pole_holes(seq(0, 3, length.out = 100)))
  expect_null(nl_pole_holes(c(seq(0, 0.08, length.out = 5),
                              seq(1, 3, length.out = 100))))
  expect_null(nl_pole_holes(c(seq(0, 1, length.out = 10),
                              seq(2, 3, length.out = 10))))
  # three holes: the nl_hole_max widest, widest first
  w3 <- c(seq(0, 1, length.out = 50), seq(2, 3, length.out = 50),
          seq(6, 7, length.out = 50), seq(9, 10, length.out = 50))
  h3 <- nl_pole_holes(w3)
  expect_identical(nrow(h3), nl_hole_max)
  expect_equal(unname(h3[, "lo"]), c(3, 7))
})

test_that("a hole run that rises without end is not kept", {
  skip_on_cran()
  # y = 1 for x > 2 on the band data: a pole in the hole separates every
  # row, and the likelihood rises without end as a grows. The first hole
  # build kept the run on seeds 2 to 10: a 1052 to 1237, logLik about
  # -1e-268, standard errors about 1e133, code 0, no warning, with the
  # message; 0.83.0 warned on all 10
  stop_warn <- c("Optimizer did not report convergence",
                 "Large maximum absolute gradient",
                 "Standard errors are not available")
  for (seed in 2:4) {
    d <- band_data(seed)
    d$y <- as.integer(d$x > 2)
    got <- fit_conds(frm(band_body, family = bernoulli(), data = d),
                     allowed = stop_warn)
    expect_false(has_reason(got$conds, "nl_pole_start"))
    expect_true(any(vapply(got$conds, inherits, NA, "warning")))
    # the refused fit is higher, so frm() says why it is not returned
    expect_true(has_reason(got$conds, "nl_pole_refused"))
  }
})

test_that("a hole run starts the rest of the model at the default start", {
  skip_on_cran()
  # student band data: the clear fit has log nu at its limit, 19.7, and
  # hole runs that kept it there ended 16.2, 20.3 and 44.0 below the
  # maximum, with the boundary message of the clear fit
  for (seed in 1:3) {
    set.seed(seed)
    x <- band_data(seed)$x
    d <- data.frame(x = x, y = 1 / (x - 2) + 0.2 * rt(length(x), 3))
    ref <- frm(band_body, data = d, family = student(),
               start = list(beta = c(1, -2)),
               control = frmtmb_control(nl_starts = FALSE, starts = 0))
    # the start check repairs the short stop this measures the gap to
    off <- suppressMessages(frm(band_body, data = d, family = student(),
                                control = frmtmb_control(nl_starts = FALSE,
                                                         starts = 0)))
    got <- fit_conds(frm(band_body, data = d, family = student()))
    expect_true(has_reason(got$conds, "nl_pole_start"))
    expect_false(has_reason(got$conds,
      c("boundary", "limit", "gp_basis", "gp_white")))
    # within a millionth of the gap the hole start closes (481 to 521)
    gap <- as.numeric(logLik(ref)) - as.numeric(logLik(off))
    expect_lt(abs(as.numeric(logLik(got$value)) - as.numeric(logLik(ref))),
              1e-6 * gap)
  }
})

test_that("a kept hole fit says its own boundary message", {
  skip_on_cran()
  # student() on the gaussian band data, seed 2: the maximum has nu at its
  # limit; the fit from (1, -2) says so, and the kept hole fit said
  # nothing, its refit's messages suppressed
  d <- band_data(2)
  ref <- fit_conds(frm(band_body, data = d, family = student(),
                       start = list(beta = c(1, -2)),
                       control = frmtmb_control(nl_starts = FALSE, starts = 0)))
  got <- fit_conds(frm(band_body, data = d, family = student()))
  expect_true(has_reason(got$conds, "nl_pole_start"))
  expect_true(has_reason(ref$conds,
    c("boundary", "limit", "gp_basis", "gp_white")))
  expect_true(has_reason(got$conds,
    c("boundary", "limit", "gp_basis", "gp_white")))
})

test_that("a hole fit is kept where the data place its pole loosely", {
  skip_on_cran()
  # n 60 with the narrowest hole about 2 the rule flags, y = 0.2 / (x - 2)
  # + N(0, 2), seed 13: the hole's refit is a maximum 1.46 above the first
  # fit with a standard error of b 0.29, above half the hole's width,
  # 0.27, and far below the span of the poles, 3.9; an earlier rule
  # refused it in silence
  for (h in seq(0.2, 1.6, by = 0.02)) {
    set.seed(13)
    x <- runif(2000, 0, 4)
    x <- x[abs(x - 2) > h][seq_len(60)]
    hs <- nl_pole_holes(sort(unique(-x)))
    if (!is.null(hs) && any(hs[, "lo"] < -2 & hs[, "hi"] > -2)) break
  }
  set.seed(513)
  d <- data.frame(x = x, y = 0.2 / (x - 2) + rnorm(60, 0, 2))
  # starts = 0 on both: the subject is the hole start's choice. The start
  # check finds a point 0.29 above the hole fit, outside the hole, from
  # both fits: the hole fit is not the highest maximum of these data
  off <- suppressMessages(frm(band_body, data = d,
                              control = frmtmb_control(nl_starts = FALSE,
                                                       starts = 0)))
  # the data come from the pole model, and the pole sits in the hole with
  # a standard error of b of 0.29: no row carries the gain, so no warning
  # (none is allowed, so any would reach testthat). A rule that read the
  # top row's share of the gain warned here, naming a row 11.3 median gaps
  # from the pole
  got <- fit_conds(frm(band_body, data = d,
                       control = frmtmb_control(starts = 0)))
  expect_true(has_reason(got$conds, "nl_pole_start"))
  expect_false(has_reason(got$conds, "nl_pole_carried"))
  b <- got$value$estimates$beta[[2L]]
  expect_true(b > -min(d$x[d$x > 2]) && b < -max(d$x[d$x < 2]))
  expect_gt(as.numeric(logLik(got$value)), as.numeric(logLik(off)))
})

# y = 1 / (x - 2) + noise on 400 rows of U(0, 4), no hole: the pole of a /
# (x + b) lies between two adjacent rows
dense_data <- function(seed) {
  set.seed(seed)
  x <- runif(400, 0, 4)
  data.frame(x = x, y = 1 / (x - 2) + rnorm(400, 0, 0.2))
}
# the default fit of `d` against the fit from `from` and the fit with no
# restart: is it within a millionth of the gap the restart closes?
reaches <- function(d, from, got) {
  ref <- frm(band_body, data = d, start = list(beta = from),
             control = frmtmb_control(nl_starts = FALSE, starts = 0))
  # the fit with no restart can end on a ridge to a limit of the body,
  # which its warnings say
  off <- suppressMessages(allow_warnings(
    frm(band_body, data = d,
        control = frmtmb_control(nl_starts = FALSE, starts = 0)),
    allowed = c("Standard errors are not available",
                "The data do not determine the coefficients")))
  gap <- as.numeric(logLik(ref)) - as.numeric(logLik(off))
  gap > 0 &&
    abs(as.numeric(logLik(got)) - as.numeric(logLik(ref))) < 1e-6 * gap
}

test_that("a pole between adjacent rows of dense data is reached", {
  skip_on_cran()
  # 0.84.0 stopped at b 0.06, 5.20 and 0.88, code 0 and no condition,
  # 2005, 2100 and 1575 below the maximum at b -2.0000
  for (seed in 1:3) {
    d <- dense_data(seed)
    got <- fit_conds(frm(band_body, data = d))
    expect_true(has_reason(got$conds, "nl_pole_start"))
    expect_true(reaches(d, c(1, -2), got$value))
    # between the walls of the two rows beside x = 2
    b <- got$value$estimates$beta[[2L]]
    expect_true(b > -min(d$x[d$x > 2]) && b < -max(d$x[d$x < 2]))
    # a stop at "false convergence (8)" is measured to be the maximum (it
    # gave only its code)
    if (!identical(as.integer(got$value$opt$convergence), 0L)) {
      expect_true(got$value$cert$evidence$at_max)
    }
  }
  # every rounding of the response a few ulps apart
  d <- dense_data(1)
  for (k in 1:4) {
    dk <- d
    dk$y <- dk$y * (1 + 2e-15 * k)
    gk <- fit_conds(frm(band_body, data = dk))
    expect_true(has_reason(gk$conds, "nl_pole_start"))
    expect_true(reaches(dk, c(1, -2), gk$value))
  }
})

test_that("a maximum with its pole near a row's wall is kept", {
  skip_on_cran()
  # a pole 0.003 below the first row above the hole, nearer that row's
  # wall than the walls' median gap: 0.84.0 refused the hole run that
  # reached it by that distance, and ended 1510 to 1611 below with a
  # warning
  for (seed in 1:3) {
    d <- band_data(seed)
    p <- min(d$x[d$x > 2]) - 0.003
    set.seed(seed + 700)
    d$y <- 1 / (d$x - p) + rnorm(nrow(d), 0, 0.2)
    got <- fit_conds(frm(band_body, data = d))
    expect_true(has_reason(got$conds, "nl_pole_start"))
    expect_true(reaches(d, c(1, -p), got$value))
  }
})

# did frm() keep a run from a gap that the rows' poles leave (its pole
# message names the gap)?
gap_start_kept <- function(conds) {
  any(vapply(conds, function(cnd) {
    cert_has_reason(cnd, "nl_pole_start") &&
      grepl("a gap that the rows' poles leave", conditionMessage(cnd),
            fixed = TRUE)
  }, NA))
}

test_that("a gap run that ends against a row's pole is not kept", {
  skip_on_cran()
  # bernoulli band data with the pole on a row, x1: the likelihood rises
  # toward b = -x1 and has no maximum in the hole. A hole run ended 5.5e-14
  # from that wall, the row's probability 1 at every point between, and a
  # rule that read only a fall toward the wall kept it with code 1 and two
  # convergence warnings
  d <- band_data(3)
  x1 <- min(d$x[d$x > 2])
  set.seed(503)
  p <- plogis(2 / (d$x - x1))
  p[d$x == x1] <- 1
  d$y <- rbinom(nrow(d), 1, p)
  got <- fit_conds(frm(band_body, family = bernoulli(), data = d),
                   allowed = "The likelihood has no maximum where")
  # no gap run is kept; the start past the other end of the poles finds
  # a maximum beyond the rows, -222.86 against -240.01 at b -0.005
  expect_false(gap_start_kept(got$conds))
  # the supremum on the wall is above the fit returned, so the maximum
  # likelihood estimate does not exist
  expect_true(has_reason(got$conds, "nl_pole_wall"))
  b <- got$value$estimates$beta[[2L]]
  expect_true(b > -min(d$x) || b < -max(d$x))
})

# the 5199 design with a bounded density: logit p = 1 / (x - p0), p0
# 0.003 below the first row above a hole
binnear_data <- function(seed, trials) {
  set.seed(seed)
  x <- runif(300, 0, 4)
  x <- x[abs(x - 2) > 0.3]
  p0 <- min(x[x > 2]) - 0.003
  set.seed(seed + 900)
  n <- rep(trials, length(x))
  data.frame(x = x, n = n, y = rbinom(length(x), n, plogis(1 / (x - p0))))
}

test_that("a supremum on a row's pole above the fit returned warns", {
  skip_on_cran()
  # binomial seed 5: the profile rises to -519.4 at the wall of a row of
  # 20 successes in 20, and the fit returned, -1319.4, came with a message
  # only; bernoulli seed 5: another gap's fit is kept, -171.8, and the
  # supremum, -139.2, was not said
  wall_txt <- "The likelihood has no maximum where"
  d <- binnear_data(5, 20)
  got <- fit_conds(frm(bf(y | trials(n) ~ a / (x + b), a + b ~ 1,
                          nl = TRUE), family = binomial(), data = d),
                   allowed = wall_txt)
  expect_true(has_reason(got$conds, "nl_pole_wall"))
  # the start past the other end finds a maximum beyond the rows,
  # -1217.94; no gap run is kept
  expect_false(gap_start_kept(got$conds))
  d <- binnear_data(5, 1)
  got <- fit_conds(frm(band_body, family = bernoulli(), data = d),
                   allowed = wall_txt)
  expect_true(has_reason(got$conds, "nl_pole_wall"))
  expect_true(has_reason(got$conds, "nl_pole_start"))
  # where the gap has its maximum near the row, no warning: seed 1 (no
  # warning is allowed, so any would reach testthat)
  d <- binnear_data(1, 20)
  got <- fit_conds(frm(bf(y | trials(n) ~ a / (x + b), a + b ~ 1,
                          nl = TRUE), family = binomial(), data = d))
  expect_true(has_reason(got$conds, "nl_pole_start"))
  expect_false(has_reason(got$conds, "nl_pole_wall"))
})

test_that("a body spelled a / (x + b)^2 has its poles read", {
  skip_on_cran()
  # the same model as a * (x + b)^-2: 0.84.0 did not read the base of the
  # square and stopped 745, 710 and 862 below the hole's maximum
  expect_true(any(vapply(nl_denoms(quote(a / (x + b)^2)), identical, NA,
                         quote((x + b)))))
  body2 <- bf(y ~ a / (x + b)^2, a + b ~ 1, nl = TRUE)
  d <- band_data(1)
  d$y <- 1 / (d$x - 2)^2 + rnorm(nrow(d), 0, 0.2)
  ref <- frm(body2, data = d, start = list(beta = c(1, -1.9)),
             control = frmtmb_control(nl_starts = FALSE, starts = 0))
  off <- suppressMessages(allow_warnings(
    frm(body2, data = d,
        control = frmtmb_control(nl_starts = FALSE, starts = 0)),
    allowed = c("Standard errors are not available",
                "Optimizer did not report convergence",
                "Large maximum absolute gradient",
                "The data do not determine the coefficients")))
  got <- fit_conds(frm(body2, data = d))
  expect_true(has_reason(got$conds, "nl_pole_start"))
  # within a millionth of the gap the restart closes
  gap <- as.numeric(logLik(ref)) - as.numeric(logLik(off))
  expect_gt(gap, 0)
  expect_lt(abs(as.numeric(logLik(got$value)) - as.numeric(logLik(ref))),
            1e-6 * gap)
})

test_that("a prior that gives the objective a maximum is not separation", {
  skip_on_cran()
  # separated bernoulli data with proper priors on a and b: the penalized
  # objective at 1000 times a is 1.3e5 to 2.9e6 worse than at the fit, and
  # a certificate that read the likelihood alone warned separation on 12
  # of 12 seeds, among them seed 2, a converged fit with finite standard
  # errors
  pr <- c(prior(normal(0, 2), nlpar = "a"),
          prior(normal(-2, 1), nlpar = "b"))
  conv <- c("Optimizer did not report convergence",
            "Large maximum absolute gradient")
  for (s in 1:12) {
    set.seed(800 + s)
    x <- runif(100, 0, 4)
    d <- data.frame(x = x, y = as.integer(x > 2))
    got <- fit_conds(frm(band_body, data = d, family = bernoulli(),
                         prior = pr, start = list(beta = c(1, -2))),
                     allowed = if (s != 2L) conv else character())
    expect_false(has_reason(got$conds, "separation"))
    if (s == 2L) {
      expect_identical(as.integer(got$value$opt$convergence), 0L)
      se <- suppressWarnings(fixef(got$value))[, "Est.Error"]
      expect_true(all(is.finite(se)))
    } else {
      # the optimizer's own verdict stays
      expect_true(has_reason(got$conds, "code"))
    }
  }
  # cauchy(0, 1) on a, seed 4: the objective along a falls from 18.90 at
  # the fit to 9.31 at 2 times and 7.96 at 10, then rises to 17.16 at 1000
  # times, so the penalized fit has a maximum the two points 2 and 1000
  # did not see; that certificate warned separation. The optimizer's stop
  # is the subject, and the start check moves the fit off it: starts = 0
  set.seed(804)
  x <- runif(100, 0, 4)
  d <- data.frame(x = x, y = as.integer(x > 2))
  prc <- c(prior(cauchy(0, 1), nlpar = "a"),
           prior(normal(-2, 1), nlpar = "b"))
  got <- fit_conds(frm(band_body, data = d, family = bernoulli(),
                       prior = prc, start = list(beta = c(1, -2)),
                       control = frmtmb_control(starts = 0)),
                   allowed = conv)
  expect_false(has_reason(got$conds, "separation"))
  expect_true(has_reason(got$conds, "code"))
})

test_that("a maximum rises toward each wall, and a point beside it does not", {
  skip_on_cran()
  d <- dense_data(1)
  ref <- frm(band_body, data = d, start = list(beta = c(1, -2)),
             control = frmtmb_control(nl_starts = FALSE, starts = 0))
  wl <- band_walls(ref)[[1L]]
  walls <- c(wl$below, wl$above)
  expect_true(all(is.finite(walls)))
  p <- ref$opt$par
  st <- mget(c("last.par", "last.par.best"), envir = ref$obj$env)
  expect_false(nl_wall_rises(ref$obj, p, 2L, walls))
  # halfway from the lower wall to the maximum: the way to the upper wall
  # passes the maximum, which is lower in the objective
  q <- p
  q[2L] <- (wl$below + p[[2L]]) / 2
  expect_true(nl_wall_rises(ref$obj, q, 2L, walls))
  # the objective's state is left as it was
  expect_identical(mget(c("last.par", "last.par.best"), envir = ref$obj$env),
                   st)
})

test_that("a jump is a change of the response far beyond those around it", {
  set.seed(1)
  w <- seq(0, 4, length.out = 200)
  y <- sin(w) + rnorm(200, 0, 0.1)
  expect_null(nl_pole_jumps(w, y))
  y2 <- y + 50 * (w > 2)
  j <- nl_pole_jumps(w, y2)
  expect_identical(nrow(j), 1L)
  expect_true(j[1L, "lo"] < 2 && j[1L, "hi"] > 2)
  # the rows in any order; rows on one wall read as their mean
  o <- sample(200)
  expect_identical(nl_pole_jumps(w[o], y2[o]), j)
  wr <- rep(w, each = 2)
  expect_equal(nl_pole_jumps(wr, rep(y2, each = 2) + c(-1, 1)), j)
  # most responses equal (a local median of 0), or one not finite: none
  expect_null(nl_pole_jumps(w, c(rep(0, 150), rep(1, 50))))
  expect_null(nl_pole_jumps(w, replace(y2, 7L, NA)))
  # no pole in the data: the band body's response reads no jump
  set.seed(2)
  d <- data.frame(x = runif(400, 0, 4))
  d$y <- 1 / (d$x + 0.5) + rnorm(400, 0, 0.2)
  expect_null(nl_pole_jumps(-d$x, d$y))
})

test_that("the walls of a dilution series are read on every draw", {
  # 30 two-fold levels to x 5.4e5: the affine test compared a rounding
  # error of about |x| eps with 1e-8 of the step, and read the walls on
  # seed 1 only
  for (seed in 1:3) {
    set.seed(seed)
    x <- rep(0.001 * 2^(0:29), each = 4)
    d <- data.frame(x = x, y = 5 / (x + 0.5) + rnorm(120, 0, 0.2))
    fit <- suppressMessages(frm(band_body, data = d,
                                control = frmtmb_control(nl_starts = FALSE,
                                                         starts = 0)))
    wl <- band_walls(fit)
    expect_length(wl, 1L)
    # a wall is read through the slope of the denominator, a difference of
    # two values near 5.4e5 that are 2e-3 apart: its rounding is about 5e-8
    # of the wall
    expect_equal(c(wl[[1L]]$lo, wl[[1L]]$hi), -rev(range(x)),
                 tolerance = 1e-6)
  }
})

test_that("a nonlinear body that separates the outcomes says so", {
  skip_on_cran()
  # y = 1 for x > 2 on the band data, a / (x + b) from a = 1221, b = -2.01:
  # 0.84.0 stopped at code 0 with log-likelihood -5e-268 and kept standard
  # errors of 9e133 and 1e131 with no warning
  for (seed in 2:4) {
    d <- band_data(seed)
    d$y <- as.integer(d$x > 2)
    got <- fit_conds(frm(band_body, family = bernoulli(), data = d,
                         start = list(beta = c(1221, -2.01))),
                     allowed = "The data separate the outcomes")
    expect_true(has_reason(got$conds, "separation"))
    se <- suppressWarnings(fixef(got$value))[, "Est.Error"]
    expect_false(any(is.finite(se)))
  }
  # outcomes the body does not separate: every row moves when a grows,
  # and some move away from their outcome, so no certificate
  d <- band_data(1)
  set.seed(11)
  d$y <- rbinom(nrow(d), 1, plogis(2 / (d$x - 2)))
  fit <- suppressMessages(frm(band_body, family = bernoulli(), data = d))
  expect_null(separation_check(fit))
})

test_that("a pole maximum that one row carries is kept, with a warning", {
  skip_on_cran()
  # smooth data under c + a / (x + b), the pole outside the data, one row
  # moved by 8 (40 noise sd): the jump start reaches the maximum that puts
  # the pole beside that row, 176 above the smooth fit, and 0.84.0 said
  # nothing of either. The user chose
  # on 2026-11-24 to keep that maximum and to warn
  cab <- bf(y ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE)
  outl <- function(seed, bump) {
    set.seed(seed)
    x <- runif(400, 0, 4)
    y <- 2 + 0.5 / (x + 0.5) + rnorm(400, 0, 0.2)
    k <- order(x)[200]
    y[k] <- y[k] + bump
    list(d = data.frame(x = x, y = y), k = k)
  }
  o <- outl(101, 8)
  got <- fit_conds(frm(cab, data = o$d),
                   allowed = "is carried by one row")
  expect_true(has_reason(got$conds, "nl_pole_start"))
  expect_true(has_reason(got$conds, "nl_pole_carried"))
  w <- Filter(function(cnd) cert_has_reason(cnd, "nl_pole_carried"),
              got$conds)[[1L]]
  expect_match(conditionMessage(w), paste0("(", o$k, ")"), fixed = TRUE)
  # the moved row's wall borders the pole's gap, so the text says that
  # the pole fits it (user decision of 2026-11-30)
  expect_match(conditionMessage(w),
               paste0("The pole sits beside row ", o$k, ", where it fits ",
                      "that row"), fixed = TRUE)
  # the pole sits beside the moved row
  b <- got$value$estimates$beta[[3L]]
  expect_lt(abs(b + o$d$x[o$k]), 1e-3)
  # a row moved by 4 (20 sd) makes no jump: no start, no warning (none is
  # allowed, so any would reach testthat)
  got3 <- fit_conds(frm(cab, data = outl(103, 4)$d))
  expect_false(has_reason(got3$conds, "nl_pole_start"))
  # a pole that many rows support does not warn: the dense data, where the
  # two rows nearest the pole carry at most 0.11 of the gain
  d <- dense_data(2)
  got4 <- fit_conds(frm(band_body, data = d))
  expect_true(has_reason(got4$conds, "nl_pole_start"))
  expect_false(has_reason(got4$conds, "nl_pole_carried"))
})

test_that("t2 noise: a pole on one row warns, from the rows' contributions", {
  skip_on_cran()
  # t2 noise on 1000 rows under c + a / (x + b): 6 of 20 fits move to a
  # pole on one row; seed 1 of those
  cab <- bf(y ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE)
  set.seed(2001)
  x <- runif(1000, 0, 4)
  d <- data.frame(x = x, y = 2 + 0.5 / (x + 0.5) + 0.2 * rt(1000, 2))
  # beside the short verdict the flat test may say that (a, b) are not
  # determined at this stop: with a near 0, one row alone holds b
  got <- fit_conds(frm(cab, data = d),
                   allowed = c("is carried by one row",
                               "the data do not determine a combination"))
  expect_true(has_reason(got$conds, "nl_pole_carried"))
  # the rows' contributions the rule reads sum to the fit's
  # log-likelihood, and the refit without a row can only gain on it
  ll <- nl_row_loglik(got$value, "y")
  expect_length(ll, 1000L)
  expect_equal(sum(ll), as.numeric(logLik(got$value)), tolerance = 1e-8)
  keep <- seq_len(1000L)[-which.max(ll)]
  expect_gte(nl_rows_refit(got$value, "y", keep), sum(ll[keep]))
})

test_that("two outlying rows side by side warn, and name both rows", {
  skip_on_cran()
  # two adjacent rows both moved by 8 (40 noise sd, a double entry)
  # under c + a / (x + b): 0 of 5 kept fits warned under an earlier
  # rule. On seed 7001 the pole sits
  # between the two rows; on seed 7005 it fits one of them, and without
  # it the refit moves the pole to the other, the row the second-largest
  # gain at the kept fit does not name
  cab <- bf(y ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE)
  for (seed in c(7001, 7005)) {
    set.seed(seed)
    x <- runif(400, 0, 4)
    y <- 2 + 0.5 / (x + 0.5) + rnorm(400, 0, 0.2)
    k <- order(x)[200:201]
    y[k] <- y[k] + 8
    got <- fit_conds(frm(cab, data = data.frame(x = x, y = y)),
                     allowed = "is carried by two rows")
    expect_true(has_reason(got$conds, "nl_pole_carried"))
    w <- Filter(function(cnd) cert_has_reason(cnd, "nl_pole_carried"),
                got$conds)
    msg <- conditionMessage(w[[1L]])
    hit <- regmatches(msg, regexpr("[(][0-9]+ and [0-9]+[)]", msg))
    rows <- as.integer(strsplit(gsub("[()]", "", hit), " and ")[[1L]])
    expect_setequal(rows, k)
    beside <- regmatches(msg, regexpr("beside rows? [0-9]+( and [0-9]+)?",
                                      msg))
    named <- as.integer(unlist(strsplit(sub("beside rows? ", "", beside),
                                        " and ")))
    if (seed == 7001) {
      # the pole fits both rows, so the text names both beside it,
      # though the inner row's wall lies between the outer row's and the
      # pole
      expect_setequal(named, k)
    } else {
      # the pole fits row 24 alone; at the kept fit row 385 is the
      # worst-fitted of the 400, so the text does not say the pole fits
      # it
      expect_identical(named, 24L)
    }
  }
})

test_that("a pole row the gap does not border still warns (t2 seed 11)", {
  skip_on_cran()
  # the row of the largest gain sits two rows' walls from the pole, so
  # an earlier rule, which asked its wall to bound the pole's gap,
  # did not test it; without it the fit with the pole trails by 59.6
  cab <- bf(y ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE)
  set.seed(2011)
  x <- runif(1000, 0, 4)
  d <- data.frame(x = x, y = 2 + 0.5 / (x + 0.5) + 0.2 * rt(1000, 2))
  got <- fit_conds(frm(cab, data = d), allowed = "is carried by one row")
  expect_true(has_reason(got$conds, "nl_pole_start"))
  expect_true(has_reason(got$conds, "nl_pole_carried"))
  # the text says what was measured, and not that the pole fits the row:
  # that row's wall does not border the pole's gap (user decision of
  # 2026-11-30)
  w <- Filter(function(cnd) cert_has_reason(cnd, "nl_pole_carried"),
              got$conds)[[1L]]
  msg <- conditionMessage(w)
  expect_match(msg, "flips the choice between the two starts", fixed = TRUE)
  expect_match(msg, "The standard errors do not reflect that choice",
               fixed = TRUE)
  expect_no_match(msg, "where it fits", fixed = TRUE)
})

test_that("refits that meet do not call a true pole carried", {
  skip_on_cran()
  # 15 rows of 1 / (x - 2) + N(0, 1): the fit beaten is a pole fit in the
  # next gap, and without the two rows beside the pole both refits end
  # at one point, a lead of -6e-14; no warning is allowed, so any would reach
  # testthat
  ab <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
  set.seed(15002)
  x <- runif(15, 0, 4)
  d <- data.frame(x = x, y = 1 / (x - 2) + rnorm(15, 0, 1))
  got <- fit_conds(frm(ab, data = d))
  expect_true(has_reason(got$conds, "nl_pole_start"))
  expect_false(has_reason(got$conds, "nl_pole_carried"))
  expect_lt(abs(got$value$estimates$beta[[2L]] + 2), 0.01)
})

# A denominator affine in a monotone function g of a coefficient has its
# walls at g^-1 of each row's value: `exp(b) - x` at b = log(x_i). The
# default fit of each body below stopped among or beside the walls, far
# below the maximum and mostly in silence (seen to fail on 0.87.1).
mono_data <- function(seed, body, hole = 0.3) {
  set.seed(seed)
  if (body == "exp") {
    x <- runif(400, 0.05, 4)
    x <- x[abs(x - 2) > hole]
    return(data.frame(x = x, y = 1 / (2 - x) + rnorm(length(x), 0, 0.2)))
  }
  if (body == "log") {
    x <- runif(400, -1, 2)
    x <- x[abs(x - log(2)) > hole]
    return(data.frame(x = x,
                      y = 1 / (log(2) - x) + rnorm(length(x), 0, 0.2)))
  }
  x <- runif(400, -4, 4)
  x <- x[abs(x + 2) > hole]
  data.frame(x = x, y = 1 / (8 + x^3) + rnorm(length(x), 0, 0.2))
}
mono_body <- list(
  exp = bf(y ~ a / (exp(b) - x), a + b ~ 1, nl = TRUE),
  log = bf(y ~ a / (log(b) - x), a + b ~ 1, nl = TRUE),
  cube = bf(y ~ a / (b^3 + x^3), a + b ~ 1, nl = TRUE))
# the coefficient at the pole of each design
mono_truth <- list(exp = log(2), log = 2, cube = 2)
# the default fit of `d` against the fit from the pole, nl_starts off: is
# it within a millionth of the gap between that fit and the one with no
# restart?
mono_reaches <- function(d, body, got) {
  ctl <- frmtmb_control(nl_starts = FALSE, starts = 0)
  ref <- frm(mono_body[[body]], data = d, control = ctl,
             start = list(beta = c(1, mono_truth[[body]])))
  off <- suppressMessages(allow_warnings(
    frm(mono_body[[body]], data = d, control = ctl),
    allowed = c("Standard errors are not available",
                "The data do not determine the coefficients",
                "did not report convergence", "gradient",
                "NaNs produced")))
  gap <- as.numeric(logLik(ref)) - as.numeric(logLik(off))
  gap > 0 &&
    abs(as.numeric(logLik(got)) - as.numeric(logLik(ref))) < 1e-6 * gap
}

test_that("a denominator affine in exp(b), log(b) or b^3 is read", {
  skip_on_cran()
  # 0.87.1 stopped 609.4 (exp, seed 1, code 0, no condition), 651.2 (log,
  # seed 2) and 52.9 (cube, seed 2, b at 0 with a gradient warning) below
  # the maximum at the pole; with every row, log at seed 4 stopped at b
  # 7.5e-12, the edge of the domain of log(b), 2192 below it, warned
  for (x in list(c("exp", 1, 0.3), c("log", 2, 0.3), c("cube", 2, 0.3),
                 c("log", 4, 0))) {
    d <- mono_data(as.integer(x[2]), x[1], as.numeric(x[3]))
    got <- fit_conds(frm(mono_body[[x[1]]], data = d))
    expect_true(has_reason(got$conds, "nl_pole_start"))
    expect_true(mono_reaches(d, x[1], got$value))
  }
  # each wall of exp(b) - x is log(x), to the rounding of the denominator
  # there
  d <- mono_data(1, "exp")
  f <- frm(mono_body$exp, data = d,
           control = frmtmb_control(nl_starts = FALSE, starts = 0))
  lp <- Filter(function(q) !is.null(q$nl_body), f$frame$linpreds)[[1L]]
  wl <- nl_pole_walls(f$frame, lp, f$estimates, "beta", 2L,
                      nl_denoms(lp$nl_body))
  expect_length(wl, 1L)
  w <- wl[[1L]]$wall_row
  expect_true(all(abs(exp(w) - d$x) <= 16 * .Machine$double.eps * d$x))
  # every rounding of the response a few ulps apart
  for (k in 1:4) {
    dk <- d
    dk$y <- dk$y * (1 + 2e-15 * k)
    gk <- fit_conds(frm(mono_body$exp, data = dk))
    expect_true(has_reason(gk$conds, "nl_pole_start"))
    expect_true(mono_reaches(dk, "exp", gk$value))
  }
})

# a fit of body `f` to noise, only for its frame: the walls are read at a
# template the test sets
wall_fit <- function(f, d) {
  suppressMessages(allow_warnings(
    frm(bf(f, a + b ~ 1, nl = TRUE), data = d,
        control = frmtmb_control(nl_starts = FALSE, starts = 0)),
    allowed = c("Standard errors are not available",
                "The data do not determine the coefficients",
                "did not report convergence", "gradient")))
}

test_that("a denominator with two walls a row, or not one g, is not read", {
  # b^2 - x passes the test of one g (b^2 on every row) and has walls at
  # both -sqrt(x) and sqrt(x); 1 + exp(b * x) reads a different function
  # of b on each row; exp(b) - x is the case where the walls are read
  set.seed(1)
  d <- data.frame(x = runif(200, 0.5, 4))
  d$y <- rnorm(200)
  walls_of <- function(f, b0) {
    fit <- wall_fit(f, d)
    lp <- Filter(function(q) !is.null(q$nl_body), fit$frame$linpreds)[[1L]]
    tpl <- fit$estimates
    tpl$beta[2L] <- b0
    nl_pole_walls(fit$frame, lp, tpl, "beta", 2L, nl_denoms(lp$nl_body))
  }
  expect_null(walls_of(y ~ a / (b^2 - x), 0.3))
  expect_null(walls_of(y ~ a / (1 + exp(b * x)), 0.3))
  expect_length(walls_of(y ~ a / (exp(b) - x), 0.3), 1L)
})

test_that("a squared denominator of large values is not read as affine", {
  # with every x above about 2e4, (x + b)^2 passed the affine test at the
  # step, and 0.87.1 read the walls of its linearization at -x / 2 beside
  # those of its base at -x; and the base's walls, read from the central
  # slope, were 1.7 from -x at x near 1e7, where adjacent walls are 0.02
  # apart
  set.seed(1)
  for (x0 in c(2e4, 1e5, 1e7)) {
    d <- data.frame(x = x0 + runif(200, 0, 4), y = rnorm(200))
    fit <- wall_fit(y ~ a / (x + b)^2, d)
    lp <- Filter(function(q) !is.null(q$nl_body), fit$frame$linpreds)[[1L]]
    tpl <- fit$estimates
    tpl$beta[2L] <- 0
    wl <- nl_pole_walls(fit$frame, lp, tpl, "beta", 2L,
                        nl_denoms(lp$nl_body))
    expect_length(wl, 1L)
    expect_true(all(abs(wl[[1L]]$wall_row + d$x) <=
                      16 * .Machine$double.eps * d$x))
  }
})

test_that("a fit on a ridge beyond a band is restarted past its other end", {
  # binomial Vm * xp / (K + xp) with the pole at K -6, beyond the rows'
  # walls (K = -xp, xp in 0.1 to 5): 0.87.1 ended on the ridge to the
  # linear limit at K 3.8e8 and 1.1e8, warned, 18.0 and 8.3 below the fit
  # from K -7.5
  fm <- bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
  for (seed in c(9001, 9002)) {
    set.seed(seed)
    xp <- runif(200, 0.1, 5)
    d <- data.frame(xp = xp, nt = 10L)
    d$y <- rbinom(200, 10, plogis(-0.5 * xp / (-6 + xp)))
    got <- fit_conds(frm(fm, family = binomial(), data = d))
    expect_true(has_reason(got$conds, "nl_pole_start"))
    msg <- conditionMessage(Filter(function(cnd) {
      cert_has_reason(cnd, "nl_pole_start")
    }, got$conds)[[1L]])
    expect_match(msg, "beyond the other end of the poles", fixed = TRUE)
    ctl <- frmtmb_control(nl_starts = FALSE, starts = 0)
    ref <- frm(fm, family = binomial(), data = d, control = ctl,
               start = list(beta = c(0, -7.5)))
    # off is on the ridge to the linear limit, where only Vm / K is
    # determined: by rounding the limit warning, the SE check or, where the
    # stop is short and the limit check does not name it, the flat test
    # names the pair
    off <- suppressMessages(allow_warnings(
      frm(fm, family = binomial(), data = d, control = ctl),
      allowed = c("Standard errors are not available",
                  "The data do not determine the coefficients",
                  "did not report convergence", "gradient",
                  "the data do not determine a combination")))
    gap <- as.numeric(logLik(ref)) - as.numeric(logLik(off))
    expect_gt(gap, 0)
    expect_lt(abs(as.numeric(logLik(got$value)) - as.numeric(logLik(ref))),
              1e-6 * gap)
    expect_lt(got$value$estimates$beta[[2L]], -max(xp))
  }
  # a maximum near the band is kept: gaussian Vm * x / (K + x) on y = 0.5
  # x + N(0, 0.2), 50 rows of U(0, 1); the run past the far end ends at K
  # -1.897, 0.93 beyond walls that span 0.95, 1.67 above the ridge fit
  fg <- bf(y ~ Vm * x / (K + x), Vm + K ~ 1, nl = TRUE)
  set.seed(5)
  d <- data.frame(x = runif(50, 0, 1))
  d$y <- 0.5 * d$x + rnorm(50, 0, 0.2)
  got <- fit_conds(frm(fg, data = d))
  expect_true(has_reason(got$conds, "nl_pole_start"))
  ctl <- frmtmb_control(nl_starts = FALSE, starts = 0)
  ref <- frm(fg, data = d, control = ctl, start = list(beta = c(-0.6, -1.9)))
  ridge <- suppressMessages(allow_warnings(
    frm(fg, data = d, control = ctl, start = list(beta = c(1, 1))),
    allowed = c("Standard errors are not available",
                "The data do not determine the coefficients",
                "did not report convergence", "gradient")))
  gap <- as.numeric(logLik(ref)) - as.numeric(logLik(ridge))
  expect_gt(gap, 0)
  expect_lt(abs(as.numeric(logLik(got$value)) - as.numeric(logLik(ref))),
            1e-6 * gap)
})

mm_ridge_data <- function() {
  set.seed(9002)
  xp <- runif(200, 0.1, 5)
  d0 <- data.frame(xp = xp, nt = 10L)
  d0$y <- rbinom(200, 10, plogis(-0.5 * xp / (-6 + xp)))
  d0
}

test_that("the start check leaves a ridge to a linear limit for the maximum", {
  skip_on_cran()
  # the ridge fit above (seed 9002, K far out): the first fit stops on a
  # ridge to the body's linear limit on every ulp draw of xp, 8.31 below
  # an interior maximum (Vm -0.94, K -7.38; the data are drawn at Vm
  # -0.5, K -6). The ridge has no maximum, but the body has one inside,
  # so the start check runs there; when the ridge verdict was on its
  # no-maximum list, 13 of 20 draws stayed on the ridge
  fm <- bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
  ctl <- frmtmb_control(nl_starts = FALSE)
  d0 <- mm_ridge_data()
  ll_max <- -353.624261
  for (k in 0:19) {
    d <- d0
    d$xp <- d0$xp * (1 + 2e-15 * k)
    # one start of 16 reaches the maximum, so the moved fit is short with
    # the starts_disagree warning, the only warning
    got <- fit_conds(frm(fm, family = binomial(), data = d, control = ctl),
                     allowed = "The search may be thin there")
    fit <- got$value
    info <- paste(k)
    expect_equal(fit$opt$convergence, 0L, info = info)
    expect_lt(abs(as.numeric(logLik(fit)) - ll_max), 1e-4)
    expect_identical(fit$cert$evidence$starts$refit, "kept", info = info)
    expect_setequal(names(fit$cert$reasons),
                    c("starts_moved", "starts_disagree"))
    expect_identical(fit$cert$level, "short", info = info)
    warns <- Filter(function(cnd) inherits(cnd, "warning"), got$conds)
    expect_length(warns, 1L)
    expect_s3_class(warns[[1L]], "frmtmb_cert_short")
    # an interior maximum: both standard errors are finite
    expect_true(all(is.finite(sqrt(diag(vcov(fit))))), info = info)
  }
})

test_that("a fit held on a ridge to a linear limit says so once", {
  skip_on_cran()
  # the limit warning named no parameter, so the flat test named the pair
  # again in a second warning. The subject is the ridge stop's verdicts,
  # so the first fit that gives the stop runs no start check (it would
  # move to the interior maximum, test above)
  fm <- bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
  ctl <- frmtmb_control(nl_starts = FALSE, starts = 0)
  d0 <- mm_ridge_data()
  # forced: the ridge stop given as the start, an optimizer that stays
  # there with code 0. The limit warning holds the pair from the flat
  # test, and loses their standard errors itself: held, they were
  # finite (2.89e10 and 1.07e11) at level "undetermined"
  f0 <- suppressMessages(allow_warnings(
    frm(fm, family = binomial(), data = d0, control = ctl),
    allowed = c("Standard errors are not available",
                "The data do not determine the coefficients",
                "did not report convergence", "gradient",
                "the data do not determine a combination")))
  stay <- function(par, fn, gr, lower, upper, control) {
    list(par = par, objective = fn(par), convergence = 0L,
         message = "relative convergence (4)")
  }
  f <- suppressMessages(allow_warnings(
    frm(fm, family = binomial(), data = d0,
        start = list(beta = unname(f0$opt$par)),
        control = frmtmb_control(nl_starts = FALSE, optimizer = stay,
                                 restarts = 0)),
    allowed = "The data do not determine the coefficients"))
  expect_identical(names(f$cert$reasons), "nl_limit")
  # the parameters the limit moves, by their outer names
  expect_gt(length(f$cert$reasons$nl_limit$pars), 0L)
  expect_true(all(f$cert$reasons$nl_limit$pars %in% outer_par_names(f)))
  expect_identical(f$cert$level, "undetermined")
  expect_true(all(is.nan(suppressWarnings(sqrt(diag(vcov(f)))))))
})

test_that("two poles in one body are each moved to their gap", {
  skip_on_cran()
  # a / ((x + b) * (x + c)) with poles at x = 1 and 3: 0.87.1 moved one
  # coefficient into a gap and stopped 353.4, 395.6 and 377.4 below the
  # maximum (seeds 1, 2 and 4); on seeds 1 and 4 the first kept fit has
  # the other coefficient far out on a ridge
  ab <- bf(y ~ a / ((x + b) * (x + c)), a + b + c ~ 1, nl = TRUE)
  ctl <- frmtmb_control(nl_starts = FALSE, starts = 0)
  for (seed in c(1, 2, 4)) {
    set.seed(seed)
    x <- runif(400, 0, 4)
    x <- x[abs(x - 1) > 0.25 & abs(x - 3) > 0.25]
    d <- data.frame(x = x, y = 1 / ((x - 1) * (x - 3)) +
                      rnorm(length(x), 0, 0.2))
    got <- fit_conds(frm(ab, data = d))
    expect_true(has_reason(got$conds, "nl_pole_start"))
    ref <- frm(ab, data = d, control = ctl,
               start = list(beta = c(1, -1, -3)))
    off <- suppressMessages(allow_warnings(
      frm(ab, data = d, control = ctl),
      allowed = c("Standard errors are not available",
                  "The data do not determine the coefficients",
                  "did not report convergence", "gradient")))
    gap <- as.numeric(logLik(ref)) - as.numeric(logLik(off))
    expect_gt(gap, 0)
    expect_lt(abs(as.numeric(logLik(got$value)) - as.numeric(logLik(ref))),
              1e-6 * gap)
    # one coefficient in each hole of the data
    bc <- sort(got$value$estimates$beta[2:3])
    expect_true(bc[1] > -min(x[x > 3]) && bc[1] < -max(x[x < 3]))
    expect_true(bc[2] > -min(x[x > 1]) && bc[2] < -max(x[x < 1]))
  }
})

test_that("a fit beyond a band is restarted past its other end on any ridge", {
  # a / (sinh(b) - x) with the pole at x = 6, beyond the rows: 0.87.1, and
  # a start past the band asked only where the limit check found a ridge,
  # stopped at b -16.2, code 0 and no condition, 267.4 below the maximum
  # at b 2.49; no limit message fires on that ridge
  ctl <- frmtmb_control(nl_starts = FALSE, starts = 0)
  # the stop on the ridge determines only a / sinh(b) there, which the
  # certificate's flat-direction test says
  allowed <- c("Standard errors are not available",
               "The data do not determine the coefficients",
               "the data do not determine a combination",
               "did not report convergence", "gradient")
  fs <- bf(y ~ a / (sinh(b) - x), a + b ~ 1, nl = TRUE)
  set.seed(1)
  d <- data.frame(x = runif(200, 0.1, 5))
  d$y <- 1 / (6 - d$x) + rnorm(200, 0, 0.05)
  got <- fit_conds(frm(fs, data = d))
  expect_true(has_reason(got$conds, "nl_pole_start"))
  ref <- frm(fs, data = d, control = ctl, start = list(beta = c(1, asinh(6))))
  off <- suppressMessages(allow_warnings(frm(fs, data = d, control = ctl),
                                         allowed = allowed))
  gap <- as.numeric(logLik(ref)) - as.numeric(logLik(off))
  expect_gt(gap, 0)
  expect_lt(abs(as.numeric(logLik(got$value)) - as.numeric(logLik(ref))),
            1e-6 * gap)
  # a maximum with a coefficient on its bound is a maximum when the
  # gradient there points out of the box: c + Vm * x / (K + x) with lb = 0
  # on c, y = -0.1 + 0.5 x + N(0, 0.1); 0.87.1 ended on the ridge, 6.73
  # below the maximum with c at 0 and K -1.71
  fc <- bf(y ~ c + Vm * x / (K + x), c + Vm + K ~ 1, nl = TRUE)
  pr <- set_prior("", nlpar = "c", lb = 0)
  set.seed(1)
  d <- data.frame(x = runif(100, 0, 1))
  d$y <- -0.1 + 0.5 * d$x + rnorm(100, 0, 0.1)
  got <- fit_conds(frm(fc, data = d, prior = pr), allowed = allowed)
  expect_true(has_reason(got$conds, "nl_pole_start"))
  ref <- suppressMessages(allow_warnings(
    frm(fc, data = d, prior = pr, control = ctl,
        start = list(beta = c(0, -1, -3))), allowed = allowed))
  off <- suppressMessages(allow_warnings(
    frm(fc, data = d, prior = pr, control = ctl), allowed = allowed))
  gap <- as.numeric(logLik(ref)) - as.numeric(logLik(off))
  expect_gt(gap, 0)
  expect_lt(abs(as.numeric(logLik(got$value)) - as.numeric(logLik(ref))),
            1e-6 * gap)
})

test_that("a far run that stops on a ridge is not kept", {
  # gaussian Vm * x / (K + x) on y = 0.5 x + N(0, 0.2), 50 rows of U(0,
  # 1): a fit from (1, 1) stops on the ridge to the linear limit (K about
  # 3e11), where both standard errors are lost as "flat" and the fit is no
  # maximum; the maximum beyond the band, K about -2.95, loses none
  ctl <- frmtmb_control(nl_starts = FALSE, starts = 0)
  fg <- bf(y ~ Vm * x / (K + x), Vm + K ~ 1, nl = TRUE)
  set.seed(2)
  d <- data.frame(x = runif(50, 0, 1))
  d$y <- 0.5 * d$x + rnorm(50, 0, 0.2)
  ridge <- suppressMessages(allow_warnings(
    frm(fg, data = d, control = ctl, start = list(beta = c(1, 1))),
    allowed = c("Standard errors are not available",
                "The data do not determine the coefficients",
                "did not report convergence", "gradient")))
  expect_true("flat" %in% se_fit_analysis(ridge, force = TRUE)$lost)
  expect_false(nl_far_at_max(list(fit = ridge, held = list())))
  top <- frm(fg, data = d, control = ctl, start = list(beta = c(-1, -3)))
  expect_length(se_fit_analysis(top, force = TRUE)$lost, 0L)
  expect_true(nl_far_at_max(list(fit = top, held = list())))
  # the default fit is that maximum, and above the ridge
  got <- fit_conds(frm(fg, data = d))
  expect_true(has_reason(got$conds, "nl_pole_start"))
  gap <- as.numeric(logLik(top)) - as.numeric(logLik(ridge))
  expect_gt(gap, 0)
  expect_lt(abs(as.numeric(logLik(got$value)) - as.numeric(logLik(top))),
            1e-6 * gap)
})
