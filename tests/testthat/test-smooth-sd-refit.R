# smooth_sd_refit() (R/fit-smooth-sd.R): a smooth's sd can stop at a
# maximum inside, below a higher one at its boundary, or at the boundary
# below a maximum inside, at code 0 and in silence.

ssr_data <- function(seed) {
  set.seed(seed)
  d <- NULL
  utils::capture.output(d <- suppressMessages(
    mgcv::gamSim(eg = 6, n = 200, verbose = FALSE)))
  # these draws place the group shifts added to y below
  d$z <- stats::runif(nrow(d))
  d$g <- factor(sample(c("a", "b", "c"), nrow(d), TRUE))
  d$g8 <- factor(sample(letters[1:8], nrow(d), TRUE))
  d$gr <- factor(rep(1:20, length.out = nrow(d)))
  d$y <- d$y + 0.6 * stats::rnorm(20)[d$gr]
  d
}

ssr_fit <- function(d, args, start = NULL) {
  do.call(frm, c(list(bf(y ~ s(x1), sigma ~ s(x2)), data = d), args,
                 if (!is.null(start)) list(start = start)))
}

ssr_ll <- function(f) as.numeric(logLik(f))

test_that("a smooth's sd that stops on the wrong side reaches the maximum", {
  skip_on_cran()
  # seed, fit options, y's scale, and where the reference fit starts the
  # thetas (the stop's, with one moved); on 0.84.0 each stopped 0.11 to
  # 0.65 short. y * 100 and y * 10: the sd of
  # sigma's smooth does not change with y's units, and a line that did
  # left seeds 5 and 8 short.
  # Seed 46 stops with that sd at the boundary, below a maximum inside.
  at <- function(k, v) function(th) replace(th, k, v)
  cases <- list(list(5, list(), 1, at(2L, -10)),
                list(8, list(), 1, at(2L, -10)),
                list(14, list(), 1, at(2L, -10)),
                list(5, list(REML = TRUE), 1, at(2L, -10)),
                list(15, list(control = frmtmb_control(profile = TRUE)), 1,
                     at(1L, -10)),
                list(5, list(), 100, at(2L, -10)),
                list(8, list(), 10, at(2L, -10)),
                list(46, list(), 1, function(th) c(-10, 0)))
  refs <- list()
  for (i in seq_along(cases)) {
    cs <- cases[[i]]
    d <- ssr_data(cs[[1]])
    d$y <- d$y * cs[[3]]
    lbl <- paste0("seed ", cs[[1]], " ", paste(names(cs[[2]]), collapse = ""),
                  " y * ", cs[[3]])
    f <- ssr_fit(d, cs[[2]])
    th <- cs[[4]](f$estimates[["theta"]])
    ref <- max(ssr_ll(f), ssr_ll(ssr_fit(d, cs[[2]], list(theta = th))))
    tol <- f$control$grad_tol
    expect_gte(ssr_ll(f), ref - tol, label = lbl)
    expect_identical(f$opt$convergence, 0L, label = lbl)
    refs[[i]] <- list(d = d, lbl = lbl, ref = ref, tol = tol)
  }
  # without the refit the stop is short: the data still give the case
  # this test is about (on every one of 21 roundings of y)
  local_mocked_bindings(smooth_sd_refit = function(...) NULL,
                        .package = "frmtmb")
  for (i in seq_along(cases)) {
    r <- refs[[i]]
    f0 <- ssr_fit(r$d, cases[[i]][[2]])
    expect_lt(ssr_ll(f0), r$ref - r$tol, label = r$lbl)
  }
})

test_that("a fit at its maximum with its smooth's sd inside is not moved", {
  skip_on_cran()
  # the sd of s(x2) stops inside at its maximum: the refit runs from its
  # boundary and ends lower (0.058 on 0.84.0);
  # the sd of s(x1) stops at the boundary, and its run up loses too
  d <- ssr_data(11)
  got <- list()
  orig <- smooth_sd_refit
  local_mocked_bindings(smooth_sd_refit = function(fit, ...) {
    k <- smooth_sd_theta(fit)
    # the refit's condition holds: the sd is not already near zero
    got$asked <<- any(fit$opt$par[which(outer_par_map(fit)$comp ==
                                          "theta")][k] >=
                        log(se_sd_escape_frac *
                              vapply(k, function(i) se_sd_scale(fit, i), 0)))
    got$value <<- orig(fit, ...)
    got$value
  }, .package = "frmtmb")
  f1 <- ssr_fit(d, list())
  expect_true(got$asked)
  expect_null(got$value)
  local_mocked_bindings(smooth_sd_refit = function(...) NULL,
                        .package = "frmtmb")
  f0 <- ssr_fit(d, list())
  expect_identical(f1$opt$par, f0$opt$par)
  expect_identical(f1$opt$objective, f0$opt$objective)
  expect_identical(f1$estimates, f0$estimates)
  expect_identical(sqrt(diag(vcov(f1))), sqrt(diag(vcov(f0))))
})

test_that("smooth_sd_refit is a flag, TRUE by default", {
  expect_true(frmtmb_control()$smooth_sd_refit)
  expect_false(frmtmb_control(smooth_sd_refit = FALSE)$smooth_sd_refit)
  expect_error(frmtmb_control(smooth_sd_refit = "no"), "smooth_sd_refit")
  expect_error(frmtmb_control(smooth_sd_refit = NA), "smooth_sd_refit")
})

test_that("smooth_sd_refit = FALSE is the fit without the runs", {
  skip_on_cran()
  # seed 5 stops with the sd of s(x2) inside, seed 46 with it at the
  # boundary; each run moves its fit. FALSE
  # turns off these runs only: the fit is the one with the function
  # replaced by NULL, and TRUE is the default's
  for (seed in c(5, 46)) {
    d <- ssr_data(seed)
    on <- ssr_fit(d, list())
    on2 <- ssr_fit(d, list(control = frmtmb_control(smooth_sd_refit = TRUE)))
    off <- ssr_fit(d, list(control = frmtmb_control(smooth_sd_refit = FALSE)))
    expect_identical(on2$opt$par, on$opt$par)
    expect_identical(on2$opt$objective, on$opt$objective)
    expect_false(is.null(on$opt$smooth_sd_refit))
    expect_null(off$opt$smooth_sd_refit)
    expect_lt(ssr_ll(off), ssr_ll(on) - on$control$grad_tol)
    local({
      local_mocked_bindings(smooth_sd_refit = function(...) NULL,
                            .package = "frmtmb")
      none <- ssr_fit(d, list())
      expect_identical(off$opt$par, none$opt$par)
      expect_identical(off$opt$objective, none$opt$objective)
      expect_identical(off$estimates, none$estimates)
    })
  }
})

# The direction of each smooth sd's run, "down" or "up", read off the
# start of each run smooth_sd_refit() makes against the stop it was
# handed.
ssr_dirs <- function(fit_call) {
  rec <- new.env(parent = emptyenv())
  rec$inside <- FALSE
  rec$dirs <- character(0)
  orig_ssr <- smooth_sd_refit
  orig_opt <- optimize_obj
  local_mocked_bindings(
    smooth_sd_refit = function(fit, ...) {
      rec$inside <- TRUE
      on.exit(rec$inside <- FALSE)
      rec$p <- fit$opt$par
      rec$j <- which(outer_par_map(fit)$comp == "theta")[smooth_sd_theta(fit)]
      orig_ssr(fit, ...)
    },
    optimize_obj = function(obj, ..., start_par = obj$par) {
      if (rec$inside) {
        d <- start_par[rec$j] - rec$p[rec$j]
        k <- which.max(abs(d))
        rec$dirs <- c(rec$dirs, if (d[k] < 0) "down" else "up")
      }
      orig_opt(obj, ..., start_par = start_par)
    }, .package = "frmtmb")
  f <- fit_call()
  structure(rec$dirs, fit = f)
}

test_that("the direction of each run does not depend on y's units", {
  skip_on_cran()
  # The same model in other units must run each sd the same way. The
  # direction once came from a line at 0.01 of se_sd_scale(), which read
  # y's units for a nonlinear parameter on the log scale (exp(B): 496.8
  # at y * 1000) and 1 for a mixture's location at any units, so an sd
  # inside got the run up.
  # No fit short for it was found.
  set.seed(3)
  n <- 300
  x <- stats::runif(n)
  e <- stats::rnorm(n, 0, 0.5)
  mu <- exp(1 + 0.5 * sin(2 * pi * x))
  nl <- function(cc) {
    d <- data.frame(x, y = (mu + e) * cc)
    ssr_dirs(function() frm(bf(y ~ exp(B), B ~ s(x), nl = TRUE), data = d))
  }
  glog <- function(cc) {
    d <- data.frame(x, y = (mu + e) * cc)
    ssr_dirs(function() frm(bf(y ~ s(x)), data = d,
                            family = gaussian(link = "log")))
  }
  ref <- c(glog(1))
  expect_length(ref, 1L)
  expect_identical(c(nl(1)), ref)
  expect_identical(c(glog(1000)), ref)
  expect_identical(c(nl(1000)), ref)
  grp <- stats::rbinom(n, 1, 0.5)
  em <- stats::rnorm(n, 0, 0.5)
  mix <- function(cc, start = NULL) {
    d <- data.frame(x, y = (ifelse(grp == 1, 3, -3) + sin(2 * pi * x) + em) *
                      cc)
    # from the carried start nlminb stops at "false convergence (8)",
    # which the fit's message calls the maximum
    ssr_dirs(function() suppressMessages(
      frm(bf(y ~ s(x)) + mixture(gaussian(), gaussian()), data = d,
          start = start)))
  }
  m1 <- mix(1)
  expect_length(m1, 2L)
  # at y * 1e-4, started at the y * 1 fit carried to those units, so that
  # the stop is that fit's with both log sds near -8 (the default start
  # stops elsewhere there)
  est <- attr(m1, "fit")$estimates
  sig <- grepl("sigma", names(est[["betad"]]), fixed = TRUE)
  st <- list(beta = est[["beta"]] * 1e-4,
             betad = est[["betad"]] + ifelse(sig, log(1e-4), 0),
             theta = est[["theta"]] + log(1e-4))
  expect_identical(c(mix(1e-4, st)), c(m1))
})

test_that("an objective not finite at the far run-down start still runs down", {
  skip_on_cran()
  # The stops of seeds 5, 8 and 14 have the sd of sigma's s(x2)
  # inside, below the maximum at zero. If the inner solve fails at the
  # far start, the run must still go down, from nearer, and reach it; as
  # a tie it went up and stayed short.
  # No design was seen to give
  # such a value, so it is forced: NaN at the far start only.
  for (seed in c(5, 8, 14)) {
    d <- ssr_data(seed)
    f <- local({
      local_mocked_bindings(smooth_sd_refit = function(...) NULL,
                            .package = "frmtmb")
      ssr_fit(d, list())
    })
    p <- f$opt$par
    k <- smooth_sd_theta(f)[[2L]]
    j <- which(outer_par_map(f)$comp == "theta")[k]
    sc <- se_sd_scale(f, k)
    far <- log(sc) - se_sd_far
    nan_far <- list(fn = function(x) {
      if (x[j] <= far * (1 - 1e-12)) NaN else f$obj$fn(x)
    })
    tol <- f$control$grad_tol
    lo <- rep_len(-Inf, length(p))
    hi <- rep_len(Inf, length(p))
    q <- smooth_sd_start(nan_far, p, j, sc, f$opt$objective, lo, hi, tol)
    lbl <- paste("seed", seed)
    expect_lt(q[j], p[j], label = lbl)
    o <- optimize_obj(f$obj, f$control, f$cache$bounds, f$par_units,
                      start_par = q)
    expect_gt(f$opt$objective - o$objective, tol, label = lbl)
  }
})

test_that("a retry of the run-down start is below a stop far below the scale", {
  skip_on_cran()
  # y ~ exp(B) at y * 1000: the scale is in y's units, about 380, and the
  # sds stop at -2.5 and -0.6, more than 2 below log(scale). With the far
  # start not finite, the retries 2 and 5 below the scale were clamped to
  # the stop, read the stop's own value as a tie, and sent every sd up
  # from log(scale)
  d <- ssr_data(1)
  d$y <- 1000 * exp(1 + 0.15 * (d$y - mean(d$y)) / stats::sd(d$y)) *
    exp(stats::rnorm(nrow(d), 0, 0.05))
  f <- frm(bf(y ~ exp(B), B ~ s(x1) + s(x2), nl = TRUE), data = d,
           control = frmtmb_control(smooth_sd_refit = FALSE))
  p <- f$opt$par
  thpos <- which(outer_par_map(f)$comp == "theta")
  tol <- f$control$grad_tol
  lo <- rep_len(-Inf, length(p))
  hi <- rep_len(Inf, length(p))
  n_far <- 0L
  for (k in smooth_sd_theta(f)) {
    j <- thpos[k]
    sc <- se_sd_scale(f, k)
    far <- log(sc) - se_sd_far
    # the sds this asks about: the first retry's offset is not below the
    # stop, and a retry that far below the stop is nearer than the far
    # start
    if (log(sc) - smooth_sd_retry[1L] < p[j] ||
          p[j] - smooth_sd_retry[1L] <= far) {
      next
    }
    n_far <- n_far + 1L
    nan_far <- list(fn = function(x) {
      if (x[j] <= far * (1 - 1e-12)) NaN else f$obj$fn(x)
    })
    sv <- obj_state_save(f$obj)
    q <- smooth_sd_start(nan_far, p, j, sc, f$opt$objective, lo, hi, tol)
    obj_state_restore(f$obj, sv)
    expect_lt(q[j], p[j], label = paste("theta", k))
  }
  expect_gt(n_far, 0L)
})

test_that("a kept sd escape run is checked for an infinite-density end", {
  # sd_up_escape()'s kept run replaces the fit's optimum, and through
  # 0.87.1 the check of an end where a prior's density is infinite read
  # the first optimum only, as smooth_sd_refit()'s kept run once did. A
  # kept run that stops at such an end is forced here: no design was
  # seen to give one
  set.seed(36)
  d <- data.frame(g = factor(rep(1:20, each = 5)), x = stats::rnorm(100))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(100)
  local_mocked_bindings(sd_up_escape = function(fit, ...) {
    o <- fit$opt
    o$open_local <- "b_x at its bound 0"
    o
  }, .package = "frmtmb")
  allow_warnings(frm(y ~ x + (1 | g), data = d),
                 "The posterior is unbounded toward the end",
                 require = "The posterior is unbounded toward the end")
  # the guard's condition absent: a kept run with no such end
  local_mocked_bindings(sd_up_escape = function(fit, ...) fit$opt,
                        .package = "frmtmb")
  expect_no_warning(frm(y ~ x + (1 | g), data = d))
})
