# The certificate of a fit (R/cert.R): `fit$cert`, its levels, one
# condition per level with the classes of the certificate, the precedence
# of the levels, the classes under check_se = "stop", and the wiring of the
# flat-direction test.

# every condition of `expr`, warnings and messages muffled and kept
cert_conds <- function(expr) {
  w <- list()
  m <- list()
  v <- withCallingHandlers(expr, warning = function(x) {
    w[[length(w) + 1L]] <<- x
    invokeRestart("muffleWarning")
  }, message = function(x) {
    m[[length(m) + 1L]] <<- x
    invokeRestart("muffleMessage")
  })
  list(value = v, warnings = w, messages = m)
}

# a gaussian fit with a group whose sd ends at 0
cert_null_group <- function(seed = 1, k = 0) {
  set.seed(seed)
  d <- data.frame(x = stats::rnorm(80), g = factor(rep(1:8, 10)))
  d$y <- stats::rnorm(80, 1 + d$x) * (1 + 2e-15 * k)
  d
}

# a bernoulli GLMM whose indicator k separates its rows and whose group
# sd ends at 0 (400 rows, 20 groups)
cert_sep_data <- function(seed = 2028, k = 0) {
  set.seed(seed)
  n <- 400
  d <- data.frame(x = stats::rnorm(n), k = stats::rbinom(n, 1, 0.25),
                  g = factor(sample(1:20, n, TRUE)))
  d$y <- ifelse(d$k == 1, 1L, stats::rbinom(n, 1, plogis(0.2 + 0.6 * d$x)))
  d$x <- d$x * (1 + 2e-15 * k)
  d
}

# nlminb run to its end and reported with its code-9 message, as a stop
# that rounding sends there would be
cert_code9 <- function(par, fn, gr, lower, upper, control) {
  o <- stats::nlminb(par, fn, gr, lower = lower, upper = upper,
                     control = list(iter.max = 1000, eval.max = 2000))
  list(par = o$par, objective = o$objective, convergence = 1L,
       message = "function evaluation limit reached without convergence (9)")
}

test_that("a fit that passes every check is certified and says nothing", {
  set.seed(3)
  d <- data.frame(x = stats::rnorm(60))
  d$y <- stats::rnorm(60, 1 + d$x)
  r <- cert_conds(frm(y ~ x, data = d))
  expect_length(r$warnings, 0L)
  expect_length(r$messages, 0L)
  cert <- r$value$cert
  expect_s3_class(cert, "frmtmb_certificate")
  expect_identical(cert$level, "certified")
  expect_length(cert$reasons, 0L)
  # a gaussian GLM with the identity link has one maximum by a theorem
  expect_identical(cert$scope$tier, "T1")
  expect_identical(cert$scope$means, "global")
  expect_true(all(c("code", "gradient", "se") %in% cert$scope$checks))
  ev <- cert$evidence
  expect_identical(ev$code, 0L)
  expect_lt(ev$max_grad, r$value$control$grad_tol)
  expect_identical(ev$se, "checked")
  # the flat test ran, found no flat direction, and is among the checks
  expect_true(ev$flat$run)
  expect_false(ev$flat$flat)
  expect_true("flat" %in% cert$scope$checks)
  # one line in summary() and print(), the whole of it in diagnose()
  out <- utils::capture.output(print(r$value))
  expect_true(any(grepl("Certificate: Certified (global: code, gradient",
                        out, fixed = TRUE)))
  dg <- utils::capture.output(dd <- diagnose(r$value))
  expect_identical(dd$cert$level, "certified")
  expect_true(any(grepl("scope: tier T1", dg, fixed = TRUE)))
  expect_false(any(grepl("No convergence problems detected", dg,
                         fixed = TRUE)))
})

test_that("a random intercept is local, and an edge is certified, edge", {
  r <- cert_conds(frm(y ~ x + (1 | g), data = cert_null_group()))
  expect_length(r$warnings, 0L)
  expect_length(r$messages, 1L)
  m <- r$messages[[1L]]
  # the edge level, its own class first, frmtmb's after
  expect_identical(class(m), c("frmtmb_cert_edge", "frmtmb_cert",
                               "frmtmb_message", "message", "condition"))
  expect_identical(cert_reason(m), "boundary")
  expect_match(conditionMessage(m), "Boundary (singular) fit", fixed = TRUE)
  cert <- r$value$cert
  expect_identical(cert$level, "edge")
  expect_identical(cert$scope$tier, "T2")
  expect_identical(cert$scope$means, "local")
  expect_identical(cert$reasons$boundary$pars, "sd_g__Intercept")
  expect_identical(unname(cert$evidence$se_lost), "boundary")
  expect_match(cert_line(cert), "Certified, edge (at an edge: sd_g__Intercept)",
               fixed = TRUE)
})

test_that("each level that is not certified is one condition", {
  # three iterations stop short: the code and the gradient are two
  # reasons of one level, said in one warning
  r <- cert_conds(frm(y ~ x + (1 | g), data = cert_null_group(),
                      control = frmtmb_control(
                        optCtrl = list(iter.max = 3, eval.max = 5))))
  expect_length(r$warnings, 1L)
  w <- r$warnings[[1L]]
  expect_identical(class(w)[1:3], c("frmtmb_cert_short", "frmtmb_cert",
                                    "frmtmb_warning"))
  expect_setequal(cert_reason(w), c("code", "gradient"))
  expect_match(conditionMessage(w), "Optimizer did not report convergence",
               fixed = TRUE)
  expect_match(conditionMessage(w), "Large maximum absolute gradient",
               fixed = TRUE)
  cert <- r$value$cert
  expect_identical(cert$level, "short")
  expect_true(all(c("code", "gradient") %in% names(cert$reasons)))
  # the SE check waits at a stop that is not certified, and says so
  expect_identical(cert$evidence$se, "not run at a stop short of the maximum")
  expect_true(is.finite(cert$evidence$newton_gain))
  expect_true("newton" %in% cert$scope$checks)
  expect_match(cert_line(cert), "Not certified: short (code, gradient)",
               fixed = TRUE)
})

test_that("a non-zero code measured at the maximum is certified", {
  # 120 columns and a group, whose nlminb run ends on its evaluation cap
  # (code 1, "(9)") a Newton step of 2.89e-6 from the maximum: the same
  # measurement that certifies a "false convergence (8)" stop certifies
  # it, and nothing contradicts the level. Which draws reach the cap, if
  # any, moves with the runner's CPU (none on some ubuntu and windows
  # runners), so the case below forces the code at the maximum
  skip_on_cran()
  set.seed(21)
  n <- 2000
  X <- matrix(stats::rnorm(n * 120), n, 120)
  colnames(X) <- paste0("x", 1:120)
  dd <- data.frame(X, g = factor(rep(1:20, 100)))
  y0 <- stats::rnorm(n, 1 + X[, 1])
  fo <- stats::as.formula(paste("y ~", paste(colnames(X), collapse = " + "),
                                "+ (1 | g)"))
  for (k in 0:4) {
    dd$y <- y0 * (1 + 2e-15 * k)
    r <- cert_conds(frm(fo, data = dd))
    info <- paste("draw", k)
    f <- r$value
    expect_length(r$warnings, 0L)
    expect_true(f$cert$level %in% c("certified", "edge"), info = info)
    expect_false("code" %in% names(f$cert$reasons), info = info)
    if (f$opt$convergence != 0L) {
      expect_true(f$cert$evidence$at_max, info = info)
      expect_lte(f$cert$evidence$newton_gain, 2e-5)
    }
  }
  # the forced case: an optimizer that reaches the maximum but reports
  # the cap's code is certified on every rounding
  cap9 <- function(par, fn, gr, lower, upper, control) {
    o <- stats::nlminb(par, fn, gr, lower = lower, upper = upper)
    list(par = o$par, objective = o$objective, convergence = 1L,
         message = paste("function evaluation limit reached without",
                         "convergence (9)"))
  }
  # the guard's absent case: a code-9 report of a stop really short of
  # the maximum stays short, on every rounding of the data
  short9 <- function(par, fn, gr, lower, upper, control) {
    o <- stats::nlminb(par, fn, gr, lower = lower, upper = upper,
                       control = list(iter.max = 2, eval.max = 4))
    list(par = o$par, objective = o$objective, convergence = 1L,
         message = paste("function evaluation limit reached without",
                         "convergence (9)"))
  }
  set.seed(2)
  d <- data.frame(x = stats::rnorm(200))
  d$y <- stats::rpois(200, exp(1 + 0.5 * d$x))
  x0 <- d$x
  for (k in 0:19) {
    d$x <- x0 * (1 + 2e-15 * k)
    r <- cert_conds(frm(y ~ x, data = d, family = poisson(),
                        start = list(beta = c(-3, 3)),
                        control = frmtmb_control(optimizer = short9,
                                                 restarts = 0)))
    info <- paste("draw", k)
    expect_identical(r$value$cert$level, "short", info = info)
    expect_true("code" %in% names(r$value$cert$reasons), info = info)
    expect_false(r$value$cert$evidence$at_max, info = info)
    expect_length(r$warnings, 1L)
    expect_s3_class(r$warnings[[1L]], "frmtmb_cert_short")
    r <- cert_conds(frm(y ~ x, data = d, family = poisson(),
                        start = list(beta = c(-3, 3)),
                        control = frmtmb_control(optimizer = cap9,
                                                 restarts = 0)))
    expect_identical(r$value$opt$convergence, 1L)
    expect_identical(r$value$cert$level, "certified", info = info)
    expect_false("code" %in% names(r$value$cert$reasons), info = info)
    expect_true(r$value$cert$evidence$at_max, info = info)
    expect_lte(r$value$cert$evidence$newton_gain, 2e-5)
    expect_length(r$warnings, 0L)
  }
})

test_that("a measured maximum at a boundary is an edge, whatever the code", {
  # a year column with a block of zeros and a random slope: the correlation
  # is at -1, and at the maximum the slope's gradient is rounding, above
  # grad_tol on some draws, where the code alone decided which fits warned
  skip_on_cran()
  set.seed(1)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  b0 <- stats::rnorm(20, 0, 0.5)
  b1 <- stats::rnorm(20, 0, 0.5)
  y0 <- 0.5 + b0[g] + (0.3 + b1[g]) * z + stats::rnorm(300)
  x <- 2000 + 3 * z
  x[seq_len(300) %% 10 < 3] <- 0
  d <- data.frame(g = g, x = x, y = y0)
  for (k in 0:4) {
    if (k > 0) {
      set.seed(k)
      d$y <- y0 * (1 + sample(c(-1, 0, 1), 300, TRUE) * 2^-52)
    }
    for (se in c(FALSE, TRUE)) {
      r <- cert_conds(frm(y ~ x + (1 + x | g), data = d, se = se))
      info <- paste("draw", k, "se", se)
      expect_length(r$warnings, 0L)
      expect_identical(r$value$cert$level, "edge", info = info)
      # the correlation alone loses its standard error
      expect_length(r$value$cert$evidence$se_lost, 1L)
      expect_true(all(is.finite(fixef(r$value)[, "Est.Error"])), info = info)
    }
  }
  # the guard: the same boundary with the intercept 0.05 off its maximum
  # is short, on every draw of the code
  off <- function(par, fn, gr, lower, upper, control) {
    o <- stats::nlminb(par, fn, gr, lower = lower, upper = upper)
    p <- o$par
    p[1L] <- p[1L] + 0.05
    list(par = p, objective = fn(p), convergence = 1L,
         message = "false convergence (8)")
  }
  r <- cert_conds(frm(y ~ x + (1 + x | g), data = d,
                      control = frmtmb_control(optimizer = off, restarts = 0,
                                               starts = 0)))
  expect_identical(r$value$cert$level, "short")
  expect_s3_class(r$warnings[[1L]], "frmtmb_cert_short")
})

test_that("a code stop short of the bound never claims the maximum", {
  # a gaussian fit moved off its maximum by a Newton gain of about 1e-4:
  # within grad_tol, above the 2e-5 that certifies a code stop, so the
  # level is short and no condition says the estimates are at the maximum
  set.seed(6)
  d <- data.frame(x = stats::rnorm(60))
  y0 <- stats::rnorm(60, 1 + d$x)
  for (k in 0:19) {
    d$y <- y0 * (1 + 2e-15 * k)
    ref <- frm(y ~ x, data = d)
    se1 <- sqrt(diag(vcov(ref)))[[1L]]
    off <- function(par, fn, gr, lower, upper, control) {
      o <- stats::nlminb(par, fn, gr, lower = lower, upper = upper)
      p <- o$par
      # a gain of 1e-4 along the intercept alone
      p[1L] <- p[1L] + sqrt(2 * 1e-4) * se1
      list(par = p, objective = fn(p), convergence = 1L,
           message = paste("function evaluation limit reached without",
                           "convergence (9)"))
    }
    r <- cert_conds(frm(y ~ x, data = d,
                        control = frmtmb_control(optimizer = off,
                                                 restarts = 0)))
    info <- paste("draw", k)
    gain <- r$value$cert$evidence$newton_gain
    expect_gt(gain, 2e-5)
    expect_lt(gain, r$value$control$grad_tol)
    expect_identical(r$value$cert$level, "short", info = info)
    txt <- vapply(c(r$warnings, r$messages), conditionMessage, "")
    expect_true(length(txt) > 0L)
    expect_false(any(grepl("at the maximum", txt, fixed = TRUE)),
                 info = info)
    expect_true(any(grepl("judged as for a converged fit", txt,
                          fixed = TRUE)), info = info)
  }
})

test_that("separation beside a non-zero code keeps the SE check's verdicts", {
  # Separation explains the code, so the stop is not short: the boundary
  # verdict of the group sd, which separation does not name, still fires.
  # Before the certificate the code-9 report gave the separation warning
  # alone on every ulp draw, and the standard-error check said nothing
  for (k in 0:19) {
    for (opt in c("nlminb", "code9")) {
      ctl <- if (opt == "nlminb") frmtmb_control(restarts = 0) else
        frmtmb_control(optimizer = cert_code9, restarts = 0)
      r <- cert_conds(frm(y ~ k + x + (1 | g), data = cert_sep_data(k = k),
                          family = bernoulli(), control = ctl))
      info <- paste("draw", k, opt)
      expect_identical(r$value$opt$convergence,
                       if (opt == "nlminb") 0L else 1L, info = info)
      expect_length(r$warnings, 1L)
      expect_identical(cert_reason(r$warnings[[1L]]), "separation",
                       info = info)
      expect_s3_class(r$warnings[[1L]], "frmtmb_cert_edge")
      expect_length(r$messages, 1L)
      expect_identical(cert_reason(r$messages[[1L]]), "boundary", info = info)
      expect_identical(r$value$cert$level, "edge", info = info)
      expect_setequal(names(r$value$cert$reasons), c("separation", "boundary"))
    }
  }
})

test_that("under check_se = \"stop\" the edge verdicts keep their class", {
  stop_ctl <- frmtmb_control(check_se = "stop")
  # a group sd at 0
  e <- tryCatch(frm(y ~ x + (1 | g), data = cert_null_group(),
                    control = stop_ctl), error = function(e) e)
  expect_s3_class(e, "frmtmb_cert_edge")
  expect_s3_class(e, "frmtmb_error")
  expect_identical(cert_reason(e), "boundary")
  # a family parameter at the end of its range: a negbinomial shape at its
  # poisson limit
  set.seed(2)
  d <- data.frame(x = stats::rnorm(200))
  d$y <- stats::rpois(200, exp(1 + 0.4 * d$x))
  e <- tryCatch(frm(y ~ x, family = negbinomial(), data = d,
                    control = stop_ctl), error = function(e) e)
  expect_s3_class(e, "frmtmb_cert_edge")
  expect_identical(cert_reason(e), "limit")
  # an approximate gp() at the white limit of its basis
  set.seed(9603)
  x <- sort(stats::runif(60, 0, 10))
  K <- exp(-outer(x, x, "-")^2 / (2 * 0.7^2)) + diag(1e-8, 60)
  dg <- data.frame(x = x, y = as.vector(t(chol(K)) %*% stats::rnorm(60)) +
                     0.3 * stats::rnorm(60))
  e <- tryCatch(frm(bf(y ~ gp(x, k = 10)), data = dg, family = gaussian(),
                    control = stop_ctl), error = function(e) e)
  expect_s3_class(e, "frmtmb_cert_edge")
  expect_identical(cert_reason(e), "gp_basis")
  # an exact gp() whose length scale ran below its positions' distances
  set.seed(7700 + 10 * 3 + 2)
  xs <- sort(stats::runif(40, 0, 10))
  u <- stats::rnorm(40)
  de <- data.frame(x = rep(xs, each = 3))
  de$y <- rep(u, each = 3) + 0.3 * stats::rnorm(120)
  e <- tryCatch(frm(bf(y ~ gp(x)), data = de, family = gaussian(),
                    control = stop_ctl), error = function(e) e)
  expect_s3_class(e, "frmtmb_cert_edge")
  expect_identical(cert_reason(e), "gp_white")
  # and a standard error lost along a flat direction is the undetermined
  # level's error: a mo() term whose middle category no row holds leaves
  # its simplex flat
  e <- tryCatch(frm(ls ~ mo(inc) + age, data = mo_flat_data(),
                    control = stop_ctl), error = function(e) e)
  expect_s3_class(e, "frmtmb_cert_undetermined")
  expect_s3_class(e, "frmtmb_error")
  expect_identical(cert_reason(e), "lost_flat")
})

test_that("a flat direction makes a fit undetermined, naming its parameters", {
  # the wiring of the flat-direction test: a result with flat = TRUE gives
  # the level "undetermined", one warning that names the parameters, and
  # the test's numbers in the evidence
  flat <- function(fit, hess = NULL) {
    list(run = TRUE, ratio = 3e-9, flat = TRUE,
         pars = frmtmb:::outer_par_names(fit)[1:2], source = "ad",
         seconds = 0.01)
  }
  local_mocked_bindings(cert_flat_check = flat, .package = "frmtmb")
  set.seed(3)
  d <- data.frame(x = stats::rnorm(60))
  d$y <- stats::rnorm(60, 1 + d$x)
  r <- cert_conds(frm(y ~ x, data = d))
  expect_length(r$messages, 0L)
  expect_length(r$warnings, 1L)
  w <- r$warnings[[1L]]
  expect_s3_class(w, "frmtmb_cert_undetermined")
  expect_identical(cert_reason(w), "flat")
  cert <- r$value$cert
  expect_identical(cert$level, "undetermined")
  expect_identical(cert$reasons$flat$pars, c("(Intercept)", "x"))
  expect_match(conditionMessage(w), "(Intercept), x", fixed = TRUE)
  expect_identical(cert$evidence$flat$ratio, 3e-9)
  expect_true("flat" %in% cert$scope$checks)
  # a result that is not flat changes nothing
  local_mocked_bindings(cert_flat_check = function(fit, hess = NULL) {
    list(run = TRUE, ratio = 0.2, flat = FALSE, pars = character(),
         source = "ad", seconds = 0.01)
  }, .package = "frmtmb")
  r <- cert_conds(frm(y ~ x, data = d))
  expect_length(r$warnings, 0L)
  expect_identical(r$value$cert$level, "certified")
  # a test that ran but read a diagonal entry at or below 0 says nothing:
  # no verdict, its ratio kept as it is
  local_mocked_bindings(cert_flat_check = function(fit, hess = NULL) {
    list(run = TRUE, ratio = -Inf, flat = FALSE, pars = character(),
         source = "ad", seconds = 0.01)
  }, .package = "frmtmb")
  r <- cert_conds(frm(y ~ x, data = d))
  expect_length(r$warnings, 0L)
  expect_identical(r$value$cert$level, "certified")
  expect_identical(r$value$cert$evidence$flat$ratio, -Inf)
  line_inf <- cert_line(r$value$cert)
  # and a test it could not compute reads the same in the scope and the
  # summary line: only the evidence tells the two apart
  local_mocked_bindings(cert_flat_check = function(fit, hess = NULL) {
    list(run = FALSE, ratio = NA_real_, flat = FALSE, pars = character(),
         source = "richardson", seconds = 0.01)
  }, .package = "frmtmb")
  r2 <- cert_conds(frm(y ~ x, data = d))
  expect_length(r2$warnings, 0L)
  expect_identical(r2$value$cert$level, "certified")
  expect_identical(r2$value$cert$scope, r$value$cert$scope)
  expect_identical(cert_line(r2$value$cert), line_inf)
  expect_true("flat" %in% r2$value$cert$scope$checks)
  expect_true(any(grepl("flat test not computable here",
                        utils::capture.output(print(r2$value$cert)),
                        fixed = TRUE)))
})

test_that("an edge on a fit that is not certified is not said as an edge", {
  # the group sd at 0 is an edge; with the fit undetermined the edge
  # message does not fire, and the warning that does names the sd and
  # carries the edge's text after it
  local_mocked_bindings(cert_flat_check = function(fit, hess = NULL) {
    list(run = TRUE, ratio = 1e-8, flat = TRUE,
         pars = frmtmb:::outer_par_names(fit)[2L], source = "ad",
         seconds = 0)
  }, .package = "frmtmb")
  for (k in 0:19) {
    r <- cert_conds(frm(y ~ x + (1 | g), data = cert_null_group(k = k)))
    info <- paste("draw", k)
    expect_length(r$messages, 0L)
    expect_length(r$warnings, 1L)
    w <- r$warnings[[1L]]
    expect_s3_class(w, "frmtmb_cert_undetermined")
    expect_setequal(cert_reason(w), c("flat", "boundary"))
    expect_match(conditionMessage(w),
                 "at an edge of its range: sd_g__Intercept", fixed = TRUE,
                 info = info)
    expect_match(conditionMessage(w), "Boundary (singular) fit",
                 fixed = TRUE, info = info)
    expect_identical(r$value$cert$level, "undetermined", info = info)
  }
})

test_that("a verdict outside frm() reaches its caller with its class", {
  # a post-fit refusal of the same verdict keeps the edge's class
  expect_identical(cert_reason_class("ald_no_se"),
                   c("frmtmb_ald_no_se", "frmtmb_cert_edge", "frmtmb_cert"))
  w <- tryCatch(cert_signal("text", "lost_se", pars = "b"),
                warning = function(w) w)
  expect_s3_class(w, "frmtmb_cert_se")
  expect_identical(cert_reason(w), "lost_se")
  m <- tryCatch(cert_signal("text", "nl_restart"), message = function(m) m)
  expect_s3_class(m, "frmtmb_cert_moved")
  # every reason has a level the certificate knows and a condition type
  lv <- vapply(cert_reasons, `[[`, "", "level")
  expect_true(all(lv %in% c(cert_level_order, "moved")))
  expect_true(all(vapply(cert_reasons, `[[`, "", "kind") %in%
                    c("warning", "message")))
  # every short reason is a warning
  expect_true(all(vapply(cert_reasons[lv == "short"], `[[`, "", "kind") ==
                    "warning"))
  expect_error(cert_signal("text", "no_such_reason"), "internal error")
})

test_that("a fit inside another collector reads only its own verdicts", {
  # the collector's own verdicts name a direction for the checks after
  # them; an outer collector's are about another fit, whatever their
  # parameters are called
  got <- cert_collect({
    cert_signal("outer", "boundary", pars = c("a", "b"))
    cert_collect({
      cert_signal("inner", "lost_se", pars = "c")
      list(inner = cert_named_live(), held = cert_named_live("lost_se"))
    })$value
  })
  expect_identical(got$value$inner, "c")
  expect_null(got$value$held)
  expect_length(cert_live$stack, 0L)
  # an error leaves no entry behind
  expect_error(suppressWarnings(cert_collect({
    cert_signal("outer", "boundary", pars = "a")
    stop("inside")
  })), "inside")
  expect_length(cert_live$stack, 0L)
  # an aliased nonlinear pair under a collector whose verdict names the
  # same outer parameters: the fit read the outer verdict as its own and
  # lost its pair as "se" where alone it was "undetermined"
  set.seed(1)
  d <- data.frame(x = stats::rnorm(60))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(60, sd = 0.3)
  fo <- bf(y ~ a + exp(b), a ~ 1 + x, b ~ 1, nl = TRUE)
  alone <- suppressWarnings(frm(fo, data = d, family = gaussian()))
  on <- outer_par_names(alone)
  nested <- suppressWarnings(cert_collect({
    cert_signal("outer verdict", "boundary", pars = on)
    frm(fo, data = d, family = gaussian())
  }))$value
  expect_identical(nested$cert$level, alone$cert$level)
  expect_identical(names(nested$cert$reasons), names(alone$cert$reasons))
  expect_length(cert_live$stack, 0L)
})

test_that("every reason is raised with the class vector of its level", {
  # each reason of the table, as its raise site raises it outside frm():
  # its own class first where it has one, the level's, frmtmb_cert, then
  # frmtmb's classes of its condition type
  for (r in names(cert_reasons)) {
    def <- cert_reasons[[r]]
    got <- tryCatch(cert_signal("text", r), condition = function(c) c)
    own <- if (nzchar(def$subclass)) paste0("frmtmb_", def$subclass)
    expect_identical(class(got),
                     c(own, paste0("frmtmb_cert_", def$level), "frmtmb_cert",
                       paste0("frmtmb_", def$kind), def$kind, "condition"),
                     info = r)
    expect_identical(cert_reason(got), r, info = r)
    # and as an error under check_se = "stop"
    e <- tryCatch(cert_signal("text", r, kind = "error"),
                  error = function(e) e)
    expect_identical(class(e), c(own, paste0("frmtmb_cert_", def$level),
                                 "frmtmb_cert", "frmtmb_error", "error",
                                 "condition"), info = r)
  }
  # the eleven reasons that keep a class of their own: seven edge
  # reasons, and four short ones whose warnings had a class before they
  # were verdicts
  subs <- vapply(cert_reasons, `[[`, "", "subclass")
  lv <- vapply(cert_reasons, `[[`, "", "level")
  expect_setequal(subs[nzchar(subs) & lv == "edge"],
                  c("ald_no_se", "frechet_nu_edge", "frechet_nu_near_edge",
                    "gev_xi_edge", "gev_xi_near_edge", "gev_xi_nonregular",
                    "latres_dispersion"))
  expect_setequal(subs[nzchar(subs) & lv == "short"],
                  c("quad_unsettled", "quad_unanchored", "quad_runoff",
                    "prior_unbounded_local"))
  expect_true(all(lv[nzchar(subs)] %in% c("edge", "short")))
})

test_that("a fit's tier is read from its family, link and structures", {
  sp <- function(fo, fam = gaussian(), d = NULL, prior = NULL) {
    set.seed(5)
    d <- d %||% data.frame(x = stats::rnorm(40),
                           g = factor(rep(1:5, 8)),
                           m = ordered(rep(1:4, 10)))
    d$y <- exp(stats::rnorm(40))
    frm(fo, data = d, family = fam, prior = prior, dry_run = "objective")
  }
  expect_identical(cert_tier(sp(y ~ x)), "T1")
  expect_identical(cert_tier(sp(y ~ x, gaussian(link = "log"))), "T2")
  expect_identical(cert_tier(sp(y ~ x + (1 | g))), "T2")
  expect_identical(cert_tier(sp(bf(y ~ x, sigma ~ x))), "T2")
  expect_identical(cert_tier(sp(y ~ x + (1 + x | g))), "T3")
  expect_identical(cert_tier(sp(y ~ x, student())), "T3")
  expect_identical(cert_tier(sp(bf(y ~ a * exp(b * x), a + b ~ 1,
                                   nl = TRUE))), "T3")
  # each sign of a mo() term's scale has its own maximum
  expect_identical(cert_tier(sp(y ~ mo(m))), "T3")
  # a log-concave prior keeps the theorem's T1; a heavy-tailed one or a
  # gamma with a shape below 1 does not
  b <- function(p) set_prior(p, class = "b")
  expect_identical(cert_tier(sp(y ~ x, prior = b("normal(0, 5)"))), "T1")
  expect_identical(cert_tier(sp(y ~ x, prior = b("logistic(0, 1)"))), "T1")
  expect_identical(cert_tier(sp(y ~ x, prior = b("cauchy(0, 1)"))), "T2")
  expect_identical(cert_tier(sp(y ~ x, prior = b("student_t(3, 0, 1)"))),
                   "T2")
  sg <- function(p) set_prior(p, class = "sigma")
  expect_identical(cert_tier(sp(y ~ x, prior = sg("gamma(2, 1)"))), "T1")
  expect_identical(cert_tier(sp(y ~ x, prior = sg("gamma(0.5, 1)"))), "T2")
  expect_true(cert_prior_concave(NULL))
  expect_true(cert_prior_concave(set_prior("", class = "b", lb = 0)))
  expect_false(cert_prior_concave(b("lognormal(0, 1)")))
  expect_true(cert_prior_concave(b("beta(1, 2)")))
  expect_false(cert_prior_concave(b("beta(0.5, 2)")))
  # a density of kind "flat" (frmtmb.sample's spelling of brms's (flat))
  # is as flat as no prior, which keeps the theorem's T1
  expect_true(cert_prior_concave(
    list(structure(list(kind = "flat"), class = "frmtmb_prior"))))
  # one density per ordinal threshold, none on the second: log-concave
  # when each density is, and not when one of them is not
  vec <- function(...) {
    list(structure(list(kind = "vec", dists = list(...)),
                   class = "frmtmb_prior"))
  }
  expect_true(cert_prior_concave(
    vec(list(kind = "normal"), NULL, list(kind = "logistic"))))
  expect_false(cert_prior_concave(
    vec(list(kind = "normal"), NULL, list(kind = "student_t"))))
  expect_false(cert_prior_concave(
    vec(list(kind = "normal"), list(kind = "gamma", shape = 0.5))))
})

test_that("a structure's verdict is given only where it confounds", {
  # an observation-level sd and sigma are one sum only where every row
  # has the same residual variance; a one-level sd is lost only where
  # the fixed design holds the constant. Elsewhere both are estimated,
  # and the fit is certified with no warning
  conds <- function(expr) {
    w <- character(0)
    f <- withCallingHandlers(expr, warning = function(c) {
      w <<- c(w, conditionMessage(c))
      invokeRestart("muffleWarning")
    })
    list(fit = f, w = w)
  }
  set.seed(11)
  n <- 300
  x <- rnorm(n)
  w <- runif(n, 0.1, 4)
  w <- 0.99 * w / mean(w)
  d <- data.frame(x = x, w = w, w_half = 0.5, obs = factor(seq_len(n)),
                  g1 = factor("a"),
                  f = factor(rep(c("a", "b"), length.out = n)),
                  y = 1 + x + rnorm(n, 0, 0.5) + rnorm(n, 0, 0.6 / sqrt(w)),
                  lsig = log(0.6))
  olre <- "gives every observation its own random effect"
  r <- conds(frm(y ~ x + (1 | obs), data = d))
  expect_identical(r$fit$cert$level, "se")
  expect_identical(names(r$fit$cert$reasons), "olre")
  expect_setequal(r$fit$cert$reasons$olre$pars,
                  c("sd_obs__Intercept", "sigma_(Intercept)"))
  # a weight multiplies its row's log-likelihood, so weights of 0.5 add
  # 0.5 * log(sigma) per row and pull the observation-level sd to 0
  r <- conds(frm(y | weights(w_half) ~ x + (1 | obs), data = d))
  expect_false(any(grepl(olre, r$w, fixed = TRUE)))
  expect_false("olre" %in% names(r$fit$cert$reasons))
  expect_identical(r$fit$cert$level, "edge")
  for (fo in list(bf(y | weights(w) ~ x + (1 | obs)),
                  bf(y ~ x + (1 | obs), sigma ~ 0 + offset(lsig)))) {
    r <- conds(frm(fo, data = d))
    expect_identical(r$fit$cert$level, "certified")
    expect_false(any(grepl(olre, r$w, fixed = TRUE)))
    expect_false("olre" %in% names(r$fit$cert$reasons))
  }
  # a sigma free in each cell of a factor: each cell identifies only
  # tau^2 + sigma_g^2, at every point
  d$g <- factor(rep(c("a", "b", "c"), length.out = n))
  d$y3 <- 1 + x + rnorm(n, 0, 0.5) +
    rnorm(n, 0, c(a = 0.4, b = 0.6, c = 0.9)[as.character(d$g)])
  cells <- list(
    list(bf(y3 ~ x + (1 | obs), sigma ~ g),
         c("sigma_(Intercept)", "sigma_gb", "sigma_gc")),
    list(bf(y3 ~ x + (1 | obs), sigma ~ 0 + g),
         c("sigma_ga", "sigma_gb", "sigma_gc")))
  for (cl in cells) {
    r <- conds(frm(cl[[1L]], data = d))
    expect_identical(r$fit$cert$level, "se")
    expect_true("olre" %in% names(r$fit$cert$reasons))
    expect_setequal(r$fit$cert$reasons$olre$pars,
                    c("sd_obs__Intercept", cl[[2L]]))
  }
  # a sigma that moves inside a cell separates them: a slope, or
  # weights that differ inside a cell (below 1 in sum over each cell,
  # where a weighted observation-level fit has a maximum)
  d$w7 <- 0.7 * d$w
  for (fo in list(bf(y3 ~ x + (1 | obs), sigma ~ x),
                  bf(y3 | weights(w7) ~ x + (1 | obs), sigma ~ g))) {
    r <- conds(frm(fo, data = d))
    expect_false(any(grepl(olre, r$w, fixed = TRUE)))
    expect_false("olre" %in% names(r$fit$cert$reasons))
  }
  # one level beside an intercept, or a factor coded without one: edge
  for (fo in list(y ~ x + (1 | g1), y ~ 0 + f + (1 | g1))) {
    r <- conds(frm(fo, data = d))
    expect_identical(r$fit$cert$level, "edge")
    expect_identical(names(r$fit$cert$reasons), "nlev_1")
    expect_identical(r$fit$cert$reasons$nlev_1$pars, "sd_g1__Intercept")
  }
  # under 0 + x the one shift is estimated (sd 1.0065, SE 0.71)
  r <- conds(frm(y ~ 0 + x + (1 | g1), data = d))
  expect_identical(r$fit$cert$level, "certified")
  expect_false(any(grepl("single level", r$w, fixed = TRUE)))
  expect_lt(abs(VarCorr(r$fit)$g1$sd[1, "Estimate"] - 1.0065), 1e-3)
})

test_that("an observation-level sd confounded through mo(), not a group", {
  # each fit is checked before it starts, so the verdicts read the
  # model, not the point the optimizer reaches
  olre <- "gives every observation its own random effect"
  warned <- function(r, txt) {
    any(vapply(r$warnings, function(w) {
      grepl(txt, conditionMessage(w), fixed = TRUE)
    }, NA))
  }
  set.seed(1)
  n <- 400
  d <- data.frame(x = rnorm(n), z = sample(1:4, n, TRUE),
                  obs = factor(seq_len(n)),
                  h = factor(sample(seq_len(30), n, TRUE)))
  # sigma ~ mo(z) is a + b * m_z with m monotone: it reaches every
  # monotone set of cell sds, and the trade keeps their order
  d$y <- 1 + d$x + rnorm(n, 0, 0.5) +
    rnorm(n, 0, c(0.3, 0.5, 0.6, 1.0)[d$z])
  r <- cert_conds(frm(bf(y ~ x + (1 | obs), sigma ~ mo(z)), data = d))
  expect_true(warned(r, olre))
  expect_identical(r$value$cert$level, "se")
  expect_setequal(as.character(r$value$cert$reasons$olre$pars),
                  c("sd_obs__Intercept", "sigma_(Intercept)", "sigma_moz",
                    "zeta1_1", "zeta1_2"))
  # the simplex is explained with the rest, not lost a second time
  expect_false("lost_se" %in% names(r$value$cert$reasons))
  # a slope of sigma moves it inside each cell of z
  d$y2 <- 1 + d$x + rnorm(n, 0, 0.5) +
    rnorm(n, 0, exp(log(c(0.3, 0.5, 0.6, 1.0))[d$z] + 0.6 * d$x))
  r <- cert_conds(frm(bf(y2 ~ x + (1 | obs), sigma ~ mo(z) + x), data = d))
  expect_false(warned(r, olre))
  expect_false("olre" %in% names(r$value$cert$reasons))
  # a random effect on sigma ties its levels through their normal law,
  # and no verdict holds. The check runs on the frame, before any fit
  u <- rnorm(30, 0, 0.4)
  d$y3 <- 1 + d$x + rnorm(n, 0, 0.5) + rnorm(n, 0, 0.6 * exp(u[d$h]))
  r <- cert_conds(frm(bf(y3 ~ x + (1 | obs), sigma ~ 1 + (1 | h)),
                      data = d, dry_run = "frame"))
  expect_false(warned(r, olre))
  expect_null(attr(r$value, "se_explained"))
  # a numeric predictor of sigma with two values is a factor, and
  # weights of 0.5 and 1.5 sum to the rows and cancel in
  # w * exp(-2 * o) with the offset: each cell is one sum
  d$x2 <- rep(c(0, 1), length.out = n)
  d$w <- rep(c(0.5, 1.5), length.out = n)
  d$o <- 0.5 * log(d$w)
  for (fo in list(bf(y ~ x + (1 | obs), sigma ~ x2),
                  bf(y | weights(w) ~ x + (1 | obs),
                     sigma ~ 1 + offset(o)))) {
    r <- cert_conds(frm(fo, data = d))
    expect_true(warned(r, olre))
    expect_identical(r$value$cert$level, "se")
    expect_true("olre" %in% names(r$value$cert$reasons))
  }
  # weights that do not sum to the rows (0.5 and 1.2 with the same
  # offset, or 0.8 throughout) add (1 - w) * log(sigma) per row: the
  # observation-level sd has its maximum at 0
  d$w2 <- rep(c(0.5, 1.2), length.out = n)
  d$o2 <- 0.5 * log(d$w2)
  d$w3 <- 0.8
  for (fo in list(bf(y | weights(w2) ~ x + (1 | obs),
                     sigma ~ 1 + offset(o2)),
                  bf(y | weights(w3) ~ x + (1 | obs)))) {
    r <- cert_conds(frm(fo, data = d))
    expect_false(warned(r, olre))
    expect_false("olre" %in% names(r$value$cert$reasons))
    expect_identical(r$value$cert$level, "edge")
  }
  # an offset of sigma that differs between the mo() levels moves their
  # sigmas by different amounts, which the monotone order can block:
  # the observation-level sd has a strict maximum
  set.seed(7)
  m <- 1000
  e <- data.frame(x = rnorm(m), z = sample(1:4, m, TRUE),
                  obs = factor(seq_len(m)))
  e$o <- c(0, 0.7, 0, 0.7)[e$z]
  e$y <- 1 + e$x + rnorm(m, 0, 0.5) + rnorm(m, 0, 0.5 * exp(e$o))
  r <- cert_conds(frm(bf(y ~ x + (1 | obs), sigma ~ mo(z) + offset(o)),
                      data = e))
  expect_false(warned(r, olre))
  expect_false("olre" %in% names(r$value$cert$reasons))
})

test_that("the structure checks read a design with no columns as none", {
  # NCOL(NULL) is 1 before R 4.4.0, where a NULL random-effect design
  # of sigma once read as a term and switched the check off
  ns <- asNamespace("frmtmb")
  old_ncol <- new.env(parent = ns)
  old_ncol$NCOL <- function(x) if (is.null(x)) 1L else base::NCOL(x)
  with_old_ncol <- function(f) {
    environment(f) <- old_ncol
    f
  }
  set.seed(3)
  n <- 60
  d <- data.frame(x = rnorm(n), x2 = rep(c(0, 1), length.out = n),
                  obs = factor(seq_len(n)), g1 = factor("a"))
  d$y <- 1 + d$x + rnorm(n)
  fr <- cert_conds(frm(bf(y ~ x + (1 | obs), sigma ~ x2), data = d,
                       dry_run = "frame"))$value
  bk <- fr$re_blocks[[1L]]
  lp <- fr$linpreds[[bk$components[[1L]]$lp_key]]
  expect_null(fr$linpreds[[ns$linpred_key(lp$resp, "sigma")]]$Z)
  expect_true(ns$olre_confounded(fr, lp))
  expect_true(with_old_ncol(ns$olre_confounded)(fr, lp))
  fr <- cert_conds(frm(bf(y ~ a + b, a ~ 1, b ~ 0 + (1 | g1), nl = TRUE),
                       data = d, dry_run = "frame"))$value
  bk <- fr$re_blocks[[1L]]
  lp <- fr$linpreds[[bk$components[[1L]]$lp_key]]
  # cannot fail: the one NULL design (mu's) is skipped before NCOL()
  expect_identical(ns$nlev1_body_partner(fr, lp, bk), "a")
  expect_identical(with_old_ncol(ns$nlev1_body_partner)(fr, lp, bk), "a")
})

test_that("a one-level term is lost where the formula adds another nlpar", {
  nlev <- "has a single level"
  set.seed(4)
  n <- 200
  d <- data.frame(x = rnorm(n), g1 = factor("a"),
                  f = factor(rep(c("p", "q"), length.out = n)))
  d$y <- 1.7 + rnorm(n, 0, 0.6)
  d$ye <- exp(0.5 + 0.1 * d$x) + rnorm(n, 0, 0.3)
  # the formula reads a and b only through a + b, and the fixed design
  # of a holds the one level's column: the shift is a's
  for (fo in list(bf(y ~ a + b, a ~ 1, b ~ 0 + (1 | g1), nl = TRUE),
                  bf(y ~ a + b, a ~ 0 + f, b ~ 0 + (1 | g1), nl = TRUE),
                  bf(ye ~ exp(a + b), a ~ 1 + x, b ~ 0 + (1 | g1),
                     nl = TRUE))) {
    r <- cert_conds(frm(fo, data = d))
    msgs <- vapply(r$warnings, conditionMessage, "")
    expect_true(any(grepl(nlev, msgs, fixed = TRUE)))
    expect_true(any(grepl("nlpar 'a'", msgs, fixed = TRUE)))
    expect_identical(r$value$cert$reasons$nlev_1$pars, "sd_g1__b_Intercept")
  }
  # under b * x, or where a has no constant, the one shift is estimated
  d$y_slope <- 1 + 0.7 * d$x + rnorm(n, 0, 0.6)
  for (fo in list(bf(y_slope ~ a + b * x, a ~ 1, b ~ 0 + (1 | g1),
                     nl = TRUE),
                  bf(y ~ a + b, a ~ 0 + x, b ~ 0 + (1 | g1), nl = TRUE))) {
    r <- cert_conds(frm(fo, data = d))
    msgs <- vapply(r$warnings, conditionMessage, "")
    expect_false(any(grepl(nlev, msgs, fixed = TRUE)))
    expect_false("nlev_1" %in% names(r$value$cert$reasons))
  }
})

test_that("a structure, a prior end and a failed flat test are recorded", {
  # check_re_structure() runs before the fit; its verdicts join the
  # fit's. As plain warnings they left the fits "certified"
  set.seed(1)
  x <- rnorm(120)
  d <- data.frame(y = 1 + x + rnorm(120) + rnorm(120), x = x,
                  obs = factor(seq_len(120)), g = factor("a"))
  fit <- suppressWarnings(frm(y ~ x + (1 | obs), data = d))
  expect_identical(fit$cert$level, "se")
  expect_identical(names(fit$cert$reasons), "olre")
  expect_setequal(fit$cert$reasons$olre$pars,
                  c("sd_obs__Intercept", "sigma_(Intercept)"))
  # a variance a single level collapses to zero: an edge
  fit <- suppressWarnings(frm(y ~ x + (1 | g), data = d))
  expect_identical(fit$cert$level, "edge")
  expect_identical(names(fit$cert$reasons), "nlev_1")
  expect_identical(fit$cert$reasons$nlev_1$pars, "sd_g__Intercept")
  # with no fit to take it, the verdict is said at once
  expect_warning(frm(y ~ x + (1 | g), data = d, dry_run = "frame"),
                 class = "frmtmb_cert_edge")
  # a MAP fit at a local mode of a posterior with no maximum: short, of
  # the class it had
  set.seed(1)
  d3 <- data.frame(x = rnorm(150), z = rnorm(150))
  d3$y <- 1 + 0.4 * d3$x - 0.3 * d3$z + rnorm(150, sd = 0.7)
  w <- NULL
  fit <- withCallingHandlers(
    frm(y ~ x + z, data = d3,
        prior = set_prior("gamma(0.5, 1)", class = "b", coef = "x",
                          lb = 0)),
    warning = function(c) {
      w <<- c
      invokeRestart("muffleWarning")
    })
  expect_s3_class(w, "frmtmb_prior_unbounded_local")
  expect_s3_class(w, "frmtmb_cert_short")
  expect_identical(fit$cert$level, "short")
  expect_identical(names(fit$cert$reasons), "prior_unbounded_local")
  expect_length(fit$cert$reasons$prior_unbounded_local$pars, 0L)
  # a flat test that fails leaves its error in the evidence
  testthat::local_mocked_bindings(
    cert_flat_check = function(...) stop("no reading here"),
    .package = "frmtmb")
  fit <- frm(y ~ x + z, data = d3)
  expect_identical(fit$cert$level, "certified")
  expect_identical(fit$cert$evidence$flat$error, "no reading here")
  expect_output(print(fit$cert), "flat test failed (no reading here)",
                fixed = TRUE)
})
