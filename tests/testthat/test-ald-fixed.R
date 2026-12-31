# asym_laplace() fits without random effects: the Hessian standard error is
# refused by name, the fit stops at
# the exact quantile regression solution and says nothing about its
# convergence there, a stop the proof does not cover still warns, and a
# response whose every row is censored on one side has no estimate.

# every warning and message of `expr`, by class
ald_conds <- function(expr) {
  w <- list()
  m <- list()
  v <- withCallingHandlers(expr, warning = function(x) {
    w[[length(w) + 1L]] <<- x
    invokeRestart("muffleWarning")
  }, message = function(x) {
    m[[length(m) + 1L]] <<- x
    invokeRestart("muffleMessage")
  })
  list(value = v, warnings = w, messages = m,
       # each warning's first certificate reason (or class), and every
       # reason of them all
       wclass = vapply(w, function(x) cond_names(x)[1L], ""),
       wnames = unlist(lapply(w, cond_names)))
}

# the asymmetric Laplace log-likelihood at the fit's sigma and quantile,
# with the location coefficients `b`
ald_ll_at <- function(fit, b, X, y) {
  dp <- frmtmb:::eval_dpars(fit)[[1L]]
  r <- y - drop(X %*% b)
  p <- dp$quantile
  sum(log(p) + log1p(-p) - log(dp$sigma) - r * (p - (r < 0)) / dp$sigma)
}

ald_data <- function(seed, n = 100) {
  set.seed(seed)
  d <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(n)
  d
}

test_that("the Hessian standard error is refused by name", {
  d <- ald_data(5)
  r <- ald_conds(frm(y ~ x, family = asym_laplace(), data = d))
  f <- r$value
  # one warning, the refusal; no convergence warning at the exact
  # solution
  expect_identical(r$wclass, "ald_no_se")
  expect_match(conditionMessage(r$warnings[[1L]]),
               "linear in mu on each side of its mode", fixed = TRUE)
  expect_match(conditionMessage(r$warnings[[1L]]), "frm_bootstrap()",
               fixed = TRUE)
  lost <- sdr_of(f)$se_lost
  expect_identical(sort(names(lost)), sort(frmtmb:::outer_par_names(f)))
  expect_true(all(lost == "kink"))
  # every reader agrees: NaN, and the reason in words
  s <- summary(f)
  expect_true(all(is.nan(s$fixed[, "Est.Error"])))
  expect_match(paste(s$se_lost, collapse = " "),
               "no Hessian standard error, by design", fixed = TRUE)
  expect_true(all(is.nan(vcov(f))))
  ci <- confint(f)
  expect_true(all(is.nan(ci[, "lwr"])))
  ft <- allow_warnings(stats::fitted(f), "no Hessian standard error by design",
                       require = "no Hessian standard error by design")
  expect_true(all(is.nan(ft[, "Est.Error"])))
  out <- gsub("\\s+", " ", paste(utils::capture.output(diagnose(f)),
                                 collapse = " "))
  expect_match(out, "exact quantile regression solution", fixed = TRUE)
  expect_match(out, "no Hessian standard error, by design", fixed = TRUE)
  # under check_se the refusal is silent or an error, by its class
  r2 <- ald_conds(frm(y ~ x, family = asym_laplace(), data = d,
                      control = frmtmb_control(check_se = "ignore")))
  expect_length(r2$warnings, 0L)
  expect_error(frm(y ~ x, family = asym_laplace(), data = d,
                   control = frmtmb_control(check_se = "stop")),
               class = "frmtmb_ald_no_se")
})

test_that("the fit is the exact quantile regression solution", {
  skip_if_not_installed("quantreg")
  # the 4982 cases: gaussian data, a fixed quantile, asymmetric Laplace
  # data; quantreg::rq() at the fit's own quantile
  d <- ald_data(5)
  set.seed(43)
  da <- data.frame(x = stats::rnorm(160))
  da$y <- brms::rasym_laplace(160, 1 + 0.5 * da$x, 1, 0.3)
  cases <- list(list(fo = y ~ x, d = d),
                list(fo = bf(y ~ x, quantile = 0.5), d = d),
                list(fo = y ~ x, d = da))
  for (k in seq_along(cases)) {
    cs <- cases[[k]]
    r <- ald_conds(frm(cs$fo, family = asym_laplace(), data = cs$d))
    f <- r$value
    expect_identical(r$wclass, "ald_no_se", info = paste(k))
    expect_identical(f$opt$convergence, 0L, info = paste(k))
    expect_true(isTRUE(f$opt$ald_cert$ok), info = paste(k))
    p <- frmtmb:::eval_dpars(f)[[1L]]$quantile[1L]
    rq <- quantreg::rq(y ~ x, tau = p, data = cs$d)
    X <- stats::model.matrix(~x, cs$d)
    b <- frmtmb:::fixef_by_dpar(f)$mu
    l_fit <- ald_ll_at(f, b, X, cs$d$y)
    l_rq <- ald_ll_at(f, stats::coef(rq), X, cs$d$y)
    # rq's objective is not above the fit's, to rounding of the sum
    expect_lte((l_rq - l_fit) / abs(l_fit), 1e-13, label = paste(k))
    expect_lte(max(abs(b - stats::coef(rq))) / max(abs(stats::coef(rq))),
               1e-8, label = paste(k))
  }
})

test_that("the proof holds on every rounding of the data", {
  skip_on_cran()
  d0 <- ald_data(5, 60)
  set.seed(109)
  dt <- data.frame(x = sample(0:2, 60, TRUE))
  dt$y0 <- stats::rpois(60, 3 + dt$x)
  for (k in 0:20) {
    d <- d0
    d$y <- d0$y * (1 + 2e-15 * k)
    r <- ald_conds(frm(y ~ x, family = asym_laplace(), data = d))
    expect_identical(r$wclass, "ald_no_se", info = paste(k))
    expect_true(isTRUE(r$value$opt$ald_cert$global), info = paste(k))
    # tied data, where the vertex is degenerate
    dt$y <- dt$y0 * (1 + 2e-15 * k)
    r <- ald_conds(frm(bf(y ~ x, quantile = 0.5), family = asym_laplace(),
                       data = dt))
    expect_identical(r$wclass, "ald_no_se", info = paste("ties", k))
    expect_true(isTRUE(r$value$opt$ald_cert$global), info = paste("ties", k))
  }
})

test_that("an estimated quantile is searched for the highest maximum", {
  skip_if_not_installed("quantreg")
  # design B, seed 109:
  # the first proved maximum is at quantile 0.4197, logLik
  # -137.159; the highest, from the quantile process, is at 0.7247,
  # -134.506, and the fit used to stop at the first with code 0
  set.seed(2109)
  d <- data.frame(x = stats::rnorm(100))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(100)
  r <- ald_conds(frm(y ~ x, family = asym_laplace(), data = d))
  f <- r$value
  expect_identical(r$wclass, "ald_no_se")
  expect_identical(f$opt$convergence, 0L)
  expect_true(isTRUE(f$opt$ald_cert$global))
  # the highest maximum over every solution of the quantile process
  pr <- suppressWarnings(quantreg::rq(y ~ x, tau = -1, data = d))
  taus <- pr$sol[1L, ]
  B <- pr$sol[-(1:3), , drop = FALSE]
  X <- stats::model.matrix(~x, d)
  top <- -Inf
  for (j in seq_len(ncol(B))) {
    lo <- max(taus[j], 1e-9)
    hi <- min(if (j < ncol(B)) taus[j + 1L] else 1, 1 - 1e-9)
    if (hi <= lo) next
    rr <- d$y - drop(X %*% B[, j])
    prof <- function(p) {
      100 * (log(p) + log1p(-p) - log(sum(rr * (p - (rr < 0))) / 100) - 1)
    }
    top <- max(top, stats::optimize(prof, c(lo, hi), maximum = TRUE,
                                    tol = 1e-12)$objective)
  }
  ll <- as.numeric(logLik(f))
  expect_lte((top - ll) / abs(ll), 1e-10)
  expect_gt(frmtmb:::eval_dpars(f)[[1L]]$quantile[1L], 0.7)
})

# the highest log-likelihood of `bf(y ~ x, sigma ~ z)` that alternating
# maximization reaches from `starts` (rows: the quantile, or NA for the
# fixed `p`, and sigma's slope): quantreg's exact solution at the scale
# and quantile held, then BFGS on those
ald_alt_best <- function(d, starts, p = NULL) {
  X <- cbind(1, d$x)
  Z <- cbind(1, d$z)
  ll_of <- function(b, t) {
    q <- if (is.null(p)) stats::plogis(t[3L]) else p
    s <- exp(drop(Z %*% t[1:2]))
    r <- d$y - drop(X %*% b)
    sum(log(q) + log1p(-q) - log(s) - r * (q - (r < 0)) / s)
  }
  best <- -Inf
  for (k in seq_len(nrow(starts))) {
    t <- c(0, starts[k, 2L], if (is.null(p)) stats::qlogis(starts[k, 1L]))
    cur <- -Inf
    for (it in 1:200) {
      q <- if (is.null(p)) stats::plogis(t[3L]) else p
      b <- suppressWarnings(quantreg::rq.wfit(
        X, d$y, tau = q, weights = exp(-drop(Z %*% t[1:2])),
        method = "br"))$coefficients
      o <- stats::optim(t, function(u) -ll_of(b, u), method = "BFGS",
                        control = list(reltol = 1e-14, maxit = 2000))
      t <- o$par
      new <- ll_of(b, t)
      done <- abs(new - cur) <= 1e-12 * abs(new)
      cur <- new
      if (done) break
    }
    best <- max(best, cur)
  }
  best
}

test_that("a scale model sigma ~ z is searched for the highest maximum", {
  skip_on_cran()
  skip_if_not_installed("quantreg")
  # the multi-start designs H2 (seed 12, quantile 0.2, sd
  # exp(1.2 z)) and D (seed 7, the quantile estimated): on 0.84.0 the
  # fits stopped 0.153 and 0.394 below a multi-start maximum, as local
  # maxima with code 1 and the ald_local reason
  set.seed(4012)
  d <- data.frame(x = stats::rnorm(200), z = stats::rnorm(200))
  d$y <- 1 + 0.5 * d$x + exp(1.2 * d$z) * stats::rnorm(200)
  r <- ald_conds(frm(bf(y ~ x, sigma ~ z, quantile = 0.2),
                     family = asym_laplace(), data = d))
  f <- r$value
  expect_identical(r$wclass, "ald_no_se")
  expect_identical(f$opt$convergence, 0L)
  expect_true(isTRUE(f$opt$ald_cert$global))
  ll <- as.numeric(logLik(f))
  ref <- ald_alt_best(d, cbind(NA, c(-1, 0, 1, 2)), p = 0.2)
  expect_lte((ref - ll) / abs(ll), 1e-10)
  set.seed(4007)
  d <- data.frame(x = stats::rnorm(200), z = stats::rnorm(200))
  d$y <- 1 + 0.5 * d$x + exp(0.4 * d$z) * stats::rnorm(200)
  r <- ald_conds(frm(bf(y ~ x, sigma ~ z), family = asym_laplace(),
                     data = d))
  f <- r$value
  expect_identical(r$wclass, "ald_no_se")
  expect_identical(f$opt$convergence, 0L)
  expect_true(isTRUE(f$opt$ald_cert$global))
  ll <- as.numeric(logLik(f))
  ref <- ald_alt_best(d, cbind(c(0.3, 0.5, 0.7), 0))
  expect_lte((ref - ll) / abs(ll), 1e-10)
})

test_that("the scale model's search holds on every rounding", {
  skip_on_cran()
  set.seed(4012)
  d <- data.frame(x = stats::rnorm(200), z = stats::rnorm(200))
  y0 <- 1 + 0.5 * d$x + exp(1.2 * d$z) * stats::rnorm(200)
  lls <- numeric(0)
  for (k in 0:20) {
    d$y <- y0 * (1 + 2e-15 * k)
    r <- ald_conds(frm(bf(y ~ x, sigma ~ z, quantile = 0.2),
                       family = asym_laplace(), data = d))
    expect_identical(r$wclass, "ald_no_se", info = paste(k))
    expect_true(isTRUE(r$value$opt$ald_cert$global), info = paste(k))
    lls <- c(lls, as.numeric(logLik(r$value)))
  }
  # every rounding reaches the same maximum
  expect_lte(diff(range(lls)) / abs(lls[1L]), 1e-10)
})

# the highest profile log-likelihood of `bf(y ~ x, quantile ~ z)` with a
# constant sigma that Nelder-Mead reaches in the quantile model's two
# coefficients from a grid of starts, the location from quantreg's exact
# solution at a quantile per row (an extra row carries the linear term
# of the check function, so the median fit is that solution)
ald_qmodel_ref <- function(d) {
  X <- cbind(1, d$x)
  n <- nrow(d)
  prof <- function(cf) {
    e <- cf[1L] + cf[2L] * d$z
    p <- stats::plogis(e)
    cc <- colSums((2 * p - 1) * X)
    M <- 1e4 * (1 + max(abs(d$y)))
    b <- suppressWarnings(quantreg::rq.wfit(rbind(X, cc), c(d$y, M),
                                            tau = 0.5,
                                            weights = rep(1, n + 1L),
                                            method = "br"))
    r <- d$y - drop(X %*% b$coefficients)
    S <- sum(p * pmax(r, 0) + stats::plogis(-e) * pmax(-r, 0))
    sum(stats::plogis(e, log.p = TRUE) + stats::plogis(-e, log.p = TRUE)) -
      n * log(S / n) - n
  }
  best <- -Inf
  for (q0 in c(0.2, 0.35, 0.5, 0.65, 0.8)) for (sl in c(-1, 0, 1)) {
    o <- stats::optim(c(stats::qlogis(q0), sl), prof,
                      control = list(fnscale = -1, reltol = 1e-12,
                                     maxit = 500))
    best <- max(best, o$value)
  }
  best
}

test_that("a quantile model is searched for the highest maximum", {
  skip_on_cran()
  skip_if_not_installed("quantreg")
  # y = 1 + x / 2 + N(0, 1) with quantile ~ z: the first proved maximum
  # is 1.885 below the highest; a local fit without the search stays
  # there with code 1 and the ald_local reason
  set.seed(5018)
  d <- data.frame(x = stats::rnorm(200), z = stats::rnorm(200))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(200)
  r <- ald_conds(frm(bf(y ~ x, quantile ~ z), family = asym_laplace(),
                     data = d))
  expect_identical(r$wclass, "ald_no_se")
  expect_identical(r$value$opt$convergence, 0L)
  expect_true(isTRUE(r$value$opt$ald_cert$global))
  ll <- as.numeric(logLik(r$value))
  expect_lte((ald_qmodel_ref(d) - ll) / abs(ll), 1e-9)
  # the guard's absent case: on seed 1 the first proved maximum is the
  # highest, and the fit stays there
  set.seed(5001)
  d <- data.frame(x = stats::rnorm(200), z = stats::rnorm(200))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(200)
  r <- ald_conds(frm(bf(y ~ x, quantile ~ z), family = asym_laplace(),
                     data = d))
  expect_identical(r$wclass, "ald_no_se")
  expect_true(isTRUE(r$value$opt$ald_cert$global))
  ll <- as.numeric(logLik(r$value))
  expect_lte(abs(ald_qmodel_ref(d) - ll) / abs(ll), 1e-9)
})

# y ~ x with quantile ~ z on 200 rows of skewed errors
ald_skew_data <- function(seed, err) {
  set.seed(seed)
  d <- data.frame(x = stats::rnorm(200), z = stats::rnorm(200))
  d$y <- 1 + 0.5 * d$x + err(200)
  d
}

test_that("a quantile model on skewed errors is searched to its end", {
  skip_on_cran()
  # log-normal errors: the highest maximum is at quantiles of 0.01 to
  # 0.04, 1.96 above the local fit and outside a box of half-width 3,
  # where the corner strips next to the box did not close
  d <- ald_skew_data(70301, function(n) exp(stats::rnorm(n)))
  fo <- bf(y ~ x, quantile ~ z)
  r <- ald_conds(frm(fo, family = asym_laplace(), data = d))
  expect_identical(r$wclass, "ald_no_se")
  expect_true(isTRUE(r$value$opt$ald_cert$global))
  ll <- as.numeric(logLik(r$value))
  # the local run alone: a work cap of one linear program
  withr::with_options(list(frmtmb.ald_scale_work = 1), {
    r0 <- ald_conds(frm(fo, family = asym_laplace(), data = d))
  })
  expect_false(isTRUE(r0$value$opt$ald_cert$global))
  expect_gt(ll - as.numeric(logLik(r0$value)), 1.9)
  # chi-square errors: the profile rises as every quantile goes to 0, so
  # the likelihood has no maximum, and the fit says so, at the highest
  # point the search read
  d <- ald_skew_data(70601, function(n) stats::rchisq(n, 3))
  r <- ald_conds(frm(fo, family = asym_laplace(), data = d))
  expect_false(isTRUE(r$value$opt$ald_cert$global))
  expect_false(identical(r$value$opt$convergence, 0L))
  w <- r$warnings[vapply(r$warnings, cert_has_reason, NA, "ald_local")][[1L]]
  expect_match(conditionMessage(w), "has no maximum", fixed = TRUE)
  expect_match(conditionMessage(w), "goes to 0", fixed = TRUE)
  expect_no_match(conditionMessage(w), "work cap", fixed = TRUE)
})

# the state ald_qmodel_search() hands its bounds, with rows at `lam` of the
# way between the quantile model's two ends
ald_qm_state <- function(x, y, lam, w = rep(1, length(y))) {
  list2env(list(X = cbind(1, x), y = y, w = w, W = sum(w), lam = lam,
                n = length(y), b0 = c(stats::median(y), 0), h0 = NULL,
                evals = 0L))
}

test_that("the quantile model's bound is above the profile on its box", {
  skip_on_cran()
  set.seed(1130)
  errs <- list(stats::rnorm, stats::rexp, function(n) stats::rt(n, 1.5),
               function(n) round(2 * stats::rnorm(n)))
  for (it in 1:120) {
    n <- c(12L, 40L, 200L)[it %% 3L + 1L]
    # a heavy tail puts one row at an end of the box and the rest together
    lam <- if (it %% 2L) stats::runif(n) else stats::rt(n, 1.5)
    lam <- (lam - min(lam)) / diff(range(lam))
    st <- ald_qm_state(stats::rnorm(n), errs[[it %% 4L + 1L]](n), lam,
                       if (it %% 5L) rep(1, n) else sample(3L, n, TRUE))
    cen <- stats::rnorm(2L, 0, c(1, 5, 15)[it %% 3L + 1L])
    size <- 10^stats::runif(1L, -3, 1)
    u <- stats::rnorm(2L) * size
    v <- stats::rnorm(2L) * size * stats::runif(1L)
    V <- rbind(cen - u - v, cen + u - v, cen + u + v, cen - u + v)
    prof <- function(s) {
      q <- cen + s[1L] * u + s[2L] * v
      frmtmb:::ald_qm_prof(st, q[1L], q[2L])$value
    }
    S <- rbind(c(0, 0), expand.grid(c(-1, 1), c(-1, 1)),
               matrix(stats::runif(12L, -1, 1), ncol = 2L,
                      dimnames = list(NULL, c("Var1", "Var2"))))
    f <- unlist(apply(as.matrix(S), 1L, prof))
    slack <- 1e-8 * (1 + abs(max(f)))
    # a low cut takes the first bound that stops, a high one reads all
    for (cut in c(-1e300, 1e300)) {
      b <- frmtmb:::ald_qm_box_ub(st, V, cut)
      expect_gte(b$ub, max(f) - slack)
      if (!is.null(b$at)) expect_lte(b$at, f[[1L]] + slack)
    }
  }
})

test_that("the scale search's least sum is below every slope's", {
  skip_on_cran()
  set.seed(1131)
  for (it in 1:30) {
    n <- c(40L, 150L)[it %% 2L + 1L]
    x <- stats::rnorm(n)
    z <- if (it %% 3L) stats::rnorm(n) else stats::rt(n, 1.5)
    z <- z - mean(z)
    y <- if (it %% 4L) stats::rnorm(n) else stats::rexp(n)
    p <- stats::runif(1L, 0.05, 0.95)
    blk <- list(X = cbind(1, x), y = y, w = rep(1, n))
    s <- frmtmb:::ald_scale_search(blk, z, p, 0, c(stats::median(y), 0),
                                   2e-5)
    expect_true(s$proved)
    g <- s$g + c(-1, 1) %o% 10^seq(-6, 1, by = 0.25) / max(abs(z))
    at <- vapply(as.vector(g), function(g) {
      a <- exp(-g * z)
      v <- frmtmb:::ald_vertex_try(blk$X, y, a / max(a), rep(p, n), s$b)
      log(v$S) + log(max(a))
    }, 0)
    expect_gte(min(at), s$logS - 2.1e-5 / n)
  }
})

test_that("the searches settle in few linear programs, on every rounding", {
  skip_on_cran()
  set.seed(5001)
  d <- data.frame(x = stats::rnorm(200), z = stats::rnorm(200))
  y0 <- 1 + 0.5 * d$x + stats::rnorm(200)
  ys <- 1 + 0.5 * d$x + exp(0.4 * d$z) * (y0 - 1 - 0.5 * d$x)
  for (k in 0:4) {
    # about 920 and 500 of them; 3300 and 1600 with bounds of first order
    # and boxes along the model's two ends
    d$y <- y0 * (1 + 2e-15 * k)
    r <- ald_conds(frm(bf(y ~ x, quantile ~ z), family = asym_laplace(),
                       data = d))
    expect_true(isTRUE(r$value$opt$ald_cert$global))
    expect_lt(r$value$opt$ald_cert$search$evals, 1500)
    # a proved highest maximum needs no other starts
    expect_null(r$value$cache$cert_starts)
    d$y <- ys * (1 + 2e-15 * k)
    r <- ald_conds(frm(bf(y ~ x, sigma ~ z), family = asym_laplace(),
                       data = d))
    expect_true(isTRUE(r$value$opt$ald_cert$global))
    expect_lt(r$value$opt$ald_cert$search$evals, 900)
  }
})

test_that("a local run deep in a corner does not hold up the search", {
  skip_on_cran()
  # exponential errors, no maximum: a first box drawn around the local
  # run's point, 21 out, ran to the work cap
  set.seed(5008)
  x <- stats::rnorm(200)
  z <- stats::rnorm(200)
  y <- 1 + 0.5 * x + stats::rexp(200)
  lam <- (z - min(z)) / diff(range(z))
  for (k in 0:4) {
    blk <- list(X = cbind(1, x), y = y * (1 + 2e-15 * k), w = rep(1, 200))
    s <- frmtmb:::ald_qmodel_search(blk, list(lam = lam), -21.3, -21.2,
                                    c(1, 0.5), 2e-5)
    expect_identical(s$nomax, -1L)
    expect_false(s$capped)
  }
})

test_that("a quantile model the search does not read is a local maximum", {
  set.seed(5018)
  d <- data.frame(x = stats::rnorm(200), z = stats::rnorm(200))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(200)
  # two terms
  r <- ald_conds(frm(bf(y ~ x, quantile ~ z + x), family = asym_laplace(),
                     data = d))
  expect_setequal(r$wnames, c("ald_local", "ald_no_se"))
  expect_false(identical(r$value$opt$convergence, 0L))
  expect_false(isTRUE(r$value$opt$ald_cert$global))
  w <- r$warnings[vapply(r$warnings, cert_has_reason, NA, "ald_local")][[1L]]
  expect_match(conditionMessage(w), "Fix the quantile", fixed = TRUE)
  # a bound on the model
  r <- ald_conds(frm(bf(y ~ x, quantile ~ z), family = asym_laplace(),
                     data = d,
                     prior = set_prior("", class = "b", coef = "z",
                                       dpar = "quantile", lb = -1, ub = 1)))
  expect_false(isTRUE(r$value$opt$ald_cert$global))
  w <- r$warnings[vapply(r$warnings, cert_has_reason, NA, "ald_local")][[1L]]
  expect_match(conditionMessage(w), "a bound on the quantile model",
               fixed = TRUE)
  # the work cap
  withr::local_options(frmtmb.ald_scale_work = 1e4)
  r <- ald_conds(frm(bf(y ~ x, quantile ~ z), family = asym_laplace(),
                     data = d))
  expect_false(isTRUE(r$value$opt$ald_cert$global))
  w <- r$warnings[vapply(r$warnings, cert_has_reason, NA, "ald_local")][[1L]]
  expect_match(conditionMessage(w), "search over the quantile model",
               fixed = TRUE)
  expect_match(conditionMessage(w), "work cap", fixed = TRUE)
})

test_that("a scale model with two terms is a local maximum, and says so", {
  set.seed(4007)
  d <- data.frame(x = stats::rnorm(200), z = stats::rnorm(200))
  d$y <- 1 + 0.5 * d$x + exp(0.4 * d$z) * stats::rnorm(200)
  r <- ald_conds(frm(bf(y ~ x, sigma ~ z + x, quantile = 0.5),
                     family = asym_laplace(), data = d))
  expect_setequal(r$wnames, c("ald_local", "ald_no_se"))
  expect_false(isTRUE(r$value$opt$ald_cert$global))
  w <- r$warnings[vapply(r$warnings, cert_has_reason, NA, "ald_local")][[1L]]
  expect_match(conditionMessage(w), "one term on the log link", fixed = TRUE)
})

test_that("a profile interval is refused for a refused parameter", {
  d <- ald_data(5)
  f <- allow_warnings(frm(y ~ x, family = asym_laplace(), data = d),
                      "no Hessian standard error")
  expect_error(confint(f, parm = "x", method = "profile"),
               class = "frmtmb_ald_no_se")
  expect_error(confint(f, parm = "x", method = "uniroot"),
               class = "frmtmb_ald_no_se")
})

test_that("distributional and zero-inflated fits are covered", {
  d <- ald_data(7, 150)
  d$y <- d$y * exp(0.3 * d$z)
  r <- ald_conds(frm(bf(y ~ x, sigma ~ z, quantile ~ z),
                     family = asym_laplace(), data = d))
  expect_setequal(r$wnames, c("ald_local", "ald_no_se"))
  expect_true(isTRUE(r$value$opt$ald_cert$ok))
  expect_true(all(sdr_of(r$value)$se_lost == "kink"))
  expect_length(sdr_of(r$value)$se_lost, 6L)
  # zi reads only the zero rows: its coefficients keep the standard
  # errors of their own block, a logistic regression on the zeros
  set.seed(9)
  dz <- data.frame(x = stats::rnorm(200))
  dz$y <- ifelse(stats::runif(200) < stats::plogis(-1.5 + dz$x), 0,
                 brms::rasym_laplace(200, 1 + 0.5 * dz$x, 1, 0.5))
  r <- ald_conds(frm(bf(y ~ x, zi ~ x), family = zero_inflated_asym_laplace(),
                     data = dz))
  f <- r$value
  expect_identical(r$wclass, "ald_no_se")
  lost <- sdr_of(f)$se_lost
  expect_setequal(names(lost), c("(Intercept)", "x", "sigma_(Intercept)",
                                 "quantile_(Intercept)"))
  se <- sqrt(diag(sdr_of(f)$cov.fixed))
  zi <- grepl("^zi_", frmtmb:::outer_par_names(f))
  expect_true(all(is.finite(se[zi]) & se[zi] > 0))
  g <- stats::glm(I(y == 0) ~ x, family = stats::binomial(), data = dz)
  ratio <- se[zi] / sqrt(diag(stats::vcov(g)))
  expect_lt(max(abs(ratio - 1)), 1e-4)
})

test_that("a stop the proof does not cover still warns", {
  d <- ald_data(5)
  # a stop held short (three iterations), from which the exact solution
  # is higher. The start check, which would leave the stop, is off
  ctl <- frmtmb_control(optCtrl = list(iter.max = 3), restarts = 0,
                        starts = 0)
  ok <- ald_conds(frm(y ~ x, family = asym_laplace(), data = d,
                      control = ctl))
  expect_identical(ok$wclass, "ald_no_se")
  # the vertex search taken away: the optimizer's own stop keeps its
  # convergence warnings beside the refusal
  testthat::local_mocked_bindings(ald_vertex = function(...) NULL,
                                  .package = "frmtmb")
  r <- ald_conds(frm(y ~ x, family = asym_laplace(), data = d,
                     control = ctl))
  f <- r$value
  expect_false(isTRUE(f$opt$ald_cert$ok))
  expect_gt((as.numeric(logLik(ok$value)) - as.numeric(logLik(f))) /
              abs(as.numeric(logLik(f))), 1e-6)
  expect_true(any(r$wnames %in% c("code", "gradient")))
  expect_true("ald_no_se" %in% r$wnames)
  code <- r$warnings[vapply(r$warnings, cert_has_reason, NA, "code")]
  for (w in code) {
    expect_match(conditionMessage(w), "quantile regression's optimum failed",
                 fixed = TRUE)
  }
})

test_that("a censored row, another link or a random effect is not proved", {
  d <- ald_data(5)
  d$cy <- ifelse(d$y > 2, "right", "none")
  d$yc <- pmin(d$y, 2)
  r <- ald_conds(frm(yc | cens(cy) ~ x, family = asym_laplace(), data = d))
  # censored rows read curved tail probabilities: no proof, the
  # refusal still applies (the exact rows' kinks)
  expect_false(isTRUE(r$value$opt$ald_cert$ok))
  expect_match(r$value$opt$ald_cert$why, "censored", fixed = TRUE)
  expect_true("ald_no_se" %in% r$wnames)
  # a random effect outside mu: the outer Hessian is the Laplace
  # marginal's, which the refusal by name does not cover
  d$g <- factor(rep(1:10, 10))
  f <- allow_warnings(frm(bf(y ~ x, sigma ~ (1 | g)),
                          family = asym_laplace(), data = d),
                      c("did not report convergence", "Large maximum",
                        "Standard errors are not", "Boundary"))
  expect_null(f$opt$ald_cert)
  expect_false(any(sdr_of(f)$se_lost == "kink"))
  # the guard's absent case: a gaussian fit is untouched
  r <- ald_conds(frm(y ~ x, family = gaussian(), data = d))
  expect_length(r$warnings, 0L)
  expect_null(r$value$opt$ald_cert)
})

test_that("every row censored on one side has no estimate", {
  # 80 rows right censored at
  # their minimum, with and without a group term
  set.seed(20261021)
  n <- 80
  d <- data.frame(x = stats::rnorm(n), g4 = factor(rep(1:20, each = 4)))
  d$ya <- 1 + 0.5 * d$x + stats::rnorm(n)
  d$ca <- "right"
  d$yac <- rep(min(d$ya), n)
  for (fo in list(yac | cens(ca) ~ x, yac | cens(ca) ~ x + (1 | g4))) {
    r <- ald_conds(frm(fo, family = asym_laplace(), data = d))
    sep <- r$warnings[vapply(r$warnings, cert_has_reason, NA, "separation")]
    expect_length(sep, 1L)
    expect_match(conditionMessage(sep[[1L]]),
                 "maximum likelihood estimates do not exist", fixed = TRUE)
    expect_false(any(r$wnames %in% c("code", "ald_no_se")))
    expect_true(all(sdr_of(r$value)$se_lost == "separation"))
  }
  # the guard's absent case: 72 of 80 censored, a finite estimate, and
  # the exact rows' refusal by name
  d$ca[1:8] <- "none"
  d$yac[1:8] <- d$ya[1:8] + abs(d$ya[1:8] - min(d$ya)) + 0.1
  r <- ald_conds(frm(yac | cens(ca) ~ x, family = asym_laplace(), data = d))
  expect_false("separation" %in% r$wnames)
  expect_true("ald_no_se" %in% r$wnames)
  expect_null(frmtmb:::ald_cens_sep(r$value))
})

test_that("a bound keeps the fit inside it, and the proof reads it", {
  # on design B seed 109,
  # whose highest maximum is at quantile 0.7247 (logit 0.968, log sigma
  # -1.267), a bound on the quantile's or sigma's intercept was crossed,
  # and the fit called "the highest maximum" outside it
  set.seed(2109)
  d <- data.frame(x = stats::rnorm(100))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(100)
  inside_box <- function(f) {
    bx <- f$cache$bounds
    np <- length(f$opt$par)
    all(f$opt$par >= rep_len(bx$lower %||% -Inf, np) &
          f$opt$par <= rep_len(bx$upper %||% Inf, np))
  }
  # a box on sigma beside an estimated quantile: the search reads the
  # clamped sigma. A binding lower and a binding upper end, on every
  # rounding, against the profile on a fine grid of quantiles
  y0 <- d$y
  X <- cbind(1, d$x)
  for (box in list(c(-1.1, 2), c(-9, -1.6))) {
    ll <- NULL
    for (k in 0:3) {
      d$y <- y0 * (1 + 2e-15 * k)
      r <- ald_conds(frm(bf(y ~ x, sigma ~ 1), family = asym_laplace(),
                         data = d,
                         prior = set_prior("", class = "Intercept",
                                           dpar = "sigma", lb = box[1L],
                                           ub = box[2L])))
      f <- r$value
      expect_true(inside_box(f))
      expect_true(isTRUE(f$opt$ald_cert$global))
      expect_identical(f$opt$convergence, 0L)
      expect_identical(r$wclass, "ald_no_se")
      ll <- c(ll, as.numeric(logLik(f)))
    }
    expect_lte(diff(range(ll)), 1e-9)
    prof <- vapply(seq(0.005, 0.995, by = 0.0025), function(p) {
      v <- frmtmb:::ald_vertex_try(X, y0, rep(1, 100), rep(p, 100),
                                   c(1, 0.5))
      s <- min(max(v$S / 100, exp(box[1L])), exp(box[2L]))
      100 * (log(p) + log1p(-p) - log(s)) - v$S / s
    }, 0)
    expect_lte(max(prof), ll[1L] + 2e-5)
    expect_gte(max(prof), ll[1L] - 0.1)
  }
  d$y <- y0
  # beside a scale model the search profiles sigma freely, so the fit is
  # local
  d$z <- rev(d$x)
  r <- ald_conds(frm(bf(y ~ x, sigma ~ z), family = asym_laplace(), data = d,
                     prior = set_prior("", class = "b", coef = "z",
                                       dpar = "sigma", lb = -2, ub = 2)))
  expect_true(inside_box(r$value))
  expect_false(isTRUE(r$value$opt$ald_cert$global))
  expect_false(identical(r$value$opt$convergence, 0L))
  expect_true("ald_local" %in% r$wnames)
  # a box on the quantile: the search runs over the box's quantiles, and
  # the fit is the highest maximum inside it
  r <- ald_conds(frm(bf(y ~ x, quantile ~ 1), family = asym_laplace(),
                     data = d,
                     prior = set_prior("", class = "Intercept",
                                       dpar = "quantile", lb = -2, ub = 0.3)))
  f <- r$value
  expect_true(inside_box(f))
  expect_true(isTRUE(f$opt$ald_cert$global))
  expect_identical(f$opt$convergence, 0L)
  expect_identical(r$wclass, "ald_no_se")
  expect_match(conditionMessage(r$warnings[[1L]]), "inside the bounds",
               fixed = TRUE)
  # a box on sigma with a fixed quantile keeps the concave proof
  r <- ald_conds(frm(bf(y ~ x, sigma ~ 1, quantile = 0.5),
                     family = asym_laplace(), data = d,
                     prior = set_prior("", class = "Intercept",
                                       dpar = "sigma", lb = -1.1, ub = 2)))
  expect_true(inside_box(r$value))
  expect_true(isTRUE(r$value$opt$ald_cert$global))
  expect_identical(r$wclass, "ald_no_se")
})

test_that("a binding bound is read at the bound", {
  # the box holds the quantile at its bound, where 0.84.0 warned
  # "Large maximum absolute gradient ... may not have converged"
  set.seed(8411)
  n <- 120
  d <- data.frame(x = stats::rnorm(n))
  d$y <- 0.5 + 0.8 * d$x + stats::rexp(n) - 1 + 0.3 * stats::rnorm(n)
  q0 <- -1.8558
  r <- ald_conds(frm(bf(y ~ x, quantile ~ 1), family = asym_laplace(),
                     data = d,
                     prior = set_prior("", class = "Intercept",
                                       dpar = "quantile", lb = q0 - 3,
                                       ub = q0 - 0.5)))
  f <- r$value
  expect_identical(r$wclass, "ald_no_se")
  expect_identical(f$opt$convergence, 0L)
  expect_true(isTRUE(f$opt$ald_cert$global))
  expect_true(isTRUE(f$opt$ald_cert$bound))
  pb <- frmtmb:::eval_dpars(f)[[1L]]$quantile[1L]
  # held at the upper bound itself
  expect_identical(sum(f$opt$par >= f$cache$bounds$upper), 1L)
  # the same likelihood as the fit at that fixed quantile, proved global
  ff <- allow_warnings(frm(bf(y ~ x, quantile = pb), family = asym_laplace(),
                           data = d), "no Hessian standard error")
  l1 <- as.numeric(logLik(f))
  l0 <- as.numeric(logLik(ff))
  expect_lte(abs(l1 - l0) / abs(l0), 1e-10)
  # a box that holds sigma with a fixed quantile: the concave case
  r <- ald_conds(frm(bf(y ~ x, quantile = 0.2, sigma ~ 1),
                     family = asym_laplace(), data = d,
                     prior = set_prior("", class = "Intercept",
                                       dpar = "sigma", lb = -1.5059,
                                       ub = 3)))
  expect_identical(r$wclass, "ald_no_se")
  expect_true(isTRUE(r$value$opt$ald_cert$global))
  expect_true(isTRUE(r$value$opt$ald_cert$bound))
  # with the quantile estimated: the search reads the box, and no generic
  # convergence warning
  r <- ald_conds(frm(bf(y ~ x, quantile ~ 1, sigma ~ 1),
                     family = asym_laplace(), data = d,
                     prior = set_prior("", class = "Intercept",
                                       dpar = "sigma", lb = -1.8059,
                                       ub = 3)))
  expect_identical(r$wclass, "ald_no_se")
  expect_true(isTRUE(r$value$opt$ald_cert$global))
  # the guard's absent case: a held parameter from which the likelihood
  # rises into the box is not proved
  fit <- r$value
  bx <- fit$cache$bounds
  j <- which(fit$opt$par <= rep_len(bx$lower, length(fit$opt$par)))
  expect_length(j, 1L)
  expect_null(frmtmb:::ald_held_ok(fit$obj, fit$opt$par, j, integer(0),
                                   1e-5))
  expect_match(frmtmb:::ald_held_ok(fit$obj, fit$opt$par, integer(0), j,
                                    1e-5),
               "rises from a bound", fixed = TRUE)
})

test_that("a constant sigma on another link keeps the proof", {
  d <- ald_data(5)
  fl <- allow_warnings(frm(bf(y ~ x, quantile = 0.5),
                           family = asym_laplace(), data = d),
                       "no Hessian standard error")
  r <- ald_conds(frm(bf(y ~ x, quantile = 0.5),
                     family = asym_laplace(link_sigma = "softplus"),
                     data = d))
  expect_identical(r$wclass, "ald_no_se")
  expect_identical(r$value$opt$convergence, 0L)
  expect_true(isTRUE(r$value$opt$ald_cert$global))
  l1 <- as.numeric(logLik(r$value))
  l0 <- as.numeric(logLik(fl))
  expect_lte(abs(l1 - l0) / abs(l0), 1e-10)
  # and an estimated quantile on the identity link is searched
  r <- ald_conds(frm(y ~ x, family = asym_laplace(link_quantile = "identity"),
                     data = d))
  expect_identical(r$wclass, "ald_no_se")
  expect_true(isTRUE(r$value$opt$ald_cert$global))
})

test_that("responses that share no parameter are proved one by one", {
  # each response alone is proved the highest
  # maximum, and the joint log-likelihood is their sum, but 0.84.0 read
  # one response only and warned the ald_local reason with code 1
  d <- ald_data(5)
  d$y2 <- d$y + stats::rnorm(nrow(d))
  r <- ald_conds(frm(bf(y ~ x) + bf(y2 ~ x) + set_rescor(FALSE),
                     family = asym_laplace(), data = d))
  expect_identical(r$wclass, "ald_no_se")
  expect_identical(r$value$opt$convergence, 0L)
  expect_true(isTRUE(r$value$opt$ald_cert$global))
  l1 <- allow_warnings(frm(y ~ x, family = asym_laplace(), data = d),
                       "no Hessian standard error")
  l2 <- allow_warnings(frm(y2 ~ x, family = asym_laplace(), data = d),
                       "no Hessian standard error")
  ls <- as.numeric(logLik(l1)) + as.numeric(logLik(l2))
  expect_lte(abs(as.numeric(logLik(r$value)) - ls) / abs(ls), 1e-10)
  # the guard's absent case: one response with a quantile model the
  # search does not read leaves the fit local, with its advice
  r <- ald_conds(frm(bf(y ~ x) + bf(y2 ~ x, quantile ~ z + x) +
                       set_rescor(FALSE), family = asym_laplace(), data = d))
  w <- r$warnings[vapply(r$warnings, cert_has_reason, NA, "ald_local")]
  expect_length(w, 1L)
  expect_false(isTRUE(r$value$opt$ald_cert$global))
  expect_match(conditionMessage(w[[1L]]), "Fix the quantile", fixed = TRUE)
})

test_that("one exact row above every censoring point has no maximum", {
  # 79 rows right
  # censored at their minimum and one exact row above it; the location
  # passes through the exact row above every censoring point, and sigma
  # runs to 0 (log sigma -238 on 0.84.0, with the kink's refusal)
  set.seed(20261021)
  n <- 80
  d <- data.frame(x = stats::rnorm(n))
  ya <- 1 + 0.5 * d$x + stats::rnorm(n)
  d$ca <- "right"
  d$yac <- rep(min(ya), n)
  d$ca[1] <- "none"
  d$yac[1] <- min(ya) + 1
  r <- ald_conds(frm(yac | cens(ca) ~ x, family = asym_laplace(), data = d))
  sep <- r$warnings[vapply(r$warnings, cert_has_reason, NA, "separation")]
  expect_length(sep, 1L)
  expect_match(conditionMessage(sep[[1L]]), "the likelihood has no maximum",
               fixed = TRUE)
  expect_false(any(r$wnames %in% c("code", "gradient")))
  # the guard's absent case: the exact row below every censoring point,
  # where the location cannot pass through it above them all
  d$yac[1] <- min(ya) - 1
  f <- allow_warnings(frm(yac | cens(ca) ~ x, family = asym_laplace(),
                          data = d),
                      c("did not report convergence", "Large maximum",
                        "Standard errors are not"))
  expect_null(frmtmb:::ald_cens_sep(f))
})

test_that("with a random effect outside mu the location's words are the kink's", {
  # the location was
  # lost as "flat ... the data do not determine them", and its profile
  # interval let TMB's warnings escape
  set.seed(5)
  d <- data.frame(x = stats::rnorm(100), z = stats::rnorm(100),
                  g3 = factor(sample(letters[1:3], 100, TRUE)))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(100)
  d$gg <- factor(rep(1:10, 10))
  r <- ald_conds(frm(bf(y ~ x, sigma ~ (1 | gg)), family = asym_laplace(),
                     data = d))
  f <- r$value
  lost <- sdr_of(f)$se_lost
  loc <- names(lost)[names(lost) %in% c("(Intercept)", "x")]
  txt <- paste(vapply(r$warnings, conditionMessage, ""), collapse = " ")
  # whether the location is lost as flat is rounding's choice (it is on
  # reference BLAS, not under OpenBLAS 0.3.26); where it is, the words
  # are the kink's, and the clause itself is read directly
  if (length(loc)) {
    expect_match(txt, "is 0 by its kinks, not because the data",
                 fixed = TRUE)
    expect_false(grepl("so the data do not determine them there", txt,
                       fixed = TRUE))
  }
  cl <- frmtmb:::se_lost_clauses(f, c("(Intercept)" = "flat", x = "flat"))
  cl <- paste(cl, collapse = " ")
  expect_match(cl, "asym_laplace() log density is linear in mu", fixed = TRUE)
  expect_false(grepl("so the data do not determine them there", cl,
                     fixed = TRUE))
  # the guard's absent case: a parameter that is not a location keeps
  # the generic words
  cl <- frmtmb:::se_lost_clauses(f, c(sigma_x = "flat"))
  expect_match(paste(cl, collapse = " "), "the data do not determine it",
               fixed = TRUE)
  # a profile of another parameter says what TMB said, once, with its
  # cause, and lets nothing else escape
  ci <- allow_warnings(confint(f, parm = "sd_gg__sigma_Intercept",
                               method = "profile"),
                       "re-optimizes the location")
  expect_identical(nrow(ci), 1L)
  expect_error(confint(f, parm = "x", method = "profile"),
               class = "frmtmb_ald_no_se")
  expect_identical(names(frmtmb:::ald_kink_names(f)), c("(Intercept)", "x"))
})

test_that("a held parameter is read with the free ones it moves with", {
  # a zi ~ x1 + x2 case:
  # zi_x1 held 0.02 below its optimum, the rest re-optimized. With the
  # free parameters held too, the step back gains 1.5e-6; with them
  # moving it gains 1.5e-4, above the proof's tolerance 2e-5
  set.seed(611)
  n <- 400
  x1 <- stats::rnorm(n)
  x2 <- x1 + 0.1 * stats::rnorm(n)
  y <- ifelse(stats::runif(n) < stats::plogis(-1 + 0.8 * x1 - 0.4 * x2), 0,
              brms::rasym_laplace(n, 1, 1, 0.5))
  d <- data.frame(y = y, x1 = x1, x2 = x2)
  f <- allow_warnings(frm(bf(y ~ 1, zi ~ x1 + x2, quantile = 0.5),
                          family = zero_inflated_asym_laplace(), data = d),
                      "no Hessian standard error")
  nm <- frmtmb:::outer_par_names(f)
  par <- f$opt$par
  j <- which(nm == "zi_x1")
  free <- which(nm %in% c("sigma_(Intercept)", "zi_(Intercept)", "zi_x2"))
  tol <- 2e-5
  q <- par
  q[j] <- par[j] - 0.02
  o <- stats::nlminb(q[free], function(v) {
    q[free] <- v
    f$obj$fn(q)
  })
  q[free] <- o$par
  gain <- f$obj$fn(q) - f$obj$fn(par)
  expect_gt(gain, 5 * tol)
  expect_match(frmtmb:::ald_held_ok(f$obj, q, j, integer(0), tol, free),
               "rises from a bound", fixed = TRUE)
  # the guard's absent case: at the optimum nothing is gained
  expect_null(frmtmb:::ald_held_ok(f$obj, par, j, integer(0), tol, free))
})

test_that("a bound on the location keeps the censored fit's maximum", {
  # censored data with the intercept's upper bound below the exact row, where
  # the
  # likelihood has a maximum (logLik -3.340262 at log sigma -2.76644)
  set.seed(20261021)
  n <- 80
  d <- data.frame(x = stats::rnorm(n))
  ya <- 1 + 0.5 * d$x + stats::rnorm(n)
  d$ca <- "right"
  d$yac <- rep(min(ya), n)
  d$ca[1] <- "none"
  d$yac[1] <- min(ya) + 1
  r <- ald_conds(frm(bf(yac | cens(ca) ~ 1, quantile = 0.5),
                     family = asym_laplace(), data = d,
                     prior = set_prior("", class = "Intercept",
                                       ub = min(ya) + 0.5)))
  expect_false("separation" %in% r$wnames)
  expect_null(frmtmb:::ald_cens_sep(r$value))
  expect_true(is.finite(as.numeric(logLik(r$value))))
})

test_that("the scale search does not depend on the units of z", {
  # design "scaled":
  # z in units of 1000; every first far end underflowed and every fit
  # stayed local
  set.seed(7001)
  n <- 200
  x <- stats::rnorm(n)
  z <- 1000 * stats::rnorm(n)
  d <- data.frame(x = x, z = z, zs = z / 1000,
                  y = 1 + 0.5 * x + exp(1.2 * z / 1000) * stats::rnorm(n))
  r1 <- ald_conds(frm(bf(y ~ x, sigma ~ z, quantile = 0.2),
                      family = asym_laplace(), data = d))
  r2 <- ald_conds(frm(bf(y ~ x, sigma ~ zs, quantile = 0.2),
                      family = asym_laplace(), data = d))
  for (r in list(r1, r2)) {
    expect_identical(r$wclass, "ald_no_se")
    expect_true(isTRUE(r$value$opt$ald_cert$global))
  }
  l1 <- as.numeric(logLik(r1$value))
  l2 <- as.numeric(logLik(r2$value))
  expect_lte(abs(l1 - l2) / abs(l2), 1e-10)
})

test_that("a scale model with no maximum says so", {
  # design "tiny5":
  # on one side of z no more rows than the location has columns,
  # which it fits exactly, so sigma goes to 0 there and the likelihood
  # grows without end; the fit said the search "did not settle"
  mk <- function(s) {
    set.seed(7000 + s)
    x <- stats::rnorm(6)
    z <- stats::rnorm(6)
    sdv <- exp(1.2 * z / max(1, stats::sd(z)))
    data.frame(x = x, z = z, y = 1 + 0.5 * x + sdv * stats::rnorm(6))
  }
  fo <- bf(y ~ x, sigma ~ z, quantile = 0.2)
  r <- ald_conds(frm(fo, family = asym_laplace(), data = mk(4)))
  w <- r$warnings[vapply(r$warnings, cert_has_reason, NA, "ald_local")]
  expect_length(w, 1L)
  expect_match(conditionMessage(w[[1L]]), "the likelihood has no maximum",
               fixed = TRUE)
  expect_false(identical(r$value$opt$convergence, 0L))
  # the guard's absent case: seed 2 has a maximum, proved the highest
  r <- ald_conds(frm(fo, family = asym_laplace(), data = mk(2)))
  expect_identical(r$wclass, "ald_no_se")
  expect_true(isTRUE(r$value$opt$ald_cert$global))
})

test_that("a quantile that runs out to 0 or 1 has no maximum", {
  # design tinyE (9 rows): the quantile
  # ran out to 1e-8 or 1 - 2e-8 with the profile still rising toward that
  # end, and the fit was called the highest maximum with code 0; with a
  # constant sigma the same on 0.84.0
  mk <- function(s) {
    set.seed(7000 + s)
    x <- stats::rnorm(9)
    z <- stats::rnorm(9)
    sdv <- exp(1.2 * z / max(1, stats::sd(z)))
    data.frame(x = x, z = z, y = 1 + 0.5 * x + sdv * stats::rnorm(9))
  }
  # seed 23 with sigma ~ z stops at quantile 0.0128 on most roundings,
  # where the local proof fails ("no maximum"
  # on 3 of 21): what must not happen is the highest maximum, code 0
  cases <- list(list(fo = bf(y ~ x, sigma ~ z), s = 23, words = FALSE),
                list(fo = bf(y ~ x, sigma ~ z), s = 24, words = TRUE),
                list(fo = bf(y ~ x), s = 7, words = TRUE),
                list(fo = bf(y ~ x), s = 17, words = TRUE))
  for (cs in cases) {
    r <- allow_warnings(
      ald_conds(frm(cs$fo, family = asym_laplace(), data = mk(cs$s))),
      c("did not report convergence", "Large maximum"))
    expect_false(isTRUE(r$value$opt$ald_cert$global), info = paste(cs$s))
    expect_false(identical(r$value$opt$convergence, 0L), info = paste(cs$s))
    if (cs$words) {
      w <- r$warnings[vapply(r$warnings, cert_has_reason, NA, "ald_local")]
      expect_length(w, 1L)
      expect_match(conditionMessage(w[[1L]]),
                   "the likelihood has no maximum: it still rises",
                   fixed = TRUE, info = paste(cs$s))
    }
  }
  # the guard's absent case: an interior quantile, proved the highest
  for (fo in list(bf(y ~ x, sigma ~ z), bf(y ~ x))) {
    r <- ald_conds(frm(fo, family = asym_laplace(), data = mk(2)))
    expect_true(isTRUE(r$value$opt$ald_cert$global))
    expect_identical(r$wclass, "ald_no_se")
  }
})

test_that("ties do not send the linear program round a cycle", {
  # rounded data: a step of length 0 goes to the program with the ties
  # broken. The plain steps ran to the end of their 70 on most programs
  set.seed(5)
  n <- 200
  d <- data.frame(x = round(stats::rnorm(n)))
  d$y <- round(2 + d$x + 2 * stats::rnorm(n))
  X <- cbind(1, d$x)
  calls <- 0L
  real <- frmtmb:::ald_vertex
  testthat::local_mocked_bindings(ald_vertex = function(...) {
    calls <<- calls + 1L
    real(...)
  }, .package = "frmtmb")
  for (p in seq(0.05, 0.95, by = 0.1)) {
    calls <- 0L
    v <- frmtmb:::ald_vertex_try(X, d$y, rep(1, n), rep(p, n), c(2, 1))
    # one program, and at most one with the ties broken
    expect_lte(calls, 2L)
    expect_lt(v$iter, 30L)
    # no vertex of the data is lower
    b <- expand.grid(a = seq(-6, 10, by = 1), b = seq(-2, 4, by = 0.5))
    rho <- function(a, b) {
      r <- d$y - a - b * d$x
      sum(r * (p - (r < 0)))
    }
    expect_lte(v$S, min(mapply(rho, b$a, b$b)) + 1e-9)
  }
})

test_that("a quantile model with no maximum names that, not the curvature", {
  skip_on_cran()
  # exponential errors: the quantile runs to 0, where the local run fails
  # on a curvature that vanishes
  set.seed(5002)
  n <- 200
  d <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n))
  d$y <- 1 + 0.5 * d$x + stats::rexp(n)
  for (k in c(0, 1, 3)) {
    w <- NULL
    withCallingHandlers(
      frm(bf(y ~ x, quantile ~ z), family = asym_laplace(),
          data = transform(d, y = y * (1 + 2e-15 * k))),
      warning = function(e) {
        w <<- c(w, conditionMessage(e))
        invokeRestart("muffleWarning")
      }, message = function(e) invokeRestart("muffleMessage"))
    expect_true(any(grepl(paste0("the likelihood has no maximum: it still ",
                                 "rises as the quantile of response y goes ",
                                 "to 0"), w, fixed = TRUE)))
    expect_false(any(grepl("is not positive definite", w, fixed = TRUE)))
  }
})
