# predict() draws the parameters from their asymptotic normal law, with
# the side law of test-predict-draw-edge.R where one parameter at a time
# shows a flat or steep side. A weakly identified mixture has no
# parameter at an end, yet its log-likelihood falls far faster than the
# normal law says along directions no single parameter shows. The draw
# check compares, at 20 test draws, the objective's drop with the drop
# the law implies there; where the median excess is above 1 the draws
# are reweighted by likelihood over proposal density (Pareto smoothed)
# and resampled. dev/predraw2-findings.md has the measurements and the
# output of these tests on 0.82.0.

# One-component poisson data fitted with a two-component mixture (the
# generator of lane ppdraw's sweep, seed 101): the check's median excess
# is 9.0, far above its threshold of 1.
pdc_mix_fit <- function() {
  set.seed(101)
  x <- stats::rnorm(300)
  invisible(stats::runif(300))
  d <- data.frame(x = x, y = stats::rpois(300, exp(1 + 0.3 * x)))
  frm(bf(y ~ x), family = mixture(poisson(), poisson()), data = d)
}

# The objective's drop from its minimum at each parameter draw predict()
# takes, under the same seed (the drawer is the first thing predict()
# takes from the stream).
pdc_drops <- function(fit, ndraws, seed = 1) {
  set.seed(seed)
  dr <- allow_warnings(
    suppressMessages(predict_par_drawer(fit, TRUE, ndraws)),
    "Pareto")
  p <- fit$opt$par
  f0 <- fit$obj$fn(p)
  vapply(seq_len(ndraws), function(s) {
    fit$obj$fn(fit_outer_vector(dr(s))) - f0
  }, 0)
}

# The same drops at draws from the normal law of vcov() alone.
pdc_drops_raw <- function(fit, ndraws, seed = 2) {
  V <- vcov(fit, full = TRUE)
  set.seed(seed)
  Z <- matrix(stats::rnorm(nrow(V) * ndraws), nrow(V), ndraws)
  D <- fit$opt$par + crossprod(chol(V), Z)
  f0 <- fit$obj$fn(fit$opt$par)
  apply(D, 2L, function(v) fit$obj$fn(v) - f0)
}

test_that("a weakly identified mixture's draws are reweighted", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- pdc_mix_fit()
  said <- character(0)
  set.seed(1)
  p <- withCallingHandlers(
    predict(fit, ndraws = 1000, summary = FALSE),
    frmtmb_draw_reweighted = function(m) {
      said <<- c(said, "message")
      invokeRestart("muffleMessage")
    },
    frmtmb_draw_pareto = function(w) {
      said <<- c(said, "warning")
      invokeRestart("muffleWarning")
    })
  # the draws predict() returns sit where the likelihood is: their median
  # drop is a fraction of that at draws from the normal law of vcov(),
  # which 0.82.0 returned (no side of this fit is flat or steep, so its
  # draws were the normal law's)
  drops <- pdc_drops(fit, 1000L)
  V <- vcov(fit, full = TRUE)
  set.seed(2)
  Z <- matrix(stats::rnorm(nrow(V) * 1000), nrow(V), 1000)
  D <- fit$opt$par + crossprod(chol(V), Z)
  f0 <- fit$obj$fn(fit$opt$par)
  raw <- apply(D, 2L, function(v) fit$obj$fn(v) - f0)
  expect_lt(stats::median(drops), stats::median(raw) / 2)
  expect_false(anyNA(p))
  # either way is valid: the weights' Pareto k decides which is said
  expect_length(said, 1L)
  chk <- fit$cache[["draw_check"]]
  expect_true(chk$fire)
  expect_gt(chk$excess, 3 * draw_check_tol)
})

test_that("the weights' Pareto k is the fit's, whatever ndraws is", {
  skip_on_cran()
  skip_if_not_installed("loo")
  # the reweighting resamples from a pool kept with the fit, and the k
  # that decides between the message and the warning is read once, on
  # its first draw_pool_n proposals, so it no longer follows the call's
  # own draws: 0.84.0 said "10 draws are too few to judge the weights"
  # at ndraws = 10, and on random-slope fires warned on 4 of 8 at 200
  # draws and 8 of 8 at 20000 (backlog 5464)
  fit <- pdc_mix_fit()
  k_after <- function(nd) {
    said <- character(0)
    set.seed(1)
    withCallingHandlers(
      predict(fit, ndraws = nd, summary = FALSE),
      frmtmb_draw_reweighted = function(m) {
        said <<- c(said, conditionMessage(m))
        invokeRestart("muffleMessage")
      },
      frmtmb_draw_pareto = function(w) {
        said <<- c(said, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    expect_false(any(grepl("too few", said, fixed = TRUE)))
    fit$cache[["draw_pool"]]$k
  }
  k10 <- k_after(10L)
  expect_true(is.finite(k10))
  # a call for more draws than the pool holds grows the pool, and k
  # stays what it was
  k_big <- k_after(draw_pool_n + 500L)
  expect_identical(ncol(fit$cache[["draw_pool"]]$D), draw_pool_n + 500L)
  expect_identical(k_big, k10)
})

# Counts the objective evaluations of `fit`: the wrapper is the fit's
# own function, so the draws and the verdicts are unchanged by it.
pdc_count_fn <- function(fit) {
  n <- new.env()
  n$k <- 0L
  fn <- fit$obj$fn
  fit$obj$fn <- function(...) {
    n$k <- n$k + 1L
    fn(...)
  }
  list(fit = fit, n = n)
}

test_that("the reweighting evaluates the objective once per proposal", {
  skip_on_cran()
  skip_if_not_installed("loo")
  # 0.84.0 evaluated it at every draw of every call: 33.9 s per 1000
  # draws on a poisson GLMM with 2000 levels (backlog 6486)
  cf <- pdc_count_fn(pdc_mix_fit())
  set.seed(1)
  allow_warnings(suppressMessages(
    predict(cf$fit, ndraws = 300, summary = FALSE)), "Pareto")
  first <- cf$n$k
  expect_gt(first, 0L)
  # a second call evaluates nothing, and its parameter draws are the
  # pool's own proposals
  set.seed(2)
  dr <- allow_warnings(suppressMessages(
    predict_par_drawer(cf$fit, TRUE, 300L)), "Pareto")
  expect_identical(cf$n$k, first)
  key <- function(D) apply(D, 2L, paste, collapse = ",")
  pool <- cf$fit$cache[["draw_pool"]]
  D2 <- environment(dr)$D
  expect_true(all(key(D2) %in% key(pool$D)))
  # the second call's draws still sit where the likelihood is, as the
  # first reweighting test asserts of a first call
  expect_lt(stats::median(pdc_drops(cf$fit, 300L, seed = 2)),
            stats::median(pdc_drops_raw(cf$fit, 300L)) / 2)
  # a call for more draws than the pool holds adds that many proposals,
  # each evaluated once, and draws from them: a fixed pool held 20000
  # draws of this fit to 393 distinct parameter vectors
  n0 <- ncol(pool$D)
  before <- cf$n$k
  set.seed(3)
  dr3 <- allow_warnings(suppressMessages(
    predict_par_drawer(cf$fit, TRUE, n0 + 2000L)), "Pareto")
  pool3 <- cf$fit$cache[["draw_pool"]]
  expect_identical(ncol(pool3$D), n0 + 2000L)
  # the new proposals, and the evaluation at the estimate of the call
  expect_identical(cf$n$k - before, 2001L)
  D3 <- environment(dr3)$D
  expect_true(any(key(D3) %in% key(pool3$D[, -seq_len(n0), drop = FALSE])))
})

test_that("a call's draws do not depend on the calls before it", {
  skip_on_cran()
  skip_if_not_installed("loo")
  # a call of n draws resamples from the pool's first
  # max(draw_pool_n, n) proposals alone: weighted over a pool that an
  # earlier, larger call had grown, a 400-draw call's parameter draws
  # moved by up to 25.4 and its Estimates by 7.7% (short review of
  # 2026-11-30)
  par_draws <- function(fit, n, seed) {
    set.seed(seed)
    dr <- allow_warnings(suppressMessages(
      predict_par_drawer(fit, TRUE, n)), "Pareto")
    environment(dr)$D
  }
  a <- pdc_mix_fit()
  first <- par_draws(a, 400L, 5)
  par_draws(a, draw_pool_n + 2000L, 6)
  expect_identical(ncol(a$cache[["draw_pool"]]$D), draw_pool_n + 2000L)
  expect_identical(par_draws(a, 400L, 5), first)
  # a fit that never grew its pool gives the same draws (built first:
  # pdc_mix_fit() sets the seed, so it cannot be a lazy argument)
  fresh <- pdc_mix_fit()
  expect_identical(par_draws(fresh, 400L, 5), first)
  # and so does a saved copy of the grown fit
  tmp <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(a, tmp)
  b <- readRDS(tmp)
  expect_identical(ncol(b$cache[["draw_pool"]]$D), draw_pool_n + 2000L)
  expect_identical(par_draws(b, 400L, 5), first)
})

test_that("a fit the normal law describes keeps its draws and stream", {
  set.seed(3)
  d <- data.frame(x = stats::rnorm(100))
  d$y <- stats::rpois(100, exp(0.5 + 0.4 * d$x))
  fit <- frm(bf(y ~ x), family = poisson(), data = d)
  set.seed(1)
  p1 <- predict(fit, ndraws = 200, summary = FALSE)
  s1 <- .Random.seed
  chk <- fit$cache[["draw_check"]]
  expect_false(chk$fire)
  # far below the threshold, not near it
  expect_lt(abs(chk$excess), draw_check_tol / 10)
  local_mocked_bindings(draw_reweight = function(object, dw) dw$D)
  set.seed(1)
  p0 <- predict(fit, ndraws = 200, summary = FALSE)
  expect_identical(p1, p0)
  expect_identical(s1, .Random.seed)
})

test_that("many well-identified coefficients do not fire the check", {
  skip_on_cran()
  # y ~ 0 + f, poisson, 200 levels of about 10 counts each: each level's
  # log-likelihood is a little skewed, and the summed excess passes 1.
  # The first build of the check fired here, and its reweighting in 200
  # dimensions cut the coefficients' 90% coverage from 0.91 to 0.83. The
  # excess relative to the law's own drop stays small whatever the
  # number of coefficients
  set.seed(1)
  d <- data.frame(f = factor(rep(seq_len(200), each = 5)))
  d$y <- stats::rpois(1000, exp(log(2) + stats::rnorm(200, 0, 0.3))[d$f])
  fit <- frm(bf(y ~ 0 + f), family = poisson(), data = d)
  set.seed(1)
  p1 <- predict(fit, ndraws = 50, summary = FALSE)
  chk <- fit$cache[["draw_check"]]
  expect_gt(chk$excess, draw_check_tol)
  expect_lt(chk$rel, draw_check_rel / 3)
  expect_false(chk$fire)
  local_mocked_bindings(draw_reweight = function(object, dw) dw$D)
  set.seed(1)
  expect_identical(predict(fit, ndraws = 50, summary = FALSE), p1)
})

test_that("the weights carry the side law's own density", {
  skip_if_not_installed("loo")
  # a 1-D objective t^2 / 2 above 0 and (t / a)^2 / 2 below, whose lower
  # side the side law narrows exactly to its shape: the weighted share
  # below 0 is the target's a / (1 + a), up to the deviates' own split
  # between the sides. Weights anchored at each side's slope at 0 kept
  # the proposal's half (0.5065 at a = 0.3 and 0.1)
  for (a in c(0.3, 0.1)) {
    obj <- list(fn = function(p) {
      t <- p[1]
      if (t >= 0) t^2 / 2 else (t / a)^2 / 2
    }, env = new.env())
    object <- list(obj = obj, opt = list(par = 0))
    law <- list(lo = list(a * (1:4)), hi = list(1), s = 1, Lc = NULL,
                edge = integer(0), narrowed = 1L)
    set.seed(1)
    N <- 20000
    Z <- matrix(stats::rnorm(N), 1, N)
    L <- matrix(1, 1, 1)
    D <- draw_edge_apply(law, L, Z)
    r <- draw_logratio(object, list(L = L, law = law, v0 = 0,
                                    held = integer(0), off = 0L), D, Z)
    neg <- Z[1, ] < 0
    # the log ratio is log(a) on every draw below 0 and 0 above: the
    # target's density over the proposal's, a on the narrowed side
    expect_lt(max(abs(r$lw[neg] - log(a))), 1e-8 * abs(log(a)))
    expect_lt(max(abs(r$lw[!neg])), 1e-8)
    # resampled, the share below 0 is the target's a / (1 + a) within the
    # Monte Carlo error of the deviates' split between the sides and of
    # the resampling
    rs <- draw_resample(r$lw, r$stratum)
    share <- mean(D[1, rs$idx] < 0)
    nl <- sum(neg)
    q <- N * a / (nl * a + N - nl)
    se <- sqrt((2 * a / (1 + a)^2)^2 * 0.25 / N + nl * q * (1 - q) / N^2)
    expect_lt(abs(share - a / (1 + a)), 4 * se)
    # the check reads none of this as an excess: the side law follows the
    # slice exactly
    expect_lt(max(abs(r$e[1:20])), 1e-8)
  }
})

test_that("the excess is 0 where the objective is the law's quadratic", {
  # se(s) with sigma fixed: the objective is exactly quadratic in the
  # coefficients, so the drop at every draw is half its Mahalanobis
  # distance, and the excess is rounding
  set.seed(4)
  d <- data.frame(x = stats::rnorm(80), s = stats::runif(80, 0.5, 1.5))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(80, 0, d$s)
  fit <- frm(bf(y | se(s) ~ x), family = gaussian(), data = d)
  ds <- fit_draw_space(fit)
  L <- chol(ds$V)
  v0 <- fit_outer_vector(fit, ds$map)
  Z <- matrix(stats::rnorm(length(v0) * 20), length(v0), 20)
  D <- v0 + crossprod(L, Z)
  r <- draw_logratio(fit, list(L = L, law = NULL, v0 = v0, held = integer(0),
                               off = 0L), D, Z)
  drop <- r$e + colSums(Z^2) / 2
  expect_lt(max(abs(r$e)), 1e-6 * max(drop))
})

test_that("a side only just steep is narrowed only a little", {
  # 0.82.0 narrowed a side in full up to its threshold (r = v[2] / 2 at
  # 0.5) and not at all past it: the 98% width of a new level's
  # prediction stepped from 5.36 to 5.76 between neighboring data sets
  z <- c(0.5, 1, 2, 3, 5)
  full <- function(v) {
    g <- stats::approx(0:4, c(0, v), xout = pmin(z, 4))$y
    g[z > 4] <- v[4] + (z[z > 4] - 4) * max(0, v[4] - v[3])
    pmin(z, z * v[2] / 2, g)
  }
  # r = 0.35: narrowed in full, as before
  v <- c(0.4, 0.7, 1.1, 1.4)
  expect_identical(draw_edge_map(z, 1, v), full(v))
  # r = 0.499: the map is within 1% of the normal law's distance from
  # the full narrowing, so it meets the normal law at the threshold
  v <- c(0.6, 0.998, 1.7, 2.3)
  h <- full(v)
  expect_true(all(h < z))
  m <- draw_edge_map(z, 1, v)
  expect_lt(max(abs(m - z) / abs(h - z)), 0.011)
  # and halfway, r = 0.45, halfway
  v <- c(0.55, 0.9, 1.5, 2)
  m <- draw_edge_map(z, 1, v)
  expect_equal((m - z) / (full(v) - z), rep(0.5, length(z)))
})

test_that("the Jacobian the check reads is the side law map's slope", {
  # a steep side's law: knots where the log-likelihood falls by z^2 / 2
  for (v in list(c(0.3, 0.5, 0.6, 0.7), c(0.05, 0.08, 0.1, 0.11),
                 c(0.9, 1.6, 2.1, 2.4))) {
    z <- c(0.1, 0.7, 1.3, 2.5, 3.2, 4.5, 6)
    h <- 1e-6
    num <- (draw_edge_map(z + h, 1, v) - draw_edge_map(z - h, 1, v)) / (2 * h)
    expect_equal(draw_edge_slope(z, v), num, tolerance = 1e-6)
  }
  expect_identical(draw_edge_slope(c(0.5, 2), 1), c(1, 1))
})

# The per-direction reading (draw_check_dirs()). The summed check's
# median moves every parameter at once, so one weak direction among
# many well-identified parameters does not show in it (backlog 5584).
# Each parameter's direction of the law is read on its own, at 2 of its
# standard deviations, and what its own slice already shows is not
# counted. dev/drawdir-findings.md has the measurements.

test_that("a joint wall fires the direction check, a slice's own does not", {
  # a correlated quadratic plus a wall along a + b: no coordinate's own
  # slice reaches the wall within 2 conditional standard deviations, but
  # a's direction of the law (b moved by its regression on a) does
  V <- matrix(c(1, 0.9, 0.9, 1), 2)
  Vi <- solve(V)
  quad <- function(p) sum(p * (Vi %*% p)) / 2
  dw <- list(L = chol(V), law = NULL, v0 = c(0, 0), held = integer(0),
             off = 0L, labels = c("a", "b"))
  one <- function(fn) {
    object <- list(obj = list(fn = fn, env = new.env()),
                   opt = list(par = c(0, 0)))
    draw_check_dirs(object, dw)
  }
  joint <- one(function(p) {
    quad(p) + 10 * max(0, sum(p) / sqrt(2) - 1.5)^2
  })
  expect_gt(joint$stat, 2 * draw_dir_tol)
  # 4 directions, and the slices of the 2 that passed the threshold
  expect_identical(joint$n, 6L)
  # the same wall along a alone, with a and b independent: a's direction
  # IS its slice, and the excess the slice shows is the side law's
  dw$L <- diag(2)
  own <- one(function(p) sum(p^2) / 2 + 40 * max(0, p[1] - 1.5)^2)
  expect_lt(own$stat, draw_dir_tol / 10)
  # the guard's condition was present: a's direction was above the
  # threshold before its slice was taken off
  expect_identical(own$n, 5L)
})

test_that("the conditional standard deviations need no inverse", {
  set.seed(6)
  B <- matrix(stats::rnorm(24), 6, 4)
  ref <- 1 / sqrt(diag(solve(crossprod(B))))
  expect_lt(max(abs(draw_dirs_csd(B) / ref - 1)), 1e-10)
})

# One-component poisson data fitted with a two-component mixture and 20
# noise covariates in both components (the short check's part R, seed
# 25, K = 20): the summed excess is 1.15 at a ratio of 0.05 to the law's
# drop, so the summed check does not fire; along the mixing weight's
# direction the log-likelihood falls 77 further than the law says
pdc_mixk_fit <- function() {
  set.seed(25)
  x <- stats::rnorm(300)
  invisible(stats::runif(300))
  d <- data.frame(x = x, y = stats::rpois(300, exp(1 + 0.3 * x)))
  set.seed(5025)
  for (j in 1:20) d[[paste0("z", j)]] <- stats::rnorm(300)
  fo <- stats::as.formula(paste("y ~", paste(c("x", paste0("z", 1:20)),
                                             collapse = " + ")))
  frm(bf(fo), family = mixture(poisson(), poisson()), data = d)
}

test_that("a weak direction among many coefficients fires the check", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- pdc_mixk_fit()
  said <- character(0)
  set.seed(1)
  p1 <- withCallingHandlers(
    predict(fit, ndraws = 200, summary = FALSE),
    frmtmb_draw_reweighted = function(m) {
      said <<- c(said, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    frmtmb_draw_pareto = function(w) {
      said <<- c(said, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  chk <- fit$cache[["draw_check"]]
  # the summed check alone stays silent here (0.83.0 returned the
  # normal law's draws), the direction does not
  expect_lt(chk$rel, draw_check_rel)
  expect_true(chk$fire)
  expect_gt(chk$dir, 3 * draw_dir_tol)
  # the mixing weight's coefficient is no variance component: the draws
  # are reweighted
  expect_false(isTRUE(chk$warn_only))
  # either way is valid: the weights' Pareto k decides which is said
  expect_length(said, 1L)
  expect_match(said, "along one direction", fixed = TRUE)
  local_mocked_bindings(draw_reweight = function(object, dw) dw$D)
  set.seed(1)
  p0 <- predict(fit, ndraws = 200, summary = FALSE)
  expect_false(identical(p1, p0))
})

test_that("a random-slope law's steep side is narrowed along its direction", {
  skip_on_cran()
  # 15 groups of 8, slope sd 0.1 (backlog 5644, design S0.1 seed 14):
  # 37% of the draws have an excess above 1 and 25% one below -0.5, so
  # the summed median is near 0. Along the slope sd and correlation's
  # direction the log-likelihood falls 46 further than the law says, and
  # the normal law's 98% interval for a new level was 10.7 wide where a
  # brms 2.23.0 posterior gives 7.3. Both directions that fire are
  # variance components', and weights by the likelihood, which is flat
  # toward a slope variance of 0, made in-sample predictions worse on 10
  # of 12 such fits. So the draws are not reweighted: the largest firing
  # direction's steep side is narrowed through a side law along it, and
  # 0.84.0's warning that the far tail is too wide is a message that it
  # was narrowed (backlog 5478)
  set.seed(2014)
  d <- data.frame(g = factor(rep(1:15, each = 8)), x = stats::rnorm(120))
  ug <- stats::rnorm(15, 0, 0.8)
  sg <- stats::rnorm(15, 0, 0.1)
  d$y <- 1 + 0.5 * d$x + ug[d$g] + sg[d$g] * d$x + stats::rnorm(120)
  fit <- frm(bf(y ~ x + (1 + x | g)), data = d)
  nd <- data.frame(x = 2, g = factor("new"))
  # an unseen level the call does not allow is refused before the draw
  # law is read, so nothing about the law is said first (backlog 5514)
  said <- character(0)
  expect_error(withCallingHandlers(
    predict(fit, newdata = nd, ndraws = 20),
    warning = function(w) said <<- c(said, conditionMessage(w)),
    message = function(m) said <<- c(said, conditionMessage(m))),
    "New levels in grouping factor `g`")
  expect_length(said, 0L)
  set.seed(1)
  p1 <- withCallingHandlers(
    predict(fit, newdata = nd, allow_new_levels = TRUE, ndraws = 2000,
            summary = FALSE),
    message = function(m) {
      if (inherits(m, "frmtmb_draw_narrowed")) {
        said <<- c(said, conditionMessage(m))
      }
      invokeRestart("muffleMessage")
    })
  # its own class, not the side law's frmtmb_draw_held
  expect_true(any(grepl("narrowed on that side", said, fixed = TRUE)))
  chk <- fit$cache[["draw_check"]]
  expect_lt(chk$excess, draw_check_tol)
  expect_true(chk$fire)
  expect_gt(chk$dir, 3 * draw_dir_tol)
  expect_true(isTRUE(chk$warn_only))
  local_mocked_bindings(draw_reweight = function(object, dw) dw$D)
  set.seed(1)
  p0 <- suppressMessages(predict(fit, newdata = nd, allow_new_levels = TRUE,
                                 ndraws = 2000, summary = FALSE))
  w <- function(p, a) diff(stats::quantile(p, c(a / 2, 1 - a / 2)))
  # the far tail is narrowed (7.6 against 10.7 at 20000 draws), the
  # central interval hardly (5.01 against 5.20): reweighting had cut it
  # to 0.89 of the posterior's
  expect_lt(w(p1, 0.02) / w(p0, 0.02), 0.85)
  expect_gt(w(p1, 0.1) / w(p0, 0.1), 0.9)
})

test_that("a group sd steep along its own slice does not fire", {
  # 30 groups of 4, group sd 0.3: along the log sd's direction the
  # log-likelihood falls 15 further than the law says at 2 standard
  # deviations, most of it along the log sd's own slice, which is the
  # side law's to judge
  set.seed(1)
  d <- data.frame(g = factor(rep(1:30, each = 4)), x = stats::rnorm(120))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(30, 0, 0.3)[d$g] + stats::rnorm(120)
  fit <- frm(bf(y ~ x + (1 | g)), data = d)
  set.seed(1)
  p1 <- suppressMessages(predict(fit, ndraws = 50, summary = FALSE))
  chk <- fit$cache[["draw_check"]]
  expect_false(chk$fire)
  expect_lt(chk$dir, draw_dir_tol)
  # a slice was read: some direction passed the threshold before its own
  # slice was taken off
  expect_gt(chk$dir_n, 2L * length(fit$opt$par))
  local_mocked_bindings(draw_reweight = function(object, dw) dw$D)
  set.seed(1)
  expect_identical(suppressMessages(predict(fit, ndraws = 50,
                                            summary = FALSE)), p1)
})

test_that("a direction the objective cannot evaluate at its end is no wall", {
  # flatter than the law (half its drop) up to a point along a + b, and
  # NaN past it, as a random-slope fit's inner solve fails far out along
  # a log sd: the end of each + direction is NaN. 0.83.0's first build
  # of the reading took that for an infinite wall and fired
  V <- matrix(c(1, 0.9, 0.9, 1), 2)
  Vi <- solve(V)
  quad <- function(p) sum(p * (Vi %*% p)) / 2
  dw <- list(L = chol(V), law = NULL, v0 = c(0, 0), held = integer(0),
             off = 0L, labels = c("a", "b"))
  one <- function(fn) {
    object <- list(obj = list(fn = fn, env = new.env()),
                   opt = list(par = c(0, 0)))
    draw_check_dirs(object, dw)
  }
  edge <- function(p) sum(p) / sqrt(2) > 1.5
  flat <- one(function(p) if (edge(p)) NaN else quad(p) / 2)
  expect_true(is.finite(flat$stat))
  expect_lt(flat$stat, 0)
  # 4 directions; the 2 + ends read again at 3/4 (still NaN) and 1/2
  expect_identical(flat$n, 8L)
  # a wall before the NaN still fires, read nearer the estimate
  wall <- one(function(p) {
    if (edge(p)) NaN else quad(p) + 40 * max(0, sum(p) / sqrt(2) - 0.5)^2
  })
  expect_true(is.finite(wall$stat))
  expect_gt(wall$stat, 2 * draw_dir_tol)
})

test_that("the warning says frm_sample() cannot predict a new level yet", {
  object <- list(cache = new.env())
  chk <- list(dir = 10, dir_par = "a", excess = 0, n = 20L)
  allow_warnings(draw_reweight_say(object, chk, 0.9, 100L, new_levels = TRUE),
                 "not reliable",
                 require = "cannot yet predict a grouping level")
  said <- character(0)
  withCallingHandlers(
    draw_reweight_say(object, chk, 0.9, 100L, new_levels = FALSE),
    warning = function(w) {
      said <<- c(said, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_length(said, 1L)
  expect_false(grepl("cannot yet predict", said, fixed = TRUE))
})

test_that("a mixed fire names the direction that makes the draws reweight", {
  # a wall on a alone, with a and b correlated 0.9: a's direction reaches
  # it (excess 25), b's (a moved 1.8 by its regression on b) less (9);
  # neither slice does. a is a variance component's, b a coefficient's,
  # so the draws are reweighted because of b, and the message names b.
  # 0.84.0 named the largest, a, which read as contradicting
  # ?predict.frmtmb_fit (backlog 5497)
  V <- matrix(c(1, 0.9, 0.9, 1), 2)
  Vi <- solve(V)
  object <- list(obj = list(fn = function(p) {
    sum(p * (Vi %*% p)) / 2 + 100 * max(0, p[1] - 1.5)^2
  }, env = new.env()), opt = list(par = c(0, 0)))
  dw <- list(L = chol(V), law = NULL, v0 = c(0, 0), held = integer(0),
             off = 0L, labels = c("a", "b"), comps = c("theta", "betad"))
  dd <- draw_check_dirs(object, dw)
  expect_identical(dd$par, "a")
  expect_false(dd$vc_only)
  expect_gt(dd$stat, 2 * draw_dir_tol)
  chk <- list(dir = dd$stat, dir_par = dd$par, say_dir = dd$say_stat,
              say_par = dd$say_par, excess = 0, n = 20L)
  msg <- draw_check_said_what(chk)
  expect_match(msg, "`b`", fixed = TRUE)
  expect_false(grepl("`a`", msg, fixed = TRUE))
  # both variance components': nothing is reweighted, and the largest,
  # a, is the one named
  dw$comps <- c("theta", "theta")
  dv <- draw_check_dirs(object, dw)
  expect_true(dv$vc_only)
  expect_identical(dv$say_par, "a")
})

test_that("reading the directions in blocks changes no value", {
  skip_on_cran()
  # the deviates of all 2p directions at once were 400 MB at p = 5000
  # (backlog 5457); each direction is read on its own, so a block of one
  # direction gives the reading of all at once
  fit <- pdc_mixk_fit()
  ds <- fit_draw_space(fit)
  v0 <- fit_outer_vector(fit, ds$map)
  dw <- list(L = chol(ds$V), law = NULL, v0 = v0, held = integer(0),
             off = length(v0) - length(fit$opt$par),
             labels = rownames(ds$V), comps = ds$map$comp)
  all <- draw_check_dirs(fit, dw)
  one <- draw_check_dirs(fit, dw, block = 2 * length(v0))
  expect_identical(one$par, all$par)
  expect_identical(one$n, all$n)
  expect_lt(abs(one$stat / all$stat - 1), 1e-10)
})

test_that("systematic resampling takes weights whose sum rounds above 1", {
  # weights normalized in floating point sum to a few ulps either side of
  # 1; here the second partial sum is 1 + 2^-52. With the last partial
  # sum set to 1 the cumulative weights were unsorted and findInterval()
  # stopped, as it did on macOS arm64, where cumsum() adds in double
  w <- c(0.5, 0.5 + .Machine$double.eps, 1e-300)
  expect_gt(sum(w[1:2]), 1)
  set.seed(1)
  i <- draw_systematic(w, 1000L)
  expect_true(all(i %in% 1:2))
  # the shares are the weights' to within one draw of the 1000
  expect_lte(abs(sum(i == 1L) - 500), 1)
})

test_that("a weight that is not finite stops as an internal error", {
  skip_on_cran()
  skip_if_not_installed("loo")
  # psis() stops on a NaN or +Inf log ratio, so only a defect of the
  # weighting can leave such a weight; it must not reach findInterval()
  real <- draw_weights
  local_mocked_bindings(draw_weights = function(lw, stratum) {
    r <- real(lw, stratum)
    r$w[1] <- NaN
    r
  })
  fit <- pdc_mix_fit()
  set.seed(1)
  expect_error(predict(fit, ndraws = 400, summary = FALSE),
               "Internal error: predict()'s importance weights are not all",
               fixed = TRUE)
})
