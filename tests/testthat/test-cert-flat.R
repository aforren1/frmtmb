# cert_flat_check(): the flat-direction test at a fit's reported point.
# Every verdict is asserted on 20 draws of the response a few ulps apart
# (y * (1 + 2e-15 k)), so none rests on one rounding.

# starts = 0 on every fit (frm_no_starts()): the flat-direction test at the
# reported point is the subject, which the start check's refit would replace
frm <- frm_no_starts

cf_ns <- asNamespace("frmtmb")
cf_draws <- 0:19
cf_ulp <- function(d, k) {
  d$y <- d$y * (1 + 2e-15 * k)
  d
}

# Two grouping factors that are one factor under two labels: only the sum
# of their variances enters the likelihood, so the two log sds lie on a
# line along which the likelihood does not change.
cf_alias_data <- function(seed = 1) {
  set.seed(seed)
  n <- 300L
  ng <- 30L
  d <- data.frame(x = stats::rnorm(n),
                  g = factor(rep(seq_len(ng), length.out = n)))
  d$g2 <- factor(paste0("h", d$g))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(ng, 0, 0.7)[d$g] +
    stats::rnorm(n, 0, 0.5)
  d
}

cf_fields <- c("run", "ratio", "flat", "pars", "source", "coords",
               "se_first", "seconds")
cf_undetermined <- "the data do not determine a combination"
# the standard-error check names an exact alias of two group terms from
# their design, before the flat test reads anything
cf_alias <- "the data determine the sum of their covariances"

test_that("an aliased pair of variances is flat and both are named", {
  skip_on_cran()
  # REML on purpose: an exact alias reads at the first-order error of the
  # stop, and REML stops tightly here (ratio about 4e-9 on every draw).
  # The same model under ML stops looser and reads above 1e-6 on some
  # data sets, which the test then misses.
  d0 <- cf_alias_data()
  for (k in cf_draws) {
    fit <- allow_warnings(
      frm(y ~ x + (1 | g) + (1 | g2), data = cf_ulp(d0, k), REML = TRUE),
      cf_alias, require = cf_alias)
    expect_identical(fit$cert$level, "undetermined")
    expect_setequal(fit$cert$reasons$lost_flat$pars,
                    c("sd_g__Intercept", "sd_g2__Intercept"))
    # the two sds lose their standard errors, as the verdict says; the
    # coefficient and sigma keep theirs
    sdr <- cf_ns$sdr_of(fit)
    se <- sqrt(diag(sdr$cov.fixed))
    th <- names(se) == "theta"
    expect_true(all(is.nan(se[th])), info = k)
    expect_true(all(is.finite(se[!th])), info = k)
    expect_true(all(sdr$se_lost %in% "flat"))
    expect_length(sdr$se_lost, 2L)
    # the test reads the alias too, where that verdict does not hold it
    r <- cf_ns$cert_flat_check(fit, unhold = names(sdr$se_lost))
    expect_identical(names(r), cf_fields)
    expect_true(r$run, info = k)
    expect_identical(r$source, "richardson", info = k)
    expect_true(r$flat, info = k)
    expect_true(r$ratio >= -cf_ns$cert_flat_tol &&
                  r$ratio < cf_ns$cert_flat_tol, info = k)
    expect_setequal(r$pars, c("sd_g__Intercept", "sd_g2__Intercept"))
    expect_true(r$seconds >= 0)
  }
})

test_that("an aliased pair of variances is undetermined on every seed", {
  skip_on_cran()
  # under ML the stop is looser: the flat test read the split 1.3e-6 to
  # 2.2e-6 either side of its 1e-6 cut on four of eight seeds, and tier 3
  # called one of those losses "neg", so the level was "se" there. The
  # alias is read from the design (re_alias_outer()), so a loss of the
  # split is undetermined whatever the flat test reads
  for (reml in c(FALSE, TRUE)) {
    for (seed in if (reml) 1:2 else 1:8) {
      lab <- paste("seed", seed, "REML", reml)
      fit <- allow_warnings(
        frm(y ~ x + (1 | g) + (1 | g2), data = cf_alias_data(seed),
            REML = reml),
        c("Standard errors are not available", cf_undetermined))
      expect_identical(fit$cert$level, "undetermined", info = lab)
      expect_false("lost_se" %in% names(fit$cert$reasons), info = lab)
      N <- cf_ns$re_alias_outer(fit)
      expect_identical(dim(N), c(length(cf_ns$outer_par_names(fit)), 1L),
                       info = lab)
      expect_identical(rownames(N)[abs(N[, 1L]) > 0.5],
                       c("theta_1", "theta_2"), info = lab)
    }
  }
})

test_that("a student-t block beside a gaussian on its columns is no alias", {
  # the sum of a t latent and a gaussian one is not the gaussian of the
  # summed covariance: along the curve sd_a^2 + sd_b^2 fixed the
  # objective of this model moved 0.153 and 0.031 on seeds 1 and 2, so
  # the data determine the split, and a loss of it is not exact
  fit <- suppressWarnings(frm(y ~ x + (1 | gr(g, dist = "student")) +
                                (1 | g2), data = cf_alias_data(1)))
  expect_null(cf_ns$re_alias_outer(fit))
  expect_length(cf_ns$re_alias_pairs(fit), 0L)
  # forced: a "neg" loss of both sds that the flat test does not confirm
  # keeps lost_se
  fit$cache$cert_named <- NULL
  local_mocked_bindings(
    cert_flat_check = function(fit, ...) list(run = TRUE, flat = FALSE),
    se_flat_src = function(fit) c(theta_1 = "neg", theta_2 = "neg"),
    .package = "frmtmb")
  expect_identical(
    unname(cf_ns$se_lost_undetermined(fit, c(theta_1 = "flat",
                                             theta_2 = "flat"))),
    c(FALSE, FALSE))
})

test_that("a loss in an exact null is undetermined whatever else reads it", {
  # forced: tier 3 calls the loss "neg" and the flat test reads it not
  # flat, as rounding can on any seed. The exact null decides
  fit <- suppressWarnings(frm(y ~ x + (1 | g) + (1 | g2),
                              data = cf_alias_data(3), REML = TRUE))
  # a mo() term whose middle category no row holds (helper-mo-flat.R)
  fm <- suppressWarnings(frm(ls ~ mo(inc) + age, data = mo_flat_data()))
  lmo <- cf_ns$sdr_of(fm)$se_lost
  lmo <- lmo[lmo == "flat"]
  expect_length(lmo, 1L)
  # the fits' own verdicts would hold these: read them as the check
  # does, before any verdict
  fit$cache$cert_named <- NULL
  fm$cache$cert_named <- NULL
  local_mocked_bindings(
    cert_flat_check = function(fit, ...) list(run = TRUE, flat = FALSE),
    .package = "frmtmb")
  lost <- c(theta_1 = "flat", theta_2 = "flat")
  neg <- function(fit) c(theta_1 = "neg", theta_2 = "neg")
  local_mocked_bindings(se_flat_src = neg, .package = "frmtmb")
  expect_identical(unname(cf_ns$se_lost_undetermined(fit, lost)),
                   c(TRUE, TRUE))
  # with no exact null, "neg" is not a direction the data leave free
  local_mocked_bindings(re_alias_outer = function(fit) NULL,
                        .package = "frmtmb")
  expect_identical(unname(cf_ns$se_lost_undetermined(fit, lost)),
                   c(FALSE, FALSE))
  # the mo() simplex step no row reads is in the design's null, whatever
  # tier 3 called it
  local_mocked_bindings(
    se_flat_src = function(fit) stats::setNames("neg", names(lmo)),
    .package = "frmtmb")
  expect_true(cf_ns$se_lost_undetermined(fm, lmo))
})

test_that("a flat direction's loadings below the cut leave other SEs", {
  skip_on_cran()
  # the direction theta_1 - theta_2 of two aliased grouping factors on a
  # cumulative fit, given a small loading (at unit diagonal) on every
  # other parameter, as rounding gives a verdict's directions under some
  # BLAS. The cosine test of the standard errors took the thresholds'
  # and the slope's directions as the lost one, and vcov() gave NaN for
  # them. The direction is built here, so no rounding decides the case
  set.seed(1)
  n <- 300L
  ng <- 30L
  d0 <- data.frame(x = stats::rnorm(n),
                   g = factor(rep(seq_len(ng), length.out = n)))
  d0$g2 <- factor(paste0("h", d0$g))
  lat <- 0.5 * d0$x + stats::rnorm(ng, 0, 0.7)[d0$g] + stats::rlogis(n)
  d0$y <- as.integer(cut(lat, c(-Inf, -1, 0, 1, Inf)))
  for (k in cf_draws) {
    d <- d0
    d$x <- d0$x * (1 + 2e-15 * k)
    fit <- suppressMessages(allow_warnings(
      frm(y ~ x + (1 | g) + (1 | g2), data = d, family = cumulative()),
      c(cf_undetermined, "Standard errors are not available")))
    sdr <- cf_ns$sdr_of(fit)
    V0 <- sdr$cov_fixed_raw %||% sdr$cov.fixed
    H <- solve(V0)
    D <- sqrt(abs(diag(H)))
    th <- which(names(fit$opt$par) == "theta")
    on <- cf_ns$outer_par_names(fit)
    for (eps in c(1e-3, 0.05)) {
      N <- matrix(0, length(D), 1)
      N[th, 1] <- c(1, -1) / D[th]
      N[-th, 1] <- eps * sqrt(sum((N[, 1] * D)^2)) / D[-th]
      s0 <- sdr
      s0$cov.fixed <- V0
      dimnames(s0$cov.fixed) <- dimnames(sdr$cov.fixed)
      s0[c("cov_fixed_prop", "cov_fixed_raw", "se_lost", "se_null",
           "se_null_flat")] <- NULL
      f2 <- fit
      f2$cache <- list2env(as.list(fit$cache))
      f2$cache$se_flat_null <- N
      f2$cache$sdr <- cf_ns$sdr_flat_lost(f2, s0, on[th], N, H)
      se <- sqrt(diag(allow_warnings(vcov(f2),
                                     "Standard errors are not available")))
      expect_true(all(is.finite(se)), info = paste(k, eps))
    }
  }
})

test_that("an alias beside a group sd at zero is still flat", {
  skip_on_cran()
  # a third group term without variance sends the SE check to its tier 3,
  # which removes a direction only far below where one-step differences
  # put this alias, so it removes nothing. That must not clear the alias:
  # the SE check's own spectrum has an eigenvalue as flat
  d0 <- cf_alias_data(3)
  set.seed(103)
  d0$h <- factor(sample(12L, nrow(d0), TRUE))
  for (k in cf_draws) {
    fit <- allow_warnings(
      frm(y ~ x + (1 | g) + (1 | g2) + (1 | h), data = cf_ulp(d0, k),
          REML = TRUE),
      cf_alias, require = cf_alias)
    expect_identical(fit$cert$level, "undetermined", info = k)
    expect_setequal(fit$cert$reasons$lost_flat$pars,
                    c("sd_g__Intercept", "sd_g2__Intercept"))
    se <- sqrt(diag(cf_ns$sdr_of(fit)$cov.fixed))
    th <- which(names(se) == "theta")
    expect_true(all(is.nan(se[th])), info = k)
    expect_true(all(is.finite(se[-th])), info = k)
  }
})

# A nonlinear body whose likelihood is exactly level along
# (a, k, log sd) -> (s a, k / s, log sd + log s); only a weak prior on k
# curves it. The fit is moved along that ridge to k = kt and refitted
# from there, so it stops on the ridge.
cf_ridge_fit <- function(seed, kt, k = 0) {
  set.seed(seed)
  d <- data.frame(g = factor(rep(seq_len(8), each = 10)))
  d$x <- stats::rnorm(nrow(d))
  u <- stats::rnorm(8, 0, 0.6)[d$g]
  d$y <- 1 + 0.3 * d$x + exp(0.3 + u)^0.8 + stats::rnorm(nrow(d), 0, 0.3)
  d <- cf_ulp(d, k)
  form <- bf(y ~ c0 + exp(a)^k, c0 ~ 1 + x, a ~ 1 + (1 | g), k ~ 1,
             nl = TRUE)
  pr <- set_prior("normal(0.5, 1000)", nlpar = "k")
  opt <- function(par, fn, gr, lower, upper, control) {
    o <- stats::nlminb(par, fn, gr, control = list(iter.max = 1000,
                                                   eval.max = 2000))
    p <- o$par
    s <- p[4L] / kt
    p[3L] <- p[3L] * s
    p[4L] <- kt
    p[length(p)] <- p[length(p)] + log(abs(s))
    list(par = p, objective = fn(p), convergence = 0L,
         message = "relative convergence (4)")
  }
  f0 <- suppressWarnings(suppressMessages(frm(
    form, data = d, prior = pr,
    control = frmtmb_control(optimizer = opt, restarts = 0))))
  frm(form, data = d, prior = pr,
      start = f0$estimates[c("beta", "betad", "theta")],
      control = frmtmb_control(restarts = 0))
}

test_that("a nonlinear ridge is undetermined whatever its re-read says", {
  skip_on_cran()
  # data seed 77: the design's coordinates are refused as asymmetric, so
  # the natural reading stands; seed 81: they are read, indefinite
  # (about -1.6e-4), which says nothing about the ridge and must not
  # clear it. Two ulp draws each, about 0.3 s a draw
  for (seed in c(77, 81)) {
    for (k in 0:1) {
      fit <- allow_warnings(cf_ridge_fit(seed, 20, k), cf_undetermined,
                            require = cf_undetermined)
      expect_identical(fit$cert$level, "undetermined",
                       info = paste(seed, k))
      expect_true(fit$cert$evidence$flat$flat, info = paste(seed, k))
    }
  }
})

test_that("check_se = \"ignore\" skips the flat test too", {
  skip_on_cran()
  fit <- frm(y ~ x + (1 | g) + (1 | g2), data = cf_alias_data(),
             REML = TRUE, control = frmtmb_control(check_se = "ignore"))
  expect_identical(fit$cert$level, "certified")
  expect_false(fit$cert$evidence$flat$run)
})

test_that("an identified ill-conditioned design is read in its coordinates", {
  # a raw polynomial of degree 4 on [1, 2]: at unit diagonal its Hessian
  # reads below the threshold in the coefficients' coordinates, while
  # lm() gives every coefficient a standard error. In the design's
  # coordinates (orthogonal columns) it is well conditioned
  set.seed(3)
  d0 <- data.frame(x = stats::runif(200, 1, 2))
  d0$y <- sin(3 * d0$x) + stats::rnorm(200, 0, 0.3)
  for (k in cf_draws) {
    fit <- frm(y ~ x + I(x^2) + I(x^3) + I(x^4), data = cf_ulp(d0, k))
    expect_identical(fit$cert$level, "certified")
    H <- fit$obj$he(fit$opt$par)
    S <- H / sqrt(outer(diag(H), diag(H)))
    ev <- eigen((S + t(S)) / 2, symmetric = TRUE, only.values = TRUE)$values
    # the guard's condition holds: the natural reading alone would flag it
    expect_true(min(ev) / max(abs(ev)) < cf_ns$cert_flat_tol, info = k)
    r <- cf_ns$cert_flat_check(fit)
    expect_true(r$run, info = k)
    expect_false(r$flat, info = k)
    expect_true(r$coords %in% c("design", "se"), info = k)
    expect_true(all(is.finite(sqrt(diag(vcov(fit))))))
  }
})

test_that("a parameter another verdict names is held, not read again", {
  set.seed(2)
  d <- data.frame(x = stats::rnorm(100), z = stats::rnorm(100))
  d$y <- 1 + d$x + stats::rnorm(100)
  fit <- frm(y ~ x + z, data = d)
  nm <- cf_ns$cert_flat_names(fit)
  A <- diag(length(nm))
  A[1, 2] <- A[2, 1] <- 1
  expect_true(cf_ns$cert_flat_check(fit, hess = A)$flat)
  # one of the pair is explained: what remains is not flat
  r <- cf_ns$cert_flat_check(fit, hess = A, explained = nm[1])
  expect_true(r$run)
  expect_false(r$flat)
  # every parameter explained: nothing left to read
  expect_false(cf_ns$cert_flat_check(fit, hess = A, explained = nm)$run)
})

test_that("the same model with one grouping term is not flat", {
  skip_on_cran()
  d0 <- cf_alias_data()
  for (k in cf_draws) {
    fit <- frm(y ~ x + (1 | g), data = cf_ulp(d0, k), REML = TRUE)
    r <- cf_ns$cert_flat_check(fit)
    expect_true(r$run, info = k)
    expect_identical(r$source, "richardson", info = k)
    expect_false(r$flat, info = k)
    expect_identical(r$pars, character(0))
    # far from the threshold, not just past it
    expect_true(r$ratio > 1e3 * cf_ns$cert_flat_tol, info = k)
  }
})

test_that("a well-determined fixed-effect model reads the AD Hessian", {
  set.seed(2)
  d0 <- data.frame(x = stats::rnorm(200), z = stats::rnorm(200))
  d0$y <- 1 + 0.5 * d0$x - 0.3 * d0$z + stats::rnorm(200)
  for (k in cf_draws) {
    fit <- frm(y ~ x + z, data = cf_ulp(d0, k))
    r <- cf_ns$cert_flat_check(fit)
    expect_true(r$run, info = k)
    expect_identical(r$source, "ad", info = k)
    expect_false(r$flat, info = k)
    expect_true(r$ratio > 1e3 * cf_ns$cert_flat_tol, info = k)
    # the AD Hessian scaled to unit diagonal, read directly
    H <- fit$obj$he(fit$opt$par)
    H <- (H + t(H)) / 2
    S <- H / sqrt(outer(diag(H), diag(H)))
    ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
    expect_equal(r$ratio, min(ev) / max(abs(ev)),
                 tolerance = 64 * .Machine$double.eps)
  }
})

test_that("Richardson differences match the AD Hessian where both exist", {
  set.seed(4)
  d <- data.frame(x = stats::rnorm(150))
  d$y <- stats::rpois(150, exp(0.5 + 0.4 * d$x))
  fit <- frm(y ~ x, data = d, family = poisson())
  p <- as.numeric(fit$opt$par)
  Had <- fit$obj$he(p)
  Hr <- cf_ns$cert_flat_jacobian(function(q) as.numeric(fit$obj$gr(q)), p)
  expect_true(max(abs(Hr - Had)) < 1e-8 * max(abs(Had)))
})

test_that("one outer parameter is never flat", {
  set.seed(5)
  d0 <- data.frame(y = stats::rexp(50, 0.5))
  for (k in cf_draws) {
    fit <- frm(y ~ 1, data = cf_ulp(d0, k), family = exponential())
    expect_length(fit$opt$par, 1L)
    r <- cf_ns$cert_flat_check(fit)
    expect_true(r$run, info = k)
    expect_identical(r$ratio, 1)
    expect_false(r$flat)
    expect_identical(r$pars, character(0))
  }
})

test_that("a fit with no outer parameters does not run", {
  set.seed(6)
  d <- data.frame(e = stats::runif(40, 1, 2))
  d$y <- stats::rpois(40, d$e)
  fit <- frm(y ~ 0 + offset(log(e)), data = d, family = poisson())
  expect_length(fit$opt$par, 0L)
  r <- cf_ns$cert_flat_check(fit)
  expect_identical(names(r), cf_fields)
  expect_false(r$run)
  expect_identical(r$ratio, NA_real_)
  expect_false(r$flat)
  expect_identical(r$pars, character(0))
})

test_that("a supplied Hessian is read in place of the test's own", {
  set.seed(2)
  d <- data.frame(x = stats::rnorm(100))
  d$y <- 1 + d$x + stats::rnorm(100)
  fit <- frm(y ~ x, data = d)
  np <- length(fit$opt$par)
  own <- cf_ns$cert_flat_check(fit)
  H <- fit$obj$he(fit$opt$par)
  same <- cf_ns$cert_flat_check(fit, hess = H)
  expect_identical(same$source, "supplied")
  expect_identical(same$ratio, own$ratio)
  # a matrix with an exactly flat pair: rows 1 and 2 equal
  A <- diag(np)
  A[1, 2] <- A[2, 1] <- 1
  fl <- cf_ns$cert_flat_check(fit, hess = A)
  expect_true(fl$run)
  expect_true(fl$flat)
  expect_setequal(fl$pars, cf_ns$cert_flat_names(fit)[1:2])
  # not finite, or not the fit's size: not computable
  for (bad in list(replace(H, 1, NaN), H[-1, -1, drop = FALSE], "H")) {
    b <- cf_ns$cert_flat_check(fit, hess = bad)
    expect_false(b$run)
    expect_identical(b$ratio, NA_real_)
    expect_false(b$flat)
    expect_identical(b$source, "supplied")
  }
  # a diagonal entry that is not positive leaves the scaling undefined:
  # the test reads nothing there
  N <- diag(np)
  N[np, np] <- 0
  z <- cf_ns$cert_flat_check(fit, hess = N)
  expect_true(z$run)
  expect_identical(z$ratio, -Inf)
  expect_false(z$flat)
  # a matrix whose asymmetry at unit diagonal is above the bound is not
  # read; one well within it is
  for (f in c(4, 1 / 4)) {
    Q <- diag(np)
    Q[2, 1] <- 2 * f * cf_ns$cert_flat_asym
    q <- cf_ns$cert_flat_check(fit, hess = Q)
    expect_identical(q$run, f < 1)
    expect_false(q$flat)
    if (f > 1) expect_identical(q$ratio, NA_real_)
  }
})

test_that("a gp() block's parameters are named as summary() prints them", {
  set.seed(7)
  d <- data.frame(x = sort(stats::runif(40, 0, 10)))
  d$y <- sin(d$x) + stats::rnorm(40, 0, 0.3)
  fit <- frm(y ~ gp(x), data = d)
  nm <- cf_ns$cert_flat_names(fit)
  expect_length(nm, length(fit$opt$par))
  gp_rows <- rownames(summary(fit)$gp)
  expect_true(length(gp_rows) >= 2L)
  expect_setequal(nm[names(fit$opt$par) == "theta"], gp_rows)
})

test_that("a gp() verdict holds the blocks it judged, not its label's", {
  skip_on_cran()
  # the second response's gp(x, k = 6) ends at its basis's white limit,
  # which the gp_basis edge names by the term. Its sd and length scale lie
  # on the white limit's ridge (8.7e-9 at unit diagonal), the edge's own
  # direction, so the flat test holds them and names nothing. The
  # standard-error check waits on this fit, so nothing else holds them
  set.seed(5)
  d <- data.frame(x = round(stats::runif(60, 0, 6), 1),
                  f = factor(rep(c("a", "b", "c"), length.out = 60)))
  d$y <- 0.5 + ifelse(d$f == "a", sin(d$x),
                      ifelse(d$f == "b", cos(d$x), 0.2 * d$x)) +
    stats::rnorm(60, 0, 0.3)
  set.seed(31)
  d$y2 <- 1 + cos(d$x) * (d$f == "a") + stats::rnorm(60, 0, 0.4)
  for (k in cf_draws) {
    fit <- allow_gp_basis(
      frm(mvbf(bf(y ~ gp(x, by = f, k = 8)), bf(y2 ~ gp(x, k = 6))) +
            set_rescor(FALSE), data = cf_ulp(d, k), family = gaussian()))
    expect_identical(fit$cert$level, "edge", info = k)
    expect_identical(fit$cert$reasons$gp_basis$pars, "gp(x, k = 6)",
                     info = k)
    expect_false(fit$cert$evidence$flat$flat, info = k)
  }
  # ys has two fields of the same label as y2's (c written two ways, so
  # their bases and kernels are the same and their sds trade exactly).
  # The verdict on y2's field holds y2's sd and length scale only: with
  # ys's in, the reading is flat (-9.5e-7 on every draw and both BLAS),
  # where holding every block of the label read 0.932 and the fit read
  # "edge". The standard-error check names the two sds as flat, at the
  # fit or, where it waits, run first by the flat test and said at the
  # fit: the level is "undetermined". The fit is the one from the
  # default start: 14 of the start check's 16 starts end 0.154 higher,
  # where ys's fields reach the white limit too, so the check is off here
  set.seed(41)
  d$ys <- 1 + 0.5 * d$x + stats::rnorm(60, 0, 0.2)
  fo <- mvbf(bf(ys ~ gp(x, k = 6, c = 5 / 4) + gp(x, k = 6, c = 1.25)),
             bf(y2 ~ gp(x, k = 6))) + set_rescor(FALSE)
  fit_of <- function(dk, wait) {
    run <- function() suppressWarnings(suppressMessages(frm(
      fo, data = dk, control = frmtmb_control(starts = 0))))
    if (!wait) return(run())
    with_mocked_bindings(run(), se_check_at_fit = function(fit) FALSE,
                         .package = "frmtmb")
  }
  for (wait in c(FALSE, TRUE)) for (k in cf_draws) {
    dk <- d
    dk$ys <- d$ys * (1 + 2e-15 * k)
    fit <- fit_of(dk, wait)
    at <- paste(k, if (wait) "waiting" else "at the fit")
    expect_identical(fit$cert$level, "undetermined", info = at)
    expect_true("lost_flat" %in% names(fit$cert$reasons), info = at)
    expect_identical(fit$cert$evidence$se, "checked", info = at)
    expect_identical(fit$cert$evidence$flat$se_first, wait, info = at)
    expect_identical(fit$cert$reasons$gp_basis$pars, "gp(x, k = 6)",
                     info = at)
    on <- cf_ns$outer_par_names(fit)
    own <- lapply(fit$frame$re_blocks, function(bk) {
      cf_ns$gp_block_outer(fit, bk)
    })
    # the three blocks share the label; the response tells them apart
    is_y2 <- vapply(fit$frame$re_blocks, function(bk) {
      key <- cf_ns$gp_block_lp(bk, fit$frame)
      identical(fit$frame$linpreds[[key]]$resp, "y2")
    }, NA)
    expect_identical(sum(is_y2), 1L, info = at)
    expect_true(all(unlist(own[is_y2]) %in% fit$cache$cert_named),
                info = at)
    # ys's length scales: no verdict names them
    ys_ls <- vapply(own[!is_y2], `[`, "", 2L)
    expect_false(any(ys_ls %in% fit$cache$cert_named), info = at)
    free <- which(!on %in% unlist(own[is_y2]))
    H <- cf_ns$cert_flat_hessian(fit$obj, fit$opt$par)$H
    expect_true(cf_ns$cert_flat_read(H[free, free, drop = FALSE])$flat,
                info = at)
  }
  # every form of the term maps a block to its own sd and length scales:
  # by-levels, a non-isotropic term, a response of a multivariate model
  # and a nonlinear parameter's term
  set.seed(7)
  e <- data.frame(x = stats::runif(60, 0, 6), z = stats::runif(60, 0, 3),
                  f = factor(rep(c("a", "b"), 30)))
  e$y <- sin(e$x) + stats::rnorm(60, 0, 0.3)
  e$y2 <- cos(e$x) + stats::rnorm(60, 0, 0.3)
  e$yn <- 2 * exp(0.3 * e$z) + sin(e$x) + stats::rnorm(60, 0, 0.3)
  forms <- list(
    bf(y ~ gp(x, by = f, k = 6)),
    bf(y ~ gp(x, z, iso = FALSE, k = 5)),
    mvbf(bf(y ~ gp(x, k = 6)), bf(y2 ~ gp(x, k = 6))) + set_rescor(FALSE),
    bf(yn ~ a * exp(b * z), a ~ gp(x, k = 6), b ~ 1, nl = TRUE))
  for (i in seq_along(forms)) {
    fit <- suppressWarnings(suppressMessages(frm(forms[[i]], data = e)))
    nm <- cf_ns$cert_flat_names(fit)
    on <- cf_ns$outer_par_names(fit)
    seen <- character(0)
    for (bk in fit$frame$re_blocks) {
      own <- cf_ns$gp_block_outer(fit, bk)
      expect_length(own, length(bk$theta_idx))
      expect_true(all(grepl("^(sdgp|lscale)\\(", nm[match(own, on)])),
                  info = i)
      expect_false(any(own %in% seen), info = i)
      seen <- c(seen, own)
    }
  }
})

test_that("a degenerate mixture component's record holds its parameters", {
  skip_on_cran()
  # component 1 ends a step function of x (doubling its latent distances
  # changes the log-likelihood by 3.4e-6), which the component verdict
  # names; its slope and thresholds run off along that direction, so the
  # flat test holds them and does not name it again, and they have no
  # standard error. Components 2 and 3 each have one threshold no row is
  # near; the record holds that one, and their placed thresholds stay in
  # the reading. About 1.2 s a draw, so four draws
  set.seed(20261005 + 31)
  n <- 400
  x <- stats::rnorm(n)
  invisible(list(stats::rnorm(n), sample(c("a", "b"), n, TRUE),
                 stats::rbinom(n, 1, 0.4), stats::rlogis(n), stats::runif(n),
                 stats::runif(n, 0.5, 2)))
  cls3 <- sample(1:3, n, TRUE, prob = c(0.3, 0.3, 0.4))
  lat <- c(1.5, -0.8, 0.3)[cls3] * x + c(1.5, -1.5, 0)[cls3] +
    stats::rlogis(n)
  d <- data.frame(y = as.integer(cut(lat, c(-Inf, -1.5, 0, 1.5, Inf))),
                  x = x)
  for (k in 0:3) {
    dk <- d
    dk$x <- d$x * (1 + 2e-15 * k)
    fit <- suppressWarnings(suppressMessages(
      frm(bf(y ~ x), family = mixture(cumulative("probit"),
                                      sratio("cloglog"), acat()), data = dk)))
    rs <- fit$cert$reasons
    # the far threshold of components 2 and 3 is the run-off kind
    # (ord_degenerate) or the unplaced kind (ord_unplaced) by which side
    # of the cut its nearest latent distance falls, and that moves with
    # the platform's rounding (some ulp draws on the ubuntu and macOS
    # runners); both are the SE level and hold the same parameters
    why <- intersect(c("ord_unplaced", "ord_degenerate"), names(rs))
    expect_length(why, 1L)
    # so the level does not move with it: SE, or short where the stop is
    expect_true(fit$cert$level %in% c("se", if (any(c(
      "code", "gradient", "gradient_nonfinite") %in% names(rs))) "short"),
      info = paste(k))
    held <- rs[[why[1L]]]$pars
    expect_true("mu1_x" %in% held, info = paste(k))
    expect_null(rs$flat)
    placed <- c("tau_raw2_1", "tau_raw2_2", "tau_raw3_2", "tau_raw3_3")
    expect_setequal(held,
                    c("mu1_x", "tau_raw1_1", "tau_raw1_2", "tau_raw1_3",
                      "tau_raw2_3", "tau_raw3_1"))
    on <- cf_ns$outer_par_names(fit)
    expect_false(any(match(placed, on) %in% cf_ns$cert_flat_explained(fit)),
                 info = paste(k))
    fe <- suppressWarnings(fixef(fit))
    lost <- cf_ns$sdr_of(fit)$se_lost
    expect_identical(unname(lost[c("mu1_x", "tau_raw1_1")]),
                     rep("degenerate", 2L), info = paste(k))
    expect_true(all(is.nan(fe[c("mu1_x", paste0("mu1_Intercept[", 1:3, "]")),
                           "Est.Error"])), info = paste(k))
    # a lost threshold has no standard error, never one of 0 (the
    # reference BLAS showed 0 and an interval of zero width)
    expect_true(is.nan(fe["mu3_Intercept[1]", "Est.Error"]), info = paste(k))
    expect_true(all(is.finite(fe[c("mu2_x", "mu3_x", "mu2_Intercept[1]",
                                   "mu3_Intercept[2]"), "Est.Error"])),
                info = paste(k))
  }
})

test_that("a degenerate mixture component reads se under every check_se", {
  skip_on_cran()
  # the data of the test above. Under check_se = "ignore" no threshold
  # has a standard error to name the component by, so the verdict is
  # ord_degenerate; it was a plain warning with no record, and the fit
  # read "certified" while it warned that its estimates run off
  set.seed(20261005 + 31)
  n <- 400
  x <- stats::rnorm(n)
  invisible(list(stats::rnorm(n), sample(c("a", "b"), n, TRUE),
                 stats::rbinom(n, 1, 0.4), stats::rlogis(n), stats::runif(n),
                 stats::runif(n, 0.5, 2)))
  cls3 <- sample(1:3, n, TRUE, prob = c(0.3, 0.3, 0.4))
  lat <- c(1.5, -0.8, 0.3)[cls3] * x + c(1.5, -1.5, 0)[cls3] +
    stats::rlogis(n)
  d <- data.frame(y = as.integer(cut(lat, c(-Inf, -1.5, 0, 1.5, Inf))),
                  x = x)
  fam <- mixture(cumulative("probit"), sratio("cloglog"), acat())
  for (cs in c("ignore", "warning", "default")) {
    ctl <- if (cs == "default") frmtmb_control() else
      frmtmb_control(check_se = cs)
    w <- list()
    fit <- withCallingHandlers(
      suppressMessages(frm(bf(y ~ x), family = fam, data = d, control = ctl)),
      warning = function(cnd) {
        w[[length(w) + 1L]] <<- cnd
        invokeRestart("muffleWarning")
      })
    # the standard-error check also finds two thresholds flat (tau_raw2_3
    # and tau_raw3_1 on this data set); the component verdict holds them,
    # so they keep its level and do not make the fit "undetermined"
    expect_identical(fit$cert$level, "se", info = cs)
    expect_false("lost_flat" %in% names(fit$cert$reasons), info = cs)
    deg <- Filter(function(cnd) grepl("degenerate boundary",
                                      conditionMessage(cnd)), w)
    expect_length(deg, 1L)
    expect_s3_class(deg[[1L]], "frmtmb_cert_se")
    rs <- fit$cert$reasons
    # with no standard errors there is no unplaced kind; otherwise the
    # far threshold's kind moves with rounding (the test above)
    why <- if (cs == "ignore") "ord_degenerate" else
      intersect(c("ord_unplaced", "ord_degenerate"), names(rs))[1L]
    expect_true(why %in% names(rs), info = cs)
    expect_true("mu1_x" %in% rs[[why]]$pars, info = cs)
    fe <- suppressWarnings(fixef(fit))
    expect_true(all(is.nan(fe[c("mu1_x", paste0("mu1_Intercept[", 1:3, "]")),
                           "Est.Error"])), info = cs)
  }
})

test_that("a waiting standard-error check runs before a flat reading", {
  skip_on_cran()
  # a degree-8 raw polynomial with (1 | g) on data with no group effect:
  # the sd ends at its boundary. With the standard-error check waiting
  # for the first use (as at fewer than 176 evaluations), the sd is not
  # yet held, the design's re-read with it in is too asymmetric to trust,
  # and the natural reading of the identified design is flat. The check's
  # analysis runs first, names the sd, and the coefficients keep lm()'s
  # standard errors. What it names is said at the fit, so the certificate
  # there is the one after the first use
  local_mocked_bindings(se_check_at_fit = function(fit) FALSE,
                        .package = "frmtmb")
  set.seed(1)
  d <- data.frame(x = stats::runif(300, 1, 2),
                  g = factor(rep(1:20, length.out = 300)))
  d$y <- sin(3 * d$x) + stats::rnorm(300, 0, 0.3)
  for (j in 1:8) d[[paste0("x", j)]] <- d$x^j
  fo <- y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + (1 | g)
  lmf <- stats::lm(y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8, data = d)
  lm_se <- unname(sqrt(diag(stats::vcov(lmf)) * (300 - 9) / 300))
  for (k in cf_draws) {
    fit <- suppressMessages(frm(fo, data = cf_ulp(d, k)))
    fl <- fit$cert$evidence$flat
    expect_true(fl$se_first, info = k)
    expect_false(fl$flat, info = k)
    # the sd at its boundary, an edge
    expect_identical(fit$cert$level, "edge", info = k)
    expect_identical(fit$cert$evidence$se, "checked", info = k)
    se <- unname(sqrt(diag(suppressWarnings(suppressMessages(vcov(fit))))))
    expect_lt(max(abs(se / lm_se - 1)), 1e-3)
    expect_identical(cf_ns$fit_cert(fit)$level, "edge", info = k)
  }
})

test_that("the check leaves the objective's state as it found it", {
  skip_on_cran()
  d0 <- cf_alias_data()
  fit <- frm(y ~ x + (1 | g), data = d0)
  # every value the objective's environment and the fit's cache hold,
  # not only the fields obj_state_save() restores, so a field the restore
  # misses fails here
  snap <- function(env) {
    nm <- setdiff(ls(env, all.names = TRUE), "...")
    keep <- nm[!vapply(nm, function(n) {
      v <- get(n, envir = env)
      is.function(v) || is.environment(v) || typeof(v) == "externalptr"
    }, NA)]
    mget(keep, envir = env)
  }
  env0 <- snap(fit$obj$env)
  cache0 <- snap(fit$cache)
  opt0 <- fit$opt
  expect_true(all(c("last.par", "last.par.best") %in% names(env0)))
  r <- cf_ns$cert_flat_check(fit)
  expect_identical(r$source, "richardson")
  expect_identical(snap(fit$obj$env), env0)
  expect_identical(snap(fit$cache), cache0)
  expect_identical(fit$opt, opt0)
})

test_that("a steep direction does not make the others look flat", {
  skip_on_cran()
  # a maximum at xi = -0.99909: the upper end of the support lies 9e-7
  # above the largest observation, so one direction is very steep, and
  # location and scale read below the threshold against it
  set.seed(1030138)
  d0 <- data.frame(y = (stats::rexp(1000)^0.99 - 1) / -0.99)
  for (k in 0:4) {
    fit <- allow_warnings(
      frm(y ~ 1, family = gen_extreme_value(link_xi = "identity"),
          data = cf_ulp(d0, k)),
      "Below -0.5 the maximum is not regular")
    expect_identical(fit$cert$level, "edge", info = k)
    H <- fit$obj$he(fit$opt$par)
    D <- 1 / sqrt(diag(H))
    ref <- D * sqrt(diag(chol2inv(chol(H * outer(D, D)))))
    expect_equal(unname(sqrt(diag(cf_ns$sdr_of(fit)$cov.fixed))), ref,
                 tolerance = 1e-3, info = k)
  }
})
