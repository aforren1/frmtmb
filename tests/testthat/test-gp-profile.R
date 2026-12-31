# The profile start of an exact gp() beside another parameter's predictor
# (R/gp-start.R gp_profile_relin()): `bf(y ~ gp(x), sigma ~ z)` can have two
# maxima that differ in the length scale and in sigma's coefficients
# together, which no start for the field alone reaches. Rows: the gsigma
# rows of a measured sweep.

# starts = 0 on every fit (frm_no_starts()): the profile start is the subject,
# and the start check's refit would replace the point it reaches
frm <- frm_no_starts

gpp_row <- function(curve, n, seed, k = 0) {
  set.seed(74000 + seed * 31 + n)
  x <- sort(round(stats::runif(n, 0, 10), 4))
  f <- switch(curve, step = 2 * (x > 5) - 1, smooth = sin(x))
  d <- data.frame(x = x, z = stats::rnorm(n), y = f + 0.02 * stats::rnorm(n))
  d$y <- d$y * (1 + 2e-15 * k)
  d
}

test_that("a field beside sigma's predictor reaches the higher maximum", {
  # 0.84.0 stopped 1.45 below the maximum a theta start reaches (34.41
  # against 35.86), at code 0 with no warning; sigma's z coefficient there
  # is -2.13 against the stop's -0.77
  skip_on_cran()
  fo <- bf(y ~ gp(x), sigma ~ z)
  for (s in 1:2) {
    d <- gpp_row("step", 40L, s)
    fit <- frm(fo, data = d, family = gaussian())
    l0 <- as.numeric(logLik(fit))
    # the reference: the best of the record's theta starts
    ref <- -Inf
    for (th in list(c(log(0.7552), log(0.7996)), c(0, log(0.3)),
                    c(0, log(1)), c(log(1.5), log(0.3)))) {
      r <- frm(fo, data = d, family = gaussian(), start = list(theta = th))
      if (identical(r$opt$convergence, 0L)) {
        ref <- max(ref, as.numeric(logLik(r)))
      }
    }
    expect_true(is.finite(ref))
    expect_gte(l0, ref - 1e-6 * abs(ref))
    expect_identical(fit$opt$convergence, 0L)
  }
})

test_that("the profile start holds on every rounding of the data", {
  skip_on_cran()
  fo <- bf(y ~ gp(x), sigma ~ z)
  ref <- as.numeric(logLik(frm(fo, data = gpp_row("step", 40L, 1L),
                               family = gaussian(),
                               start = list(theta = c(log(0.7552),
                                                      log(0.7996))))))
  for (k in c(3L, 11L, 19L)) {
    l0 <- as.numeric(logLik(frm(fo, data = gpp_row("step", 40L, 1L, k),
                                family = gaussian())))
    expect_gte(l0, ref - 1e-6 * abs(ref))
  }
})

test_that("the profile start is asked only beside another predictor", {
  d <- gpp_row("smooth", 40L, 1L)
  ns <- asNamespace("frmtmb")
  applies <- function(fo, fam = gaussian()) {
    fit <- frm(fo, data = d, family = fam, se = FALSE)
    ns$gp_profile_applies(fit$frame)
  }
  expect_true(applies(bf(y ~ gp(x), sigma ~ z)))
  # a constant sigma: no other predictor moves with the field
  expect_false(applies(bf(y ~ gp(x))))
  expect_false(applies(bf(y ~ z + gp(x))))
  # sigma by an intercept alone is a constant too
  expect_false(applies(bf(y ~ gp(x), sigma ~ 1)))
  # a field in sigma is no predictor gp_mean_relin() reads
  expect_false(applies(bf(y ~ z, sigma ~ gp(x))))
})

test_that("a fit already at its maximum keeps it under the profile start", {
  skip_on_cran()
  # the profile reads lower on both sides here, so the fit is the 0.84.0
  # route's, bit for bit
  d <- gpp_row("smooth", 40L, 1L)
  fo <- bf(y ~ gp(x), sigma ~ z)
  fit <- frm(fo, data = d, family = gaussian())
  local_mocked_bindings(gp_profile_applies = function(frame) FALSE,
                        .package = "frmtmb")
  off <- frm(fo, data = d, family = gaussian())
  expect_identical(fit$opt$par, off$opt$par)
})

test_that("the profile start reaches the same maximum under sigma ~ s(z)", {
  # sigma's z term written as a smooth: the higher maximum is the 35.86 of
  # sigma ~ z. With every step capped at 5 iterations the first step up read
  # 32.11, below the fit's 34.41, and the start stayed short, silent
  skip_on_cran()
  d <- gpp_row("step", 40L, 1L)
  fit <- frm(bf(y ~ gp(x), sigma ~ s(z, k = 5)), data = d,
             family = gaussian())
  # the reference: sigma ~ z from the record's theta start, which reaches
  # that maximum on 0.84.0 as well. sigma ~ s(z, k = 5) holds sigma ~ z as
  # its smooth's sd goes to 0 (the null space is linear in z)
  ref <- frm(bf(y ~ gp(x), sigma ~ z), data = d, family = gaussian(),
             start = list(theta = c(log(0.7552), log(0.7996))))
  l0 <- as.numeric(logLik(fit))
  l1 <- as.numeric(logLik(ref))
  expect_gte(l0, l1 - 1e-6 * abs(l1))
  expect_identical(fit$opt$convergence, 0L)
  # the pin: without the profile start the fit stops more than a nat
  # below the reference (34.41 against 35.86), so the check above is not
  # met by the default route alone (the start check, which also reaches
  # it, off)
  local_mocked_bindings(gp_profile_applies = function(frame) FALSE,
                        .package = "frmtmb")
  off <- frm(bf(y ~ gp(x), sigma ~ s(z, k = 5)), data = d,
             family = gaussian(), control = frmtmb_control(starts = 0))
  expect_gt(l1 - as.numeric(logLik(off)), 1)
})

test_that("the ladder's inner solves are warm, and its point is the tape's", {
  # each solve starts at the modes of the one before, where TMB's own rule
  # starts it at the fit's: on Gamma rows that took 1.9 times as long
  skip_on_cran()
  set.seed(74000 + 3 * 31 + 40)
  x <- sort(round(stats::runif(40, 0, 10), 4))
  z <- stats::rnorm(40)
  stats::rnorm(40)
  y0 <- stats::rgamma(40, 400, 400 / exp((sin(x) + 0.4 * sin(10 * x)) / 2))
  for (k in c(0, 3, 11)) {
    d <- data.frame(x = x, z = z, y = y0 * (1 + 2e-15 * k))
    fo <- bf(y ~ gp(x), shape ~ z)
    local_mocked_bindings(gp_profile_applies = function(frame) FALSE,
                          .package = "frmtmb")
    off <- frm(fo, data = d, family = Gamma(link = "log"))
    obj <- off$obj
    rs <- obj$env$random.start
    p <- frmtmb:::gp_profile_relin(obj, off$frame, off$opt$par)
    expect_identical(obj$env$random.start, rs)
    expect_false(is.null(p), info = paste(k))
    # read again on a tape that never saw the ladder
    fresh <- frm(fo, data = d, family = Gamma(link = "log"),
                 dry_run = "objective")$obj
    v <- fresh$fn(p)
    expect_lt(v, off$opt$objective - 1e-6)
    expect_equal(as.numeric(v), as.numeric(obj$fn(p)), tolerance = 1e-8)
  }
})

test_that("refit() reads the profile start, as a cold fit does", {
  # refit() kept the warm start and skipped the profile start: on a new
  # response it stopped 6.63 nats below a cold fit on that response, at
  # code 0 with no warning
  skip_on_cran()
  fo <- bf(y ~ gp(x), sigma ~ z)
  d <- gpp_row("step", 40L, 1L)
  y2 <- 2 * (d$x > 5) - 1 + 0.02 * stats::rnorm(40L)
  f0 <- frm(fo, data = d, family = gaussian())
  r <- refit(f0, newresp = y2)
  d$y <- y2
  cold <- frm(fo, data = d, family = gaussian())
  l1 <- as.numeric(logLik(cold))
  expect_gte(as.numeric(logLik(r)), l1 - 1e-6 * abs(l1))
})
