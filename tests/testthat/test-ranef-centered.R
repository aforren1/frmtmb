# ranef() and coef() on a fit whose random slope autoscale centers. The
# fit holds its outer covariance as a factor of the centered coordinates
# (prefit_cov()), which is no repair, so its Est.Error is read from the
# centered joint precision by sparse solves (re_cov_ctx(), route
# "sparse"). The dense route took 32.6 s and 1.2 GB at 3000 groups, and
# above options(frmtmb.ranef_dense_max = ) it gave NA with a warning that
# named a repair (release review of 0.85.0, F1).

centered_year <- function(seed, s, k = 0) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  eta <- 0.5 + stats::rnorm(20, 0, 0.5)[g] +
    stats::rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  y <- (eta + stats::rnorm(300)) * (1 + 2e-15 * k)
  data.frame(g = g, x = 2000 + s * z, y = y)
}

# the fit, its standardized twin, and the twin's Est.Error of ranef()
# (b) and coef() (beta + b) mapped exactly into x's units: b = A b' with
# A = [[1, -m/s], [0, 1/s]]
centered_pair <- function(d) {
  m <- mean(d$x)
  sx <- stats::sd(d$x)
  dz <- d
  dz$x <- (d$x - m) / sx
  w <- character(0)
  fd <- withCallingHandlers(
    allow_at_max(frm(y ~ x + (1 + x | g), data = d)),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    })
  fz <- allow_at_max(frm(y ~ x + (1 + x | g), data = dz))
  jc <- get_joint_cov(fz)
  bj <- which(jc$names == "b")
  fb <- which(jc$names == "beta")
  A <- matrix(c(1, 0, -m / sx, 1 / sx), 2)
  nl <- nlevels(d$g)
  re <- t(vapply(seq_len(nl), function(l) {
    sqrt(diag(jc_quad(jc, A, bj[2 * l - 1:0])))
  }, numeric(2)))
  co <- t(vapply(seq_len(nl), function(l) {
    sqrt(diag(jc_quad(jc, cbind(A, A), c(fb, bj[2 * l - 1:0]))))
  }, numeric(2)))
  list(fd = fd, warnings = w, re = re, co = co)
}

est_error <- function(fit, what) {
  r <- if (what == "ranef") ranef(fit)$g else coef(fit)$g
  unname(r[, "Est.Error", ])
}

test_that("a centered fit reads ranef() and coef() on the sparse route", {
  for (s in c(1, 0.1)) {
    p <- centered_pair(centered_year(1, s))
    expect_identical(p$warnings, character(0), label = s)
    expect_false(is.null(sdr_joint_of(p$fd)$joint_center), label = s)
    expect_false(is.null(sdr_of(p$fd)$cov_fixed_root), label = s)
    expect_identical(re_cov_ctx(p$fd)$route, "sparse", label = s)
    expect_lt(max(abs(est_error(p$fd, "ranef") / p$re - 1)), 1e-3,
              label = paste(s, "ranef Est.Error against the twin"))
    expect_lt(max(abs(est_error(p$fd, "coef") / p$co - 1)), 1e-3,
              label = paste(s, "coef Est.Error against the twin"))
  }
})

test_that("a centered fit above ranef_dense_max still has its Est.Error", {
  p <- centered_pair(centered_year(2, 1))
  old <- options(frmtmb.ranef_dense_max = 10L)
  on.exit(options(old), add = TRUE)
  # the joint parameters are above the limit of 10, where the dense route
  # gave NA with a frmtmb_ranef_dense warning
  expect_gt(length(p$fd$obj$env$par), 10L)
  got <- NULL
  expect_no_warning(got <- est_error(p$fd, "ranef"))
  expect_identical(sum(is.na(got)), 0L)
  expect_lt(max(abs(got / p$re - 1)), 1e-3)
  expect_no_warning(gco <- est_error(p$fd, "coef"))
  expect_identical(sum(is.na(gco)), 0L)
  expect_lt(max(abs(gco / p$co - 1)), 1e-3)
})

test_that("above joint_root_limit() ranef() skips the reader check", {
  # Above the limit a centered fit has no dense centered factor, and
  # joint_precision() measures readers that invert the mapped Q
  # (joint_reader_check(), once per fit). ranef() reads Qc and inverts
  # nothing, so it neither runs that check nor says its loss: at
  # x = 2000 + 0.1 z the check finds 1.7e-4 for fitted(), where ranef()
  # is exact (short check of the 0.85.0 release review).
  old <- options(frmtmb.joint_root_max = 10L)
  on.exit(options(old), add = TRUE)
  for (s in c(1, 0.1)) {
    p <- centered_pair(centered_year(1, s))
    expect_identical(p$warnings, character(0), label = s)
    got <- NULL
    expect_no_warning(got <- est_error(p$fd, "ranef"))
    expect_identical(re_cov_ctx(p$fd)$route, "sparse", label = s)
    expect_null(sdr_of(p$fd)$joint_root, label = s)
    expect_false(isTRUE(p$fd$cache$joint_checked), label = s)
    expect_lt(max(abs(got / p$re - 1)), 1e-3, label = s)
    expect_lt(max(abs(est_error(p$fd, "coef") / p$co - 1)), 1e-3,
              label = s)
    # a later reader of the mapped Q still runs the check; where it
    # warns, the warning does not name ranef(), which kept its digits
    w <- character(0)
    lossy <- FALSE
    withCallingHandlers(fitted(p$fd), warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      if (inherits(cnd, "frmtmb_joint_lossy")) lossy <<- TRUE
      invokeRestart("muffleWarning")
    })
    expect_true(isTRUE(p$fd$cache$joint_checked), label = s)
    expect_false(any(grepl("ranef()", w, fixed = TRUE)), label = s)
    # at s = 0.1 the check warns, so the line above reads a real message
    if (s == 0.1) expect_true(lossy, label = s)
  }
})

test_that("the sparse route holds on every rounding of the response", {
  skip_on_cran()
  for (k in 0:19) {
    p <- centered_pair(centered_year(3, 1, k))
    expect_identical(p$warnings, character(0), label = k)
    expect_identical(re_cov_ctx(p$fd)$route, "sparse", label = k)
    expect_lt(max(abs(est_error(p$fd, "ranef") / p$re - 1)), 1e-3,
              label = k)
  }
})

test_that("a centered joint that cannot be read exactly is not route sparse", {
  # The sparse route needs K in the dimensions of the joint precision and
  # a Qc that factors. Without either it factored the mapped Q with no
  # reader check, or fell to route "jc", while joint_lossy_warn() said
  # ranef() kept its digits (short checks of the 0.85.0 release, L3, N1).
  d <- centered_year(1, 1)
  for (how in c("K", "Qc")) {
    fd <- allow_at_max(frm(y ~ x + (1 + x | g), data = d))
    sdr <- sdr_joint_of(fd)
    expect_true(re_centered_exact(fd, sdr), label = how)
    if (how == "K") {
      sdr$joint_center$K <- NULL
    } else {
      sdr$joint_center$Qc <- -sdr$joint_center$Qc
    }
    fd$cache$sdr <- sdr
    expect_false(re_centered_exact(fd, sdr_of(fd)), label = how)
    expect_identical(re_cov_ctx(fd)$route, "jc", label = how)
  }
})
