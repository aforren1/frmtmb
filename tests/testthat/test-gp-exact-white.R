# An exact gp() whose length scale ran below the distances between its
# positions (R/gp-start.R gp_exact_white()): the field there is an
# independent effect per position, the likelihood is level toward a length
# scale of 0, and the length scale is at the end of its range. Rows:
# dev/gpselimit-exact.R; numbers in dev/gp-findings.md, 4991.

gpw_row <- function(rep, seed, k = 0) {
  set.seed(7700 + 10 * rep + seed)
  xs <- sort(stats::runif(40, 0, 10))
  u <- stats::rnorm(40)
  x <- rep(xs, each = rep)
  y <- rep(u, each = rep) + 0.3 * stats::rnorm(40 * rep)
  data.frame(x = x, y = y * (1 + 2e-15 * k))
}

# every condition of a fit, the boundary message muffled and kept
gpw_fit <- function(d, fo = bf(y ~ gp(x))) {
  said <- character(0)
  fit <- withCallingHandlers(frm(fo, data = d, family = gaussian()),
    message = function(m) {
      if (inherits(m, "frmtmb_boundary_fit")) {
        said <<- c(said, class(m)[1L])
        invokeRestart("muffleMessage")
      }
    })
  attr(fit, "said") <- said
  fit
}

# the field's log sdgp and log length scale: the last two outer parameters
# of y ~ gp(x) on a gaussian response
gpw_se <- function(fit) {
  se <- sqrt(diag(vcov(fit, full = TRUE)))
  unname(utils::tail(se, 2L))
}

test_that("an exact field's length scale at its white limit has one verdict", {
  # 0.84.0: rep 3 seed 2 ends at 0.18 of the smallest gap, level toward 0;
  # in a fresh process the length scale kept a standard error (0.12, CI 0 to
  # Inf), in one that had evaluated the objective elsewhere it was lost as
  # "concave", each time with no condition
  skip_on_cran()
  for (seed in c(2L, 4L)) {
    fit <- gpw_fit(gpw_row(3, seed))
    expect_identical(attr(fit, "said"), "frmtmb_gp_white")
    se <- gpw_se(fit)
    expect_true(is.finite(se[[1L]]))
    expect_true(is.nan(se[[2L]]))
    kind <- fit$cache$se_boundary_kind
    expect_identical(unname(kind[length(kind)]), "limit")
  }
  # the same verdict after the objective was read at other points first
  fit <- gpw_fit(gpw_row(3, 2L))
  p <- fit$opt$par
  for (t in c(-2, -12, 2)) {
    q <- p
    q[length(q)] <- q[length(q)] + t
    fit$obj$fn(q)
  }
  fit$obj$fn(p)
  fit$cache$sdr <- NULL
  se <- gpw_se(fit)
  expect_true(is.finite(se[[1L]]))
  expect_true(is.nan(se[[2L]]))
})

test_that("the white verdict holds on every rounding", {
  skip_on_cran()
  for (k in c(5L, 13L)) {
    fit <- gpw_fit(gpw_row(3, 2L, k))
    expect_identical(attr(fit, "said"), "frmtmb_gp_white")
    expect_true(is.nan(gpw_se(fit)[[2L]]))
  }
})

test_that("a length scale inside its range keeps its standard error", {
  set.seed(4991)
  d <- data.frame(x = sort(stats::runif(40, 0, 10)))
  d$y <- sin(d$x) + 0.3 * stats::rnorm(40)
  fit <- gpw_fit(d)
  expect_identical(attr(fit, "said"), character(0))
  se <- gpw_se(fit)
  expect_true(all(is.finite(se)))
  ns <- asNamespace("frmtmb")
  bk <- Filter(function(b) identical(b$covstruct, "gp"),
               fit$frame$re_blocks)[[1L]]
  expect_false(ns$gp_exact_white(fit, bk))
})
