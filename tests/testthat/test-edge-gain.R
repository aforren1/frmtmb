# A fit at a correlation limit is judged short by a Newton step. The
# gradient of the block's log sds is rounding that far out, so the step
# is taken where the correlation is pulled back. The stops are placed by
# `start` with one evaluation, so that no optimizer's rounding decides
# where the correlation ends.

edge_data <- function() {
  set.seed(4)
  g <- factor(rep(1:25, each = 12))
  z <- stats::rnorm(300)
  b0 <- stats::rnorm(25)
  data.frame(g = g, z = z,
             y = stats::rbinom(300, 20,
                               stats::plogis(0.7 * b0[g] + 0.5 * b0[g] * z)))
}

# the fit left at the outer point `p`
stop_at <- function(p, d) {
  st <- split(unname(p), factor(names(p), unique(names(p))))
  frm(y | trials(20) ~ z + (1 + z | g), data = d, family = binomial(),
      start = st,
      control = frmtmb_control(starts = 0, autoscale = FALSE, restarts = 0,
                               optCtrl = list(iter.max = 1, eval.max = 1)))
}

test_that("a maximum at a correlation limit is not called short", {
  skip_on_cran()
  d <- edge_data()
  f <- suppressWarnings(allow_boundary(
    frm(y | trials(20) ~ z + (1 + z | g), data = d, family = binomial())))
  p <- f$opt$par
  j <- length(p)
  expect_gt(p[[j]], 70)
  read <- 0L
  for (t in c(5000, 6000, 7000, 8000)) {
    p[j] <- t
    w <- character(0)
    s <- withCallingHandlers(allow_boundary(stop_at(p, d)),
                             warning = function(w1) {
                               w <<- c(w, conditionMessage(w1))
                               invokeRestart("muffleWarning")
                             })
    if (s$opt$convergence == 0) next
    read <- read + 1L
    expect_identical(w, character(0), label = t)
    expect_lt(s$opt$objective - f$opt$objective, 1e-4)
  }
  expect_gt(read, 1L)
})

test_that("a stop short beside a correlation limit is called short", {
  skip_on_cran()
  d <- edge_data()
  f <- suppressWarnings(allow_boundary(
    frm(y | trials(20) ~ z + (1 + z | g), data = d, family = binomial())))
  p <- f$opt$par
  j <- length(p)
  p[j] <- 5000
  for (off in c(0.01, 0.1)) {
    q <- p
    q[3] <- q[3] + off
    w <- character(0)
    s <- withCallingHandlers(stop_at(q, d), warning = function(w1) {
      w <<- c(w, conditionMessage(w1))
      invokeRestart("muffleWarning")
    })
    short <- s$opt$objective - f$opt$objective
    expect_true(any(grepl("did not report convergence", w)), label = off)
    # the gain the warning reports is the distance to the maximum
    expect_equal(as.numeric(s$cache$conv_room), short, tolerance = 0.15,
                 label = off)
  }
})
