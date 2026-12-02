# A separated fit beside the gp() white-limit gate (R/fit.R
# check_convergence(), R/gp-start.R gp_basis_message()): the estimates run
# toward infinity, so no field there is a boundary fit at a maximum. Rows:
# dev/reviews/rel084-review-sepgp2.R (QSEP); dev/gp-findings.md, 5679.

gps_row <- function(s) {
  set.seed(9800 + s)
  x <- sort(stats::runif(200, 0, 10))
  K <- exp(-outer(x, x, "-")^2 / (2 * 0.7^2)) + diag(1e-8, 200)
  f <- as.vector(t(chol(K)) %*% stats::rnorm(200))
  g <- factor(sample(c("a", "b", "c"), 200, TRUE))
  y <- stats::rbinom(200, 1, stats::plogis(1.5 * f))
  y[g == "c"] <- 1L
  data.frame(x = x, g = g, y = y)
}

test_that("a separated fit gets no boundary message for its field", {
  # 0.84.0 at code 1 (seeds 2 and 4 of 8) said "Boundary fit: ... The
  # fitted field and its predictions hold" beside the separation warning
  skip_on_cran()
  for (s in c(2L, 4L)) {
    msgs <- character(0)
    warned <- character(0)
    # the separation warning and the field's white-limit warning are this
    # fit's; their classes are recorded on the way to allow_warnings()
    fit <- allow_warnings(
      withCallingHandlers(
        frm(y ~ g + gp(x, k = 5), family = bernoulli(), data = gps_row(s)),
        message = function(m) {
          msgs <<- c(msgs, class(m)[1L])
          invokeRestart("muffleMessage")
        },
        warning = function(w) warned <<- c(warned, class(w)[1L])),
      c("The data separate the outcomes", "spacing its basis resolves"),
      require = c("The data separate the outcomes",
                  "spacing its basis resolves"))
    expect_true("frmtmb_separation" %in% warned)
    expect_true("frmtmb_gp_basis" %in% warned)
    expect_false("frmtmb_gp_basis" %in% msgs)
    expect_true("frmtmb_separation" %in% fit$cache$conv_classes)
  }
})
