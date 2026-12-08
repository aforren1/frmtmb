# gp(x, by = g, scale = FALSE) where a level of g has one distinct value
# of x. Every distance in that level is 0, so the likelihood does not
# read its length scale: the start ran it to -Inf and the fit stopped
# after one iteration with every sdgp at its start value. Before that,
# the one-position block stopped with "incorrect number of dimensions".
# brms 2.24.0 fits the model from the length scale's prior (its
# standata() has Nsubgp_1 = 15 15 1); frmtmb refuses it by name.

gp1_data <- function(xc) {
  set.seed(1)
  d <- data.frame(x = c(stats::runif(30, 0, 10), xc),
                  g = factor(c(rep(c("a", "b"), 15), "c", "c", "c")))
  d$y <- sin(d$x) + 0.05 * stats::rnorm(nrow(d))
  d
}

test_that("a gp() level with one distinct position is refused by name", {
  d <- gp1_data(c(5, 5, 5))
  err <- expect_error(frm(bf(y ~ g + gp(x, by = g, scale = FALSE)),
                          data = d, dry_run = "frame"),
                      "one distinct position", fixed = TRUE)
  expect_match(conditionMessage(err), "gp(x)", fixed = TRUE)
  expect_match(conditionMessage(err), "[g = c]", fixed = TRUE)
  expect_match(conditionMessage(err), "no length scale to estimate",
               fixed = TRUE)
})

test_that("a level with three distinct positions still fits", {
  # the guard's condition absent: the same data with level c at 4, 5, 6
  d <- gp1_data(c(4, 5, 6))
  fit <- suppressMessages(frm(bf(y ~ g + gp(x, by = g, scale = FALSE)),
                              data = d))
  expect_identical(fit$opt$convergence, 0L)
  # the value 0.87.1, which had no refusal, reaches on these data too
  expect_equal(as.numeric(logLik(fit)), 11.9095504466, tolerance = 1e-8)
})
