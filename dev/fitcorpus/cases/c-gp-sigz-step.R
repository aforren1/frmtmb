# gaussian y ~ gp(x), sigma ~ z, a wiggle and a step at low noise: the
# profile start climbs past a deep step.
case <- list(
  id = "c-gp-sigz-step",
  kind = "CONTROL",
  source = paste(
    "path gp_second_descent (pruning round): gs_multi_row(72552, 0.005) of",
    "tests/testthat/test-gp-start.R; without gp_profile_relin() the fit stops",
    "23.63 short, code 0, no warning"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "gp exact",
  method = "ML",
  packages = character(0),
  seed = 72552L,
  data = function(seed) {
    s <- 0.005
    set.seed(seed)
    n <- 60L
    x <- sort(round(stats::runif(n, 0, 10), 4))
    z <- stats::rnorm(n)
    # the grid drew a second coordinate and two groupings here
    stats::runif(n)
    sample(c("a", "b"), n, TRUE)
    sample(letters[1:6], n, TRUE)
    f <- sin(x) + 0.3 * sin(12 * x) + (x > 6)
    data.frame(x = x, z = z, y = f + s * exp(0.7 * z) * stats::rnorm(n))
  },
  fit = function(d, ...) frm(bf(y ~ gp(x), sigma ~ z), data = d, ...)
)
