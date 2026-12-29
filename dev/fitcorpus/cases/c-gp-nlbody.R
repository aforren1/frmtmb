# gaussian y ~ a * exp(b * z), a ~ gp(x): an exact field inside a
# nonlinear body, two wiggles of different length.
case <- list(
  id = "c-gp-nlbody",
  kind = "CONTROL",
  source = paste(
    "path gp_second_descent (pruning round): dev/prune-gp.R form nl, curve",
    "two, n 80, seed 2. Without the second descent, or without the start the",
    "body's linearization gives (gp_body_start()), the fit stops 10.37",
    "short, code 0, no warning"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "gp exact in a nonlinear body",
  method = "ML",
  packages = character(0),
  seed = 81142L,
  data = function(seed) {
    set.seed(seed)
    n <- 80
    x <- sort(round(stats::runif(n, 0, 10), 4))
    # prune-gp.R drew a second coordinate, a grouping and group effects too
    stats::runif(n)
    z <- stats::rnorm(n)
    sample(c("a", "b"), n, TRUE)
    stats::rnorm(8)
    e <- stats::rnorm(n)
    f <- sin(x) + 0.4 * sin(10 * x)
    data.frame(x = x, z = z, y = (2 + f) * exp(0.3 * z) + 0.2 * e)
  },
  fit = function(d, ...) frm(
    bf(y ~ a * exp(b * z), a ~ gp(x), b ~ 1, nl = TRUE), data = d, ...)
)
