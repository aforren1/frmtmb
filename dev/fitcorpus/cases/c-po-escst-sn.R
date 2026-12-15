# skew_normal y ~ x + (1 | g) on symmetric data: alpha = 0 is a
# stationary point of the likelihood, and escape_stationary() restarts
# off it.
case <- list(
  id = "c-po-escst-sn",
  kind = "CONTROL",
  source = paste(
    "path escape_stationary (round R2, lane r2cases part 2): its design",
    "case, tests/testthat/test-optima.R 'a skew normal escape reports the",
    "modes of its optimum' (seed 20, 15 groups of 10, group sd 0.8),",
    "where the fit carries opt$stationary_escape"),
  mechanism = "none",
  family_group = "skew",
  extension = "core",
  re = "intercept",
  method = "ML",
  packages = character(0),
  seed = 20L,
  data = function(seed) {
    set.seed(seed)
    g <- factor(rep(1:15, each = 10))
    u <- stats::rnorm(15, sd = 0.8)
    d <- data.frame(g = g, x = stats::rnorm(150))
    d$y <- 1 + 0.5 * d$x + u[g] + stats::rnorm(150)
    d
  },
  fit = function(d, ...) frm(bf(y ~ x + (1 | g)), family = skew_normal(),
                             data = d, ...)
)
