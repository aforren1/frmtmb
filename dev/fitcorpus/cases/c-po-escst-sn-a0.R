# skew_normal y ~ x on skewed data, started at alpha = 0, the stationary
# point: the optimizer cannot leave it alone, and escape_stationary()
# restarts off it.
case <- list(
  id = "c-po-escst-sn-a0",
  kind = "CONTROL",
  source = paste(
    "path escape_stationary, second trigger, a start on the point (round",
    "R2, lane r2cases part 2): escape_stationary()'s roxygen (states",
    "started at alpha = 0 kept one there, 20 to 25 below); constructed",
    "here: n 200, a half-normal residual of scale 1.5 as in",
    "dev/quadseam2-snref.R, start alpha 0"),
  mechanism = "none",
  family_group = "skew",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 9301L,
  data = function(seed) {
    set.seed(seed)
    n <- 200
    x <- stats::rnorm(n)
    y <- 1 + 0.5 * x + (abs(stats::rnorm(n)) - sqrt(2 / pi)) * 1.5 +
      stats::rnorm(n, 0, 0.3)
    data.frame(y = y, x = x)
  },
  fit = function(d, ...) frm(bf(y ~ x, sigma ~ 1, alpha ~ 1),
                             family = skew_normal(), data = d,
                             start = list(betad = c(log(stats::sd(d$y)), 0)),
                             ...)
)
