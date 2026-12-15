# poisson nonlinear body b0 + b1 exp(-k x) on the log rate, data drawn
# from the model.
case <- list(
  id = "c-nl-pois",
  kind = "CONTROL",
  source = paste(
    "round R2 nonlinear control (dev/r2cases-findings.md): a decay on the",
    "log rate under poisson(), b0 1, b1 2, k 0.5, x in [0, 8], n 150"),
  mechanism = "none",
  family_group = "count",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 9104L,
  data = function(seed) {
    set.seed(seed)
    n <- 150
    x <- round(stats::runif(n, 0, 8), 4)
    data.frame(x = x, y = stats::rpois(n, exp(1 + 2 * exp(-0.5 * x))))
  },
  fit = function(d, ...) frm(bf(y ~ b0 + b1 * exp(-k * x), b0 + b1 + k ~ 1,
                                nl = TRUE), family = poisson(), data = d,
                             ...),
  # a count response: the draw moves the covariate
  ulp = fc_ulp_col("x")
)
