# poisson y ~ z + mo(xo): a monotonic effect on the log rate, data drawn
# from the model.
case <- list(
  id = "c-mo-pois",
  kind = "CONTROL",
  source = paste(
    "round R2 mo() control (dev/r2cases-findings.md): brms's monotonic",
    "effect under poisson(), xo in 0:4, b 0.2, simplex zeta",
    "(0.4, 0.2, 0.2, 0.2), slope 0.3 on z, intercept log 3, n 250"),
  mechanism = "none",
  family_group = "count",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 9202L,
  data = function(seed) {
    set.seed(seed)
    n <- 250
    xo <- sample(0:4, n, TRUE)
    z <- stats::rnorm(n)
    mo <- 0.2 * 4 * c(0, cumsum(c(0.4, 0.2, 0.2, 0.2)))[xo + 1]
    data.frame(xo = xo, z = z, y = stats::rpois(n, exp(log(3) + mo + 0.3 * z)))
  },
  fit = function(d, ...) frm(y ~ z + mo(xo), family = poisson(), data = d,
                             ...),
  # a count response: the draw moves the continuous covariate
  ulp = fc_ulp_col("z")
)
