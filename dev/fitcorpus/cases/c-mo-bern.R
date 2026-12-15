# bernoulli y ~ z + mo(xo): a monotonic effect on the logit, data drawn
# from the model.
case <- list(
  id = "c-mo-bern",
  kind = "CONTROL",
  source = paste(
    "round R2 mo() control (dev/r2cases-findings.md): brms's monotonic",
    "effect under bernoulli(), xo in 0:3 (D 3), b 0.6, simplex zeta",
    "(0.3, 0.4, 0.3), slope 0.5 on z, intercept -1, n 600"),
  mechanism = "none",
  family_group = "binary",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 9203L,
  data = function(seed) {
    set.seed(seed)
    n <- 600
    xo <- sample(0:3, n, TRUE)
    z <- stats::rnorm(n)
    mo <- 0.6 * 3 * c(0, cumsum(c(0.3, 0.4, 0.3)))[xo + 1]
    data.frame(xo = xo, z = z,
               y = stats::rbinom(n, 1, stats::plogis(-1 + mo + 0.5 * z)))
  },
  fit = function(d, ...) frm(y ~ z + mo(xo), family = bernoulli(), data = d,
                             ...),
  # a binary response: the draw moves the continuous covariate
  ulp = fc_ulp_col("z")
)
