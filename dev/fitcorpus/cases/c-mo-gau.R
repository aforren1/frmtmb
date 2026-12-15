# gaussian y ~ z + mo(xo): a monotonic effect of a 5-level ordinal
# predictor beside a slope, data drawn from the model.
case <- list(
  id = "c-mo-gau",
  kind = "CONTROL",
  source = paste(
    "round R2 mo() control (dev/r2cases-findings.md): brms's monotonic",
    "effect b D sum(zeta[1:xo]), xo in 0:4 (D 4), b 0.5, simplex zeta",
    "(0.2, 0.3, 0.25, 0.25), slope 0.4 on z, sigma 0.6, n 200"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 9201L,
  data = function(seed) {
    set.seed(seed)
    n <- 200
    xo <- sample(0:4, n, TRUE)
    z <- stats::rnorm(n)
    mo <- 0.5 * 4 * c(0, cumsum(c(0.2, 0.3, 0.25, 0.25)))[xo + 1]
    data.frame(xo = xo, z = z, y = 1 + mo + 0.4 * z + stats::rnorm(n, 0, 0.6))
  },
  fit = function(d, ...) frm(y ~ z + mo(xo), data = d, ...)
)
