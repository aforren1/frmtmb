# cumulative (logit) y ~ z + mo(xo): a monotonic effect on an ordinal
# response, data drawn from the model.
case <- list(
  id = "c-mo-cum",
  kind = "CONTROL",
  source = paste(
    "round R2 mo() control (dev/r2cases-findings.md): brms's monotonic",
    "effect under cumulative(), xo in 0:4, b 0.4, simplex zeta",
    "(0.1, 0.4, 0.3, 0.2), slope 0.6 on z, thresholds (-1, 0.5, 2) on a",
    "logistic latent, n 400"),
  mechanism = "none",
  family_group = "ordinal",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 9205L,
  data = function(seed) {
    set.seed(seed)
    n <- 400
    xo <- sample(0:4, n, TRUE)
    z <- stats::rnorm(n)
    mo <- 0.4 * 4 * c(0, cumsum(c(0.1, 0.4, 0.3, 0.2)))[xo + 1]
    lat <- mo + 0.6 * z + stats::rlogis(n)
    data.frame(xo = xo, z = z,
               y = as.integer(cut(lat, c(-Inf, -1, 0.5, 2, Inf))))
  },
  fit = function(d, ...) frm(y ~ z + mo(xo), family = cumulative(), data = d,
                             ...),
  # a category response: the draw moves the continuous covariate
  ulp = fc_ulp_col("z")
)
