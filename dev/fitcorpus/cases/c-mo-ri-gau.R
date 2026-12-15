# gaussian y ~ mo(xo) + (1 | g): a monotonic effect beside a random
# intercept, data drawn from the model.
case <- list(
  id = "c-mo-ri-gau",
  kind = "CONTROL",
  source = paste(
    "round R2 mo() control (dev/r2cases-findings.md): brms's monotonic",
    "effect, xo in 0:4, b 0.4, simplex zeta (0.25, 0.25, 0.25, 0.25),",
    "20 groups of 12 (sd 0.7), sigma 0.5"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "intercept",
  method = "ML",
  packages = character(0),
  seed = 9204L,
  data = function(seed) {
    set.seed(seed)
    ng <- 20; m <- 12; n <- ng * m
    g <- factor(rep(seq_len(ng), each = m))
    xo <- sample(0:4, n, TRUE)
    mo <- 0.4 * 4 * c(0, cumsum(rep(0.25, 4)))[xo + 1]
    u <- stats::rnorm(ng, 0, 0.7)
    data.frame(xo = xo, g = g, y = 0.5 + mo + u[g] + stats::rnorm(n, 0, 0.5))
  },
  fit = function(d, ...) frm(y ~ mo(xo) + (1 | g), data = d, ...)
)
