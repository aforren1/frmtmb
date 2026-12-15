# gaussian y ~ gp(x1, x2): one exact isotropic field over two inputs, data
# drawn from the model.
case <- list(
  id = "c-gp-2d-gau",
  kind = "CONTROL",
  source = paste(
    "round R2 gp() control (dev/r2cases-findings.md): ?gp's isotropic",
    "field over two inputs, drawn from its prior (sdgp 1, length scale",
    "0.35 on the unit square), sigma 0.3, n 90"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "gp exact 2-d",
  method = "ML",
  packages = character(0),
  seed = 9006L,
  data = function(seed) {
    set.seed(seed)
    n <- 90
    x1 <- round(stats::runif(n), 4)
    x2 <- round(stats::runif(n), 4)
    D2 <- outer(x1, x1, "-")^2 + outer(x2, x2, "-")^2
    K <- exp(-D2 / (2 * 0.35^2))
    f <- as.vector(t(chol(K + 1e-8 * diag(n))) %*% stats::rnorm(n))
    data.frame(x1 = x1, x2 = x2, y = f + stats::rnorm(n, 0, 0.3))
  },
  fit = function(d, ...) frm(y ~ gp(x1, x2), data = d, ...)
)
