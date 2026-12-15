# gaussian y ~ z + gp(x, k = 20): an approximate (Hilbert-space) field
# beside a linear term, data drawn from the model.
case <- list(
  id = "c-gp-hsgp-gau",
  kind = "CONTROL",
  source = paste(
    "round R2 gp() control (dev/r2cases-findings.md): ?gp's approximate",
    "field (k = 20 basis functions), a field drawn from the exact prior",
    "(sdgp 1, length scale 1.5 on x in [0, 10]), slope 0.5 on z, sigma",
    "0.4, n 150"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "gp approximate",
  method = "ML",
  packages = character(0),
  seed = 9002L,
  data = function(seed) {
    set.seed(seed)
    n <- 150
    x <- round(stats::runif(n, 0, 10), 4)
    z <- stats::rnorm(n)
    K <- exp(-outer(x, x, "-")^2 / (2 * 1.5^2))
    f <- as.vector(t(chol(K + 1e-8 * diag(n))) %*% stats::rnorm(n))
    data.frame(x = x, z = z, y = 0.5 + 0.5 * z + f + stats::rnorm(n, 0, 0.4))
  },
  fit = function(d, ...) frm(y ~ z + gp(x, k = 20), data = d, ...)
)
