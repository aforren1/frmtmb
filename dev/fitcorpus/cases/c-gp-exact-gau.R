# gaussian y ~ gp(x): one exact squared-exponential field, data drawn from
# the model (a field from the gp prior, gaussian noise).
case <- list(
  id = "c-gp-exact-gau",
  kind = "CONTROL",
  source = paste(
    "round R2 gp() control (dev/r2cases-findings.md): the model of ?gp,",
    "a field drawn from its prior (sdgp 1, length scale 1.5 on x in",
    "[0, 10]), sigma 0.3, n 60"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "gp exact",
  method = "ML",
  packages = character(0),
  seed = 9001L,
  data = function(seed) {
    set.seed(seed)
    n <- 60
    x <- sort(round(stats::runif(n, 0, 10), 4))
    K <- exp(-outer(x, x, "-")^2 / (2 * 1.5^2))
    f <- as.vector(t(chol(K + 1e-8 * diag(n))) %*% stats::rnorm(n))
    data.frame(x = x, y = 1 + f + stats::rnorm(n, 0, 0.3))
  },
  fit = function(d, ...) frm(y ~ gp(x), data = d, ...)
)
