# gaussian y ~ gp(x) + (1 | g): an exact field beside a random intercept,
# data drawn from the model.
case <- list(
  id = "c-gp-ri-gau",
  kind = "CONTROL",
  source = paste(
    "round R2 gp() control (dev/r2cases-findings.md): an exact field",
    "(sdgp 1, length scale 1.5 on x in [0, 10]) beside a group term",
    "(12 groups of 10, sd 0.6), sigma 0.4"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "gp exact + intercept",
  method = "ML",
  packages = character(0),
  seed = 9004L,
  data = function(seed) {
    set.seed(seed)
    ng <- 12; m <- 10; n <- ng * m
    g <- factor(rep(seq_len(ng), each = m))
    x <- round(stats::runif(n, 0, 10), 4)
    K <- exp(-outer(x, x, "-")^2 / (2 * 1.5^2))
    f <- as.vector(t(chol(K + 1e-8 * diag(n))) %*% stats::rnorm(n))
    u <- stats::rnorm(ng, 0, 0.6)
    data.frame(x = x, g = g, y = 1 + f + u[g] + stats::rnorm(n, 0, 0.4))
  },
  fit = function(d, ...) frm(y ~ gp(x) + (1 | g), data = d, ...)
)
