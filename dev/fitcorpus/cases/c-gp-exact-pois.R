# poisson y ~ gp(x): one exact field on the log rate, data drawn from the
# model.
case <- list(
  id = "c-gp-exact-pois",
  kind = "CONTROL",
  source = paste(
    "round R2 gp() control (dev/r2cases-findings.md): ?gp's exact field",
    "under poisson(), a log-rate field drawn from its prior (sdgp 0.8,",
    "length scale 2 on x in [0, 10]) around log 4, n 80"),
  mechanism = "none",
  family_group = "count",
  extension = "core",
  re = "gp exact",
  method = "ML",
  packages = character(0),
  seed = 9003L,
  data = function(seed) {
    set.seed(seed)
    n <- 80
    x <- sort(round(stats::runif(n, 0, 10), 4))
    K <- 0.8^2 * exp(-outer(x, x, "-")^2 / (2 * 2^2))
    f <- as.vector(t(chol(K + 1e-8 * diag(n))) %*% stats::rnorm(n))
    data.frame(x = x, y = stats::rpois(n, exp(log(4) + f)))
  },
  fit = function(d, ...) frm(y ~ gp(x), family = poisson(), data = d, ...),
  # a count response: the draw moves the gp input on every other row
  # (gp() scales x by its spread, so x times (1 + 2e-15 k) on every row
  # cancels; d-gp-hbypois)
  ulp = function(d, k) {
    if (k == 0) return(d)
    odd <- seq_len(nrow(d)) %% 2 == 1
    d$x[odd] <- d$x[odd] * (1 + 2e-15 * k)
    d
  }
)
