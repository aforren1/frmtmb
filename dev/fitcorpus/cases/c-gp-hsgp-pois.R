# poisson y ~ gp(x, k = 15): an approximate field on the log rate, data
# drawn from the model.
case <- list(
  id = "c-gp-hsgp-pois",
  kind = "CONTROL",
  source = paste(
    "round R2 gp() control (dev/r2cases-findings.md): ?gp's approximate",
    "field (k = 15) under poisson(), a log-rate field drawn from the exact",
    "prior (sdgp 0.8, length scale 2 on x in [0, 10]) around log 5, n 200"),
  mechanism = "none",
  family_group = "count",
  extension = "core",
  re = "gp approximate",
  method = "ML",
  packages = character(0),
  seed = 9005L,
  data = function(seed) {
    set.seed(seed)
    n <- 200
    x <- round(stats::runif(n, 0, 10), 4)
    K <- 0.8^2 * exp(-outer(x, x, "-")^2 / (2 * 2^2))
    f <- as.vector(t(chol(K + 1e-8 * diag(n))) %*% stats::rnorm(n))
    data.frame(x = x, y = stats::rpois(n, exp(log(5) + f)))
  },
  fit = function(d, ...) frm(y ~ gp(x, k = 15), family = poisson(),
                             data = d, ...),
  # a count response: the draw moves the gp input on every other row
  # (gp() scales x by its spread; d-gp-hbypois)
  ulp = function(d, k) {
    if (k == 0) return(d)
    odd <- seq_len(nrow(d)) %% 2 == 1
    d$x[odd] <- d$x[odd] * (1 + 2e-15 * k)
    d
  }
)
