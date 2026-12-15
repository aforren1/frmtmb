# Gamma (log link) nonlinear body: a saturating mean Vm x / (K + x) with K
# = exp(lK), written on the log scale, data drawn from the model.
case <- list(
  id = "c-nl-satur-gam",
  kind = "CONTROL",
  source = paste(
    "round R2 nonlinear control (dev/r2cases-findings.md): a Gamma mean",
    "Vm x / (K + x) (log link, body lVm + log(x / (exp(lK) + x))), Vm 5,",
    "K 2, x in [0.2, 10], shape 6, n 120"),
  mechanism = "none",
  family_group = "positive",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 9106L,
  data = function(seed) {
    set.seed(seed)
    n <- 120
    x <- round(stats::runif(n, 0.2, 10), 4)
    mu <- 5 * x / (2 + x)
    data.frame(x = x, y = stats::rgamma(n, shape = 6, rate = 6 / mu))
  },
  fit = function(d, ...) frm(bf(y ~ lVm + log(x / (exp(lK) + x)),
                                lVm + lK ~ 1, nl = TRUE),
                             family = Gamma(link = "log"), data = d, ...)
)
