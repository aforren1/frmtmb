# gaussian nonlinear body Vm x / (K + x): Michaelis-Menten with the rows
# well past K, data drawn from the model.
case <- list(
  id = "c-nl-mm-gau",
  kind = "CONTROL",
  source = paste(
    "round R2 nonlinear control (dev/r2cases-findings.md): SSmicmen's",
    "form, Vm 2, K 1.5, x in [0.1, 10], sigma 0.1, n 80"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 9103L,
  data = function(seed) {
    set.seed(seed)
    n <- 80
    x <- round(stats::runif(n, 0.1, 10), 4)
    data.frame(x = x, y = 2 * x / (1.5 + x) + stats::rnorm(n, 0, 0.1))
  },
  fit = function(d, ...) frm(bf(y ~ Vm * x / (K + x), Vm + K ~ 1, nl = TRUE),
                             data = d, ...)
)
