# gaussian nonlinear body c0 + A exp(-k x): an asymptotic decay, data
# drawn from the model.
case <- list(
  id = "c-nl-asym-gau",
  kind = "CONTROL",
  source = paste(
    "round R2 nonlinear control (dev/r2cases-findings.md): the asymptotic",
    "regression of ?frm's nonlinear syntax (SSasymp's form), c0 1, A 3,",
    "k 0.6, x in [0, 8], sigma 0.2, n 100"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 9101L,
  data = function(seed) {
    set.seed(seed)
    n <- 100
    x <- round(stats::runif(n, 0, 8), 4)
    data.frame(x = x, y = 1 + 3 * exp(-0.6 * x) + stats::rnorm(n, 0, 0.2))
  },
  fit = function(d, ...) frm(bf(y ~ c0 + A * exp(-k * x), c0 + A + k ~ 1,
                                nl = TRUE), data = d, ...)
)
