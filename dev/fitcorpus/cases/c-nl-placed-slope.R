# Gamma("identity") y ~ a, a ~ x under normal(2, 2) on every coefficient:
# the prior places the slope at 2 as well, the mean is negative on some
# rows, and only fit_recovery_starts() gets the fit going.
case <- list(
  id = "c-nl-placed-slope",
  kind = "CONTROL",
  source = paste(
    "path fit_recovery_starts (pruning round): the shape of brms's second example",
    "model (brmsfit-methods:955); dev/prune-fit2.R. Without the path the fit",
    "stops with NA/NaN gradient evaluation"),
  mechanism = "none",
  family_group = "positive",
  extension = "core",
  re = "none",
  method = "MAP",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    d <- data.frame(x = stats::rnorm(60))
    d$y <- stats::rgamma(60, 5, 5 / (10 + d$x))
    d
  },
  fit = function(d, ...) frm(bf(y ~ a, a ~ x, nl = TRUE), data = d,
    family = Gamma("identity"), prior = set_prior("normal(2, 2)", nlpar = "a"),
    ...)
)
