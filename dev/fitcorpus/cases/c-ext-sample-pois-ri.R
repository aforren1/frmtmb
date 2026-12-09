# Poisson GLMM with a random intercept: the core fit frmtmb.sample's
# posterior_epred() example samples from.
case <- list(
  id = "c-ext-sample-pois-ri",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.sample/man/posterior_epred.Rd example: set.seed(9),",
    "80 rows, 8 groups, bf(y ~ x + (1 | g)) + poisson()"),
  mechanism = "none",
  family_group = "count",
  extension = "frmtmb.sample",
  re = "intercept",
  method = "ML",
  packages = "frmtmb.sample",
  seed = 9L,
  data = function(seed) {
    set.seed(seed)
    dd <- data.frame(x = rnorm(80), g = factor(rep(1:8, 10)))
    dd$y <- rpois(80, exp(0.3 + 0.4 * dd$x + rnorm(8, 0, 0.5)[dd$g]))
    dd
  },
  fit = function(d, ...) frm(bf(y ~ x + (1 | g)) + poisson(), data = d, ...),
  # a count response: the covariate carries the ulp
  ulp = fc_ulp_col("x"),
  ref = list(
    # glmmTMB: the same Laplace likelihood, no constant (lib.R)
    indep = function(d) fc_indep_glmmTMB(y ~ x + (1 | g), poisson(), d)
  )
)
