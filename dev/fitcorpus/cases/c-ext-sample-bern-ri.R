# Binary GLMM with small clusters: the core fit frmtmb.sample's
# check_laplace() example checks.
case <- list(
  id = "c-ext-sample-bern-ri",
  kind = "CONTROL",
  source = paste(
    "extensions/frmtmb.sample/man/check_laplace.Rd example: set.seed(4),",
    "120 rows, 30 groups of 4, bf(y ~ x + (1 | g)) + bernoulli()"),
  mechanism = "none",
  family_group = "binary",
  extension = "frmtmb.sample",
  re = "intercept",
  method = "ML",
  packages = "frmtmb.sample",
  seed = 4L,
  data = function(seed) {
    set.seed(seed)
    dd <- data.frame(x = rnorm(120), g = factor(rep(1:30, 4)))
    dd$y <- rbinom(120, 1,
                   plogis(0.3 + 0.5 * dd$x + rnorm(30, 0, 1)[dd$g]))
    dd
  },
  fit = function(d, ...) frm(bf(y ~ x + (1 | g)) + frmtmb::bernoulli(),
                             data = d, ...),
  ulp = fc_ulp_col("x"),
  ref = list(
    # glmmTMB binomial(logit): the same Laplace likelihood, no constant
    indep = function(d) fc_indep_glmmTMB(y ~ x + (1 | g), binomial(), d)
  )
)
