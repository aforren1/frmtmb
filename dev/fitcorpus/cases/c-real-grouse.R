# Generated once by hand from a dataset the field fits; c-real-grouse1.
case <- list(
  id = "c-real-grouse",
  kind = "CONTROL",
  source = "c-real-grouse1",
  mechanism = "none",
  family_group = "count",
  extension = "core",
  re = "crossed intercepts",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    d <- lme4::grouseticks; d$cH <- d$HEIGHT - mean(d$HEIGHT); d
  },
  fit = function(d, ...) frm(bf(TICKS ~ YEAR + cH + (1 | BROOD) + (1 | LOCATION)), family = poisson(), data = d, ...),
  ulp = fc_ulp_col("cH"),
  ref = list(
    # glmmTMB fits the same likelihood (the same Laplace approximation
    # where it is one; REML integrates the coefficients out in both), so
    # the values are compared with no constant; the coefficients' SEs are
    # on the same scale.
    indep = function(d) fc_indep_glmmTMB(TICKS ~ YEAR + cH + (1 | BROOD) + (1 | LOCATION), poisson(), d, REML = FALSE)
  )
)
