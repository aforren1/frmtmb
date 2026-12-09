# Generated once by hand from a dataset the field fits; c-real-epilepsy1.
case <- list(
  id = "c-real-epilepsy",
  kind = "CONTROL",
  source = "c-real-epilepsy1",
  mechanism = "none",
  family_group = "count",
  extension = "core",
  re = "intercept",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    brms::epilepsy
  },
  fit = function(d, ...) frm(bf(count ~ zAge + zBase * Trt + (1 | patient)), family = poisson(), data = d, ...),
  ulp = fc_ulp_col("zAge"),
  ref = list(
    # glmmTMB fits the same likelihood (the same Laplace approximation
    # where it is one; REML integrates the coefficients out in both), so
    # the values are compared with no constant; the coefficients' SEs are
    # on the same scale.
    indep = function(d) fc_indep_glmmTMB(count ~ zAge + zBase * Trt + (1 | patient), poisson(), d, REML = FALSE)
  )
)
