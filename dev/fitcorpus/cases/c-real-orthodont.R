# Generated once by hand from a dataset the field fits; c-real-orthodont1.
case <- list(
  id = "c-real-orthodont",
  kind = "CONTROL",
  source = "c-real-orthodont1",
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "intercept+slope, correlated",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    as.data.frame(nlme::Orthodont)
  },
  fit = function(d, ...) frm(bf(distance ~ age + (age | Subject)), data = d, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "distance"),
  ref = list(
    # glmmTMB fits the same likelihood (the same Laplace approximation
    # where it is one; REML integrates the coefficients out in both), so
    # the values are compared with no constant; the coefficients' SEs are
    # on the same scale.
    indep = function(d) fc_indep_glmmTMB(distance ~ age + (age | Subject), gaussian(), d, REML = FALSE)
  )
)
