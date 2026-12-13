# Generated once by hand from a dataset the field fits; c-real-sleep-uncorr1.
case <- list(
  id = "c-real-sleep-uncorr",
  kind = "CONTROL",
  source = "c-real-sleep-uncorr1",
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "intercept+slope, uncorrelated",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    lme4::sleepstudy
  },
  fit = function(d, ...) frm(bf(Reaction ~ Days + (Days || Subject)), data = d, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "Reaction"),
  ref = list(
    # glmmTMB fits the same likelihood (the same Laplace approximation
    # where it is one; REML integrates the coefficients out in both), so
    # the values are compared with no constant; the coefficients' SEs are
    # on the same scale.
    indep = function(d) fc_indep_glmmTMB(Reaction ~ Days + (1 | Subject) + (0 + Days | Subject), gaussian(), d, REML = FALSE)
  )
)
