# Generated once by hand from a dataset the field fits; c-real-dyestuff-reml1.
case <- list(
  id = "c-real-dyestuff-reml",
  kind = "CONTROL",
  source = "c-real-dyestuff-reml1",
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "intercept",
  method = "REML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    lme4::Dyestuff
  },
  fit = function(d, ...) frm(bf(Yield ~ 1 + (1 | Batch)), data = d, REML = TRUE, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "Yield"),
  ref = list(
    # glmmTMB fits the same likelihood (the same Laplace approximation
    # where it is one; REML integrates the coefficients out in both), so
    # the values are compared with no constant; the coefficients' SEs are
    # on the same scale.
    indep = function(d) fc_indep_glmmTMB(Yield ~ 1 + (1 | Batch), gaussian(), d, REML = TRUE)
  )
)
