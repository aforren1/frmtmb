# Generated once by hand from a dataset the field fits; c-real-pastes-reml1.
case <- list(
  id = "c-real-pastes-reml",
  kind = "CONTROL",
  source = "c-real-pastes-reml1",
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "nested intercepts",
  method = "REML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    lme4::Pastes
  },
  fit = function(d, ...) frm(bf(strength ~ 1 + (1 | batch / cask)), data = d, REML = TRUE, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "strength"),
  ref = list(
    # glmmTMB fits the same likelihood (the same Laplace approximation
    # where it is one; REML integrates the coefficients out in both), so
    # the values are compared with no constant; the coefficients' SEs are
    # on the same scale.
    indep = function(d) fc_indep_glmmTMB(strength ~ 1 + (1 | batch / cask), gaussian(), d, REML = TRUE)
  )
)
