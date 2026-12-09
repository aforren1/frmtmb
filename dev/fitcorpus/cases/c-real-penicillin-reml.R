# Generated once by hand from a dataset the field fits; c-real-penicillin-reml1.
case <- list(
  id = "c-real-penicillin-reml",
  kind = "CONTROL",
  source = "c-real-penicillin-reml1",
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "crossed intercepts",
  method = "REML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    lme4::Penicillin
  },
  fit = function(d, ...) frm(bf(diameter ~ 1 + (1 | plate) + (1 | sample)), data = d, REML = TRUE, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "diameter"),
  ref = list(
    # glmmTMB fits the same likelihood (the same Laplace approximation
    # where it is one; REML integrates the coefficients out in both), so
    # the values are compared with no constant; the coefficients' SEs are
    # on the same scale.
    indep = function(d) fc_indep_glmmTMB(diameter ~ 1 + (1 | plate) + (1 | sample), gaussian(), d, REML = TRUE)
  )
)
