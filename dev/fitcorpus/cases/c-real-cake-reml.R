# Generated once by hand from a dataset the field fits; c-real-cake-reml1.
case <- list(
  id = "c-real-cake-reml",
  kind = "CONTROL",
  source = "c-real-cake-reml1",
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "intercept",
  method = "REML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    d <- lme4::cake; d$temp <- as.numeric(as.character(d$temperature)); d$rr <- interaction(d$recipe, d$replicate); d
  },
  fit = function(d, ...) frm(bf(angle ~ recipe + temp + (1 | rr)), data = d, REML = TRUE, ...),
  ulp = function(d, k) fc_ulp_response(d, k, "angle"),
  ref = list(
    # glmmTMB fits the same likelihood (the same Laplace approximation
    # where it is one; REML integrates the coefficients out in both), so
    # the values are compared with no constant; the coefficients' SEs are
    # on the same scale.
    indep = function(d) fc_indep_glmmTMB(angle ~ recipe + temp + (1 | rr), gaussian(), d, REML = TRUE)
  )
)
