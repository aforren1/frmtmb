# Generated once by hand from a dataset the field fits; c-real-cbpp1.
case <- list(
  id = "c-real-cbpp",
  kind = "CONTROL",
  source = "c-real-cbpp1",
  mechanism = "none",
  family_group = "binary",
  extension = "core",
  re = "intercept",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    d <- lme4::cbpp; d$neg <- d$size - d$incidence; d
  },
  fit = function(d, ...) frm(bf(incidence | trials(size) ~ period + (1 | herd)), family = binomial(), data = d, ...),
  ulp = function(d, k) d,
  ref = list(
    # glmmTMB fits the same likelihood (the same Laplace approximation
    # where it is one; REML integrates the coefficients out in both), so
    # the values are compared with no constant; the coefficients' SEs are
    # on the same scale.
    indep = function(d) fc_indep_glmmTMB(cbind(incidence, neg) ~ period + (1 | herd), binomial(), d, REML = FALSE)
  )
)
