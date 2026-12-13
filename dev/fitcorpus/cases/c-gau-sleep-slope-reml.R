# sleepstudy, correlated random intercept and slope, REML.
case <- list(
  id = "c-gau-sleep-slope-reml",
  kind = "CONTROL",
  source = "lme4 sleepstudy; ?frm examples and the lme4 vignette model",
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "intercept+slope, correlated",
  method = "REML",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    d <- lme4::sleepstudy
    d
  },
  fit = function(d, ...) frm(Reaction ~ Days + (Days | Subject), data = d, REML = TRUE,
                             ...),
  ulp = function(d, k) fc_ulp_response(d, k, "Reaction"),
  ref = list(
    indep = function(d) fc_indep_glmmTMB(Reaction ~ Days + (Days | Subject),
                                         gaussian(), d, REML = TRUE)
  )
)
