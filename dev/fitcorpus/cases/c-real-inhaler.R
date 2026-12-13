# Generated once by hand from a dataset the field fits; brms::inhaler, the
# brms ordinal example.
case <- list(
  id = "c-real-inhaler",
  kind = "CONTROL",
  source = "brms::inhaler, the brms cumulative() example with (1 | subject)",
  mechanism = "none",
  family_group = "ordinal",
  extension = "core",
  re = "intercept",
  method = "ML",
  packages = character(0),
  seed = 1L,
  data = function(seed) brms::inhaler,
  fit = function(d, ...) frm(bf(rating ~ treat + period + carry + (1 | subject)),
                             family = cumulative(), data = d, ...),
  ulp = fc_ulp_col("treat"),
  ref = list(
    # The SEs: clmm's vcov() reads 0.3137 for treat where its own profile
    # likelihood gives 0.300470 and the package and the reference
    # 0.3004609 (the review, dev/dcorpus-rev-probe-inhaler.log): the 4.4
    # percent A/I gap is clmm's Hessian, not the reference's.
    # ordinal::clmm fits the same cumulative logit likelihood under the
    # same Laplace approximation (P(y <= j) = F(tau_j - eta)), so the
    # values are compared with no constant.
    indep = function(d) {
      m <- ordinal::clmm(factor(rating, ordered = TRUE) ~ treat + period +
                           carry + (1 | subject), data = d,
                         control = ordinal::clmm.control(method = "nlminb",
                                                         gradTol = 1e-10))
      list(nll = -as.numeric(stats::logLik(m)),
           se = c("beta:treat" = sqrt(diag(stats::vcov(m)))[["treat"]]),
           how = "ordinal::clmm (Laplace)")
    }
  )
)
