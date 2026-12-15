# gaussian yneg ~ z with a gamma(0.5, 1) prior, lb = 0, on a slope the
# data put near -0.5: the prior's density is infinite at 0 and the
# likelihood finite there, so the posterior has no maximum. The box run
# stops on the end, open_end_rescue() refits in the open chart, the refit
# runs to the end, and the fit is refused.
case <- list(
  id = "d-po-open-g05",
  kind = "DEFECT",
  source = paste(
    "path open_end_rescue (round R2, lane r2cases part 2): its design",
    "case, tests/testthat/test-prior-bounds-ends.R pbe_data(1) 'an",
    "infinite-density end is refused only if the fit runs to it' (0.82.0",
    "stopped there with the objective -Inf, code 1). The one design of",
    "dev/r2cases-po-search.R on which the rescue ran past its early",
    "return on 0.89.1 (8 of 8 seeds and shifts; beta(2, 2),",
    "lognormal(0, 1), gamma(2, 2) and the poisson('identity') slopes: 0",
    "of 36)"),
  mechanism = "priors and bounds",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "MAP",
  packages = character(0),
  seed = 1L,
  data = function(seed) {
    set.seed(seed)
    n <- 120
    d <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n),
                    g = factor(rep(seq_len(n / 12), each = 12)))
    d$y <- 1 + d$z * 0.3 + stats::rnorm(n / 12)[d$g] * 0.3 +
      stats::rnorm(n, sd = 0.3)
    d$yneg <- d$y - 0.8 * d$z
    d
  },
  fit = function(d, ...) frm(yneg ~ z, data = d,
                             prior = set_prior("gamma(0.5, 1)", class = "b",
                                               coef = "z", lb = 0), ...),
  ulp = fc_ulp_col("yneg"),
  ref = list(
    # No maximum: the gamma(0.5, 1) density is z^(-1/2) e^(-z) / Gamma(1/2),
    # infinite at z = 0, and the gaussian likelihood is finite there, so the
    # log posterior rises without bound toward the end. The refusal is the
    # right answer (as d-wt-reml-scale1e-3).
    no_max = TRUE
  )
)
