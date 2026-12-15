# gaussian yneg ~ z with a beta(2, 2) prior, lb = 0, ub = 1, on a slope
# the data put near -0.5: the box run steps onto 0, where the prior's
# density is 0, and open_end_rescue() refits in the open chart.
case <- list(
  id = "c-po-open-beta22",
  kind = "CONTROL",
  source = paste(
    "path open_end_rescue (round R2, lane r2cases part 2): its design",
    "case, tests/testthat/test-prior-bounds-ends.R pbe_data(1) (n 120, 10",
    "groups) 'a bound where the density is zero is never the stop',",
    "beta(2, 2); 0.82.0 stopped at z = 0 with the objective Inf"),
  mechanism = "none",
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
                             prior = set_prior("beta(2, 2)", class = "b",
                                               coef = "z", lb = 0, ub = 1),
                             ...),
  ulp = fc_ulp_col("yneg")
)
