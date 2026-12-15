# poisson("identity") y ~ 0 + x with a gamma(0.5, 1) prior, lb = 0, on the
# slope: the box run can fail on its way ("NA/NaN gradient evaluation"),
# and open_end_failed() hands a stand-in stop to open_end_rescue().
case <- list(
  id = "c-po-open-gpois",
  kind = "CONTROL",
  source = paste(
    "path open_end_rescue, second trigger, a failed box run (round R2,",
    "lane r2cases part 2): open_end_failed()'s roxygen and",
    "tests/testthat/test-prior-bounds-ends.R (seed 11, n 80, x in [0.5,",
    "2], y ~ Poisson(1.5 x)); 0.82.0 failed with 'NA/NaN gradient",
    "evaluation' where the maximum is inside"),
  mechanism = "none",
  family_group = "count",
  extension = "core",
  re = "none",
  method = "MAP",
  packages = character(0),
  seed = 11L,
  data = function(seed) {
    set.seed(seed)
    dp <- data.frame(x = stats::runif(80, 0.5, 2))
    dp$y <- stats::rpois(80, 1.5 * dp$x)
    dp
  },
  fit = function(d, ...) frm(y ~ 0 + x, data = d,
                             family = stats::poisson(link = "identity"),
                             prior = set_prior("gamma(0.5, 1)", class = "b",
                                               coef = "x", lb = 0), ...),
  ulp = fc_ulp_col("x")
)
