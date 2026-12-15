# gaussian yl ~ x, the response near 1e6 and its slope 5e4, with a
# normal(0, 1000) prior on the slope and normal(1e6, 1e6) on the
# intercept: two modes, and prior_conflict_escape() restarts at the
# prior's location.
case <- list(
  id = "c-po-prior-b",
  kind = "CONTROL",
  source = paste(
    "path prior_conflict_escape (round R2, lane r2cases part 2): its",
    "design case, tests/testthat/test-fit-restart.R conflict_data(6201)",
    "and conflict_prior(1000) 'a prior far from the data's slope reaches",
    "the higher mode'; 0.81.0 stopped at the data's mode, about 470",
    "below, at code 0"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "none",
  method = "MAP",
  packages = character(0),
  seed = 6201L,
  data = function(seed) {
    set.seed(seed)
    n <- 200
    d <- data.frame(x = stats::rnorm(n))
    d$y <- 0.5 * d$x + stats::rnorm(n)
    d$yl <- 1e6 * (1 + 0.05 * d$x) + stats::rnorm(n, 0, 1e3)
    d
  },
  fit = function(d, ...) frm(yl ~ x, data = d,
                             prior = c(set_prior("normal(0, 1000)",
                                                 class = "b"),
                                       set_prior("normal(1e6, 1e6)",
                                                 class = "Intercept")), ...),
  ulp = fc_ulp_col("yl")
)
