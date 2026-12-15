# gaussian yl ~ x with a normal(0, 1e4) prior on the centered intercept,
# far from the data's 1e6: prior_conflict_escape() moves the intercept.
case <- list(
  id = "c-po-prior-icpt",
  kind = "CONTROL",
  source = paste(
    "path prior_conflict_escape, second trigger, a prior on the centered",
    "intercept (round R2, lane r2cases part 2): its design case,",
    "tests/testthat/test-fit-restart.R conflict_data(6201) 'a prior on",
    "the centered intercept far from the data moves it'; 0.81.0 stopped",
    "3613.6 below the mode, at code 0"),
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
                             prior = set_prior("normal(0, 1e4)",
                                               class = "Intercept"), ...),
  ulp = fc_ulp_col("yl"),
  ref = list(
    # Scored on value only. The reference SEs cannot be read here: at the
    # mode sigma is about 1e6, so the beta diagonals of the Hessian (about
    # 2e-10, plus the prior's 1e-8) fall below the reference's flat-test
    # cut, 1e-10 of log sigma's diagonal (about 400), and read SE Inf.
    # 0.89.1's SEs agree with sigma / sqrt(n) for x and with the prior
    # and data precisions for the intercept.
    se_scored = FALSE
  )
)
