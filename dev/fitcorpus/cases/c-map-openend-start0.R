# gaussian yneg ~ z under a beta(2, 2) prior on (0, 1), started on the end
# z = 0, where the density is 0: open_end_rescue() moves the fit off it.
case <- list(
  id = "c-map-openend-start0",
  kind = "CONTROL",
  source = paste(
    "path open_end_rescue (pruning round): tests/testthat/test-prior-table-brms.R",
    "'the caller's start at the box's end'. Without the path the fit ends at",
    "an infinite objective"),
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
    d <- data.frame(z = stats::rnorm(n))
    d$y <- 1 - 0.5 * d$z + stats::rnorm(n, sd = 0.3)
    d
  },
  fit = function(d, ...) frm(y ~ z, data = d,
    prior = set_prior("beta(2, 2)", class = "b", coef = "z", lb = 0, ub = 1),
    start = list(beta = c(1, 0)), ...)
)
