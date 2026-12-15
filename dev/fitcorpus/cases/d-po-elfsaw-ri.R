# quantile_elf() at smoothing 0.25 with a group intercept under the
# Laplace approximation (quadrature = FALSE): a sawtooth in the group sd,
# which elf_sawtooth_mark() scans for a higher tooth.
case <- list(
  id = "d-po-elfsaw-ri",
  kind = "DEFECT",
  source = paste(
    "path elf_sawtooth_mark (round R2, lane r2cases part 2): its design",
    "case, tests/testthat/test-families-quantile.R 'a stop on a tooth of",
    "the Laplace sawtooth is warned' (seed 20261123, n 80, 20 groups,",
    "quantile 0.9, smoothing 0.25, quadrature = FALSE; the test's 21",
    "roundings of y are this case's ulp draws)"),
  mechanism = "quantile",
  family_group = "quantile",
  extension = "core",
  re = "intercept",
  method = "ML",
  packages = character(0),
  seed = 20261123L,
  data = function(seed) {
    set.seed(seed)
    n <- 80
    d <- data.frame(x = stats::rnorm(n),
                    g = factor(rep(seq_len(n / 4), each = 4)))
    u <- stats::rnorm(n / 4, 0, 0.7)[as.integer(d$g)]
    d$y <- 1 + 0.5 * d$x + u + stats::rnorm(n)
    d
  },
  fit = function(d, ...) frm(bf(y ~ x + (1 | g), quantile = 0.9),
                             family = quantile_elf(smoothing = 0.25),
                             data = d, quadrature = FALSE, ...)
)
