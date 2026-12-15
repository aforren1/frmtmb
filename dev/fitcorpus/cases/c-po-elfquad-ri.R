# quantile_elf() at quantile 0.9 with a group intercept and the default
# `quadrature`: frm() tries the quadrature rule first (elf_quad_attempt()).
case <- list(
  id = "c-po-elfquad-ri",
  kind = "CONTROL",
  source = paste(
    "path elf_quad_attempt (round R2, lane r2cases part 2): its trigger is",
    "a quantile_elf() model with group terms and `quadrature` not given",
    "(elf_quad_route()); the tooth data of tests/testthat/",
    "test-families-quantile.R (seed 20261123, n 80, 20 groups, group sd",
    "0.7) at smoothing 0.25, where the Laplace approximation is a sawtooth"),
  mechanism = "none",
  family_group = "quantile",
  extension = "core",
  re = "intercept (quadrature)",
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
                             data = d, ...)
)
