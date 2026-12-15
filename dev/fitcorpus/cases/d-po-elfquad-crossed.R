# quantile_elf() with crossed group intercepts and the default
# `quadrature`: the rule refuses crossed blocks, and elf_quad_attempt()
# hands the fit back to the Laplace approximation, which the sawtooth
# scan then reads (elf_sawtooth_mark()).
case <- list(
  id = "d-po-elfquad-crossed",
  kind = "DEFECT",
  source = paste(
    "path elf_quad_attempt, second trigger, the refusal (round R2, lane",
    "r2cases part 2): the tooth data of tests/testthat/",
    "test-families-quantile.R (seed 20261123) with a second, crossed",
    "factor h of 4 levels (sd 0.5), constructed here; also a case of",
    "elf_sawtooth_mark, which reads the Laplace fit"),
  mechanism = "quantile",
  family_group = "quantile",
  extension = "core",
  re = "crossed intercepts",
  method = "ML",
  packages = character(0),
  seed = 20261123L,
  data = function(seed) {
    set.seed(seed)
    n <- 80
    d <- data.frame(x = stats::rnorm(n),
                    g = factor(rep(seq_len(n / 4), each = 4)),
                    h = factor(rep(1:4, n / 4)))
    u <- stats::rnorm(n / 4, 0, 0.7)[as.integer(d$g)]
    v <- stats::rnorm(4, 0, 0.5)[as.integer(d$h)]
    d$y <- 1 + 0.5 * d$x + u + v + stats::rnorm(n)
    d
  },
  fit = function(d, ...) frm(bf(y ~ x + (1 | g) + (1 | h), quantile = 0.9),
                             family = quantile_elf(smoothing = 0.25),
                             data = d, ...)
)
