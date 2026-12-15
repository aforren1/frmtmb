# quantile_elf() with a nonlinear body a + exp(lb) * x and a group
# intercept in a, under the Laplace approximation: the sign probe returns
# a refit that ran unannounced, and elf_scan_late() scans it.
case <- list(
  id = "c-po-elflate-nl",
  kind = "CONTROL",
  source = paste(
    "path elf_scan_late (round R2, lane r2cases part 2): its design case,",
    "tests/testthat/test-families-quantile.R 'a nonlinear fit that a",
    "refit replaced is scanned too' (the tooth data, seed 20261123, body",
    "a + exp(lb) * x, a ~ 1 + (1 | g), quantile 0.9, smoothing 0.25,",
    "quadrature = FALSE)"),
  mechanism = "none",
  family_group = "quantile",
  extension = "core",
  re = "intercept in a nonlinear parameter",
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
  fit = function(d, ...) frm(bf(y ~ a + exp(lb) * x, a ~ 1 + (1 | g),
                                lb ~ 1, nl = TRUE, quantile = 0.9),
                             family = quantile_elf(smoothing = 0.25),
                             data = d, quadrature = FALSE, ...)
)
