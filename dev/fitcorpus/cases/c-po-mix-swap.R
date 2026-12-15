# mixture(cumulative(), sratio()) y ~ x + z on a two-class process:
# mixture_starts() runs swapped (and, when asked, jittered) starts and
# keeps the best maximum where no component is a step function.
case <- list(
  id = "c-po-mix-swap",
  kind = "CONTROL",
  source = paste(
    "path mixture_starts (round R2, lane r2cases part 2):",
    "tests/testthat/test-mixture-starts.R oms_data(13, n = 1000) 'a mixture",
    "of two families keeps a swapped fit that is better': the default",
    "run swaps the components; the swapped start reached a proper",
    "maximum 0.835 above the default's"),
  mechanism = "none",
  family_group = "mixture",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 13L,
  data = function(seed) {
    set.seed(seed)
    n <- 1000
    d <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n))
    cls <- stats::rbinom(n, 1, 0.4)
    lat <- ifelse(cls == 1, 1.5 * d$x + 1, -0.8 * d$x - 1) + stats::rlogis(n)
    d$y <- 1L + (lat > -1 + 0.1 * d$z) + (lat > 0) + (lat > 1 - 0.1 * d$z)
    d
  },
  fit = function(d, ...) frm(bf(y ~ x + z), family = mixture(cumulative(),
                                                           sratio()),
                             data = d, ...),
  ulp = fc_ulp_col("x")
)
