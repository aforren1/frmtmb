# gaussian y ~ x + (1 | g) started with the group sd at exp(-20): nlminb
# stops near zero short of the interior maximum, and sd_up_escape()
# restarts from the larger sd the upward probe finds.
case <- list(
  id = "c-po-sdup-start20",
  kind = "CONTROL",
  source = paste(
    "path sd_up_escape, second trigger, a start at the edge (round R2,",
    "lane r2cases part 2): its design case, tests/testthat/",
    "test-se-tier.R 'an sd the fit left near zero short of the maximum",
    "is no boundary' (seed 36, 20 groups of 5, start theta = -20): from",
    "there nlminb stopped at 2.1e-9, 0.825 short, at code 0"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "intercept",
  method = "ML",
  packages = character(0),
  seed = 36L,
  data = function(seed) {
    set.seed(seed)
    d <- data.frame(g = factor(rep(1:20, each = 5)), x = stats::rnorm(100))
    d$y <- 1 + 0.5 * d$x + stats::rnorm(100)
    d
  },
  fit = function(d, ...) frm(y ~ x + (1 | g), data = d,
                             start = list(theta = -20), ...)
)
