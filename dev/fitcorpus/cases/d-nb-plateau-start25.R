# negbinomial on overdispersed counts, started far out on the poisson
# plateau (log shape 25).
case <- list(
  id = "d-nb-plateau-start25",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.84.0 release', 'From lane",
    "nbrobust': MEDIUM. A negbinomial fit started far out on the poisson",
    "plateau of overdispersed data stays there, with only a false 'flat'",
    "SE warning. Construction: dev/reviews/nbrobust-review-start.R",
    "(c5198119), seed 5, n 200, start betad = 25."),
  mechanism = "dispersion plateau",
  family_group = "count",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 5L,
  data = function(seed) {
    set.seed(seed)
    d <- data.frame(x = stats::rnorm(200))
    d$y <- stats::rnbinom(200, size = 2, mu = exp(1 + 0.4 * d$x))
    d
  },
  fit = function(d, ...) frm(y ~ x, family = negbinomial(), data = d,
                             start = list(betad = 25), ...),
  ulp = fc_ulp_col("x"),
  ref = list(
    # glmmTMB's nbinom2 is brms's negbinomial (variance mu + mu^2 /
    # shape), the same likelihood with no constant.
    indep = function(d) fc_indep_glmmTMB(y ~ x, glmmTMB::nbinom2(), d),
    # The start and the stop are both at log shape 25, so the default box
    # (4 units around them) would not hold the maximum near 0.76; the
    # data's moment estimate of the shape is of order 1.
    box = list("betad:shape_(Intercept)" = c(-3, 30))
  )
)
