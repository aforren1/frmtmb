# negbinomial on poisson counts right-censored at 5, started far out on
# the poisson plateau (log shape 30).
case <- list(
  id = "d-nb-cens-start30",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.84.0 release', 'From lane",
    "nbrobust': MEDIUM. A negbinomial fit started far out on the poisson",
    "plateau ... stays there; the same with item 4903's data censored at 5",
    "(`yc | cens(cc)`) from betad = 30. Construction:",
    "dev/reviews/nbrobust-review-cens.R part b (c5198119), seed 2."),
  mechanism = "dispersion plateau",
  family_group = "count",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 2L,
  data = function(seed) {
    set.seed(seed)
    d <- data.frame(x = stats::rnorm(200))
    d$y <- stats::rpois(200, exp(1 + 0.4 * d$x))
    d$cc <- ifelse(d$y >= 5, "right", "none")
    d$yc <- pmin(d$y, 5)
    d
  },
  fit = function(d, ...) frm(yc | cens(cc) ~ x, family = negbinomial(),
                             data = d, start = list(betad = 30), ...),
  ulp = fc_ulp_col("x"),
  ref = list(
    # The start and the stop are both at log shape 30, so the default box
    # would not hold the maximum the default start reaches (log shape
    # 1.6); nbinom_cdf_log() is not finite above about 37.5.
    box = list("betad:shape_(Intercept)" = c(-3, 32))
  )
)
