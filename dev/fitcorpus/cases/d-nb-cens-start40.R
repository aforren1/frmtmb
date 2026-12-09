# negbinomial on poisson counts right-censored at 5, started at log shape
# 40, where nbinom_cdf_log() is NaN for a count of 1 or more.
case <- list(
  id = "d-nb-cens-start40",
  kind = "DEFECT",
  source = paste(
    "dev/test-backlog.md, 'Filed at the 0.84.0 release', 'From lane",
    "nbrobust': LOW. `nbinom_cdf_log()` returns NaN from a log shape of",
    "about 37.5 for a count of 1 or more; a censored fit of item 4903's",
    "data started at `betad = 40` stops with 'NA/NaN gradient",
    "evaluation'. Construction: dev/reviews/nbrobust-review-cens.R part b",
    "(c5198119), seed 2, start betad = 40."),
  mechanism = "density not finite",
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
                             data = d, start = list(betad = 40), ...),
  ulp = fc_ulp_col("x"),
  ref = list(
    # The tape's start is at log shape 40, where the objective is not
    # finite; the maximum the default start reaches is at log shape 1.6,
    # and the CDF is right below about 35.
    box = list("betad:shape_(Intercept)" = c(-3, 32))
  )
)
