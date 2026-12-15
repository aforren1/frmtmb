# mixture(cumulative(), sratio()) y ~ x + z on a two-class process:
# mixture_starts() runs swapped (and, when asked, jittered) starts and
# keeps the best maximum where no component is a step function.
case <- list(
  id = "c-po-mix-ten",
  kind = "CONTROL",
  source = paste(
    "path mixture_starts (round R2, lane r2cases part 2):",
    "tests/testthat/test-mixture-starts.R oms_data(9), second trigger: jittered",
    "starts asked for (control starts = 10). 0.81.0 ended at a step",
    "function (logLik -374.88); 10 of 40 jittered starts reach a point",
    "without one, the best at -378.61. The path keeps a LOWER proper",
    "maximum by design; its value is not scored (ref$unsettled), and",
    "dev/r2cases-pathoff.R reads logLik and degeneracy per arm"),
  mechanism = "none",
  family_group = "mixture",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 9L,
  data = function(seed) {
    set.seed(seed)
    n <- 300
    d <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n))
    cls <- stats::rbinom(n, 1, 0.4)
    lat <- ifelse(cls == 1, 1.5 * d$x + 1, -0.8 * d$x - 1) + stats::rlogis(n)
    d$y <- 1L + (lat > -1 + 0.1 * d$z) + (lat > 0) + (lat > 1 - 0.1 * d$z)
    d
  },
  fit = function(d, ...) frm(bf(y ~ x + z), family = mixture(cumulative(),
                                                           sratio()),
                             control = frmtmb_control(starts = 10), data = d, ...),
  ulp = fc_ulp_col("x"),
  ref = list(
    # The maximum this path is for is the best one at which no component
    # is a step function of its predictors; the likelihood's supremum is
    # often on that degenerate boundary (0.81.0's step function, -374.88,
    # above the best proper maximum, -378.61). The reference routes cannot
    # be held to the proper region: a box bounds only their starts, and
    # nlminb polishes past it toward the step function. So the value is
    # not scored; dev/r2cases-pathoff.R reads the logLik each arm reaches
    # and whether a component is a step function
    # (mixture_ord_degeneracy()).
    unsettled = paste("the path's target is the best non-degenerate",
                      "maximum, which the reference routes cannot be held",
                      "to (see the comment)")
  )
)
