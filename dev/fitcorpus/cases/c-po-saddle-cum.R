# cumulative() y ~ b1 * exp(b2 * x): the default start is a saddle of the body (or
# runs along its ridge), and nl_fit_off_saddle() restarts from moved
# coefficients.
case <- list(
  id = "c-po-saddle-cum",
  kind = "CONTROL",
  source = paste(
    "path nl_fit_off_saddle (round R2, lane r2cases part 2): its design",
    "case, tests/testthat/test-nl-family.R nl_saddle_data(9202) (n 300)",
    "'a saddle at the default start is left, on every ordinal family';",
    "first trigger, a saddle: at b1 = b2 = 0 every gradient of a body coefficient is 0 and frm() returned the logLik of y ~ 1 (-413.5626, code 0) where brms and a start reach -371.7584"),
  mechanism = "none",
  family_group = "ordinal",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 9202L,
  data = function(seed) {
    set.seed(seed)
    n <- 300
    d <- data.frame(x = round(stats::rnorm(n), 3), z = round(stats::rnorm(n), 3))
    d$y <- ordered(cut(1.5 * exp(0.6 * d$x) + stats::rlogis(n),
                       c(-Inf, 0.5, 1.5, 3, Inf), labels = 1:4))
    d
  },
  fit = function(d, ...) frm(bf(y ~ b1 * exp(b2 * x), b1 + b2 ~ 1, nl = TRUE),
                             family = cumulative(), data = d, ...),
  ulp = fc_ulp_col("x")
)
