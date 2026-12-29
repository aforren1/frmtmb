# gaussian y ~ gp(x, by = f), three levels with their own length scales.
case <- list(
  id = "c-gp-by3-gau",
  kind = "CONTROL",
  source = paste(
    "path gp_start_scan (pruning round): three levels as in",
    "tests/testthat/test-gp-by.R, where the fit without the scan stops 65.4 short"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "gp exact by 3 levels",
  method = "ML",
  packages = character(0),
  seed = 11L,
  data = function(seed) {
    set.seed(seed)
    n <- 90
    x <- round(stats::runif(n, 0, 10), 4)
    f <- factor(rep(c("a", "b", "c"), length.out = n))
    m <- ifelse(f == "a", sin(x), ifelse(f == "b", 0.5 * x - 2, cos(3 * x)))
    data.frame(x = x, f = f, y = m + stats::rnorm(n, 0, 0.2))
  },
  fit = function(d, ...) frm(y ~ gp(x, by = f), data = d, ...)
)
