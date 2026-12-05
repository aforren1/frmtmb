# Lane cox fix round: the new test "the default knots are splines2's on
# non-dyadic ties" run against the lane's FIRST rule (stats::quantile(),
# no sort), to see it fail. The old function is put ahead of the
# namespace in the test environment; the test calls it by name.
#   Rscript dev/cox-probe-oldrule-test.R
local({
.libPaths(c("C:/Users/adf44/source/r/rellib-r26",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({
  library(testthat)
  library(frmtmb.survival)
})
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
env <- testthat::test_env("frmtmb.survival")
env$bhaz_internal_knots <- function(events, y, n_int, boundary) {
  p <- seq(0, 1, length.out = n_int + 2L)[-c(1L, n_int + 2L)]
  q <- unname(stats::quantile(events, probs = p))
  if (anyDuplicated(q) || any(q <= boundary[1L] | q >= boundary[2L])) {
    warning("spaced")
    q <- seq(boundary[1L], boundary[2L],
             length.out = n_int + 2L)[-c(1L, n_int + 2L)]
  }
  q
}
res <- test_file(
  "extensions/frmtmb.survival/tests/testthat/test-cox-bhaz.R",
  package = "frmtmb.survival", env = env, reporter = "silent",
  desc = "the default knots are splines2's on non-dyadic ties")
r <- as.data.frame(res)
for (t in res) for (x in t$results) {
  if (inherits(x, "expectation_failure")) {
    cat("DETAIL FAIL", substr(gsub("\n", " | ", conditionMessage(x)), 1, 200),
        "\n")
  }
}
cat("RESULT pass=", sum(r$passed), " fail=", sum(r$failed), " err=",
    sum(r$error), "\n", sep = "")
})
