# Lane slopecenter, route (b): the new test seen failing. In this session
# only, autoscale_route_b() always keeps the present route (returns
# NULL), and test-slope-center.R runs against it.
# Usage: Rscript dev/slopecenter-norb.R
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages({library(testthat); library(frmtmb)})
ns <- asNamespace("frmtmb")
old <- function(...) NULL
unlockBinding("autoscale_route_b", ns)
assign("autoscale_route_b", old, envir = ns)
res <- test_file("tests/testthat/test-slope-center.R", package = "frmtmb",
                 env = test_env("frmtmb"), reporter = "silent")
r <- as.data.frame(res)
cat(sprintf("RESULT test-slope-center.R pass=%d fail=%d err=%d skip=%d warn=%d\n",
            sum(r$nb) - sum(r$failed) - sum(r$skipped), sum(r$failed),
            sum(r$error), sum(r$skipped), sum(r$warning)))
for (t in res) for (e in t$results) {
  if (inherits(e, c("expectation_failure", "expectation_error",
                    "expectation_warning"))) {
    cat("  ", class(e)[1], "[", t$test, "]:",
        substr(gsub("\n", " ", conditionMessage(e)), 1, 200), "\n")
  }
}
