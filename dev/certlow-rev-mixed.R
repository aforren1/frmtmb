# Reviewer: the lane's frmtmb.spatial (review library) against the 0.89.1
# core (rellib-r31), to see whether the extension needs a version floor.
# Usage: Rscript dev/certlow-rev-mixed.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressMessages(library(testthat))
suppressMessages(library(frmtmb))
suppressMessages(library(frmtmb.spatial,
                         lib.loc = "C:/Users/adf44/source/r/wt-certlow-rev-lib"))
cat("frmtmb", format(packageVersion("frmtmb")), dirname(find.package("frmtmb")),
    "| frmtmb.spatial", format(packageVersion("frmtmb.spatial")),
    dirname(find.package("frmtmb.spatial")), "| RTMB",
    format(packageVersion("RTMB")), "\n")
res <- test_file("extensions/frmtmb.spatial/tests/testthat/test-sar.R",
                 package = "frmtmb.spatial",
                 env = testthat::test_env("frmtmb.spatial"), reporter = "silent")
r <- as.data.frame(res)
for (t in res) for (x in t$results) {
  if (inherits(x, c("expectation_failure", "expectation_error", "expectation_warning"))) {
    cat("DETAIL [", t$test, "] ", substr(conditionMessage(x), 1, 300), "\n")
  }
}
cat("RESULT test-sar.R pass=", sum(r$passed), " fail=", sum(r$failed), " err=",
    sum(r$error), " warn=", sum(r$warning), "\n", sep = "")
