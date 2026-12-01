# Lane slopecenter: one test file in one R process, against the lane's
# library ("after") or the base build alone ("before"). Prints a RESULT
# line and the message of every failure and error.
# Usage: Rscript dev/slopecenter-testfile.R <before|after> <package> <file>
a <- commandArgs(TRUE)
arm <- a[1]
p <- a[2]
f <- a[3]
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages(library(testthat))
suppressPackageStartupMessages(library(p, character.only = TRUE))
cat("lib:", dirname(find.package(p)), "frmtmb:",
    dirname(find.package("frmtmb")), "\n")
res <- testthat::test_file(f, package = p, env = testthat::test_env(p),
                           reporter = "silent")
r <- as.data.frame(res)
cat(sprintf("RESULT %s pass=%d fail=%d err=%d skip=%d warn=%d\n",
            basename(f), sum(r$nb) - sum(r$failed) - sum(r$skipped),
            sum(r$failed), sum(r$error), sum(r$skipped), sum(r$warning)))
for (t in res) {
  for (e in t$results) {
    if (inherits(e, c("expectation_failure", "expectation_error",
                      "expectation_warning"))) {
      cat("  ", class(e)[1], "[", t$test, "]:",
          substr(gsub("\n", " ", conditionMessage(e)), 1, 300), "\n")
    }
  }
}
