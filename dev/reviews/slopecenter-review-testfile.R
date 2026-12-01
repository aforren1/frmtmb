# Review of lane slopecenter: run one test file against a library.
# Usage: Rscript slopecenter-review-testfile.R <before|after> <file>
args <- commandArgs(TRUE)
arm <- args[1]
f <- args[2]
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages({library(testthat); library(frmtmb)})
cat("lib:", find.package("frmtmb"), "\n")
r <- as.data.frame(testthat::test_file(
  f, package = "frmtmb", env = testthat::test_env("frmtmb"),
  reporter = "silent"))
print(r[, c("test", "nb", "failed", "skipped", "error", "warning")])
cat(sprintf("RESULT %s pass=%d fail=%d err=%d skip=%d warn=%d\n", basename(f),
            sum(r$nb - r$failed), sum(r$failed), sum(r$error),
            sum(r$skipped), sum(r$warning)))
