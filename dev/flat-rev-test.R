# Reviewer of lane flat: run tests/testthat/test-cert-flat.R alone, count
# expectations, and time each test. Library: wt-flat-lib over rellib-r29.
#   Rscript dev/flat-rev-test.R
.libPaths(c("C:/Users/adf44/source/r/wt-flat-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages({
  library(testthat)
  library(frmtmb)
})
cat("frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"),
    "\n")
f <- "C:/Users/adf44/source/r/frmtmb-wt-flat/tests/testthat/test-cert-flat.R"
res <- testthat::test_file(f, package = "frmtmb",
                           env = testthat::test_env("frmtmb"),
                           reporter = "silent")
df <- as.data.frame(res)
print(df[, c("test", "nb", "failed", "skipped", "error", "warning", "real")],
      row.names = FALSE)
cat("pass", sum(df$nb) - sum(df$failed), "fail", sum(df$failed),
    "error", sum(df$error), "warn", sum(df$warning), "seconds",
    round(sum(df$real), 1), "\n")
cat("REV TEST DONE\n")
