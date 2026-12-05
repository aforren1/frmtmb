# Reviewer probe F (lane compois): run the two new test files with per-test timing.
.libPaths(c("C:/Users/adf44/source/r/wt-compois-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages({library(testthat); library(frmtmb)})
cat("lib:", dirname(find.package("frmtmb")), "brms", format(packageVersion("brms")), "\n")
for (f in c("test-compois.R", "test-com-poisson.R")) {
  r <- as.data.frame(testthat::test_file(file.path("C:/Users/adf44/source/r/frmtmb-wt-compois/tests/testthat", f),
                     package = "frmtmb", env = testthat::test_env("frmtmb"), reporter = "silent"))
  cat(f, ": failed", sum(r$failed), "error", sum(r$error), "skipped", sum(r$skipped), "\n")
  print(r[, c("test", "nb", "real")], row.names = FALSE)
}
