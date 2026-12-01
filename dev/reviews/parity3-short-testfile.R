# Short check of lane parity3: one core test file on the lane build.
#   NOT_CRAN=true Rscript dev/reviews/parity3-short-testfile.R <file>
.libPaths(c("C:/Users/adf44/source/r/wt-parity3-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
f <- commandArgs(trailingOnly = TRUE)[1]
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(system.file(package = "frmtmb")), "\n")
r <- as.data.frame(testthat::test_file(
  file.path("C:/Users/adf44/source/r/frmtmb-wt-parity3/tests/testthat", f),
  package = "frmtmb", env = testthat::test_env("frmtmb"),
  reporter = "silent"))
cat(f, "tests", nrow(r), "pass", sum(r$passed), "fail", sum(r$failed),
    "err", sum(r$error), "skip", sum(r$skipped), "warn", sum(r$warning), "\n")
bad <- r[r$failed > 0 | r$error | r$warning > 0, "test"]
if (length(bad)) cat("bad:", bad, sep = "\n  ")
