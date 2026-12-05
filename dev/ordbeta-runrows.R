# Lane ordbeta: run named tests of one core test file (testthat's
# `desc`), one after another in this process, with the lane libraries.
# Usage: Rscript dev/ordbeta-runrows.R <test file> <desc> [<desc> ...]
args <- commandArgs(TRUE)
f <- args[[1L]]
descs <- args[-1L]
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(FRMTMB_BRMS_FIT_TESTS = "true", NOT_CRAN = "true")
suppressPackageStartupMessages(library(frmtmb))
options(frmtmb.brms_lp_report = TRUE)
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")),
    "brms", format(packageVersion("brms")), "\n")
for (d in descs) {
  t0 <- proc.time()[["elapsed"]]
  res <- as.data.frame(testthat::test_file(
    f, package = "frmtmb", env = testthat::test_env("frmtmb"),
    reporter = "check", stop_on_failure = FALSE, desc = d))
  cat(sprintf("RESULT %s [%s] pass=%d fail=%d error=%d skip=%d warn=%d %.1fs\n",
              basename(f), d, sum(res$passed), sum(res$failed),
              sum(res$error), sum(res$skipped), sum(res$warning),
              proc.time()[["elapsed"]] - t0))
}
