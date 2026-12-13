# Reviewer of lane nestq: the draw-0 test block alone on one build
# (argument "lane" or "base").
arg <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c(if (identical(arg, "lane")) "C:/Users/adf44/source/r/wt-nestq-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", find.package("frmtmb"), "\n")
t0 <- proc.time()[[3]]
r <- testthat::test_file("tests/testthat/test-quadrature-nested.R", package = "frmtmb",
                         env = testthat::test_env("frmtmb"), reporter = "summary",
                         desc = "a restart off alpha = 0 reports the nested rule anchored there",
                         stop_on_failure = FALSE)
df <- as.data.frame(r)
cat(sprintf("RESULT pass=%d fail=%d error=%d skip=%d warning=%d seconds=%.1f\n",
            sum(df$passed), sum(df$failed), sum(df$error), sum(df$skipped),
            sum(df$warning), proc.time()[[3]] - t0))
