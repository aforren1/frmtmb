# Lane flat: test-cert-flat.R against the worktree source (pkgload, no
# install), for use while the lane library must not be reinstalled.
#   NOT_CRAN=true Rscript dev/flat-test-src.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(pkgload::load_all(
  "C:/Users/adf44/source/r/frmtmb-wt-flat", quiet = TRUE, helpers = TRUE))
library(testthat)
f <- "C:/Users/adf44/source/r/frmtmb-wt-flat/tests/testthat/test-cert-flat.R"
t0 <- Sys.time()
r <- testthat::test_file(f, package = "frmtmb", reporter = "silent")
d <- as.data.frame(r)
cat("file", basename(f), " tests", nrow(d), " pass", sum(d$passed),
    " fail", sum(d$failed), " error", sum(d$error), " skip", sum(d$skipped),
    " warning", sum(d$warning), " seconds",
    round(as.numeric(Sys.time() - t0, units = "secs"), 1), "\n")
print(d[, c("test", "nb", "failed", "error", "warning", "real")])
print(r)
cat("TEST DONE\n")
