# Reviewer short check, round 2: frmtmb.sample's test-pp-output.R under
# the lane check's environment (NOT_CRAN=true, FRMTMB_BRMS_FIT_TESTS
# unset; R_LIBS as dev/ppout-check2.sh), listing every test with its
# expectation, skip and failure counts.
.libPaths(c("C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
Sys.unsetenv("FRMTMB_BRMS_FIT_TESTS")
suppressPackageStartupMessages({
  library(testthat); library(frmtmb); library(frmtmb.sample)
})
cat("lib: frmtmb", dirname(find.package("frmtmb")), "| frmtmb.sample",
    dirname(find.package("frmtmb.sample")), "| brms",
    as.character(packageVersion("brms")), "| betareg",
    requireNamespace("betareg", quietly = TRUE), "| extraDistr",
    requireNamespace("extraDistr", quietly = TRUE), "\n")
f <- "C:/Users/adf44/source/r/frmtmb-wt-ppout/extensions/frmtmb.sample/tests/testthat/test-pp-output.R"
r <- testthat::test_file(f, package = "frmtmb.sample",
                         env = testthat::test_env("frmtmb.sample"),
                         reporter = "silent")
df <- as.data.frame(r)
for (i in seq_len(nrow(df))) {
  cat(sprintf("TEST %-62s nb=%3d failed=%d skipped=%s error=%s\n",
              substr(df$test[i], 1, 62), df$nb[i], df$failed[i],
              df$skipped[i], df$error[i]))
}
cat(sprintf("RESULT pass=%d fail=%d err=%d skip=%d\n", sum(df$passed),
            sum(df$failed), sum(df$error), sum(df$skipped)))
