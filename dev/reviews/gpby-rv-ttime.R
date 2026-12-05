# Review of lane gpby: per-test wall time and result of test-gp-by.R on one
# arm (ungated: FRMTMB_BRMS_FIT_TESTS unset).
#   Rscript dev/reviews/gpby-rv-ttime.R <arm before|after>
arm <- commandArgs(TRUE)[1]
libs <- switch(arm,
  after = c("C:/Users/adf44/source/r/wt-gpby-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25"),
  before = c("C:/Users/adf44/source/r/uplib-r87",
             "C:/Users/adf44/source/r/rellib-r25"))
.libPaths(c(libs, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages({library(testthat); library(frmtmb)})
cat("ARM", arm, "| frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "| brms", format(packageVersion("brms")), "\n")
r <- testthat::test_file("tests/testthat/test-gp-by.R", package = "frmtmb",
                         env = testthat::test_env("frmtmb"),
                         reporter = "list")
df <- as.data.frame(r)
for (i in seq_len(nrow(df))) {
  cat(sprintf("TT %6.2fs | pass %d fail %d skip %s err %s | %s\n",
              df$real[i], df$passed[i], df$failed[i], df$skipped[i],
              df$error[i], df$test[i]))
}
cat("TTIME DONE\n")
