# Reviewer of lane cox, short check: run frmtmb.eam's new
# test-gddm-refit.R on one arm.
#   Rscript dev/reviews/cox-rv-fix-gddm.R <arm>
# "after" = wt-cox-lib first; "before" = rellib-r25 (0.86.0).
local({
arm <- commandArgs(trailingOnly = TRUE)[1]
LIB <- "C:/Users/adf44/source/r/rellib-r26"
UP <- "C:/Users/adf44/source/r/uplib-r87"
REL <- "C:/Users/adf44/source/r/rellib-r25"
USR <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(switch(arm, after = c(LIB, UP, USR), before = c(REL, UP, USR)))
suppressMessages(library(testthat))
suppressMessages(library(frmtmb.eam))
cat("lib: arm=", arm, " frmtmb ", dirname(find.package("frmtmb")),
    "; frmtmb.eam ", format(packageVersion("frmtmb.eam")), " ",
    dirname(find.package("frmtmb.eam")), "\n", sep = "")
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
f <- "C:/Users/adf44/source/r/frmtmb-wt-rel087/extensions/frmtmb.eam/tests/testthat/test-gddm-refit.R"
res <- as.data.frame(test_file(f, package = "frmtmb.eam",
                               env = testthat::test_env("frmtmb.eam"),
                               reporter = "check"))
cat(sprintf("RESULT pass=%d fail=%d err=%d skip=%d warn=%d\n",
            sum(res$passed), sum(res$failed), sum(res$error),
            sum(res$skipped), sum(res$warning)))
})
