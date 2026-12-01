# Review of lane quadanchor: run one test file of the worktree against
# the lane library or rellib-r23 and time it.
#   Rscript quadanchor-review-testtime.R <lib|base> <file>
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages({
  library(testthat)
  library(frmtmb)
})
cat("lib:", dirname(find.package("frmtmb")), "\n")
f <- file.path("C:/Users/adf44/source/r/frmtmb-wt-quadanchor/tests/testthat",
               a[2])
t0 <- proc.time()
r <- testthat::test_file(f, package = "frmtmb",
                         env = testthat::test_env("frmtmb"),
                         reporter = "silent")
el <- (proc.time() - t0)[["elapsed"]]
df <- as.data.frame(r)
cat(sprintf("FILE %s arm %s pass %d fail %d err %d skip %d warn %d time %.1f\n",
            a[2], a[1], sum(df$passed), sum(df$failed),
            sum(df$error), sum(df$skipped), sum(df$warning), el))
for (i in seq_len(nrow(df))) {
  cat(sprintf("  TEST %-70s %6.1f s fail %d err %d\n",
              substr(df$test[i], 1, 70), df$real[i], df$failed[i],
              as.integer(df$error[i])))
}
