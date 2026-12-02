# Lane smallsilent: run ONE test file against the lane build or the base.
#   Rscript dev/smallsilent-runtest.R <lane|base> <package> <test file path>
# Prints the lib line, then one RESULT line with the counts, and each
# failure's message.
a <- commandArgs(trailingOnly = TRUE)
lanelib <- "C:/Users/adf44/source/r/wt-smallsilent-lib"
base <- "C:/Users/adf44/source/r/rellib-r23"
ulib <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(c(if (a[1] == "lane") lanelib, base, ulib))
Sys.setenv(NOT_CRAN = "true",
           FRMTMB_STAN_CACHE =
             "C:/Users/adf44/source/r/frmtmb-wt-smallsilent/dev/stan-cache")
p <- a[2]
f <- a[3]
suppressPackageStartupMessages({
  library(testthat)
  library(p, character.only = TRUE)
})
cat("lib:", dirname(find.package("frmtmb")), "| pkg lib:",
    dirname(find.package(p)), "\n")
t0 <- proc.time()[["elapsed"]]
res <- testthat::test_file(f, package = p, env = testthat::test_env(p),
                           reporter = "silent")
df <- as.data.frame(res)
el <- proc.time()[["elapsed"]] - t0
cat(sprintf("RESULT %s pass %d fail %d error %d skip %d warn %d tests %d %.1fs\n",
            basename(f), sum(df$passed), sum(df$failed),
            sum(df$error), sum(df$skipped), sum(df$warning), nrow(df), el))
for (r in res) {
  for (x in r$results) {
    if (inherits(x, c("expectation_failure", "expectation_error"))) {
      cat("FAILED", r$test, ":", conditionMessage(x), "\n")
    }
    if (inherits(x, "expectation_skip")) {
      cat("SKIP", r$test, ":", conditionMessage(x), "\n")
    }
    if (inherits(x, "expectation_warning")) {
      cat("WARN", r$test, ":", conditionMessage(x), "\n")
    }
  }
}
