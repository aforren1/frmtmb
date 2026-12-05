# Lane ordinal, round of 2026-12-03: run ONE test file in this process.
#
# Usage: Rscript dev/ordinal-r87-runtest.R <arm> <package> <test file>
#   arm: after (the lane library first) or before (rellib-r25, brms 2.24.0)
# Prints the lib line, one RESULT line with pass/fail/error/skip/warn,
# and every failure, error and skip message.
args <- commandArgs(trailingOnly = TRUE)
arm <- args[1]
pkg <- args[2]
f <- args[3]
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
if (!nzchar(Sys.getenv("FRMTMB_STAN_CACHE"))) {
  Sys.setenv(FRMTMB_STAN_CACHE =
               "C:/Users/adf44/source/r/frmtmb-wt-ordinal/dev/stan-cache")
}
suppressPackageStartupMessages(library(pkg, character.only = TRUE))
cat("lib:", pkg, format(packageVersion(pkg)), find.package(pkg),
    "| frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"),
    "| brms", format(packageVersion("brms")), "\n")
t0 <- proc.time()[["elapsed"]]
res <- testthat::test_file(f, package = pkg,
                           env = testthat::test_env(pkg),
                           reporter = "silent", stop_on_failure = FALSE)
df <- as.data.frame(res)
el <- proc.time()[["elapsed"]] - t0
cat(sprintf("RESULT %s pass=%d fail=%d error=%d skip=%d warn=%d time=%.0fs\n",
            basename(f), sum(df$passed), sum(df$failed),
            sum(df$error), sum(df$skipped), sum(df$warning), el))
for (r in res) {
  for (e in r$results) {
    cls <- class(e)[1]
    if (cls %in% c("expectation_failure", "expectation_error",
                   "expectation_skip", "expectation_warning")) {
      cat(sprintf("[%s] %s: %s\n", sub("expectation_", "", cls), r$test,
                  substr(gsub("\n", " ", conditionMessage(e)), 1, 600)))
    }
  }
}
