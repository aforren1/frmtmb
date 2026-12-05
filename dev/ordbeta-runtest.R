# Lane ordbeta: run ONE test file of a package with the lane's
# libraries and print one RESULT line.
# Usage: Rscript dev/ordbeta-runtest.R <pkg> <test file> [base]
# "base" drops the lane library (frmtmb 0.86.0 of rellib-r25 with brms
# 2.24.0), the "before" arm.
args <- commandArgs(TRUE)
pkg <- args[[1L]]
f <- args[[2L]]
base <- length(args) > 2L && identical(args[[3L]], "base")
.libPaths(c(if (!base) "C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(pkg, character.only = TRUE))
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")),
    pkg, find.package(pkg), "brms",
    tryCatch(format(packageVersion("brms")), error = function(e) "none"),
    "\n")
t0 <- proc.time()[["elapsed"]]
res <- as.data.frame(testthat::test_file(
  f, package = pkg, env = testthat::test_env(pkg), reporter = "check",
  stop_on_failure = FALSE))
cat(sprintf("RESULT %s %s pass=%d fail=%d error=%d skip=%d warn=%d %.1fs\n",
            pkg, basename(f), sum(res$passed), sum(res$failed),
            sum(res$error), sum(res$skipped), sum(res$warning),
            proc.time()[["elapsed"]] - t0))
