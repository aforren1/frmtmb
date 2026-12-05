# Reviewer probe (lane ppout): run one of ppout's test files on core
# merged with lane trunc's five R files (families-cdf.R, families.R,
# ad-env.R, families-extreme.R, objective.R), installed in a scratch
# library; frmtmb.sample is the lane's.
# Usage: Rscript ppout-rv-merged-test.R <merged-lib> <core|sample> [arm]
a <- commandArgs(trailingOnly = TRUE)
arm <- if (length(a) > 2L) a[3] else "merged"
.libPaths(c(if (arm == "merged") a[1],
            "C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true", FRMTMB_BRMS_FIT_TESTS = "true")
wt <- "C:/Users/adf44/source/r/frmtmb-wt-ppout"
p <- if (a[2] == "core") "frmtmb" else "frmtmb.sample"
f <- if (a[2] == "core") file.path(wt, "tests/testthat/test-pp-output.R") else
  file.path(wt, "extensions/frmtmb.sample/tests/testthat/test-pp-output.R")
suppressPackageStartupMessages({
  library(testthat)
  library(frmtmb)
  library(p, character.only = TRUE)
})
cat("lib: frmtmb", dirname(find.package("frmtmb")), "| frmtmb.sample",
    dirname(find.package("frmtmb.sample")), "| brms",
    as.character(packageVersion("brms")), "\n")
cat("has gumbel_tails_log (trunc):",
    exists("gumbel_tails_log", asNamespace("frmtmb")), "\n")
r <- testthat::test_file(f, package = p, env = testthat::test_env(p),
                         reporter = "summary")
df <- as.data.frame(r)
cat(sprintf("RESULT %s files=1 pass=%d fail=%d err=%d skip=%d warn=%d\n", p,
            sum(df$passed), sum(df$failed), sum(df$error), sum(df$skipped),
            sum(df$warning)))
