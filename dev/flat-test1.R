# Lane flat: run one test file of core against the lane library, as
# lane-env-r088.md "Tools and traps" says, with the result counts.
#   NOT_CRAN=true Rscript dev/flat-test1.R [file]   (default test-cert-flat.R)
.libPaths(c("C:/Users/adf44/source/r/wt-flat-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
a <- commandArgs(TRUE)
f <- if (length(a)) a[1] else "test-cert-flat.R"
f <- file.path("C:/Users/adf44/source/r/frmtmb-wt-flat/tests/testthat", f)
suppressPackageStartupMessages(library(frmtmb))
library(testthat)
cat("frmtmb", format(packageVersion("frmtmb")), "lib:", find.package("frmtmb"), "\n")
cat("BLAS:", extSoftVersion()[["BLAS"]], " La_library:", La_library(), "\n")
p <- "frmtmb"
r <- testthat::test_file(f, package = p, env = testthat::test_env(p),
                         reporter = "silent")
d <- as.data.frame(r)
cat("file", basename(f), " tests", nrow(d), " pass", sum(d$passed),
    " fail", sum(d$failed), " error", sum(d$error), " skip", sum(d$skipped),
    " warning", sum(d$warning), "\n")
bad <- d[d$failed > 0 | d$error | d$warning > 0, c("test", "failed", "error", "warning")]
if (nrow(bad)) print(bad)
cat("TEST DONE\n")
