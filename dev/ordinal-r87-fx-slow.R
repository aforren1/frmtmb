# Lane ordinal, fix round 1 (review finding 8): the time of each test
# of one test file. Usage: Rscript <this> <test file>
.libPaths(c("C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages(library(frmtmb))
f <- commandArgs(TRUE)[1]
res <- testthat::test_file(f, package = "frmtmb",
                           env = testthat::test_env("frmtmb"),
                           reporter = "silent")
d <- as.data.frame(res)
print(d[, c("test", "nb", "failed", "error", "real")], right = FALSE)
cat(sprintf("TOTAL real %.1f s\n", sum(d$real)))
