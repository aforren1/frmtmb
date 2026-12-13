# rel089 flat fix: the time of each test of test-cert-flat.R on the
# lane's build (the new ridge pin among them).
#   NOT_CRAN=true Rscript dev/rel089-flatfix/pin-time.R > dev/rel089-flatfix/pin-time.log
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
library(testthat)
r <- testthat::test_file("tests/testthat/test-cert-flat.R", package = "frmtmb",
                         env = testthat::test_env("frmtmb"), reporter = "silent")
d <- as.data.frame(r)
print(d[, c("test", "nb", "failed", "warning", "real")], row.names = FALSE)
cat("PIN TIME DONE\n")
