# Lane ordinal, fix round 2: run the tests of one file whose description
# matches a pattern, against the lane build.
# Usage: Rscript dev/ordinal-r87-fx2-onetest.R <file> <pattern>
.libPaths(c("C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
args <- commandArgs(TRUE)
suppressPackageStartupMessages({
  library(testthat)
  library(frmtmb)
})
r <- testthat::test_file(file.path("tests/testthat", args[1]),
                         desc = args[2], reporter = "summary",
                         package = "frmtmb", load_package = "installed")
df <- as.data.frame(r)
cat(sprintf("ONETEST %s pass %d fail %d err %d skip %d\n", args[1],
            sum(df$passed), sum(df$failed), sum(df$error), sum(df$skipped)))
