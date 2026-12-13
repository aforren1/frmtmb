# Per-test expectation counts of one test file, so two BLAS
# configurations can be compared test by test (dev/rel089-obfix.sh).
#   Rscript dev/rel089-testcounts.R <libs ;-separated> <pkg> <test file>
args <- commandArgs(trailingOnly = TRUE)
.libPaths(c(strsplit(args[1], ";")[[1]],
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressMessages(library(testthat))
suppressMessages(library(args[2], character.only = TRUE))
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")),
    " blas:", R.home(), "\n")
r <- as.data.frame(test_file(args[3], package = args[2],
                             env = testthat::test_env(args[2]),
                             reporter = "silent"))
for (i in seq_len(nrow(r))) {
  cat(sprintf("TEST nb=%d pass=%d fail=%d err=%s warn=%d [%s]\n", r$nb[i],
              r$passed[i], r$failed[i], r$error[i], r$warning[i], r$test[i]))
}
cat("COUNTS DONE\n")
