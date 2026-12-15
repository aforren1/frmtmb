# Runs one test file on an arm: Rscript dev/olre-test1.R <file> [package]
# Prints the header, then one summary line "RESULT <file> pass= fail= err= skip= warn=".
args <- commandArgs(TRUE)
f <- args[1L]
p <- if (length(args) > 1L) args[2L] else "frmtmb"
source("C:/Users/adf44/source/r/frmtmb-wt-olre/dev/olre-hdr.R")
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages(library(p, character.only = TRUE))
cat("lib:", dirname(find.package(p)), p, as.character(packageVersion(p)), "\n")
res <- testthat::test_file(f, package = p, env = testthat::test_env(p),
                           reporter = "silent", stop_on_failure = FALSE)
df <- as.data.frame(res)
for (i in seq_len(nrow(df))) {
  r <- res[[i]]
  for (x in r$results) {
    if (inherits(x, c("expectation_failure", "expectation_error"))) {
      cat("FAILED:", df$test[i], "::", conditionMessage(x), "\n")
    }
  }
}
cat(sprintf("RESULT %s pass=%d fail=%d err=%d skip=%d warn=%d\n", basename(f),
            sum(df$passed), sum(df$failed), sum(df$error), sum(df$skipped),
            sum(df$warning)))
