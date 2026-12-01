# Review of lane nlpole: the lane's test-fit-restart.R on one arm.
#   REV_ARM=before|after Rscript dev/reviews/nlpole-review-testfile.R
Sys.setenv(NOT_CRAN = "true")
source("dev/reviews/nlpole-review-common.R")
library(testthat)
f <- "tests/testthat/test-fit-restart.R"
res <- testthat::test_file(f, package = "frmtmb",
                           env = testthat::test_env("frmtmb"),
                           reporter = "silent", stop_on_failure = FALSE)
df <- as.data.frame(res)
cat(sprintf("RESULT %s pass=%d fail=%d err=%d skip=%d warn=%d\n", f,
            sum(df$passed), sum(df$failed), sum(df$error), sum(df$skipped),
            sum(df$warning)))
for (i in seq_len(nrow(df))) {
  if (df$failed[i] > 0 || df$error[i]) {
    cat("FAILED:", df$test[i], "fail", df$failed[i], "err", df$error[i],
        "\n")
  }
}
cat("DONE\n")
