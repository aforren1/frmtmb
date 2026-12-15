# Reviewer's runner: one test file of the worktree against a library.
# Usage: Rscript olre-rev-testcert.R <lib-or-"none"> <test file>
local({
  a <- commandArgs(trailingOnly = TRUE)
  front <- if (identical(a[1], "none")) NULL else a[1]
  .libPaths(c(front, "C:/Users/adf44/source/r/rellib-r31",
              "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
  suppressMessages(library(testthat))
  suppressMessages(library(frmtmb))
  cat("HDR frmtmb", as.character(packageVersion("frmtmb")),
      dirname(find.package("frmtmb")), "| RTMB",
      as.character(packageVersion("RTMB")), dirname(find.package("RTMB")),
      "| brms", as.character(packageVersion("brms")), "\n")
  f <- a[2]
  res <- testthat::test_file(f, reporter = "silent", package = "frmtmb",
                             load_package = "installed")
  df <- as.data.frame(res)
  for (i in seq_len(nrow(df))) {
    if (df$failed[i] > 0 || isTRUE(df$error[i])) {
      cat("FAILED", df$failed[i], "err", df$error[i], ":", df$test[i], "\n")
    }
  }
  cat(sprintf("RESULT %s pass=%d fail=%d err=%d skip=%d warn=%d\n",
              basename(f), sum(df$passed), sum(df$failed),
              sum(df$error), sum(df$skipped), sum(df$warning)))
})
