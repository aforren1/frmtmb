# Reviewer: the lane's test-cens-trunc.R against rellib-r27 (0.87.1 base),
# to confirm it fails there and on which expectations.
.libPaths(c("C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressMessages({library(testthat); library(frmtmb)})
cat("lib:", dirname(system.file(package = "frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "\n")
r <- testthat::test_file(
  "C:/Users/adf44/source/r/frmtmb-wt-port224/tests/testthat/test-cens-trunc.R",
  package = "frmtmb", env = testthat::test_env("frmtmb"),
  reporter = "summary", stop_on_failure = FALSE)
df <- as.data.frame(r)
cat("pass", sum(df$passed), "fail", sum(df$failed), "err", sum(df$error),
    "skip", sum(df$skipped), "\n")
print(df[df$failed > 0 | df$error, c("test", "nb", "failed")])
