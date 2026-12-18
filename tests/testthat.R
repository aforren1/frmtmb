library(testthat)
library(frmtmb)

t0 <- proc.time()[["elapsed"]]
res <- test_check("frmtmb")

# R CMD check reports only the total test time. CI sets FRMTMB_TEST_TIMES
# so that testthat.Rout, which CI prints, says which files take it. The
# time of a file counts its test_that() blocks only; code at the top
# level of a file goes into the "outside test_that()" line.
if (nzchar(Sys.getenv("FRMTMB_TEST_TIMES"))) {
  tt <- as.data.frame(res)
  per_file <- sort(tapply(tt$real, tt$file, sum), decreasing = TRUE)
  total <- proc.time()[["elapsed"]] - t0
  cat("\nTEST-TIME seconds per file\n")
  cat(sprintf("TEST-TIME %8.1f  %s\n", per_file, names(per_file)), sep = "")
  cat(sprintf("TEST-TIME %8.1f  %s\n", total - sum(per_file),
              "outside test_that()"))
  cat(sprintf("TEST-TIME %8.1f  %s\n", total, "total"))
}
