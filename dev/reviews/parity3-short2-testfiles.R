# Second short check of lane parity3: test files outside the lane's 12
# that read ranef()/coef() Est.Error, one per call, on the lane build.
#   NOT_CRAN=true Rscript dev/reviews/parity3-short2-testfiles.R <pkg> <file>...
.libPaths(c("C:/Users/adf44/source/r/wt-parity3-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
a <- commandArgs(trailingOnly = TRUE)
pkg <- a[1]
root <- "C:/Users/adf44/source/r/frmtmb-wt-parity3"
dir <- if (pkg == "frmtmb") file.path(root, "tests/testthat") else
  file.path(root, "extensions", pkg, "tests/testthat")
suppressPackageStartupMessages(library(pkg, character.only = TRUE))
cat("lib:", dirname(system.file(package = "frmtmb")), "|",
    dirname(system.file(package = pkg)), "\n")
for (f in a[-1]) {
  r <- as.data.frame(testthat::test_file(file.path(dir, f), package = pkg,
                                         env = testthat::test_env(pkg),
                                         reporter = "silent"))
  cat(f, "pass", sum(r$passed), "fail", sum(r$failed), "err", sum(r$error),
      "skip", sum(r$skipped), "warn", sum(r$warning), "\n")
  bad <- r[r$failed > 0 | r$error | r$warning > 0, "test"]
  if (length(bad)) cat("  bad:", bad, sep = "\n    ")
}
