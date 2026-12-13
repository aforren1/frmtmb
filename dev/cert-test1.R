# Lane cert: one core test file on the lane build, in this R (used with the
# OpenBLAS copies of dev/ciharden-openblas.sh).
#   Rscript dev/cert-test1.R <test file>
.libPaths(c("C:/Users/adf44/source/r/wt-cert-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
f <- commandArgs(TRUE)[1]
suppressMessages(library(testthat))
suppressMessages(library(frmtmb))
cat("lib: frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"),
    "\n")
cat("BLAS:", extSoftVersion()[["BLAS"]], " La:", La_library(), "\n")
r <- as.data.frame(testthat::test_file(f, package = "frmtmb",
                                       env = testthat::test_env("frmtmb"),
                                       reporter = "silent"))
cat("RESULT", basename(f), "pass=", sum(r$passed), "fail=", sum(r$failed),
    "err=", sum(r$error), "skip=", sum(r$skipped), "warn=", sum(r$warning),
    "\n")
print(r[r$failed > 0 | r$error, c("test", "failed", "error")])
