# One test file on a build: Rscript dev/r3-suite.R <lib> <file> <out-dir>
a <- commandArgs(TRUE)
.libPaths(c(a[1], "C:/Users/adf44/source/r/rellib-r32", "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages({library(testthat); library(frmtmb)})
stopifnot(startsWith(normalizePath(find.package("frmtmb"), "/"), a[1]))
pkg <- basename(dirname(dirname(dirname(normalizePath(a[2], "/")))))
if (!startsWith(pkg, "frmtmb.")) pkg <- "frmtmb"
if (pkg != "frmtmb") suppressPackageStartupMessages(library(pkg, character.only = TRUE))
t0 <- proc.time()[[3]]
r <- as.data.frame(test_file(a[2], package = pkg, env = test_env(package = pkg), load_package = "installed", reporter = "check", stop_on_failure = FALSE))
cat("RESULT", pkg, basename(a[2]), "tests", nrow(r), "fail", sum(r$failed), "err", sum(r$error), "skip", sum(r$skipped), "warn", sum(r$warning), "sec", round(proc.time()[[3]] - t0), "\n")
