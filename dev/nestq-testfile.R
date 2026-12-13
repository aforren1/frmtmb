# Lane nestq: run one test file of a package (one file per process).
# Usage: NESTQ_LIB=<lib or empty> Rscript dev/nestq-testfile.R <pkg> <file> [desc]
# With `desc`, only that test_that() block runs.
nestq_lib <- Sys.getenv("NESTQ_LIB")
.libPaths(c(if (nzchar(nestq_lib)) nestq_lib,
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
a <- commandArgs(TRUE)
p <- a[[1]]; f <- a[[2]]; desc <- if (length(a) > 2) a[[3]]
suppressPackageStartupMessages(library(p, character.only = TRUE))
cat("lib:", find.package(p), format(packageVersion(p)), " frmtmb:",
    find.package("frmtmb"), " testthat", format(packageVersion("testthat")), "\n")
t0 <- proc.time()[[3]]
r <- testthat::test_file(f, package = p, env = testthat::test_env(p),
                         reporter = "summary", desc = desc,
                         stop_on_failure = FALSE)
df <- as.data.frame(r)
cat(sprintf("RESULT %s pass=%d fail=%d error=%d skip=%d warning=%d seconds=%.1f\n",
            basename(f), sum(df$passed), sum(df$failed), sum(df$error),
            sum(df$skipped), sum(df$warning), proc.time()[[3]] - t0))
