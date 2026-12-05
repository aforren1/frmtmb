# Lane ppout: one test file on the worktree SOURCES (pkgload::load_all()),
# for iterating while the lane library is read by a running check.
# Usage: Rscript dev/ppout-run-tests-src.R <package> <test file>
local({
.libPaths(c("C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win")
WT <- "C:/Users/adf44/source/r/frmtmb-wt-ppout"
a <- commandArgs(trailingOnly = TRUE)
p <- a[1]
f <- a[2]
suppressMessages({
  library(testthat)
  pkgload::load_all(WT, quiet = TRUE, export_all = FALSE)
  if (p != "frmtmb") {
    pkgload::load_all(file.path(WT, "extensions", p), quiet = TRUE,
                      export_all = FALSE)
  }
})
cat("lib: ", p, " from sources ", WT, "; brms ",
    as.character(utils::packageVersion("brms")), "\n", sep = "")
res <- test_file(f, package = p, env = testthat::test_env(p),
                 reporter = "silent")
for (t in res) for (x in t$results) {
  k <- if (inherits(x, "expectation_failure")) "FAIL" else
    if (inherits(x, "expectation_error")) "ERROR" else
      if (inherits(x, "expectation_skip")) "SKIP" else
        if (inherits(x, "expectation_warning")) "WARN" else NA
  if (!is.na(k)) cat("DETAIL ", k, " [", t$test, "] ",
                     gsub("\n", " | ", conditionMessage(x)), "\n", sep = "")
}
r <- as.data.frame(res)
cat("RESULT ", basename(f), " pass=", sum(r$passed), " fail=",
    sum(r$failed), " err=", sum(r$error), " skip=", sum(r$skipped),
    " warn=", sum(r$warning), "\n", sep = "")
})
