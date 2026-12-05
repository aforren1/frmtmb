# Lane cox: one test file, one R process, against a chosen library arm.
# A copy of dev/release/run-tests.R with the round's libraries.
#
# Usage: Rscript dev/cox-run-test.R <arm> <package> <test file>
#   arm "after":  wt-cox-lib, uplib-r87 (brms 2.24.0), rellib-r25, user
#   arm "before": uplib-r87, rellib-r25, user (frmtmb 0.86.0)
#   arm "b223":   wt-cox-lib, rellib-r25, user (brms 2.23.0)
local({
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
p <- a[2]
f <- a[3]
LIB <- "C:/Users/adf44/source/r/wt-cox-lib"
UP <- "C:/Users/adf44/source/r/uplib-r87"
REL <- "C:/Users/adf44/source/r/rellib-r25"
USR <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(switch(arm,
  after = c(LIB, UP, REL, USR),
  before = c(UP, REL, USR),
  b223 = c(LIB, REL, USR),
  stop("unknown arm ", arm)))
mk <- "C:/Users/adf44/Documents/.R/Makevars.win"
if (!nzchar(Sys.getenv("R_MAKEVARS_USER")) && file.exists(mk)) {
  Sys.setenv(R_MAKEVARS_USER = mk)
}
suppressMessages(library(testthat))
suppressMessages(library(p, character.only = TRUE))
cat("lib: arm=", arm, " ", p, " ", as.character(utils::packageVersion(p)),
    " ", dirname(find.package(p)), "; frmtmb ",
    as.character(utils::packageVersion("frmtmb")), " ",
    dirname(find.package("frmtmb")), "; brms ",
    tryCatch(as.character(utils::packageVersion("brms")),
             error = function(e) "absent"), "\n", sep = "")
res <- NULL
r <- tryCatch({
  res <- test_file(f, package = p, env = testthat::test_env(p),
                   reporter = "silent")
  as.data.frame(res)
}, error = function(e) {
  cat("RESULT ", basename(f), " LOADERROR ", conditionMessage(e), "\n",
      sep = "")
  NULL
})
if (!is.null(res)) {
  for (t in res) {
    for (x in t$results) {
      k <- if (inherits(x, "expectation_failure")) "FAIL" else
        if (inherits(x, "expectation_error")) "ERROR" else
          if (inherits(x, "expectation_skip")) "SKIP" else
            if (inherits(x, "expectation_warning")) "WARN" else NA
      if (!is.na(k)) {
        cat("DETAIL ", k, " [", t$test, "] ",
            gsub("\n", " | ", conditionMessage(x)), "\n", sep = "")
      }
    }
  }
}
if (!is.null(r)) {
  cat("RESULT ", basename(f), " pass=", sum(r$passed), " fail=",
      sum(r$failed), " err=", sum(r$error), " skip=", sum(r$skipped),
      " warn=", sum(r$warning), "\n", sep = "")
}
})
