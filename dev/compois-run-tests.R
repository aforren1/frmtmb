# Lane compois: dev/release/run-tests.R with the lane's library arms
# (dev/compois-libs.R, COMPOIS_ARM = after | before) in place of its
# fixed rellib, so brms 2.24.0 (uplib-r87) is on the path.
#
# Usage: Rscript dev/compois-run-tests.R <package> <path-to-test-file>
local({
source("C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-libs.R",
       local = TRUE)
mk <- "C:/Users/adf44/Documents/.R/Makevars.win"
if (!nzchar(Sys.getenv("R_MAKEVARS_USER")) && file.exists(mk)) {
  Sys.setenv(R_MAKEVARS_USER = mk)
}
stopifnot(utils::packageVersion("tmbstan") >= "1.2.1",
          any(grepl("-std=gnu++17",
                    readLines(tools::makevars_user(), warn = FALSE),
                    fixed = TRUE)))

suppressMessages(library(testthat))
a <- commandArgs(trailingOnly = TRUE)
p <- a[1]
f <- a[2]
suppressMessages(library(p, character.only = TRUE))
# which build ran, so a log can be checked against the library it claims
cat("lib: ", p, " ", as.character(utils::packageVersion(p)), " brms ",
    as.character(utils::packageVersion("brms")), " ",
    dirname(find.package(p)), "; frmtmb ",
    as.character(utils::packageVersion("frmtmb")), " ",
    dirname(find.package("frmtmb")), "\n", sep = "")

# Tests must run with the package NAMESPACE as parent, the way
# test_check() does under R CMD check. From the global environment an
# importFrom()'d symbol is invisible, so a file using one reports
# "could not find function" and reads as a regression. frmtmb.learn
# imports five functions from frmtmb.eam, which is how this was found.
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

# every failure, error, skip and escaped warning with its test, so a
# count in a summary can be read back to what it counts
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
  # warn= last, so a reader that parses the four counts before it is
  # unchanged; an escaped warning is a defect under dev/lane-rules.md
  cat("RESULT ", basename(f), " pass=", sum(r$passed), " fail=",
      sum(r$failed), " err=", sum(r$error), " skip=", sum(r$skipped),
      " warn=", sum(r$warning), "\n", sep = "")
}
})
