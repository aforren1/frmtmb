# Lane gpjoint: one test file, on one arm, with a RESULT line and a line
# per failure.
#   Rscript dev/gpjoint-test.R <arm base|lane> <package> <test file>
args <- commandArgs(TRUE)
arm <- args[1]
p <- args[2]
f <- args[3]
libs <- switch(arm,
  base = "C:/Users/adf44/source/r/rellib-r27",
  lane = c("C:/Users/adf44/source/r/wt-gpjoint-lib",
           "C:/Users/adf44/source/r/rellib-r27"))
.libPaths(c(libs, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(p, character.only = TRUE))
suppressPackageStartupMessages(library(testthat))
cat("lib:", p, format(packageVersion(p)), dirname(find.package(p)),
    "| frmtmb", format(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "| brms",
    format(packageVersion("brms")), "| arm", arm, "\n")
r <- testthat::test_file(f, package = p, env = testthat::test_env(p),
                         reporter = "silent", stop_on_failure = FALSE)
res <- as.data.frame(r)
for (t in r) {
  for (e in t$results) {
    if (inherits(e, c("expectation_failure", "expectation_error"))) {
      cat("DETAIL", class(e)[1], "[", t$test, "]",
          gsub("\n", " | ", conditionMessage(e)), "\n")
    }
  }
}
cat(sprintf("RESULT %s pass=%d fail=%d err=%d skip=%d warn=%d\n",
            basename(f), sum(res$passed), sum(res$failed),
            sum(res$error), sum(res$skipped), sum(res$warning)))
