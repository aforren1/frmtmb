# Lane trunc: run ONE test file in this process and print a RESULT line
# with pass, fail, error, skip and warning counts, then each failure,
# error, skip and warning message.
#   TRUNC_ARM=<lane|base> Rscript dev/trunc-runtest.R <package> <file>
source("C:/Users/adf44/source/r/frmtmb-wt-trunc/dev/trunc-common.R")
a <- commandArgs(TRUE)
pkg <- a[1]
f <- a[2]
Sys.setenv(FRMTMB_BRMS_FIT_TESTS = Sys.getenv("FRMTMB_BRMS_FIT_TESTS",
                                              "false"))
suppressPackageStartupMessages(library(pkg, character.only = TRUE))
cat(sprintf("lib: %s %s at %s | brms %s\n", pkg, packageVersion(pkg),
            dirname(find.package(pkg)), packageVersion("brms")))
res <- testthat::test_file(f, package = pkg, env = testthat::test_env(pkg),
                           reporter = "silent", stop_on_failure = FALSE)
n <- c(pass = 0, fail = 0, err = 0, skip = 0, warn = 0)
msgs <- character()
for (t in res) {
  for (e in t$results) {
    k <- if (inherits(e, "expectation_success")) "pass" else
      if (inherits(e, "expectation_failure")) "fail" else
        if (inherits(e, "expectation_error")) "err" else
          if (inherits(e, "expectation_skip")) "skip" else
            if (inherits(e, "expectation_warning")) "warn" else NA
    if (is.na(k)) next
    n[[k]] <- n[[k]] + 1
    if (k != "pass") {
      msgs <- c(msgs, sprintf("[%s] %s: %s", toupper(k), t$test,
                              substr(conditionMessage(e), 1, 600)))
    }
  }
}
cat(sprintf("RESULT %s %s pass=%d fail=%d err=%d skip=%d warn=%d\n",
            Sys.getenv("TRUNC_ARM", "lane"), basename(f), n[["pass"]],
            n[["fail"]], n[["err"]], n[["skip"]], n[["warn"]]))
if (length(msgs)) cat(msgs, sep = "\n")
