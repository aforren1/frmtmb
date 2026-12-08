# Run one test file of one package, print a RESULT line.
# Usage: Rscript compoisk-test1.R <package> <file> (COMPOISK_ARM selects
# the library arm; NOT_CRAN and FRMTMB_BRMS_FIT_TESTS come from the env)
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
args <- commandArgs(TRUE)
p <- args[1]
f <- args[2]
compoisk_header()
cat("lib:", dirname(find.package(p)), "| frmtmb lib:",
    dirname(find.package("frmtmb")), "\n")
suppressMessages(library(testthat))
suppressMessages(library(p, character.only = TRUE))
t0 <- proc.time()[[3]]
res <- testthat::test_file(f, package = p, env = testthat::test_env(p),
                           reporter = "silent", stop_on_failure = FALSE)
df <- as.data.frame(res)
fails <- 0; errs <- 0; skips <- 0; warns <- 0; pass <- 0
for (r in res) {
  for (e in r$results) {
    cl <- class(e)
    if ("expectation_success" %in% cl) pass <- pass + 1
    else if ("expectation_failure" %in% cl) {
      fails <- fails + 1
      cat("FAIL:", r$test, "|", conditionMessage(e), "\n")
    } else if ("expectation_error" %in% cl) {
      errs <- errs + 1
      cat("ERROR:", r$test, "|", conditionMessage(e), "\n")
    } else if ("expectation_skip" %in% cl) {
      skips <- skips + 1
      cat("SKIP:", r$test, "|", conditionMessage(e), "\n")
    } else if ("expectation_warning" %in% cl) {
      warns <- warns + 1
      cat("WARN:", r$test, "|", conditionMessage(e), "\n")
    }
  }
}
cat(sprintf("RESULT %s %s pass=%d fail=%d err=%d skip=%d warn=%d time=%.1fs\n",
            p, basename(f), pass, fails, errs, skips, warns,
            proc.time()[[3]] - t0))
