# Lane compois, fix round 1: the COM-Poisson CDF slots under lane trunc's
# window rule. Puts frmtmb-wt-trunc's log_window_two() (read-only; the
# small tail at the lower edge) into the lane build's namespace, then
# runs a reviewer probe or a test file.
#   Rscript dev/compois-fix1-truncrule.R script <path>
#   Rscript dev/compois-fix1-truncrule.R test <package> <test file>
source("C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-kt/compois-compois-libs.R")
a <- commandArgs(TRUE)
suppressMessages({library(testthat); library(frmtmb)})
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
# KT native run, no injection: src <- readLines("C:/Users/adf44/source/r/frmtmb-wt-trunc/R/objective.R")
# KT native run, no injection: s <- grep("^log_window_two <- function", src)
# KT native run, no injection: e <- s + which(src[(s + 1):length(src)] == "}")[1]
# KT native run, no injection: f <- eval(parse(text = src[s:e]))
# KT native run, no injection: environment(f) <- asNamespace("frmtmb")
# KT native run, no injection: utils::assignInNamespace("log_window_two", f, "frmtmb")
cat("log_window_two: the installed code (no injection):\n")
print(body(frmtmb:::log_window_two))
if (a[1] == "script") {
  sys.source(a[2], envir = new.env())
} else {
  Sys.setenv(NOT_CRAN = "true")
  res <- as.data.frame(test_file(a[3], package = a[2],
                                 env = testthat::test_env(a[2]),
                                 reporter = "silent"))
  cat(sprintf("RESULT %s pass=%d fail=%d err=%d\n", basename(a[3]),
              sum(res$passed), sum(res$failed), sum(res$error)))
}
