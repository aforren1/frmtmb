# Lane compois, fix round 1: the COM-Poisson CDF slots under lane trunc's
# window rule. Puts frmtmb-wt-trunc's log_window_two() (read-only; the
# small tail at the lower edge) into the lane build's namespace, then
# runs a reviewer probe or a test file.
#   Rscript dev/compois-fix1-truncrule.R script <path>
#   Rscript dev/compois-fix1-truncrule.R test <package> <test file>
source("C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-libs.R")
a <- commandArgs(TRUE)
suppressMessages({library(testthat); library(frmtmb)})
src <- readLines("C:/Users/adf44/source/r/frmtmb-wt-trunc/R/objective.R")
s <- grep("^log_window_two <- function", src)
e <- s + which(src[(s + 1):length(src)] == "}")[1]
f <- eval(parse(text = src[s:e]))
environment(f) <- asNamespace("frmtmb")
utils::assignInNamespace("log_window_two", f, "frmtmb")
cat("log_window_two from frmtmb-wt-trunc, lines", s, "to", e, ":\n")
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
