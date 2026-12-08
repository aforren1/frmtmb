# Lane compoisk, fix round: the new tests against the lane's code before
# the fix round. The lane library's namespace is patched with the
# functions of dev/compoisk-engine-v1.R (one atomic over all rows, the
# warm-started solve); variant "lw" also restores the term formula that
# read dpois() below a mode of 1 (before the underflow fix).
#   Rscript dev/compoisk-prefix.R v1|lw > dev/compoisk-out/prefix-<variant>.txt
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
compoisk_header()
variant <- commandArgs(TRUE)[1]
Sys.setenv(NOT_CRAN = "true")
suppressMessages(library(testthat))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
old <- new.env()
sys.source(file.path(compoisk_wt, "dev/compoisk-engine-v1.R"), old)
if (identical(variant, "lw")) {
  old$cmp_lw <- function(j, mu, nu, lmu) nu * stats::dpois(j, mu, log = TRUE)
}
# the old functions live in a child of the namespace, where they find
# each other; the names the namespace has are pointed at them
home <- new.env(parent = ns)
for (nm in ls(old)) {
  f <- get(nm, envir = old)
  if (is.function(f)) environment(f) <- home
  assign(nm, f, envir = home)
}
for (nm in ls(home)) {
  if (exists(nm, envir = ns, inherits = FALSE)) {
    unlockBinding(nm, ns)
    assign(nm, get(nm, envir = home), envir = ns)
  }
}
# the atomics and caches are rebuilt from the patched functions
rm(list = ls(ns$compois_cache), envir = ns$compois_cache)
cat("patched:", paste(ls(old), collapse = " "), "\n")
for (f in c("test-com-poisson.R", "test-compois.R")) {
  res <- testthat::test_file(file.path(compoisk_wt, "tests/testthat", f),
                             package = "frmtmb",
                             env = testthat::test_env("frmtmb"),
                             reporter = "silent", stop_on_failure = FALSE)
  np <- nf <- ne <- 0
  for (r in res) for (e in r$results) {
    if (inherits(e, "expectation_success")) np <- np + 1
    if (inherits(e, "expectation_failure")) {
      nf <- nf + 1
      cat("FAIL:", r$test, "|", substr(conditionMessage(e), 1, 160), "\n")
    }
    if (inherits(e, "expectation_error")) {
      ne <- ne + 1
      cat("ERROR:", r$test, "|", substr(conditionMessage(e), 1, 160), "\n")
    }
  }
  cat(sprintf("RESULT %s %s pass=%d fail=%d err=%d\n", variant, f, np, nf, ne))
}
