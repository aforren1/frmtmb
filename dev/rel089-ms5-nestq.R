# Semantic step 5 of the 0.89.0 consolidation: which conditions does the
# fit of test-quadrature-nested.R's quad_nest_sn_fit() raise on the merged
# build, and which of them does its allow_warnings() text ("Standard
# errors are not available for 1 of 6 parameters. theta_2") match? The
# allowance must not muffle a short verdict. Draws k = 0..19, as the test.
#   Rscript dev/rel089-ms5-nestq.R <libs separated by ;>
# Run from the release tree's root.
a <- commandArgs(TRUE)
.libPaths(c(strsplit(a[1], ";", fixed = TRUE)[[1L]],
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), " frmtmb", format(packageVersion("frmtmb")),
    " brms", format(packageVersion("brms")), "\n")
ns <- asNamespace("frmtmb")
env <- new.env(parent = ns)
allowed <- "Standard errors are not available for 1 of 6 parameters. theta_2"
seen <- list()
env$allow_warnings <- function(expr, allowed, require = NULL) {
  withCallingHandlers(expr,
    warning = function(x) {
      seen[[length(seen) + 1L]] <<- x
      invokeRestart("muffleWarning")
    },
    message = function(x) invokeRestart("muffleMessage"))
}
ex <- parse("tests/testthat/test-quadrature-nested.R")
for (e in ex) {
  if (is.call(e) && identical(e[[1L]], as.name("<-")) &&
        grepl("^quad_nest", as.character(e[[2L]]))) {
    eval(e, env)
  }
}
tab <- character(0)
for (k in 0:19) {
  seen <- list()
  r <- env$quad_nest_sn_fit(k)
  lab <- vapply(seen, function(x) {
    paste0(class(x)[1L], "{", paste(ns$cert_reason(x), collapse = "+"),
           "}", if (grepl(allowed, conditionMessage(x), fixed = TRUE))
             " MATCHED" else " not-matched")
  }, "")
  s <- paste0("level=", r$fit$cert$level, " [", paste(lab, collapse = "; "),
              "]")
  cat("k", k, s, "\n")
  tab <- c(tab, s)
}
print(table(tab))
cat("MS5 DONE\n")
