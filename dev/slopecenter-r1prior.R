# Lane slopecenter, fix round 2, R1: a fit with a year slope and no
# centered tape (a prior): which warnings it gives at the fit, at vcov()
# and at fitted() and ranef(condVar = TRUE), and how far its fitted()
# SEs are from the twin's under the same prior on the centered column.
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
src <- readLines("tests/testthat/test-slope-center.R")
eval(parse(text = src[seq_len(grep("^conditions_of", src) - 1L)]))
say <- function(tag, expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, paste0(class(c)[1], ": ", substr(conditionMessage(c), 1, 60)))
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  cat(sprintf("  %-8s %d warnings %s\n", tag, length(w),
              paste(w, collapse = " || ")))
  v
}
for (s in c(3, 1, 0.3, 0.1)) for (seed in c(11, 12)) {
  d <- year_data(seed, s)
  cat("s", s, "seed", seed, "\n")
  pr <- set_prior("normal(0, 1000)", class = "b")
  fp <- say("fit", frm(y ~ x + (1 + x | g), data = d, prior = pr))
  say("vcov", vcov(fp))
  fs <- say("fitted", fitted(fp)[, "Est.Error"])
  say("ranef", ranef(fp, condVar = TRUE))
  cat("  outer_re_basis:", !is.null(frmtmb:::outer_re_basis(fp)), "\n")
}
