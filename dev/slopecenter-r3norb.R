# Lane slopecenter, fix round 3, F3: fits without route (b) (switched off
# in the session) and fits under a prior: does the outer Hessian come
# from the centered tape (`centered`), and how far is the point from the
# twin's (log-likelihood)?
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
setwd("C:/Users/adf44/source/r/frmtmb-wt-slopecenter")
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
src <- readLines("tests/testthat/test-slope-center.R")
eval(parse(text = src[seq_len(grep("^conditions_of", src) - 1L)]))
q <- function(e) suppressWarnings(suppressMessages(e))
old <- get("autoscale_route_b", envir = ns)
for (arm in c("norb", "prior")) {
  if (arm == "norb") {
    unlockBinding("autoscale_route_b", ns)
    assign("autoscale_route_b", function(...) NULL, envir = ns)
  } else {
    assign("autoscale_route_b", old, envir = ns)
  }
  for (s in c(1, 0.3, 0.1, 0.03)) for (seed in 11:12) {
    d <- year_data(seed, s)
    f <- q(if (arm == "norb") frm(y ~ x + (1 + x | g), data = d) else
      frm(y ~ x + (1 + x | g), data = d,
          prior = set_prior("normal(0, 100)", class = "b")))
    h <- ns$fit_outer_hessian(f)
    cat(sprintf("%-5s s %-4g seed %d centered %-5s cov_fixed_root %-5s\n",
                arm, s, seed, isTRUE(h$centered),
                !is.null(ns$sdr_of(f)$cov_fixed_root)))
  }
}
